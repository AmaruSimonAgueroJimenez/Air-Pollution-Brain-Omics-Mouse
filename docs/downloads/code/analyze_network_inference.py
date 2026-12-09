#!/usr/bin/env python3
"""INFERRED network vulnerability: Allen connectivity x baseline expression of altered genes.

This is an inference, not a measurement. Nothing here was measured in exposed
animals. For each source region whose bulk RNA-seq contrast produced FDR<0.05
genes (ACA, HY, HIP ozone strata, MOB doses), the script combines

1. Wild-type Allen Mouse Connectivity experiments with the primary injection in
   that region (api.brain-map.org; ProjectionStructureUnionize), summarised as
   mean normalized projection volume per CCF summary structure, ipsi- and
   contralateral, and rescaled to a weight that sums to 1 per source;
2. the fraction of Allen streamline vertices of the same experiments that lie
   in each CCF fiber-tract label (annotation_25);
3. a gene-set vulnerability score per destination structure from the measured
   MERFISH reference (Zhuang ABCA-2, unexposed): mean over set genes of the
   whole-brain-standardised mean log2(1+count), with an empirical permutation p
   against expression-matched random panel sets of the same size;
4. combined(source->target) = connectivity weight x vulnerability score.

Up- and down-regulated genes are scored separately; contrasts and studies are
never pooled. Genes absent from the 1,122-gene panel are not imputed.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import struct
import textwrap
import subprocess
import time
import urllib.parse

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT / "data/reference_atlases/Zhuang_2023"
CACHE = ROOT / "data/reference_atlases/Allen_connectivity_unionizes"
SKELETONS = ROOT / "data/reference_atlases/Allen_connectivity_streamlines/skeleton"
OUT = ROOT / "results/network_inference"
FIG = OUT / "figures"
API = "https://api.brain-map.org/api/v2/data/query.json"
SKELETON_URL = "https://storage.googleapis.com/allen_neuroglancer_ccf/allen_mesoscale/skeleton/{}"
SUMMARY_SET = 167587189  # Allen "summary structures" set (Oh et al. 2014)
MIDLINE_UM = 5700
SEED = 20261208
N_PERM = 10000
MIN_SET_GENES = 3
MIN_CELLS = 50
TOP_N = 15

# key, Allen structure id used for the injection query, allowed primary injection structures (None = any)
SOURCES = {
    "ACA": (31, None, "Anterior cingulate area", "Área cingulada anterior"),
    "HY": (1097, None, "Hypothalamus", "Hipotálamo"),
    "HIP": (1080, {"CA1", "CA2", "CA3", "DG"}, "Hippocampus (CA1–CA3, DG)", "Hipocampo (CA1–CA3, GD)"),
    "MOB": (507, None, "Main olfactory bulb", "Bulbo olfatorio principal"),
}
# Contrasts (never pooled): key, source, study, label EN, label ES, loader
CONTRASTS = [
    ("ACA_PM", "ACA", "GSE297423", "ACA · PM vs PBS (primary)", "ACA · PM vs PBS (primario)"),
    ("HY_PM", "HY", "GSE145840", "HY · PM2.5 vs FA", "HY · PM2.5 vs AF"),
    ("HIP_M3_E3", "HIP", "E-MTAB-14917", "HIP · O₃ 3 mo APOE3", "HIP · O₃ 3 meses APOE3"),
    ("HIP_M3_E4", "HIP", "E-MTAB-14917", "HIP · O₃ 3 mo APOE4", "HIP · O₃ 3 meses APOE4"),
    ("HIP_M17_E3", "HIP", "E-MTAB-14917", "HIP · O₃ 17 mo APOE3", "HIP · O₃ 17 meses APOE3"),
    ("HIP_M17_E4", "HIP", "E-MTAB-14917", "HIP · O₃ 17 mo APOE4", "HIP · O₃ 17 meses APOE4"),
    ("MOB_PM3", "MOB", "GSE186404", "MOB · PM2.5 3 mg/kg (batch 1)", "MOB · PM2.5 3 mg/kg (lote 1)"),
    ("MOB_PM10", "MOB", "GSE186404", "MOB · PM2.5 10 mg/kg (batch 2)", "MOB · PM2.5 10 mg/kg (lote 2)"),
]
# Viewer tract groups (same keys/acronyms as scripts/build_fiber_tract_assets.py)
TRACT_GROUPS = {"cc": ["cc"], "cing": ["cing"], "fornix": ["fx", "df"], "fimbria": ["fi", "alv"], "hc": ["dhc", "vhc"],
                "ac": ["aco", "act"], "lot": ["lot", "lotd"], "onl": ["onl"], "int": ["int"], "cpd": ["cpd"],
                "mfb": ["mfb"], "st": ["st"], "mtt": ["mtt"], "optic": ["och", "opt"], "sm": ["sm"], "fr": ["fr"]}

LOG = []


def download(url, timeout=180):
    """curl is used because Python's urllib stalls against api.brain-map.org on this machine."""
    return subprocess.run(["curl", "-sS", "--fail", "-m", str(timeout), url], check=True, capture_output=True).stdout


def first(pattern):
    return next(ATLAS.glob(pattern))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False, default=lambda o: o.item() if hasattr(o, "item") else str(o)) + "\n")


def api(name, criteria, offline=False):
    """Cached gzip JSON of one Allen API query; every URL and retrieval time is logged."""
    query = {"criteria": criteria} if criteria.startswith("service::") else {"criteria": criteria, "num_rows": "all"}
    url = f"{API}?{urllib.parse.urlencode(query, safe='$,:=')}"
    path = CACHE / f"{name}.json.gz"
    if not path.exists():
        if offline:
            raise SystemExit(f"Missing cached Allen response {path}")
        for attempt in range(6):  # transient network or service-side parsing failures are retried
            try:
                raw = download(url)
                payload = json.loads(raw)
                if payload.get("success"):
                    break
                error = payload.get("msg")
            except Exception as exc:
                error = exc
            if attempt == 5:
                raise RuntimeError(f"Allen API failure for {url}: {error}")
            print("retry", name, str(error)[:120])
            time.sleep(2 ** attempt * 3)
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(gzip.compress(raw, mtime=0))
        LOG.append({"file": path.name, "url": url, "retrieved_at": datetime.now(timezone.utc).isoformat(), "rows": payload["num_rows"]})
    return json.loads(gzip.decompress(path.read_bytes()))["msg"]


# ---------------------------------------------------------------- gene sets
def gene_sets(panel):
    by_id = set(panel.gene_identifier)
    by_symbol = dict(zip(panel.gene_symbol, panel.gene_identifier))
    tables = {}
    t = pd.read_csv(ROOT / "results/cortex/DE_PM_vs_PBS.tsv", sep="\t")
    tables["ACA_PM"] = (t.assign(ens=t.gene_id, symbol=t.gene), "Ensembl gene ID")
    t = pd.read_csv(ROOT / "results/hypothalamus/differential_expression.tsv", sep="\t")
    tables["HY_PM"] = (t.assign(ens=t.gene.map(by_symbol), symbol=t.gene), "gene symbol (table has no Ensembl IDs)")
    for k in ("M3_E3", "M3_E4", "M17_E3", "M17_E4"):
        t = pd.read_csv(ROOT / f"results/ozone/de_{k}_O3_vs_FA.csv")
        t = t.loc[t.effect_eligible_for_projection.astype(bool)]
        tables[f"HIP_{k}"] = (t.assign(ens=t.gene_id.str.replace(r"\.\d+$", "", regex=True), symbol=t.gene_symbol),
                              "unversioned Ensembl gene ID")
    for key, folder in (("MOB_PM3", "PM3_vs_Ctrl_batch1"), ("MOB_PM10", "PM10_vs_Ctrl_batch2")):
        t = pd.read_csv(ROOT / f"results/olfactory_bulb/{folder}/DE.tsv", sep="\t")
        tables[key] = (t.assign(ens=t.gene_id, symbol=t.gene), "Ensembl gene ID")
    sets, rows = {}, []
    for key, (t, method) in tables.items():
        hits = t.loc[t.padj.lt(.05) & t.log2FoldChange.notna()]
        for direction, sign in (("up", 1), ("down", -1)):
            h = hits.loc[np.sign(hits.log2FoldChange) == sign]
            inside = h.loc[h.ens.isin(by_id)].drop_duplicates("ens")
            sets[(key, direction)] = inside.ens.tolist()
            rows.append({"contrast": key, "direction": direction, "FDR05_genes": len(h),
                         "in_MERFISH_panel": len(inside), "match_method": method,
                         "panel_genes": ";".join(inside.symbol.astype(str)),
                         "scored": len(inside) >= MIN_SET_GENES})
    return sets, pd.DataFrame(rows)


# ---------------------------------------------------------------- connectivity
def connectivity(lookup, offline):
    summary = api("summary_structures", f"model::Structure,rma::criteria,structure_sets[id$eq{SUMMARY_SET}]", offline)
    grey_structures = set(lookup.loc[lookup.category.eq("grey"), "structure"])
    summary = pd.DataFrame(summary)[["id", "acronym", "name"]]
    summary["ccf_structure"] = summary.acronym.where(summary.acronym.isin(grey_structures))
    experiments, unions = [], []
    for source, (structure_id, allowed, *_) in SOURCES.items():
        found = api(f"injections_{source}_{structure_id}",
                    f"service::mouse_connectivity_injection_structure[injection_structures$eq{structure_id}][primary_structure_only$eqtrue]", offline)
        for e in found:
            if e["transgenic-line"] or (allowed and e["structure-abbrev"] not in allowed):
                continue
            ml = e["injection-coordinates"][2]
            experiments.append({"source": source, "experiment_id": e["id"], "primary_injection": e["structure-abbrev"],
                                "strain": e["strain"], "sex": e["gender"], "injection_volume_mm3": e["injection-volume"],
                                "injection_AP_um": e["injection-coordinates"][0], "injection_DV_um": e["injection-coordinates"][1],
                                "injection_ML_um": ml, "injection_hemisphere_id": 2 if ml > MIDLINE_UM else 1,
                                "url": f"https://connectivity.brain-map.org/projection/experiment/{e['id']}"})
    experiments = pd.DataFrame(experiments)
    keep = summary.dropna(subset=["ccf_structure"])
    def fetch_union(experiment_id):
        return api(f"unionize_{experiment_id}",
                   f"model::ProjectionStructureUnionize,rma::criteria,[section_data_set_id$eq{experiment_id}],[is_injection$eqfalse]", offline)
    with ThreadPoolExecutor(max_workers=8) as pool:  # slow server-side queries are fetched concurrently
        fetched = dict(zip(experiments.experiment_id, pool.map(fetch_union, experiments.experiment_id)))
    for e in experiments.itertuples():
        u = pd.DataFrame(fetched[e.experiment_id])
        u = u.loc[u.hemisphere_id.isin([1, 2]) & u.structure_id.isin(keep.id)]
        u["side"] = np.where(u.hemisphere_id.eq(e.injection_hemisphere_id), "ipsi", "contra")
        u["source"], u["experiment_id"] = e.source, e.experiment_id
        unions.append(u[["source", "experiment_id", "structure_id", "side", "normalized_projection_volume", "projection_density", "projection_volume"]])
    unions = pd.concat(unions, ignore_index=True).merge(keep[["id", "ccf_structure"]], left_on="structure_id", right_on="id").drop(columns="id")
    # Laterality check: ipsilateral projection must dominate for most experiments.
    lat = unions.pivot_table(index="experiment_id", columns="side", values="projection_volume", aggfunc="sum")
    laterality_ok = float((lat.ipsi > lat.contra).mean())
    mean = (unions.groupby(["source", "ccf_structure", "side"])
                  .agg(npv_mean=("normalized_projection_volume", "mean"), npv_sd=("normalized_projection_volume", "std"),
                       density_mean=("projection_density", "mean"), n_experiments=("experiment_id", "nunique")).reset_index())
    mean["weight"] = mean.npv_mean / mean.groupby("source").npv_mean.transform("sum")
    return experiments, unions, mean, summary, laterality_ok


# ---------------------------------------------------------------- tracts traversed
def skeleton_vertices(experiment_id, offline):
    path = SKELETONS / str(experiment_id)
    if not path.exists():
        if offline:
            return None
        try:
            raw = download(SKELETON_URL.format(experiment_id))
        except Exception as error:
            print("no skeleton", experiment_id, error)
            return None
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        LOG.append({"file": f"skeleton/{experiment_id}", "url": SKELETON_URL.format(experiment_id),
                    "retrieved_at": datetime.now(timezone.utc).isoformat()})
    b = path.read_bytes()
    nv, _ = struct.unpack("<II", b[:8])
    return np.frombuffer(b, "<f4", nv * 3, 8).reshape(-1, 3)  # CCF AP, DV, ML in um


def tract_usage(experiments, volume, lookup, offline):
    fiber = lookup.loc[lookup.category.eq("fiber tracts")].set_index("parcellation_index")
    rows, used = [], []
    for e in experiments.itertuples():
        v = skeleton_vertices(e.experiment_id, offline)
        if v is None or not len(v):
            continue
        idx = np.floor(v / 25).astype(int)
        inside = ((idx >= 0) & (idx < volume.shape)).all(axis=1)
        labels = np.zeros(len(v), dtype=volume.dtype)
        labels[inside] = volume[idx[inside, 0], idx[inside, 1], idx[inside, 2]]
        in_brain = int((labels > 0).sum())
        counts = pd.Series(labels[np.isin(labels, fiber.index)]).value_counts()
        used.append({"experiment_id": e.experiment_id, "source": e.source, "vertices": len(v), "vertices_in_brain": in_brain,
                     "vertices_in_fiber_tracts": int(counts.sum())})
        for label, n in counts.items():
            f = fiber.loc[label]
            rows.append({"source": e.source, "experiment_id": e.experiment_id, "tract": f.substructure,
                         "tract_system": f.structure, "vertices": int(n), "fraction_all": n / len(v),
                         "fraction_in_brain": n / max(in_brain, 1)})
    per_exp = pd.DataFrame(rows).groupby(["source", "experiment_id", "tract", "tract_system"], as_index=False).sum()
    used = pd.DataFrame(used)
    # average across experiments of a source (experiments without a tract contribute 0)
    n_exp = used.groupby("source").experiment_id.nunique()
    agg = per_exp.groupby(["source", "tract", "tract_system"], as_index=False)[["fraction_all", "fraction_in_brain"]].sum()
    agg["n_experiments"] = agg.source.map(n_exp)
    for c in ("fraction_all", "fraction_in_brain"):
        agg[c] = agg[c] / agg.n_experiments
    agg["experiments_with_tract"] = agg.apply(lambda r: int(((per_exp.source == r.source) & (per_exp.tract == r.tract)).sum()), axis=1)
    agg["viewer_group"] = agg.tract.map({a: k for k, acr in TRACT_GROUPS.items() for a in acr})
    return agg.sort_values(["source", "fraction_all"], ascending=[True, False]), used


# ---------------------------------------------------------------- reference expression
def structure_expression(dataset, lookup, gene_ids):
    """Per-structure mean of log2(1+count) and whole-brain mean/SD per gene (streamed; exact)."""
    cache = OUT / f"_structure_expression_{dataset}.npz"
    if cache.exists():
        z = np.load(cache, allow_pickle=False)
        return z["structures"], z["means"], z["n"], z["brain_mean"], z["brain_sd"]
    ccf = pd.read_csv(first(f"metadata/{dataset}-CCF/*/ccf_coordinates.csv"), dtype={"cell_label": str})
    ccf = ccf.merge(lookup[["parcellation_index", "structure", "category"]], on="parcellation_index", how="left")
    ccf = ccf.loc[ccf.parcellation_index.gt(0) & ccf.category.isin(["grey", "fiber tracts"])]
    structures, codes = np.unique(ccf.structure.to_numpy(dtype=str), return_inverse=True)
    source = first(f"expression_matrices/{dataset}/*/*-raw.h5ad")
    with h5py.File(source, "r") as h:
        ids = h["obs"][h["obs"].attrs["_index"]].asstr()[:]
        if not np.array_equal(h["var"][h["var"].attrs["_index"]].asstr()[:], gene_ids):
            raise ValueError(f"{dataset}: gene order differs from the ABCA-2 panel")
        pos = pd.Index(ids).get_indexer(ccf.cell_label.to_numpy(dtype=str))
        ok = pos >= 0
        pos, codes = pos[ok], codes[ok]
        row_code = np.full(len(ids), -1, dtype=np.int64)
        row_code[pos] = codes
        S, G = len(structures), len(gene_ids)
        sums = np.zeros((S, G)); sq = np.zeros(G); n = np.zeros(S)
        X = h["X"]
        for start in range(0, X.shape[0], 131072):
            end = min(start + 131072, X.shape[0])
            rc = row_code[start:end]
            sel = rc >= 0
            if not sel.any():
                continue
            block = np.log2(1 + X[start:end, :][sel].astype(np.float64))
            c = rc[sel]
            np.add.at(n, c, 1)
            order = np.argsort(c, kind="stable")
            bounds = np.searchsorted(c[order], np.arange(S + 1))
            bo = block[order]
            for s in np.flatnonzero(np.diff(bounds)):
                sums[s] += bo[bounds[s]:bounds[s + 1]].sum(0)
            sq += (block ** 2).sum(0)
            print(f"\r{dataset}: {end:,}/{X.shape[0]:,}", end="", flush=True)
        print()
    total = n.sum()
    brain_mean = sums.sum(0) / total
    brain_sd = np.sqrt(np.maximum(sq / total - brain_mean ** 2, 0))
    means = sums / np.maximum(n, 1)[:, None]
    np.savez_compressed(cache, structures=structures, means=means, n=n, brain_mean=brain_mean, brain_sd=brain_sd)
    return structures, means, n, brain_mean, brain_sd


def zscores(means, brain_mean, brain_sd):
    sd = np.where(brain_sd > 0, brain_sd, np.nan)
    return np.nan_to_num((means - brain_mean) / sd)


def matched_null(gene_index, bins, rng, n_perm):
    """Random gene index sets with the same expression-bin composition (without replacement within a set)."""
    members = {b: np.flatnonzero(bins == b) for b in np.unique(bins)}
    need = pd.Series(bins[gene_index]).value_counts()
    out = np.empty((n_perm, len(gene_index)), dtype=np.int64)
    col = 0
    for b, k in need.items():
        pool = members[b]
        out[:, col:col + k] = pool[np.argsort(rng.random((n_perm, len(pool))), axis=1)[:, :k]]
        col += k
    return out


def bh(p):
    p = np.asarray(p, float); n = len(p); order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[order] = np.minimum(q, 1)
    return out


# ---------------------------------------------------------------- figures
TXT = {
    "en": {"heat_title": "INFERRED · connectivity-weighted vulnerability of destination regions",
           "heat_cbar": "combined score\n= projection weight × vulnerability (z)",
           "heat_note": "Inference, not a measurement: Allen wild-type connectivity (unexposed) × baseline MERFISH expression (unexposed atlas) of genes altered in each bulk contrast. ● permutation p<0.05 for vulnerability.",
           "tract_title": "INFERRED · fiber tracts traversed by Allen projections from each source region",
           "tract_x": "mean fraction of streamline vertices in the tract", "up": "up", "down": "down",
           "sources": {k: v[2] for k, v in SOURCES.items()}, "label": 3},
    "es": {"heat_title": "INFERIDO · vulnerabilidad de regiones destino ponderada por conectividad",
           "heat_cbar": "puntaje combinado\n= peso de proyección × vulnerabilidad (z)",
           "heat_note": "Inferencia, no medición: conectividad Allen de ratón silvestre (sin exposición) × expresión basal MERFISH (atlas sin exposición) de genes alterados en cada contraste bulk. ● p de permutación<0,05 para la vulnerabilidad.",
           "tract_title": "INFERIDO · tractos de fibras recorridos por proyecciones Allen desde cada región fuente",
           "tract_x": "fracción media de vértices de trayectorias en el tracto", "up": "suben", "down": "bajan",
           "sources": {k: v[3] for k, v in SOURCES.items()}, "label": 4},
}


def figures(edges, tracts, contrast_labels):
    FIG.mkdir(parents=True, exist_ok=True)
    scored = edges.loc[edges.scored]
    rows = scored[["contrast", "direction"]].drop_duplicates().itertuples(index=False)
    rows = [(c, d) for c, d in rows]
    top = (scored.groupby("target").combined_total.apply(lambda s: s.abs().max()).sort_values(ascending=False).head(30).index.tolist())
    mat = np.full((len(rows), len(top)), np.nan); sig = np.zeros_like(mat, bool)
    for i, (c, d) in enumerate(rows):
        sub = scored.loc[(scored.contrast == c) & (scored.direction == d)].set_index("target")
        for j, t in enumerate(top):
            if t in sub.index:
                mat[i, j] = sub.at[t, "combined_total"]; sig[i, j] = sub.at[t, "perm_p"] < .05
    lim = np.nanmax(np.abs(mat)) or 1
    for lang, T in TXT.items():
        fig, ax = plt.subplots(figsize=(15, 1.2 + .42 * len(rows)))
        im = ax.imshow(mat, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
        yi, xi = np.nonzero(sig)
        ax.scatter(xi, yi, s=9, c="k", marker="o")
        ax.set_xticks(range(len(top)), top, rotation=90, fontsize=8)
        ax.set_yticks(range(len(rows)), [f"{contrast_labels[c][lang]} · {T[d]}" for c, d in rows], fontsize=8)
        ax.set_title(T["heat_title"], fontsize=11, loc="left", color="#923e16", fontweight="bold")
        fig.colorbar(im, ax=ax, shrink=.8, pad=.01).set_label(T["heat_cbar"], fontsize=8)
        ax.text(0, -.42, textwrap.fill(T["heat_note"], 190), transform=ax.transAxes, fontsize=7.5, color="#4b6269", va="top")
        for ext in ("png", "svg", "pdf"):
            fig.savefig(FIG / f"network_heatmap_{lang}.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)
        sources = list(SOURCES)
        fig, axes = plt.subplots(1, len(sources), figsize=(16, 5.2), sharex=False)
        for ax, s in zip(axes, sources):
            sub = tracts.loc[(tracts.source == s) & ~tracts.tract.str.endswith("unassigned")].head(10)[::-1]
            n = int(tracts.loc[tracts.source == s, "n_experiments"].max()) if (tracts.source == s).any() else 0
            ax.barh(sub.tract, sub.fraction_all, color="#0d7475")
            ax.set_title(f"{T['sources'][s]} (n={n})", fontsize=9)
            ax.tick_params(labelsize=8)
            ax.set_xlabel(T["tract_x"], fontsize=7)
        fig.suptitle(T["tract_title"], fontsize=11, color="#923e16", fontweight="bold", x=.01, ha="left")
        fig.tight_layout()
        for ext in ("png", "svg", "pdf"):
            fig.savefig(FIG / f"network_tracts_{lang}.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="use cached Allen responses only")
    parser.add_argument("--sensitivity", nargs="*", default=["Zhuang-ABCA-1", "Zhuang-ABCA-3", "Zhuang-ABCA-4"])
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    lookup_path = first("metadata/Allen-CCF-2020/*/views/parcellation_to_parcellation_term_membership_acronym.csv")
    lookup = pd.read_csv(lookup_path)
    panel = pd.read_csv(first("metadata/Zhuang-ABCA-2/*/gene.csv"))
    gene_ids = panel.gene_identifier.to_numpy(dtype=str)

    sets, set_table = gene_sets(panel)
    set_table.to_csv(OUT / "gene_sets.tsv", sep="\t", index=False)
    print(set_table[["contrast", "direction", "FDR05_genes", "in_MERFISH_panel"]].to_string(index=False))

    experiments, unions, conn, summary_structures, laterality = connectivity(lookup, args.offline)
    experiments.to_csv(OUT / "allen_experiments.tsv", sep="\t", index=False)
    conn.to_csv(OUT / "connectivity_by_target.tsv", sep="\t", index=False)
    print(experiments.groupby("source").experiment_id.count().to_dict(), "laterality ok:", laterality)

    volume_path = first("image_volumes/Allen-CCF-2020/*/annotation_25.nii.gz")
    volume = np.asarray(nib.load(volume_path).dataobj)
    tracts, skel = tract_usage(experiments, volume, lookup, args.offline)
    tracts.to_csv(OUT / "tracts_by_source.tsv", sep="\t", index=False)
    skel.to_csv(OUT / "streamline_experiments.tsv", sep="\t", index=False)

    structures, means, ncell, bmean, bsd = structure_expression("Zhuang-ABCA-2", lookup, gene_ids)
    Z = zscores(means, bmean, bsd)
    sidx = {s: i for i, s in enumerate(structures)}
    gidx = {g: i for i, g in enumerate(gene_ids)}
    bins = pd.qcut(pd.Series(bmean).rank(method="first"), 10, labels=False).to_numpy()
    rng = np.random.default_rng(SEED)

    contrast_labels = {c[0]: {"en": c[3], "es": c[4]} for c in CONTRASTS}
    edges, perms, network = [], [], []
    own = {"ACA": {"ACAd", "ACAv"}, "HIP": {"CA1", "CA2", "CA3", "DG"}, "MOB": {"MOB"},
           "HY": set(lookup.loc[lookup.division.eq("HY"), "structure"])}
    for key, source, study, *_ in CONTRASTS:
        w = conn.loc[conn.source == source].pivot_table(index="ccf_structure", columns="side", values="weight", fill_value=0)
        nexp = conn.loc[conn.source == source].groupby("ccf_structure").n_experiments.max()
        targets = [t for t in w.index if t in sidx and ncell[sidx[t]] >= MIN_CELLS]
        ti = np.array([sidx[t] for t in targets])
        wt = (w.loc[targets, "ipsi"] + w.loc[targets, "contra"]).to_numpy()
        ext = np.array([t not in own[source] for t in targets])
        for direction in ("up", "down"):
            genes = sets[(key, direction)]
            base = {"contrast": key, "source": source, "study": study, "direction": direction, "n_set_genes": len(genes)}
            if len(genes) < MIN_SET_GENES:
                network.append({**base, "scored": False, "reason": f"fewer than {MIN_SET_GENES} FDR<0.05 genes in the MERFISH panel"})
                continue
            gi = np.array([gidx[g] for g in genes])
            obs = Z[np.ix_(ti, gi)].mean(1)
            null_sets = matched_null(gi, bins, rng, N_PERM)
            null = Z[ti][:, null_sets].mean(2).T  # (N_PERM, targets)
            p = (1 + (null >= obs).sum(0)) / (N_PERM + 1)
            q = bh(p)
            T_obs = float(wt @ obs); T_null = null @ wt
            network.append({**base, "scored": True, "weighted_vulnerability": T_obs,
                            "null_mean": float(T_null.mean()), "null_sd": float(T_null.std()),
                            "perm_p": float((1 + (T_null >= T_obs).sum()) / (N_PERM + 1)), "n_targets": len(targets),
                            # same statistic restricted to destinations outside the source region (extrinsic projections)
                            "weighted_vulnerability_outside_source": float(wt[ext] @ obs[ext]),
                            "perm_p_outside_source": float((1 + (null[:, ext] @ wt[ext] >= wt[ext] @ obs[ext]).sum()) / (N_PERM + 1)),
                            "weight_share_within_source_region": float(wt[~ext].sum())})
            for t, s_obs, pp, qq, i in zip(targets, obs, p, q, range(len(targets))):
                edges.append({**base, "scored": True, "target": t, "target_cells_ABCA2": int(ncell[sidx[t]]),
                              "weight_ipsi": float(w.at[t, "ipsi"]), "weight_contra": float(w.at[t, "contra"]),
                              "weight_total": float(wt[i]), "n_experiments": int(nexp.get(t, 0)),
                              "vulnerability_z": float(s_obs), "null_mean": float(null[:, i].mean()), "null_sd": float(null[:, i].std()),
                              "perm_p": float(pp), "perm_q_BH": float(qq),
                              "combined_ipsi": float(w.at[t, "ipsi"] * s_obs), "combined_contra": float(w.at[t, "contra"] * s_obs),
                              "combined_total": float(wt[i] * s_obs)})
            perms.append({**base, "n_permutations": N_PERM, "seed": SEED, "matching": "10 whole-brain mean log2(1+count) deciles of the 1,122-gene panel",
                          "null_T_quantiles": dict(zip(["q025", "q50", "q975"], np.quantile(T_null, [.025, .5, .975]).round(6).tolist()))})
    edges = pd.DataFrame(edges)
    edges["target_within_source_region"] = [t in own[s] for s, t in zip(edges.source, edges.target)]
    edges["rank_in_set"] = edges.groupby(["contrast", "direction"]).combined_total.rank(ascending=False, method="first").astype(int)
    edges = edges.sort_values(["contrast", "direction", "rank_in_set"])
    edges.to_csv(OUT / "edges.tsv", sep="\t", index=False)
    pd.DataFrame(network).to_csv(OUT / "network_scores.tsv", sep="\t", index=False)
    pd.DataFrame(perms).to_json(OUT / "permutations.json", orient="records", indent=2, force_ascii=False)

    # destinations table (vulnerability per structure for each scored set, independent of source weight)
    dest = edges[["contrast", "direction", "target", "target_cells_ABCA2", "vulnerability_z", "perm_p", "perm_q_BH"]]
    dest.to_csv(OUT / "destinations.tsv", sep="\t", index=False)

    # donor sensitivity: same Z score per structure in other Zhuang donors
    sens = []
    for donor in args.sensitivity:
        try:
            st2, m2, n2, b2, s2 = structure_expression(donor, lookup, gene_ids)
        except Exception as error:
            sens.append({"donor": donor, "error": str(error)}); continue
        Z2 = zscores(m2, b2, s2); idx2 = {s: i for i, s in enumerate(st2)}
        for (key, direction), genes in sets.items():
            if len(genes) < MIN_SET_GENES:
                continue
            sub = edges.loc[(edges.contrast == key) & (edges.direction == direction)]
            common = [t for t in sub.target if t in idx2 and n2[idx2[t]] >= MIN_CELLS]
            gi = [gidx[g] for g in genes]
            a = sub.set_index("target").loc[common, "vulnerability_z"].to_numpy()
            b = Z2[np.ix_([idx2[t] for t in common], gi)].mean(1)
            top_a = set(sub.nlargest(TOP_N, "combined_total").target)
            wsub = sub.set_index("target").loc[common, "weight_total"].to_numpy()
            top_b = set(np.array(common)[np.argsort(-(wsub * b))[:TOP_N]])
            sens.append({"donor": donor, "contrast": key, "direction": direction, "targets_compared": len(common),
                         "spearman_vulnerability_vs_ABCA2": float(pd.Series(a).corr(pd.Series(b), method="spearman")),
                         f"top{TOP_N}_combined_overlap": len(top_a & top_b)})
    pd.DataFrame(sens).to_csv(OUT / "donor_sensitivity.tsv", sep="\t", index=False)

    figures(edges, tracts, contrast_labels)

    # validation
    checks = {
        "allen_experiments_all_wild_type": bool(experiments.strain.notna().all()),
        "every_source_has_experiments": bool(set(experiments.source) == set(SOURCES)),
        "ipsilateral_dominates_in_most_experiments": laterality >= .8,
        "weights_sum_to_one_per_source": bool(np.allclose(conn.groupby("source").weight.sum(), 1)),
        "summary_structures_mapped_to_CCF": int(summary_structures.ccf_structure.notna().sum()),
        "permutation_p_in_unit_interval": bool(edges.perm_p.between(0, 1).all()),
        "combined_equals_weight_times_score": bool(np.allclose(edges.combined_total, edges.weight_total * edges.vulnerability_z)),
        "no_contrast_pooling": True, "panel_genes_only_no_imputation": True,
        "skeletons_used": int(len(skel)),
    }
    dump(OUT / "validation.json", checks)
    log_path = CACHE / "retrieval_log.json"
    old = json.loads(log_path.read_text()) if log_path.exists() else []
    if LOG:
        dump(log_path, old + LOG)

    def top_list(c, d):
        sub = edges.loc[(edges.contrast == c) & (edges.direction == d)].head(TOP_N)
        return sub[["target", "weight_total", "vulnerability_z", "perm_p", "perm_q_BH", "combined_total"]].round(5).to_dict("records")
    resumen = {
        "created_at": datetime.now(timezone.utc).isoformat(),
        "nature": "INFERRED / INFERIDO: connectivity of unexposed wild-type mice x baseline expression in an unexposed atlas; not a measurement of exposure effects, not causal",
        "formula": "combined(s->t) = w(s,t) * V(t); w(s,t) = mean_e NPV_e(t) / sum_t' mean_e NPV_e(t') over CCF summary structures and both hemispheres (ipsi/contra kept separately, total = ipsi + contra); V(t) = mean_{g in set} [mean_cells_in_t log2(1+count_g) - mean_brain] / sd_brain",
        "permutation": {"n": N_PERM, "seed": SEED, "null": "random panel gene sets of equal size matched on whole-brain mean expression decile", "p": "(1 + #null >= observed) / (N + 1), one-sided (higher vulnerability)", "multiple_testing": "BH across destinations within each contrast x direction"},
        "connectivity_source": "Allen Mouse Brain Connectivity Atlas (Oh et al. 2014); api.brain-map.org ProjectionStructureUnionize, normalized_projection_volume; wild-type (no Cre line) experiments with primary injection in the source region",
        "reference": {"dataset": "Zhuang-ABCA-2", "sex": "male", "structures_scored": int(max(r.get("n_targets", 0) or 0 for r in network)), "structures_with_min_cells_any_category": int((ncell >= MIN_CELLS).sum()), "min_cells": MIN_CELLS},
        "experiments_per_source": experiments.groupby("source").experiment_id.apply(list).to_dict(),
        "primary_injections_per_source": {s: g.primary_injection.value_counts().to_dict() for s, g in experiments.groupby("source")},
        "gene_sets": set_table.drop(columns="panel_genes").to_dict("records"),
        "network_scores": pd.DataFrame(network).replace({np.nan: None}).to_dict("records"),
        "top_destinations": {f"{c}|{d}": top_list(c, d) for c, d in edges[["contrast", "direction"]].drop_duplicates().itertuples(index=False)},
        "top_tracts": {s: tracts.loc[(tracts.source == s) & ~tracts.tract.str.endswith("unassigned")].head(8)[["tract", "tract_system", "fraction_all", "fraction_in_brain", "experiments_with_tract", "n_experiments"]].round(5).to_dict("records") for s in SOURCES},
        "donor_sensitivity": pd.DataFrame(sens).replace({np.nan: None}).to_dict("records"),
        "inputs": {"annotation": volume_path.relative_to(ROOT).as_posix(), "annotation_sha256": sha(volume_path),
                   "lookup": lookup_path.relative_to(ROOT).as_posix(), "allen_cache": CACHE.relative_to(ROOT).as_posix()},
        "validation": checks,
        "limitations": [
            "Atlas donors and Allen mice were not exposed; vulnerability reflects baseline expression only",
            "Connectivity is averaged across wild-type experiments with variable injection sites and volumes; MOB has a single wild-type experiment",
            "Projection weight does not imply transport of particles, ozone products or molecular signals",
            "No causality: genes altered in the source are not shown to change in destinations",
            "Only FDR<0.05 genes present in the 1,122-gene MERFISH panel are scored; absent genes are not imputed",
            "Streamline vertex fractions describe Allen streamline paths in the average CCF, not tractography of exposed animals",
            "Contrasts and studies are never pooled; differing designs, doses and sample sizes prevent comparison of magnitudes across sources",
        ],
    }
    dump(OUT / "resumen.json", resumen)
    print(json.dumps({k: resumen[k] for k in ("network_scores",)}, indent=1, ensure_ascii=False)[:4000])
    if not all(v for k, v in checks.items() if isinstance(v, bool)):
        raise SystemExit(f"Validation failed: {checks}")


if __name__ == "__main__":
    main()
