#!/usr/bin/env python3
"""Write the INFERRED network viewer asset (docs/assets/viewer-network/network-data.js).

Reads results/network_inference (run scripts/analyze_network_inference.py first)
and the CCF annotation volume. Destination meshes are split at the CCF midline:
the right hemisphere (Allen injection side) is coloured by the ipsilateral
combined score and the left by the contralateral one. Tract surfaces and
streamlines come from the shared assets in docs/assets/viewer/.
Nothing here is a measurement of exposed animals.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

from build_fiber_tract_assets import tract_surface
import analyze_network_inference as net

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results/network_inference"
WEB = ROOT / "docs/assets/viewer-network"
MIDLINE_INDEX = 228  # 5.7 mm / 25 um
TOP = 15


def mesh(mask, step):
    """Smoothed surface at the coarsest workable step (falls back to finer steps for small structures)."""
    if mask.sum() < 8:
        return None
    for s in range(step, 0, -1):
        try:
            return tract_surface(mask, s)
        except (ValueError, RuntimeError):
            continue
    return None


def main():
    WEB.mkdir(parents=True, exist_ok=True)
    lookup = pd.read_csv(net.first("metadata/Allen-CCF-2020/*/views/parcellation_to_parcellation_term_membership_acronym.csv"))
    volume = np.asarray(nib.load(net.first("image_volumes/Allen-CCF-2020/*/annotation_25.nii.gz")).dataobj)
    edges = pd.read_csv(RES / "edges.tsv", sep="\t")
    network = pd.read_csv(RES / "network_scores.tsv", sep="\t")
    tracts = pd.read_csv(RES / "tracts_by_source.tsv", sep="\t")
    experiments = pd.read_csv(RES / "allen_experiments.tsv", sep="\t")
    gene_sets = pd.read_csv(RES / "gene_sets.tsv", sep="\t")
    labels = {c[0]: (c[3], c[4]) for c in net.CONTRASTS}

    sets = []
    for row in network.itertuples():
        g = gene_sets.loc[(gene_sets.contrast == row.contrast) & (gene_sets.direction == row.direction)].iloc[0]
        item = {"key": f"{row.contrast}|{row.direction}", "contrast": row.contrast, "source": row.source, "study": row.study,
                "direction": row.direction, "label_en": labels[row.contrast][0], "label_es": labels[row.contrast][1],
                "FDR05_genes": int(g.FDR05_genes), "panel_genes": int(g.in_MERFISH_panel),
                "genes": [] if pd.isna(g.panel_genes) else str(g.panel_genes).split(";"), "scored": bool(row.scored)}
        if row.scored:
            sub = edges.loc[(edges.contrast == row.contrast) & (edges.direction == row.direction)]
            top = sub.sort_values("combined_total", ascending=False).head(TOP)
            item.update({"network_T": round(row.weighted_vulnerability, 5), "network_p": row.perm_p,
                         "targets": [{"t": r.target, "w_i": round(r.weight_ipsi, 5), "w_c": round(r.weight_contra, 5),
                                      "w": round(r.weight_total, 5), "v": round(r.vulnerability_z, 4), "p": r.perm_p,
                                      "q": round(r.perm_q_BH, 4), "c_i": round(r.combined_ipsi, 5), "c_c": round(r.combined_contra, 5),
                                      "c": round(r.combined_total, 5), "n": int(r.n_experiments)} for r in top.itertuples()]})
        else:
            item["reason_en"] = f"Fewer than {net.MIN_SET_GENES} FDR<0.05 genes are in the MERFISH panel; not scored."
            item["reason_es"] = f"Menos de {net.MIN_SET_GENES} genes FDR<0,05 están en el panel MERFISH; no se puntúa."
        sets.append(item)

    needed = sorted({t["t"] for s in sets for t in s.get("targets", [])})
    structure_index = lookup.groupby("structure").parcellation_index.apply(np.array)
    right = np.zeros(volume.shape, bool); right[:, :, MIDLINE_INDEX:] = True
    target_meshes = {}
    for t in needed:
        mask = np.isin(volume, structure_index[t])
        step = 3 if mask.sum() < 20_000 else 4 if mask.sum() < 150_000 else 5
        name = lookup.loc[lookup.structure == t, "division"].iloc[0]
        target_meshes[t] = {"division": name, "ipsi": mesh(mask & right, step), "contra": mesh(mask & ~right, step)}
    source_masks = {"ACA": ["ACAd", "ACAv"], "HY": list(lookup.loc[lookup.division.eq("HY"), "structure"].unique()),
                    "HIP": ["CA1", "CA2", "CA3", "DG"], "MOB": ["MOB"]}
    source_meshes = {s: mesh(np.isin(volume, lookup.loc[lookup.structure.isin(a) & lookup.category.eq("grey"), "parcellation_index"]), 5)
                     for s, a in source_masks.items()}
    brain = tract_surface(volume > 0, 8)

    usage = {}
    for s in net.SOURCES:
        sub = tracts.loc[(tracts.source == s) & tracts.viewer_group.notna()]
        usage[s] = {k: round(float(v), 5) for k, v in sub.groupby("viewer_group").fraction_all.sum().items()}
    top_tracts = {s: tracts.loc[(tracts.source == s) & ~tracts.tract.str.endswith("unassigned")].head(10)
                  [["tract", "tract_system", "fraction_all", "experiments_with_tract", "n_experiments"]].round(5).to_dict("records")
                  for s in net.SOURCES}
    exps = {s: experiments.loc[experiments.source == s, ["experiment_id", "primary_injection", "url"]].to_dict("records") for s in net.SOURCES}
    data = {"created_at": datetime.now(timezone.utc).isoformat(), "nature": "INFERRED",
            "sources": {s: {"label_en": v[2], "label_es": v[3], "n_experiments": len(exps[s]), "experiments": exps[s]} for s, v in net.SOURCES.items()},
            "sets": sets, "default_set": "ACA_PM|up", "tract_usage": usage, "top_tracts": top_tracts,
            "brain": brain, "source_meshes": source_meshes, "target_meshes": target_meshes,
            "formula": "combined = w × V; w = mean normalized projection volume (Allen WT) / Σ over targets; V = mean z of log2(1+count) of the set genes in the target (Zhuang ABCA-2)"}
    text = "window.NETWORK_DATA=" + json.dumps(net_safe(data), separators=(",", ":"), allow_nan=False, ensure_ascii=False) + ";\n"
    (WEB / "network-data.js").write_text(text)
    meta = {"asset": "docs/assets/viewer-network/network-data.js", "bytes": len(text.encode()), "sha256": hashlib.sha256(text.encode()).hexdigest(),
            "target_structures_meshed": needed, "sets": [s["key"] for s in sets]}
    (RES / "viewer_asset.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps({k: meta[k] for k in ("bytes",)}), len(needed), "target structures")


def net_safe(value):
    if isinstance(value, dict):
        return {str(k): net_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [net_safe(v) for v in value]
    if isinstance(value, np.generic):
        return net_safe(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


if __name__ == "__main__":
    main()
