#!/usr/bin/env python3
"""Bayesian, cell-type-resolved version of the regional MERFISH exposure scenario.

The deterministic scenario used by the 3D viewers is
    E_scenario(c,g) = E_ref(c,g) * 2**beta_g,
i.e. the same bulk log2 fold change beta_g for every cell c of the region. This script
replaces that single number by a posterior distribution for a cell-type-specific effect
delta_{g,k} (log2 scale) given the bulk estimate, the atlas composition of the region and
the atlas expression of the gene in each cell type.

Model (per contrast; g = gene of the MERFISH panel with a bulk estimate, k = cell group):
  mixture weights   w_gk = pi_k mu_gk / sum_j pi_j mu_gj
                    pi = class composition of the CCF region, mu_gk = mean MERFISH
                    imaging count of g in group k (ABCA-2 donor cells of that region)
  likelihood        bhat_g | delta_g. ~ N( sum_k w_gk delta_gk , s_g^2 )
                    (first-order linearisation of log2 of the mixture; bhat = MLE
                    log2FoldChange, s = lfcSE of DESeq2 / limma, never the shrunken value)
  prior             delta_gk = theta_g + u_gk ; theta_g ~ N(0,tau^2) ; u_gk ~ N(0,sigma_u^2)
  hyperpriors       tau ~ HalfNormal(1), sigma_u ~ HalfNormal(1) (log2 units), evaluated on
                    a fixed grid; their posterior uses the marginal likelihood at pi_hat
                    bhat_g ~ N(0, s_g^2 + tau^2 + sigma_u^2 ||w_g||^2)
  conditional posterior (closed form, conjugate Gaussian), with c_gk = tau^2 + sigma_u^2 w_gk,
                    v_g = s_g^2 + tau^2 + sigma_u^2 ||w_g||^2:
                    E[delta_gk] = c_gk bhat_g / v_g ; Var[delta_gk] = tau^2 + sigma_u^2 - c_gk^2 / v_g
  integration       D Monte Carlo draws; draw d pairs pi_d ~ Dirichlet(alpha) with one
                    (tau, sigma_u) drawn from the grid posterior; the posterior of delta_gk is the
                    equal-weight mixture of the D Gaussians. Quantiles by bisection of the
                    mixture CDF; P(delta>0) = mean_d Phi(m_d / sd_d).
  composition       alpha = alpha0 * p_ABCA2 with alpha0 moment-matched to the between-donor
                    variance of the class composition of the same CCF region in the Zhuang
                    ABCA-1..4 donors (capped at the ABCA-2 cell count); sensitivity:
                    alpha_k = n_k + 1/2 from ABCA-2 counts only.

Identifiability: with one bulk observation per gene, sigma_u is informed only through the
spread of ||w_g||^2 across genes, and u_gk only through the weights w. The script reports the
fraction of prior variance of u_gk removed by the data (it is small), the comparison with the
deterministic scenario (delta_gk = bhat_g for all k, no uncertainty), and a simulation-based
recovery check of the 95% credible-interval coverage.

Usage:  .venv-analysis/bin/python scripts/simulate_bayesian_celltype.py
Outputs: results/bayesian_simulation/ and docs/assets/viewer*/bayes.js
"""
from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import argparse
import hashlib
import json
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT / "data/reference_atlases/Zhuang_2023"
OUT = ROOT / "results/bayesian_simulation"

# ---------------------------------------------------------------- configuration (recorded)
CONFIG = {
    "seed": 20261210,
    "n_draws": 2000,                    # Monte Carlo draws (pi, tau, sigma_u) for the main fit
    "group_level": "class",             # WMB taxonomy level used for cell groups
    "group_min_share": 0.01,            # a class is its own group if >= 1% of region cells ...
    "group_min_cells": 50,              # ... and >= 50 cells; otherwise pooled in "Other classes"
    "group_max": 15,                    # at most 15 groups including the pooled one
    "hyperprior": "independent HalfNormal(scale=1 log2 unit) on tau and sigma_u",
    "hyperprior_scale": 1.0,
    "grid_points": 81,                  # per hyperparameter; quadratic spacing on [0, grid_max]
    "grid_max": 3.0,
    "donor_min_cells": 200,             # donors with fewer region cells do not inform alpha0
    "bisection_iterations": 40,
    "recovery_replicates": 10,          # per contrast and scenario
    "recovery_draws": 200,
    "effect_column": "log2FoldChange (MLE)",
    "se_column": "lfcSE",
}

REGIONS = {
    # key: (viewer asset dir, registered-cell table, count cache, CCF selection)
    "HY": ("viewer", "results/spatial_viewer/registered_hypothalamus_cells.tsv.gz",
           "results/spatial_viewer/reference_counts.npz", dict(division="HY", structures=None)),
    "ACA": ("viewer-cortex", "results/spatial_cortex/registered_cortex_cells.tsv.gz",
            "results/spatial_cortex/reference_counts.npz", dict(division="Isocortex", structures=["ACAd", "ACAv"])),
    "HIP": ("viewer-hippocampus", "results/spatial_hippocampus/registered_hippocampus_cells.tsv.gz",
            "results/spatial_hippocampus/reference_counts.npz", dict(division="HPF", structures=["CA1", "CA2", "CA3", "DG"])),
    "MOB": ("viewer-olfactory", "results/spatial_olfactory/registered_olfactory_bulb_cells.tsv.gz",
            "results/spatial_olfactory/reference_counts.npz", dict(division="OLF", structures=["MOB"])),
}
STUDY = {"HY": "GSE145840 · PM2.5 vs FA", "ACA": "GSE297423 · PM vs PBS",
         "HIP": "E-MTAB-14917 · O3 vs FA (stratum)", "MOB": "GSE186404 · PM vs control (dose = batch)"}
DONORS = ["Zhuang-ABCA-1", "Zhuang-ABCA-2", "Zhuang-ABCA-3", "Zhuang-ABCA-4"]
INPUTS: dict[str, str] = {}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def record(path: Path) -> Path:
    INPUTS[str(path.relative_to(ROOT))] = sha(path)
    return path


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, np.generic):
        return clean(x.item())
    if isinstance(x, float) and not np.isfinite(x):
        return None
    return x


def dump(path: Path, obj, compact=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(clean(obj), ensure_ascii=False, allow_nan=False,
                               indent=None if compact else 2,
                               separators=(",", ":") if compact else None) + "\n")


def first(pattern: str) -> Path:
    hits = sorted(ATLAS.glob(pattern))
    assert len(hits) == 1, (pattern, hits)
    return hits[0]


def read_viewer_data(asset_dir: str) -> dict:
    path = record(ROOT / "docs/assets" / asset_dir / "data.js")
    text = path.read_text()
    assert text.startswith("window.ATLAS_DATA=")
    return json.loads(text[len("window.ATLAS_DATA="):].rstrip().rstrip(";"))


# ---------------------------------------------------------------- inputs per region
def contrasts_of(data: dict) -> list[dict]:
    """Bulk effects per contrast, exactly as stored in the viewer (built from results/*)."""
    if data.get("contrasts"):
        out = []
        for c in data["contrasts"]:
            eff = {g["id"]: g["contrast_effects"].get(c["key"]) for g in data["genes"]}
            out.append(dict(key=c["key"], label_es=c["label_es"], label_en=c["label_en"],
                            n_control=c["n_control"], n_exposed=c["n_exposed"], effects=eff))
        return out
    eff = {g["id"]: dict(effect=g["effect"], estimable=g["estimable"], significant=g["significant"])
           for g in data["genes"]}
    n_c = data.get("n_control", 4)
    n_e = data.get("n_PM", 3)
    if "n_control" not in data:  # hypothalamus viewer: counts from its bulk values
        g0 = next(g for g in data["genes"] if g["bulk_values"])
        n_c = sum(v["condition"] == "FA" for v in g0["bulk_values"])
        n_e = sum(v["condition"] == "PM" for v in g0["bulk_values"])
    return [dict(key="primary", label_es="PM₂.₅ vs control", label_en="PM2.5 vs control",
                 n_control=n_c, n_exposed=n_e, effects=eff)]


def make_groups(classes: pd.Series):
    n = classes.value_counts()
    N = int(n.sum())
    own = n[(n >= CONFIG["group_min_cells"]) & (n / N >= CONFIG["group_min_share"])]
    if len(own) > CONFIG["group_max"] - 1 and len(own) < len(n):
        own = own.iloc[:CONFIG["group_max"] - 1]
    if len(own) > CONFIG["group_max"]:
        own = own.iloc[:CONFIG["group_max"] - 1]
    labels = sorted(own.index)
    pooled = [c for c in n.index if c not in own.index]
    if pooled:
        labels.append("Other classes")
    mapping = {c: (labels.index(c) if c in own.index else len(labels) - 1) for c in n.index}
    assert len(labels) <= CONFIG["group_max"]
    return labels, mapping, pooled


def donor_class_counts(lookup: pd.DataFrame) -> pd.DataFrame:
    """Class counts of each CCF region in every Zhuang donor (cached; metadata only)."""
    cache = OUT / "donor_region_class_counts.tsv"
    rows = []
    for donor in DONORS:
        ccf = pd.read_csv(record(first(f"metadata/{donor}-CCF/*/ccf_coordinates.csv")),
                          usecols=["cell_label", "parcellation_index"], dtype={"cell_label": str})
        meta = pd.read_csv(record(first(f"metadata/{donor}/*/views/cell_metadata_with_cluster_annotation.csv")),
                           usecols=["cell_label", "class", "donor_sex"], dtype={"cell_label": str})
        ccf = ccf.merge(lookup[["parcellation_index", "division", "structure"]], on="parcellation_index",
                        how="left", validate="many_to_one")
        ccf = ccf.merge(meta, on="cell_label", how="inner", validate="one_to_one")
        for region, (_, _, _, sel) in REGIONS.items():
            m = ccf.division.eq(sel["division"])
            if sel["structures"] is not None:
                m &= ccf.structure.isin(sel["structures"])
            for cls, k in ccf.loc[m, "class"].value_counts().items():
                rows.append(dict(donor=donor, sex=";".join(sorted(ccf.donor_sex.dropna().unique())),
                                 region=region, **{"class": cls}, n=int(k)))
        print(f"  donor {donor}: {len(ccf):,} registered cells", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(cache, sep="\t", index=False)
    return df


def composition_prior(region, labels, mapping, donor_counts, n_abca2):
    """Dirichlet parameters: donor-calibrated (primary) and count-based (sensitivity)."""
    K = len(labels)
    count_alpha = n_abca2 + 0.5
    p2 = n_abca2 / n_abca2.sum()
    d = donor_counts[donor_counts.region == region]
    props, used = [], []
    for donor, sub in d.groupby("donor"):
        tot = int(sub.n.sum())
        if tot < CONFIG["donor_min_cells"]:
            continue
        v = np.zeros(K)
        dropped = 0
        for cls, n in zip(sub["class"], sub["n"]):
            if cls in mapping:
                v[mapping[cls]] += n
            elif "Other classes" in labels:
                v[labels.index("Other classes")] += n
            else:  # class absent from ABCA-2 in this region and no pooled group: excluded, counted
                dropped += n
        assert v.sum() + dropped == tot
        props.append(v / v.sum())
        used.append(dict(donor=donor, cells=tot, cells_in_classes_absent_from_ABCA2=int(dropped)))
    info = dict(donors_used=used, n_ABCA2=int(n_abca2.sum()))
    if len(props) >= 2:
        P = np.array(props)
        pbar = P.mean(0)
        between = P.var(0, ddof=1)
        # Remove the multinomial sampling variance of each donor's proportion estimate.
        sampling = np.mean([pbar * (1 - pbar) / u["cells"] for u in used], axis=0)
        excess = np.clip(between - sampling, 0, None).sum()
        if excess <= 0:
            raise ValueError(f"{region}: no between-donor variance above sampling noise")
        alpha0 = (pbar * (1 - pbar)).sum() / excess - 1
        alpha0_used = float(min(alpha0, n_abca2.sum()))
        info.update(alpha0_moment=float(alpha0), alpha0_used=alpha0_used, donor_props=P, donor_mean=pbar,
                    method="donor-calibrated: alpha = alpha0 * p_ABCA2, alpha0 moment-matched to between-donor variance")
        alpha = alpha0_used * p2
    else:
        info.update(method="count-based only (fewer than two donors cover the region)")
        alpha = count_alpha
    return np.maximum(alpha, 1e-3), count_alpha, info


# ---------------------------------------------------------------- hyperparameters
def grid_axis():
    i = np.arange(CONFIG["grid_points"])
    return CONFIG["grid_max"] * (i / (CONFIG["grid_points"] - 1)) ** 2


def hyper_posterior(bhat, s2, q):
    """Grid posterior over (tau, sigma_u) with half-normal priors; marginal likelihood at pi_hat."""
    ax = grid_axis()
    T, S = np.meshgrid(ax, ax, indexing="ij")
    ll = np.zeros_like(T)
    for i in range(len(ax)):
        v = s2[None, :] + T[i, :, None] ** 2 + S[i, :, None] ** 2 * q[None, :]
        ll[i] = -0.5 * (np.log(2 * np.pi * v) + bhat[None, :] ** 2 / v).sum(1)
    sc = CONFIG["hyperprior_scale"]
    lp = -0.5 * (T / sc) ** 2 - 0.5 * (S / sc) ** 2
    # trapezoid cell widths on the non-uniform grid
    wid = np.gradient(ax)
    lw = np.log(wid)[:, None] + np.log(wid)[None, :]
    post = ll + lp + lw
    post = np.exp(post - post.max())
    post /= post.sum()
    i_ml = np.unravel_index(np.argmax(ll), ll.shape)
    mt, ms = post.sum(1), post.sum(0)

    def q_(marg, p):
        return float(np.interp(p, np.cumsum(marg), ax))
    # profile likelihood 95% interval for sigma_u (max over tau), and for tau
    prof_s = ll.max(0)
    prof_t = ll.max(1)
    keep_s = ax[prof_s >= ll.max() - 1.92]
    keep_t = ax[prof_t >= ll.max() - 1.92]
    summary = dict(tau_ML=float(ax[i_ml[0]]), sigma_u_ML=float(ax[i_ml[1]]),
                   tau_post_median=q_(mt, .5), tau_post_95=[q_(mt, .025), q_(mt, .975)],
                   sigma_u_post_median=q_(ms, .5), sigma_u_post_95=[q_(ms, .025), q_(ms, .975)],
                   tau_post_mean=float((mt * ax).sum()), sigma_u_post_mean=float((ms * ax).sum()),
                   tau_profile95=[float(keep_t.min()), float(keep_t.max())],
                   sigma_u_profile95=[float(keep_s.min()), float(keep_s.max())],
                   loglik_max=float(ll.max()),
                   loglik_drop_sigma_u_zero=float(ll.max() - ll[:, 0].max()))
    return post, ax, summary


def draw_hyper(post, ax, n, rng):
    flat = rng.choice(post.size, size=n, p=post.ravel())
    i, j = np.unravel_index(flat, post.shape)
    return ax[i], ax[j]


# ---------------------------------------------------------------- posterior computation
def weights(pi, mu):
    """pi (D,K) composition draws, mu (G,K) group means -> w (G,K,D)."""
    num = mu[:, :, None] * pi.T[None, :, :]
    den = num.sum(1, keepdims=True)
    assert np.all(den > 0)
    return num / den


def components(bhat, s2, w, tau, sig):
    """Conditional Gaussian posterior of delta for each draw: means/sds (G,K,D) and the regional eta."""
    t2, u2 = tau ** 2, sig ** 2                          # (D,)
    c = t2[None, None, :] + u2[None, None, :] * w        # Cov(delta_gk, bhat_g)
    v = s2[:, None] + t2[None, :] + u2[None, :] * (w ** 2).sum(1)   # (G,D) marginal variance
    m = c * (bhat[:, None, None] / v[:, None, :])
    var = (t2 + u2)[None, None, :] - c ** 2 / v[:, None, :]
    assert np.all(var > -1e-12)
    # regional mixture effect eta_g = sum_k w_gk delta_gk
    ceta = t2[None, :] + u2[None, :] * (w ** 2).sum(1)
    meta = ceta * bhat[:, None] / v
    veta = ceta - ceta ** 2 / v
    # u_gk = delta_gk - theta_g; posterior-variance reduction relative to the prior sigma_u^2
    red_u = np.where(u2[None, None, :] > 0, (u2[None, None, :] * w) ** 2 / v[:, None, :] / np.maximum(u2, 1e-300)[None, None, :], 0.0)
    return m, np.sqrt(np.maximum(var, 0)), meta, np.sqrt(np.maximum(veta, 0)), red_u


def mixture_quantiles(m, sd, probs, iters):
    """Equal-weight Gaussian mixtures along the last axis; exact CDF bisection."""
    sd = np.maximum(sd, 1e-9)
    lo = (m - 8 * sd).min(-1)
    hi = (m + 8 * sd).max(-1)
    out = []
    for p in probs:
        a, b = lo.copy(), hi.copy()
        for _ in range(iters):
            x = 0.5 * (a + b)
            F = ndtr((x[..., None] - m) / sd).mean(-1)
            below = F < p
            a = np.where(below, x, a)
            b = np.where(below, b, x)
        out.append(0.5 * (a + b))
    return out


def summarize(bhat, s2, mu, pi_draws, tau_d, sig_d, chunk_cells=3_000_000, quantiles=True):
    G, K = mu.shape
    D = pi_draws.shape[0]
    step = max(1, chunk_cells // (K * D))
    res = {k: [] for k in ("mean", "sd", "p_pos", "lo", "hi", "eta_mean", "eta_lo", "eta_hi", "eta_p", "u_red")}
    for a in range(0, G, step):
        sl = slice(a, a + step)
        w = weights(pi_draws, mu[sl])
        m, sd, meta, seta, red = components(bhat[sl], s2[sl], w, tau_d, sig_d)
        mean = m.mean(-1)
        res["mean"].append(mean)
        res["sd"].append(np.sqrt((sd ** 2).mean(-1) + m.var(-1)))
        res["p_pos"].append(ndtr(m / np.maximum(sd, 1e-12)).mean(-1) if np.all(sd > 0) else
                            np.where(sd > 0, ndtr(m / np.maximum(sd, 1e-12)), 0.5 * (1 + np.sign(m))).mean(-1))
        res["eta_mean"].append(meta.mean(-1))
        res["eta_p"].append(ndtr(meta / np.maximum(seta, 1e-12)).mean(-1))
        res["u_red"].append(red.mean(-1))
        if quantiles:
            lo, hi = mixture_quantiles(m, sd, (.025, .975), CONFIG["bisection_iterations"])
            res["lo"].append(lo)
            res["hi"].append(hi)
            elo, ehi = mixture_quantiles(meta, seta, (.025, .975), CONFIG["bisection_iterations"])
            res["eta_lo"].append(elo)
            res["eta_hi"].append(ehi)
    return {k: np.concatenate(v) for k, v in res.items() if v}


# ---------------------------------------------------------------- recovery check
def recovery(bhat_s2, mu, alpha, tau0, sig0, rng, scenario):
    """Simulate known delta, generate bhat, refit with the full procedure, check 95% coverage."""
    s2 = bhat_s2
    G, K = mu.shape
    pi_true = rng.dirichlet(alpha)
    w_true = weights(pi_true[None, :], mu)[:, :, 0]
    theta = rng.normal(0, tau0, G)
    if scenario == "well_specified":
        u = rng.normal(0, sig0, (G, K))
    else:  # sparse type-specific effect: one random group per gene, SD = tau0 (misspecified prior)
        u = np.zeros((G, K))
        u[np.arange(G), rng.integers(0, K, G)] = rng.normal(0, tau0, G)
    delta = theta[:, None] + u
    eta = (w_true * delta).sum(1)
    bhat = eta + rng.normal(0, np.sqrt(s2))
    pi_hat = alpha / alpha.sum()
    q = (weights(pi_hat[None, :], mu)[:, :, 0] ** 2).sum(1)
    post, ax, hs = hyper_posterior(bhat, s2, q)
    D = CONFIG["recovery_draws"]
    tau_d, sig_d = draw_hyper(post, ax, D, rng)
    pis = rng.dirichlet(alpha, D)
    r = summarize(bhat, s2, mu, pis, tau_d, sig_d)
    cov = ((delta >= r["lo"]) & (delta <= r["hi"])).mean()
    cov_eta = ((eta >= r["eta_lo"]) & (eta <= r["eta_hi"])).mean()
    det_lo, det_hi = bhat - 1.96 * np.sqrt(s2), bhat + 1.96 * np.sqrt(s2)
    cov_det = ((delta >= det_lo[:, None]) & (delta <= det_hi[:, None])).mean()
    rmse_bayes = float(np.sqrt(((r["mean"] - delta) ** 2).mean()))
    rmse_det = float(np.sqrt(((bhat[:, None] - delta) ** 2).mean()))
    width = float((r["hi"] - r["lo"]).mean())
    return dict(coverage_delta=float(cov), coverage_eta=float(cov_eta), coverage_deterministic_wald=float(cov_det),
                rmse_bayes=rmse_bayes, rmse_deterministic=rmse_det, mean_width_95=width,
                tau_hat=hs["tau_post_median"], sigma_u_hat=hs["sigma_u_post_median"])


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--skip-recovery", action="store_true", help="development only; final outputs require recovery")
    args = ap.parse_args()
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(CONFIG["seed"])
    lookup = pd.read_csv(record(first("metadata/Allen-CCF-2020/*/views/parcellation_to_parcellation_term_membership_acronym.csv")))
    print("donor compositions …", flush=True)
    donor_counts = donor_class_counts(lookup)
    summary = dict(created_UTC=datetime.now(timezone.utc).isoformat(), config=CONFIG,
                   model=__doc__.split("Identifiability:")[0].strip(), regions={}, contrasts=[])
    gene_rows, type_rows, rec_rows = [], [], []
    for region, (asset, cells_path, npz_path, sel) in REGIONS.items():
        print(f"region {region}", flush=True)
        data = read_viewer_data(asset)
        cells = pd.read_csv(record(ROOT / cells_path), sep="\t", usecols=["cell_label", "class"], dtype={"cell_label": str})
        z = np.load(record(ROOT / npz_path))
        counts, labels_npz, gene_ids = z["counts"], z["cell_labels"].astype(str), z["gene_ids"].astype(str)
        assert np.array_equal(labels_npz, cells.cell_label.to_numpy(str)), "count cache and cell table differ"
        assert np.array_equal(labels_npz, np.asarray(data["cell_ids"], dtype=str)), "viewer cells and count cache differ"
        assert counts.shape == (len(cells), len(data["genes"]))
        assert [g["id"] for g in data["genes"]] == list(gene_ids), "gene order differs between viewer and count cache"
        assert np.isfinite(counts).all() and (counts >= 0).all()
        glabels, mapping, pooled = make_groups(cells["class"])
        K = len(glabels)
        gidx = cells["class"].map(mapping).to_numpy()
        n_abca2 = np.bincount(gidx, minlength=K).astype(float)
        a2 = donor_counts[(donor_counts.region == region) & (donor_counts.donor == "Zhuang-ABCA-2")]
        assert int(a2.n.sum()) == len(cells), f"{region}: ABCA-2 region selection differs from the registered table"
        mu = np.stack([counts[gidx == k].mean(0) for k in range(K)], 1).astype(float)  # (Gpanel, K)
        alpha, count_alpha, comp_info = composition_prior(region, glabels, mapping, donor_counts, n_abca2)
        type_group = [mapping[t] for t in data["type_labels"]]
        reg = dict(cells=len(cells), groups=glabels, group_cells=n_abca2, pooled_classes=pooled,
                   composition=comp_info, alpha=alpha, alpha_count=count_alpha, viewer=f"docs/assets/{asset}/")
        summary["regions"][region] = reg
        web = dict(region=region, groups=glabels, type_group=type_group, contrasts={},
                   note="Posterior of delta_{g,k} (log2 scale) per cell group k; generated by scripts/simulate_bayesian_celltype.py")
        for con in contrasts_of(data):
            ids, bh, se = [], [], []
            for i, g in enumerate(data["genes"]):
                e = con["effects"].get(g["id"])
                if not e or not e.get("estimable"):
                    continue
                b, s = e["effect"].get("log2FoldChange"), e["effect"].get("lfcSE")
                if b is None or s is None or not np.isfinite(b) or not np.isfinite(s) or s <= 0:
                    continue
                if mu[i].sum() <= 0:  # never detected in this region: no mixture weights
                    continue
                ids.append(i); bh.append(b); se.append(s)
            ids = np.array(ids); bhat = np.array(bh); s2 = np.array(se) ** 2
            mu_c = mu[ids]
            pi_hat = alpha / alpha.sum()
            w_hat = weights(pi_hat[None, :], mu_c)[:, :, 0]
            q = (w_hat ** 2).sum(1)
            post, ax, hs = hyper_posterior(bhat, s2, q)
            D = CONFIG["n_draws"]
            tau_d, sig_d = draw_hyper(post, ax, D, rng)
            pis = rng.dirichlet(alpha, D)
            r = summarize(bhat, s2, mu_c, pis, tau_d, sig_d)
            # sensitivity: count-based Dirichlet (means and P only)
            pis_c = rng.dirichlet(count_alpha, D)
            rc = summarize(bhat, s2, mu_c, pis_c, tau_d, sig_d, quantiles=False)
            eff = con["effects"]
            sym = [data["genes"][i]["symbol"] for i in ids]
            gid = [data["genes"][i]["id"] for i in ids]
            padj = np.array([eff[g]["effect"].get("padj", np.nan) if eff[g]["effect"].get("padj") is not None else np.nan for g in gid], float)
            shr = np.array([eff[g]["effect"].get("log2FoldChange_shrunk", np.nan) for g in gid], float)
            sig_genes = padj < .05
            strong_pos = r["p_pos"] > .95
            strong_neg = r["p_pos"] < .05
            any_strong = strong_pos | strong_neg
            all_agree = (strong_pos.all(1) | strong_neg.all(1))
            some_only = any_strong.any(1) & ~all_agree
            spread = r["mean"].max(1) - r["mean"].min(1)
            shrink_eta = np.median(np.abs(r["eta_mean"]) / np.maximum(np.abs(bhat), 1e-12))
            ckey = f"{region}|{con['key']}"
            cs = dict(key=ckey, region=region, contrast=con["key"], label_es=con["label_es"], study=STUDY[region],
                      n_control=con["n_control"], n_exposed=con["n_exposed"], genes=len(ids), groups=K,
                      hyper=hs, fdr_genes_in_panel=int(sig_genes.sum()),
                      eta_p95_genes=int((r["eta_p"] > .975).sum() + (r["eta_p"] < .025).sum()),
                      eta_p95_up=int((r["eta_p"] > .975).sum()), eta_p95_down=int((r["eta_p"] < .025).sum()),
                      pairs_p_gt_095=int(strong_pos.sum()), pairs_p_lt_005=int(strong_neg.sum()),
                      genes_with_any_strong_type=int(any_strong.any(1).sum()),
                      genes_strong_in_all_types=int(all_agree.sum()),
                      genes_strong_in_some_types_only=int(some_only.sum()),
                      median_abs_eta_over_abs_bhat=float(shrink_eta),
                      median_type_spread_of_posterior_mean=float(np.median(spread)),
                      max_type_spread_of_posterior_mean=float(spread.max()),
                      mean_u_variance_reduction=float(r["u_red"].mean()),
                      max_u_variance_reduction=float(r["u_red"].max()),
                      mean_ci_width_bayes=float((r["hi"] - r["lo"]).mean()),
                      mean_ci_width_wald=float((2 * 1.96 * np.sqrt(s2)).mean()),
                      corr_eta_bhat=float(np.corrcoef(r["eta_mean"], bhat)[0, 1]),
                      corr_eta_apeglm=float(pd.Series(r["eta_mean"]).corr(pd.Series(shr))),
                      sensitivity_count_dirichlet=dict(
                          max_abs_diff_mean=float(np.abs(rc["mean"] - r["mean"]).max()),
                          max_abs_diff_p=float(np.abs(rc["p_pos"] - r["p_pos"]).max()),
                          changed_p095_calls=int(((rc["p_pos"] > .95) != strong_pos).sum() + ((rc["p_pos"] < .05) != strong_neg).sum())))
            top = np.argsort(-np.abs(r["mean"]).max(1))[:12]
            cs["top_genes"] = [dict(symbol=sym[i], bhat=bhat[i], se=float(np.sqrt(s2[i])), padj=padj[i],
                                    eta=r["eta_mean"][i], eta_lo=r["eta_lo"][i], eta_hi=r["eta_hi"][i],
                                    types=[dict(group=glabels[k], mean=r["mean"][i, k], lo=r["lo"][i, k], hi=r["hi"][i, k],
                                                p=r["p_pos"][i, k], w=w_hat[i, k]) for k in range(K)]) for i in top]
            summary["contrasts"].append(cs)
            print(f"  {ckey}: G={len(ids)} K={K} tau={hs['tau_post_median']:.3f} sigma_u={hs['sigma_u_post_median']:.3f} "
                  f"pairs>0.95={cs['pairs_p_gt_095']} <0.05={cs['pairs_p_lt_005']} u-red={cs['mean_u_variance_reduction']:.4f}", flush=True)
            for j, i in enumerate(ids):
                gene_rows.append(dict(contrast=ckey, gene_id=gid[j], symbol=sym[j], bhat_MLE=bhat[j], lfcSE=np.sqrt(s2[j]),
                                      log2FC_apeglm=shr[j], padj=padj[j], eta_mean=r["eta_mean"][j],
                                      eta_lo95=r["eta_lo"][j], eta_hi95=r["eta_hi"][j], eta_P_gt0=r["eta_p"][j],
                                      type_spread=spread[j], sum_w2=q[j]))
                for k in range(K):
                    type_rows.append(dict(contrast=ckey, gene_id=gid[j], symbol=sym[j], group=glabels[k], w=w_hat[j, k],
                                          mean=r["mean"][j, k], sd=r["sd"][j, k], lo95=r["lo"][j, k], hi95=r["hi"][j, k],
                                          P_gt0=r["p_pos"][j, k], u_var_reduction=r["u_red"][j, k],
                                          deterministic=bhat[j], deterministic_apeglm=shr[j]))
            web["contrasts"][con["key"]] = dict(
                label_es=con["label_es"], tau=hs["tau_post_median"], sigma_u=hs["sigma_u_post_median"],
                genes={gid[j]: [np.round(r["mean"][j], 4).tolist(), np.round(r["p_pos"][j], 4).tolist(),
                                np.round(r["lo"][j], 4).tolist(), np.round(r["hi"][j], 4).tolist()] for j in range(len(ids))})
            if not args.skip_recovery:
                tau0, sig0 = hs["tau_post_median"], hs["sigma_u_post_median"]
                for scen in ("well_specified", "sparse_type_specific"):
                    for rep in range(CONFIG["recovery_replicates"]):
                        rr = recovery(s2, mu_c, alpha, tau0, sig0, rng, scen)
                        rec_rows.append(dict(contrast=ckey, scenario=scen, replicate=rep, true_tau=tau0, true_sigma_u=sig0, **rr))
                sub = pd.DataFrame([x for x in rec_rows if x["contrast"] == ckey])
                print("   recovery:", sub.groupby("scenario")[["coverage_delta", "coverage_eta", "coverage_deterministic_wald"]].mean().round(3).to_dict(), flush=True)
        js = ROOT / "docs/assets" / asset / "bayes.js"
        js.write_text("/* Generated by scripts/simulate_bayesian_celltype.py; do not edit. */\nwindow.ATLAS_BAYES="
                      + json.dumps(clean(web), separators=(",", ":"), allow_nan=False) + ";\n")
    pd.DataFrame(gene_rows).to_csv(OUT / "posterior_regional_by_gene.tsv.gz", sep="\t", index=False)
    pd.DataFrame(type_rows).to_csv(OUT / "posterior_gene_by_celltype.tsv.gz", sep="\t", index=False)
    if rec_rows:
        rec = pd.DataFrame(rec_rows)
        rec.to_csv(OUT / "recovery_check.tsv", sep="\t", index=False)
        agg = rec.groupby(["contrast", "scenario"])[["coverage_delta", "coverage_eta", "coverage_deterministic_wald",
                                                    "rmse_bayes", "rmse_deterministic", "mean_width_95"]].mean().reset_index()
        summary["recovery"] = dict(
            replicates_per_contrast_and_scenario=CONFIG["recovery_replicates"], draws=CONFIG["recovery_draws"],
            by_contrast=agg.to_dict("records"),
            overall=rec.groupby("scenario")[["coverage_delta", "coverage_eta", "coverage_deterministic_wald",
                                             "rmse_bayes", "rmse_deterministic"]].mean().to_dict("index"))
    summary["inputs_sha256"] = INPUTS
    summary["environment"] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                                  pandas=pd.__version__, platform=platform.platform())
    summary["runtime_s"] = round(time.time() - t0, 1)
    summary["complete"] = not args.skip_recovery
    dump(OUT / "summary.json", summary)
    print(f"done in {summary['runtime_s']} s")


if __name__ == "__main__":
    main()
