#!/usr/bin/env python3
"""Prespecified DESeq2 analyses of the December 2026 GEO PM candidates.

GSE186404 (olfactory bulb): each PM2.5 dose is compared only with the controls
sequenced in the same batch, because GEO names the batches ("1st", "2nd") and
each dose occurs in exactly one of them:
    3 mg/kg  (Pmlow-1st, n=3)  versus Ctrl-1st (n=4)
    10 mg/kg (Pmhigh-2nd, n=3) versus Ctrl-2nd (n=3)
Doses are never pooled and never compared with each other (dose is nested in batch).

GSE292770 (adult offspring hippocampus after prenatal PM): PM (n=6) versus
saline (n=5). The two GEO submission waves (GSM8864969-74, GSM9206232-36; library
names restart) are modelled as a batch covariate: design ~batch + condition.

GSE252133 is not analysed: one pooled library per time point and tissue gives
no biological replication (documented in docs/datasets_candidates_2026-12.md).
"""
from __future__ import annotations

import os
for _key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_key, "1")

import argparse
import glob
import importlib.metadata
import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

import analyze_cortex as shared

ROOT = Path(__file__).resolve().parents[1]
SEED = 20261208
MERFISH_GENES = next((ROOT / "data/reference_atlases/Zhuang_2023/metadata").glob("Zhuang-ABCA-2/*/gene.csv"))


def load_gse186404():
    source = ROOT / "data/GSE186404/processed/GSE186404_gene_expression.txt.gz"
    data = pd.read_csv(source, sep="\t").set_index("gene_id")
    if not data.index.is_unique:
        raise ValueError("Ensembl identifiers are not unique")
    counts = data.filter(regex="_count$").rename(columns=lambda c: c.removesuffix("_count"))
    annotation = pd.DataFrame({"gene": data.gene_name, "description": data.description,
                               "gene_chr": data.locus.str.split(":").str[0]}, index=data.index)
    samples = pd.read_csv(ROOT / "metadata/GSE186404/samples.csv")
    samples["sample"] = samples.title.str.replace("Olfactory bulb, ", "", regex=False)
    samples = samples.set_index("sample")
    if set(samples.index) != set(counts.columns) or len(samples) != 13:
        raise ValueError("GSE186404 matrix columns do not match the 13 GEO sample titles")
    samples["batch"] = samples.index.str.extract(r"-(1st|2nd)-", expand=False)
    samples["treatment"] = samples.characteristics.str.extract(r"treatment: ([^|]+)", expand=False).str.strip()
    return source, counts, annotation, samples


def load_gse292770():
    files = sorted(glob.glob(str(ROOT / "data/GSE292770/processed/GSM*.txt.gz")))
    columns = {}
    for path in files:
        name = Path(path).name.removesuffix(".txt.gz")
        gsm, title = name.split("_", 1)
        series = pd.read_csv(path, sep="\t", header=None, index_col=0).iloc[:, 0]
        if not series.index.is_unique:
            raise ValueError(f"Duplicated gene symbols in {path}")
        columns[title] = series
    counts = pd.DataFrame(columns)
    special = counts.loc[counts.index.str.startswith("__")]
    total = counts.sum()
    assignment = pd.DataFrame({"total_htseq_reads": total,
                               "assigned_fraction": counts.loc[~counts.index.str.startswith("__")].sum() / total,
                               **{name.strip("_") + "_fraction": special.loc[name] / total for name in special.index}})
    assignment.index.name = "sample"
    out = ROOT / "results/hippocampus_prenatal_pm"
    out.mkdir(parents=True, exist_ok=True)
    assignment.to_csv(out / "htseq_assignment_qc.tsv", sep="\t")
    if counts.isna().any().any():
        raise ValueError("GSE292770 per-sample tables do not share one gene list")
    counts = counts.loc[~counts.index.str.startswith("__")]
    counts.index.name = "gene_id"
    annotation = pd.DataFrame({"gene": counts.index}, index=counts.index)
    samples = pd.read_csv(ROOT / "metadata/GSE292770/samples.csv").set_index("title")
    if set(samples.index) != set(counts.columns) or len(samples) != 11:
        raise ValueError("GSE292770 tables do not match the 11 GEO samples")
    samples["batch"] = np.where(samples.gsm.str.startswith("GSM8864"), "wave1_GSM8864", "wave2_GSM9206")
    samples["treatment"] = samples.characteristics.str.extract(r"treatment: ([^|]+)", expand=False).str.strip()
    return Path(files[0]).parent, counts, annotation, samples


DATASETS = {
    "GSE186404": {
        "loader": load_gse186404, "out": "results/olfactory_bulb", "tissue": "olfactory bulb",
        "id_type": "Ensembl gene ID", "pollutant": "PM2.5 3 or 10 mg/kg every 3 days for 28 days (administration route not stated in GEO)",
        "contrasts": [
            {"key": "PM3_vs_Ctrl_batch1", "label": "PM2.5 3 mg/kg vs control (batch 1st)",
             "control": ["Ctrl-1st-1", "Ctrl-1st-2", "Ctrl-1st-3", "Ctrl-1st-4"],
             "exposed": ["Pmlow-1st-1", "Pmlow-1st-2", "Pmlow-1st-3"], "design": "~condition"},
            {"key": "PM10_vs_Ctrl_batch2", "label": "PM2.5 10 mg/kg vs control (batch 2nd)",
             "control": ["Ctrl-2nd-1", "Ctrl-2nd-2", "Ctrl-2nd-3"],
             "exposed": ["Pmhigh-2nd-1", "Pmhigh-2nd-2", "Pmhigh-2nd-3"], "design": "~condition"},
        ],
    },
    "GSE292770": {
        "loader": load_gse292770, "out": "results/hippocampus_prenatal_pm", "tissue": "hippocampus (adult offspring)",
        "id_type": "gene symbol (HTSeq table supplies symbols only)",
        "pollutant": "PM 200 ug/kg intranasal to dams on gestational days 9, 12 and 15",
        "contrasts": [
            {"key": "PM_vs_Vehicle", "label": "Prenatal PM vs saline (batch-adjusted)",
             "control": ["Vehicle_rep1", "Vehicle_rep2", "Vehicle_rep3", "Vehicle_rep4", "Vehicle_rep5"],
             "exposed": ["PM_rep1", "PM_rep2", "PM_rep3", "PM_rep4", "PM_rep5", "PM_rep6"],
             "design": "~batch + condition"},
        ],
    },
}


def merfish_overlap(result: pd.DataFrame, id_type: str) -> list[dict]:
    panel = pd.read_csv(MERFISH_GENES)
    hits = result.loc[result.significant_FDR05]
    if id_type.startswith("Ensembl"):
        matched = hits.loc[hits.index.isin(panel.gene_identifier)]
    else:
        matched = hits.loc[hits.index.isin(panel.gene_symbol)]
    return [{"gene_id": str(i), "gene": str(r.gene), "log2FoldChange": float(r.log2FoldChange),
             "padj": float(r.padj)} for i, r in matched.iterrows()]


def run_contrast(accession: str, config: dict, contrast: dict, counts_all, annotation, samples, source, workers):
    out = ROOT / config["out"] / contrast["key"]
    out.mkdir(parents=True, exist_ok=True)
    chosen = contrast["control"] + contrast["exposed"]
    metadata = samples.loc[chosen, ["gsm", "batch", "treatment"]].copy()
    metadata["condition"] = pd.Categorical(["Control"] * len(contrast["control"]) + ["PM"] * len(contrast["exposed"]),
                                           categories=["Control", "PM"])
    metadata.index.name = "sample"
    if contrast["design"] == "~condition" and metadata.batch.nunique() != 1:
        raise ValueError("A within-batch contrast received samples from more than one batch")
    metadata.to_csv(out / "sample_metadata.tsv", sep="\t")
    counts = counts_all[chosen]
    array = counts.to_numpy()
    if not np.isfinite(array).all() or (array < 0).any() or not np.equal(array, np.floor(array)).all():
        raise ValueError("Raw input contains missing, negative or noninteger values")
    counts = counts.astype("int64")
    counts.to_csv(out / "counts.tsv.gz", sep="\t", compression="gzip")
    n_min = min(len(contrast["control"]), len(contrast["exposed"]))
    keep = (counts >= 10).sum(axis=1) >= n_min
    annotation.join(pd.DataFrame({"samples_with_count_ge_10": (counts >= 10).sum(axis=1), "retained": keep})).to_csv(
        out / "gene_filter.tsv.gz", sep="\t", compression="gzip")
    dds = DeseqDataSet(counts=counts.loc[keep].T, metadata=metadata, design=contrast["design"],
                       refit_cooks=True, n_cpus=workers, quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", "PM", "Control"], alpha=.05, n_cpus=workers,
                       cooks_filter=True, independent_filter=True, quiet=True)
    stats.summary()
    mle = stats.results_df.copy(deep=True)
    mle.to_csv(out / "DE_MLE.tsv", sep="\t", index_label="gene_id")
    coeff = next(c for c in dds.varm["LFC"].columns if c.startswith("condition"))
    stats.lfc_shrink(coeff=coeff)
    shrunk = stats.results_df[["log2FoldChange", "lfcSE"]].rename(
        columns={"log2FoldChange": "log2FoldChange_shrunk", "lfcSE": "lfcSE_shrunk"})
    result = annotation.join(mle, how="inner").join(shrunk)
    result["significant_FDR05"] = result.padj.lt(.05)
    result["direction"] = np.where(result.log2FoldChange > 0, "higher_in_PM", "lower_in_PM")
    result = result.sort_values(["padj", "pvalue"], na_position="last")
    result.index.name = "gene_id"
    result.to_csv(out / "DE.tsv", sep="\t")
    normalized = pd.DataFrame(dds.layers["normed_counts"].T, index=dds.var_names, columns=dds.obs_names)
    normalized.to_csv(out / "normalized_counts.tsv.gz", sep="\t", index_label="gene_id", compression="gzip")
    dds.vst(use_design=False)
    vst = pd.DataFrame(dds.layers["vst_counts"].T, index=dds.var_names, columns=dds.obs_names)
    vst.to_csv(out / "vst_counts.tsv.gz", sep="\t", index_label="gene_id", compression="gzip")
    qc = pd.DataFrame(index=metadata.index)
    qc["condition"] = metadata.condition
    qc["batch"] = metadata.batch
    qc["library_size"] = counts.sum()
    qc["detected_genes_count_gt_0"] = (counts > 0).sum()
    qc["size_factor"] = np.asarray(dds.obs["size_factors"])
    if "gene_chr" in annotation:
        qc["mitochondrial_count_fraction"] = counts.loc[annotation.gene_chr.eq("MT")].sum() / qc.library_size
    qc.to_csv(out / "sample_qc.tsv", sep="\t")
    captions = {}
    title = f"{accession} {config['tissue']}: {contrast['label']}"
    _, variance = shared.sample_plots(vst, metadata, qc, out, title, "blind variance-stabilized counts", captions)
    significant = result.significant_FDR05
    fig, ax = plt.subplots(figsize=(7, 5.2), layout="constrained")
    ax.scatter(result.loc[~significant, "baseMean"], result.loc[~significant, "log2FoldChange_shrunk"], s=7, color="#9A9A9A", alpha=.55, rasterized=True)
    ax.scatter(result.loc[significant, "baseMean"], result.loc[significant, "log2FoldChange_shrunk"], s=10, color="#D55E00", marker="^", alpha=.75, rasterized=True)
    ax.axhline(0, color="black", lw=.8)
    ax.set(xscale="log", xlabel="Mean size-factor normalized count", ylabel="Shrunken log2 fold change (PM / control)", title=f"{accession}: MA plot · {contrast['key']}")
    shared.export(fig, out, "ma", "Mean normalized counts versus shrunken log2 fold change. Orange triangles: BH-adjusted Wald p < 0.05 from the preserved unshrunken test; gray circles: all other retained genes.", ["DE.tsv"], captions)
    fig, ax = plt.subplots(figsize=(7, 5.2), layout="constrained")
    plot = result.loc[result.pvalue.notna() & result.log2FoldChange.notna()]
    for selected, color, marker, size in [(~plot.significant_FDR05, "#9A9A9A", "o", 8), (plot.significant_FDR05, "#D55E00", "^", 12)]:
        ax.scatter(plot.loc[selected, "log2FoldChange"], -np.log10(plot.loc[selected, "pvalue"].clip(lower=np.finfo(float).tiny)),
                   s=size, color=color, marker=marker, alpha=.6, rasterized=True)
    ax.axvline(0, color="black", lw=.8)
    ax.set(xlabel="Unshrunken log2 fold change (PM / control)", ylabel="-log10(Wald p value)", title=f"{accession}: volcano · {contrast['key']}")
    for gene_id, row in plot.loc[plot.significant_FDR05].head(5).iterrows():
        ax.annotate(str(row.gene), (row.log2FoldChange, -np.log10(max(row.pvalue, np.finfo(float).tiny))), fontsize=8,
                    xytext=(4, 3), textcoords="offset points")
    shared.export(fig, out, "volcano", "Each point is one retained gene with a finite Wald p value. Orange triangles: BH-adjusted p < 0.05; labels mark up to five top FDR-significant genes. No nominal-p cutoff is drawn.", ["DE.tsv"], captions)
    shared.heatmap(vst, result.reset_index(), "gene_id", "gene", out, "top30_heatmap", f"{accession}: top 30 ranked genes", captions,
                   "adjusted Wald p value, then nominal p value")
    overlap = merfish_overlap(result, config["id_type"])
    summary = {"dataset": accession, "tissue": config["tissue"], "contrast": contrast["key"], "label": contrast["label"],
               "design": contrast["design"], "n_control": len(contrast["control"]), "n_PM": len(contrast["exposed"]),
               "genes_input": int(len(counts)), "genes_retained": int(keep.sum()),
               "genes_with_adjusted_pvalue": int(result.padj.notna().sum()),
               "FDR05_genes": int(significant.sum()),
               "FDR05_higher_in_PM": int((significant & result.log2FoldChange.gt(0)).sum()),
               "FDR05_lower_in_PM": int((significant & result.log2FoldChange.lt(0)).sum()),
               "FDR05_abs_shrunken_log2FC_ge_1": int((significant & result.log2FoldChange_shrunk.abs().ge(1)).sum()),
               "top_FDR05_genes": result.loc[significant, "gene"].head(25).astype(str).tolist(),
               "FDR05_in_MERFISH_panel": overlap,
               "library_size_range": [int(qc.library_size.min()), int(qc.library_size.max())],
               "PCA_PC1_percent": float(variance[0]), "PCA_PC2_percent": float(variance[1]),
               "samples_excluded_by_analysis": []}
    shared.write_json(out / "summary.json", summary)
    methods = {"created_at_UTC": datetime.now(timezone.utc).isoformat(), "source": str(Path(source).relative_to(ROOT)),
               "samples": chosen, "design": contrast["design"], "contrast": ["condition", "PM", "Control"],
               "LFC_coefficient": coeff, "gene_identifiers": config["id_type"] + "; no collapse or aggregation",
               "prefilter": f"At least 10 counts in at least {n_min} selected samples (smallest group size)",
               "normalization": "DESeq2 median-of-ratios size factors",
               "differential_expression": "PyDESeq2 negative-binomial GLM, two-sided Wald test, BH FDR, alpha=0.05, independent and Cook's filtering",
               "effect_size_shrinkage": "PyDESeq2 lfc_shrink (apeGLM-style prior); unshrunken MLE statistics preserved",
               "random_seed": SEED, "workers": workers,
               "software": {p: importlib.metadata.version(p) for p in ["pydeseq2", "numpy", "pandas", "scipy", "matplotlib", "scikit-learn"]}}
    shared.write_json(out / "methods.json", methods)
    shared.write_json(out / "figure_captions.json", captions)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*", default=list(DATASETS))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    np.random.seed(SEED)
    shared.style()
    for accession in args.datasets:
        config = DATASETS[accession]
        source, counts, annotation, samples = config["loader"]()
        summaries = [run_contrast(accession, config, c, counts, annotation, samples, source, args.workers)
                     for c in config["contrasts"]]
        out = ROOT / config["out"]
        flat = pd.DataFrame([{k: v for k, v in s.items() if k not in ("FDR05_in_MERFISH_panel", "top_FDR05_genes")}
                             | {"FDR05_in_MERFISH_panel": ";".join(g["gene"] for g in s["FDR05_in_MERFISH_panel"])}
                             for s in summaries])
        flat.to_csv(out / "de_summary.tsv", sep="\t", index=False)
        samples.to_csv(out / "all_samples.tsv", sep="\t")
        flags = []
        if accession == "GSE292770":
            qc = pd.read_csv(out / "htseq_assignment_qc.tsv", sep="\t", index_col=0)
            by_group = qc.assigned_fraction.groupby(qc.index.str.startswith("PM")).agg(["min", "max"])
            if by_group.loc[False, "max"] < by_group.loc[True, "min"]:
                flags.append(f"Technical confound: HTSeq assigned-read fraction is {by_group.loc[False, 'min']:.2f}-{by_group.loc[False, 'max']:.2f} "
                             f"in every saline library and {by_group.loc[True, 'min']:.2f}-{by_group.loc[True, 'max']:.2f} in every PM library "
                             "(no overlap, in both submission waves). The DE result cannot separate PM from library/RNA-fraction differences; "
                             "it is not used for spatial projection.")
        shared.write_json(out / "summary.json", {"dataset": accession, "tissue": config["tissue"], "pollutant": config["pollutant"],
                                                 "contrasts": summaries, "qc_flags": flags,
                                                 "note": "Contrasts are separate fits and are not pooled or compared with each other."})
        for s in summaries:
            print(accession, s["contrast"], "FDR<0.05:", s["FDR05_genes"], "(up", s["FDR05_higher_in_PM"], "/ down", s["FDR05_lower_in_PM"], ")",
                  "MERFISH:", [g["gene"] for g in s["FDR05_in_MERFISH_panel"]])


if __name__ == "__main__":
    main()
