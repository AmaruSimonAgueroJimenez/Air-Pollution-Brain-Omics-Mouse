#!/usr/bin/env python3
"""Build the measured hippocampus reference and explicit regional ozone scenarios.

All registered CA1/CA2/CA3/DG cells of the male Zhuang-ABCA-2 donor are kept.
Effects come from the E-MTAB-14917 ozone DESeq2 fit (three filtered-air and
three O3 libraries per starting-age x APOE stratum), matched by unversioned
Ensembl gene ID. Each of the four strata is a separate, selectable scenario.
No per-cell exposure effect, absent transcript, or additional animal is inferred.
The miRNA hippocampus study (GSE93967) cannot be projected: miRNAs are not in
the 1,122-gene MERFISH panel.
"""
from __future__ import annotations

import base64
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

import build_spatial_viewer as shared

ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT / "data/reference_atlases/Zhuang_2023"
OUT = ROOT / "results/spatial_hippocampus"
WEB = ROOT / "docs/assets/viewer-hippocampus"
META = ROOT / "metadata/spatial_hippocampus"
DATASET = "Zhuang-ABCA-2"
STRUCTURES = ["CA1", "CA2", "CA3", "DG"]
CONTRASTS = [  # key, DE file stem, starting age, genotype
    ("M3_E3", "M3_E3_O3_vs_FA", "3 months", "3 meses", "APOE3"),
    ("M3_E4", "M3_E4_O3_vs_FA", "3 months", "3 meses", "APOE4"),
    ("M17_E3", "M17_E3_O3_vs_FA", "17 months", "17 meses", "APOE3"),
    ("M17_E4", "M17_E4_O3_vs_FA", "17 months", "17 meses", "APOE4"),
]
DEFAULT_CONTRAST = "M3_E4"
EFFECT_COLUMNS = ["baseMean", "log2FoldChange", "lfcSE", "log2FoldChange_shrunk", "pvalue", "padj"]


def first(pattern):
    return next(ATLAS.glob(pattern))


def finite(values):
    return all(np.isfinite(v) for v in values)


def main():
    for directory in (OUT, WEB / "genes", META):
        directory.mkdir(parents=True, exist_ok=True)
    lookup = pd.read_csv(first("metadata/Allen-CCF-2020/*/views/parcellation_to_parcellation_term_membership_acronym.csv"))
    ccf = pd.read_csv(first(f"metadata/{DATASET}-CCF/*/ccf_coordinates.csv"), dtype={"cell_label": str})
    ccf = ccf.merge(lookup, on="parcellation_index", how="left", validate="many_to_one")
    selected_lookup = lookup.loc[lookup.division.eq("HPF") & lookup.structure.isin(STRUCTURES)].copy()
    cells = ccf.loc[ccf.parcellation_index.isin(selected_lookup.parcellation_index)].copy()
    annotation = pd.read_csv(first(f"metadata/{DATASET}/*/views/cell_metadata_with_cluster_annotation.csv"),
                             usecols=["cell_label", "class", "subclass", "cluster_alias"], dtype={"cell_label": str})
    cells = cells.merge(annotation, on="cell_label", how="left", validate="one_to_one")
    if cells[["class", "subclass", "x", "y", "z"]].isna().any().any() or cells.cell_label.duplicated().any():
        raise ValueError("Hippocampus cell-to-coordinate/annotation join is incomplete or duplicated")
    genes = pd.read_csv(first(f"metadata/{DATASET}/*/gene.csv"))
    shared.OUT = OUT  # scope the validated extraction helper's cache to the hippocampus
    counts = shared.extract_reference(DATASET, cells, genes.gene_identifier.to_numpy(dtype=str))

    samples = pd.read_csv(ROOT / "results/ozone/samples.csv")
    if samples.group.value_counts().nunique() != 1 or len(samples) != 24:
        raise ValueError("Ozone sample population differs from 8 groups x 3 libraries")
    normalized = pd.read_csv(ROOT / "results/ozone/normalized_counts.csv.gz")
    normalized["gene"] = normalized.gene_id.str.replace(r"\.\d+$", "", regex=True)
    if normalized.gene.duplicated().any():
        raise ValueError("Unversioned Ensembl IDs are not unique in the ozone counts")
    normalized = normalized.set_index("gene")
    de = {}
    for key, stem, *_ in CONTRASTS:
        table = pd.read_csv(ROOT / f"results/ozone/de_{stem}.csv")
        table["gene"] = table.gene_id.str.replace(r"\.\d+$", "", regex=True)
        de[key] = table.set_index("gene", verify_integrity=True)

    entries = []
    for i, row in enumerate(genes.itertuples()):
        gene_id = row.gene_identifier
        values = np.ascontiguousarray(counts[:, i], dtype="<f4")
        packed = base64.b64encode(gzip.compress(values.tobytes(), compresslevel=6, mtime=0)).decode()
        (WEB / "genes" / f"{gene_id}.js").write_text("window.receiveAtlasGene(" + json.dumps(
            {"id": gene_id, "n": len(values), "gzip_f32le": packed}, separators=(",", ":")) + ");\n")
        contrast_effects = {}
        for key, *_ in CONTRASTS:
            if gene_id not in de[key].index:
                contrast_effects[key] = {"effect": {}, "estimable": False, "significant": False}
                continue
            r = de[key].loc[gene_id]
            effect = {c: (float(r[c]) if pd.notna(r[c]) else None) for c in EFFECT_COLUMNS}
            effect["gene"] = r.gene_symbol
            estimable = bool(r.effect_eligible_for_projection) and finite(
                [effect[c] if effect[c] is not None else np.nan for c in ("log2FoldChange_shrunk", "log2FoldChange", "lfcSE", "padj")])
            item = {"effect": effect, "estimable": estimable, "significant": bool(estimable and effect["padj"] < .05)}
            if estimable:
                item["ci_low"] = float(effect["log2FoldChange"] - 1.96 * effect["lfcSE"])
                item["ci_high"] = float(effect["log2FoldChange"] + 1.96 * effect["lfcSE"])
            contrast_effects[key] = item
        bulk = ([round(float(normalized.at[gene_id, s]), 2) for s in samples.sample_id]
                if gene_id in normalized.index else [])
        entries.append(shared.safe({"id": gene_id, "symbol": row.gene_symbol, "name": row.name,
                                    "match_method": "unversioned Ensembl gene ID" if bulk else "not matched",
                                    "reference_nonzero_cells": int(np.count_nonzero(values)),
                                    "reference_max": float(values.max()), "leave_one_out": None,
                                    "contrast_effects": contrast_effects, "bulk_counts": bulk}))

    contrasts, defaults = [], {}
    for key, stem, age_en, age_es, genotype in CONTRASTS:
        hits = sorted([g for g in entries if g["contrast_effects"][key]["significant"]],
                      key=lambda g: (g["contrast_effects"][key]["effect"]["padj"], g["id"]))
        ranked = sorted([g for g in entries if g["contrast_effects"][key]["estimable"]],
                        key=lambda g: (g["contrast_effects"][key]["effect"]["padj"], g["id"]))
        defaults[key] = (hits or ranked)[0]["symbol"]
        contrasts.append({"key": key, "stem": stem, "control_group": f"{key}_FA", "exposed_group": f"{key}_O3",
                          "label_en": f"Starting age {age_en} · {genotype}", "label_es": f"Edad inicial {age_es} · {genotype}",
                          "n_control": 3, "n_exposed": 3, "measured_FDR_hits": len(hits),
                          "measured_FDR_hit_symbols": [g["symbol"] for g in hits],
                          "all_FDR_hits": int(de[key].padj.lt(.05).sum()), "default_gene": defaults[key]})
    types, type_codes = np.unique(cells["class"], return_inverse=True)
    regions, region_codes = np.unique(cells["substructure"], return_inverse=True)
    volume = np.asarray(nib.load(first("image_volumes/Allen-CCF-2020/*/annotation_25.nii.gz")).dataobj)
    region_surface = shared.surface(np.isin(volume, selected_lookup.parcellation_index.to_numpy()), step=2)
    geometry = {"brain": shared.surface(volume > 0), "region": region_surface, "hypothalamus": region_surface}
    voxels = np.floor(cells[["x", "y", "z"]].to_numpy() / .025).astype(int)
    inside = ((voxels >= 0) & (voxels < volume.shape)).all(axis=1)
    vi = voxels[inside]
    agreement = float(np.mean(volume[vi[:, 0], vi[:, 1], vi[:, 2]] == cells.loc[inside, "parcellation_index"].to_numpy()))
    if agreement < .85:
        raise ValueError("Hippocampus coordinates disagree with the anatomical label volume")
    data = {"dataset": DATASET, "donor_sex": "male", "region": "HIP", "region_key": "HIP",
            "region_label_en": "Hippocampus (CA1–CA3, DG)", "region_label_es": "Hipocampo (CA1–CA3, GD)",
            "control_label": "FA", "exposure_label": "O3", "exposure_display": "O₃",
            "n_control": 3, "n_PM": 3, "bulk_sample_n": 6, "bulk_source": "E-MTAB-14917",
            "contrasts": contrasts, "default_contrast": DEFAULT_CONTRAST,
            "bulk_samples": samples[["sample_id", "group", "age", "genotype", "exposure"]].to_dict("records"),
            "study_limit_en": "The unexposed atlas donor is not a matched control for the APOE-targeted-replacement ozone animals. Each stratum has three filtered-air and three ozone libraries; strata are separate scenarios, and a null stratum does not demonstrate absence of response.",
            "study_limit_es": "El donante del atlas sin exposición no es un control emparejado de los animales APOE expuestos a ozono. Cada estrato tiene tres bibliotecas de aire filtrado y tres de ozono; los estratos son escenarios separados y un estrato nulo no demuestra ausencia de respuesta.",
            "default_gene": defaults[DEFAULT_CONTRAST], "cell_count": len(cells), "genes": entries,
            "type_labels": types, "region_labels": regions, "type_codes": type_codes, "region_codes": region_codes,
            "cell_ids": cells.cell_label.to_numpy(), "x": np.round(cells.z.to_numpy(), 4),
            "y": np.round(cells.x.to_numpy(), 4), "z": np.round(-cells.y.to_numpy(), 4), "meshes": geometry}
    (WEB / "data.js").write_text("window.ATLAS_DATA=" + json.dumps(shared.safe(data), separators=(",", ":"), allow_nan=False) + ";\n")
    cells.to_csv(OUT / "registered_hippocampus_cells.tsv.gz", sep="\t", index=False)
    coverage = pd.DataFrame([{"id": g["id"], "symbol": g["symbol"], "match_method": g["match_method"],
                              "reference_nonzero_cells": g["reference_nonzero_cells"],
                              **{f"significant_{k}": g["contrast_effects"][k]["significant"] for k, *_ in CONTRASTS}}
                             for g in entries])
    coverage.to_csv(OUT / "gene_panel_coverage.tsv", sep="\t", index=False)
    selected_lookup.to_csv(META / "HIP_parcellation_selection.csv", index=False)
    transport_exact = True
    for i, gene in enumerate(genes.itertuples()):
        content = (WEB / "genes" / f"{gene.gene_identifier}.js").read_text()
        payload = json.loads(content.removeprefix("window.receiveAtlasGene(").removesuffix(");\n"))
        decoded = np.frombuffer(gzip.decompress(base64.b64decode(payload["gzip_f32le"])), dtype="<f4")
        transport_exact &= payload["n"] == len(cells) and np.array_equal(decoded, counts[:, i])
    checks = {"unique_cell_identifiers": not cells.cell_label.duplicated().any(),
              "complete_coordinate_annotation_join": True,
              "finite_nonnegative_measured_counts": bool(np.isfinite(counts).all() and (counts >= 0).all()),
              "three_FA_three_O3_per_stratum": bool(samples.group.value_counts().eq(3).all()),
              "anatomical_coordinate_check_pass": agreement >= .85,
              "all1122_gene_vectors_roundtrip_exactly": bool(transport_exact)}
    summary = {"created_at": datetime.now(timezone.utc).isoformat(), "reference_dataset": DATASET,
               "region": "HIP", "region_definition": "division=HPF and structure in {CA1,CA2,CA3,DG}",
               "cells": len(cells), "structures": cells.structure.value_counts().to_dict(),
               "cell_classes": len(types), "measured_genes": len(genes),
               "genes_matched_to_ozone_fit": int(sum(bool(g["bulk_counts"]) for g in entries)),
               "contrasts": contrasts, "default_contrast": DEFAULT_CONTRAST,
               "coordinate_parcellation_agreement": agreement, "validation": checks,
               "model": "E_scenario(c,g)=E_reference(c,g)*2**shrunken_log2FC_stratum(g), restricted to CA1-CA3/DG",
               "not_projected": "GSE93967 hippocampal miRNA: miRNAs are absent from the MERFISH panel",
               "limitations": ["One unexposed male reference donor; not a control for the ozone animals",
                               "Uniform regional multiplier per stratum; no cell-type-specific exposure effect is identified",
                               "Only the 1122 measured MERFISH genes; absent genes are not imputed",
                               "Three versus three libraries per stratum; strata are not pooled"]}
    shared.dump(OUT / "summary.json", summary)
    if not all(checks.values()):
        raise SystemExit(f"Validation failed: {checks}")
    print(json.dumps(shared.safe({k: summary[k] for k in ("cells", "structures", "genes_matched_to_ozone_fit", "coordinate_parcellation_agreement")}), indent=2))
    for c in contrasts:
        print(c["key"], c["measured_FDR_hits"], "/", c["all_FDR_hits"], c["measured_FDR_hit_symbols"][:12])


if __name__ == "__main__":
    main()
