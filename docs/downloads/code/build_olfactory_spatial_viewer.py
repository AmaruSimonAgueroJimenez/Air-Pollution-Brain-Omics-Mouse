#!/usr/bin/env python3
"""Build the measured main olfactory bulb reference and regional PM2.5 scenarios.

All registered MOB cells (CCF division OLF, structure MOB) of the male
Zhuang-ABCA-2 donor are kept. Effects come from the GSE186404 DESeq2 fits in
results/olfactory_bulb (analyze_pm_candidates.py), matched by Ensembl gene ID.
Each PM2.5 dose is a separate, selectable scenario compared only with the
controls of its own sequencing batch; doses are not pooled or ranked.
No per-cell exposure effect, absent transcript, or additional animal is inferred.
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
BULK = ROOT / "results/olfactory_bulb"
OUT = ROOT / "results/spatial_olfactory"
WEB = ROOT / "docs/assets/viewer-olfactory"
META = ROOT / "metadata/spatial_olfactory"
DATASET = "Zhuang-ABCA-2"
DIVISION, STRUCTURES = "OLF", ["MOB"]
CONTRASTS = [  # key, dose (en, es), batch
    ("PM3_vs_Ctrl_batch1", "3 mg/kg", "3 mg/kg", "1st"),
    ("PM10_vs_Ctrl_batch2", "10 mg/kg", "10 mg/kg", "2nd"),
]
DEFAULT_CONTRAST = "PM10_vs_Ctrl_batch2"
EFFECT_COLUMNS = ["baseMean", "log2FoldChange", "lfcSE", "log2FoldChange_shrunk", "pvalue", "padj"]


def first(pattern):
    return next(ATLAS.glob(pattern))


def finite(values):
    return all(v is not None and np.isfinite(v) for v in values)


def main():
    for directory in (OUT, WEB / "genes", META):
        directory.mkdir(parents=True, exist_ok=True)
    lookup = pd.read_csv(first("metadata/Allen-CCF-2020/*/views/parcellation_to_parcellation_term_membership_acronym.csv"))
    ccf = pd.read_csv(first(f"metadata/{DATASET}-CCF/*/ccf_coordinates.csv"), dtype={"cell_label": str})
    ccf = ccf.merge(lookup, on="parcellation_index", how="left", validate="many_to_one")
    selected_lookup = lookup.loc[lookup.division.eq(DIVISION) & lookup.structure.isin(STRUCTURES)].copy()
    cells = ccf.loc[ccf.parcellation_index.isin(selected_lookup.parcellation_index)].copy()
    annotation = pd.read_csv(first(f"metadata/{DATASET}/*/views/cell_metadata_with_cluster_annotation.csv"),
                             usecols=["cell_label", "class", "subclass", "cluster_alias"], dtype={"cell_label": str})
    cells = cells.merge(annotation, on="cell_label", how="left", validate="one_to_one")
    if cells[["class", "subclass", "x", "y", "z"]].isna().any().any() or cells.cell_label.duplicated().any():
        raise ValueError("Olfactory bulb cell-to-coordinate/annotation join is incomplete or duplicated")
    genes = pd.read_csv(first(f"metadata/{DATASET}/*/gene.csv"))
    shared.OUT = OUT  # scope the validated extraction helper's cache to the olfactory bulb
    counts = shared.extract_reference(DATASET, cells, genes.gene_identifier.to_numpy(dtype=str))

    # Bulk display values: each sample's raw counts divided by the size factor of the fit it belongs to.
    sample_rows, normalized_parts, de = [], [], {}
    for key, dose_en, dose_es, batch in CONTRASTS:
        meta = pd.read_csv(BULK / key / "sample_metadata.tsv", sep="\t", index_col=0)
        qc = pd.read_csv(BULK / key / "sample_qc.tsv", sep="\t", index_col=0)
        raw = pd.read_csv(BULK / key / "counts.tsv.gz", sep="\t", index_col=0)
        if set(meta.batch.astype(str)) != {batch}:
            raise ValueError(f"{key} mixes sequencing batches")
        normalized_parts.append(raw[meta.index] / qc.loc[meta.index, "size_factor"])
        for sample, row in meta.iterrows():
            group = f"{key}_{'PM' if row.condition == 'PM' else 'Control'}"
            sample_rows.append({"sample_id": sample, "group": group, "batch": batch,
                                "exposure": f"PM2.5 {dose_en}" if row.condition == "PM" else "Control"})
        table = pd.read_csv(BULK / key / "DE.tsv", sep="\t")
        de[key] = table.set_index("gene_id", verify_integrity=True)
    samples = pd.DataFrame(sample_rows)
    normalized = pd.concat(normalized_parts, axis=1)
    if normalized.isna().any().any() or samples.sample_id.duplicated().any() or len(samples) != 13:
        raise ValueError("Bulk olfactory bulb samples are incomplete or duplicated")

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
            effect["gene"] = r.gene
            estimable = finite([effect[c] for c in ("log2FoldChange_shrunk", "log2FoldChange", "lfcSE", "padj")])
            item = {"effect": effect, "estimable": estimable, "significant": bool(estimable and effect["padj"] < .05)}
            if estimable:
                item["ci_low"] = float(effect["log2FoldChange"] - 1.96 * effect["lfcSE"])
                item["ci_high"] = float(effect["log2FoldChange"] + 1.96 * effect["lfcSE"])
            contrast_effects[key] = item
        bulk = ([round(float(normalized.at[gene_id, s]), 2) for s in samples.sample_id]
                if gene_id in normalized.index else [])
        entries.append(shared.safe({"id": gene_id, "symbol": row.gene_symbol, "name": row.name,
                                    "match_method": "Ensembl gene ID" if bulk else "not matched",
                                    "reference_nonzero_cells": int(np.count_nonzero(values)),
                                    "reference_max": float(values.max()), "leave_one_out": None,
                                    "contrast_effects": contrast_effects, "bulk_counts": bulk}))

    contrasts, defaults = [], {}
    for key, dose_en, dose_es, batch in CONTRASTS:
        hits = sorted([g for g in entries if g["contrast_effects"][key]["significant"]],
                      key=lambda g: (g["contrast_effects"][key]["effect"]["padj"], g["id"]))
        ranked = sorted([g for g in entries if g["contrast_effects"][key]["estimable"]],
                        key=lambda g: (g["contrast_effects"][key]["effect"]["padj"], g["id"]))
        defaults[key] = (hits or ranked)[0]["symbol"]
        n_control = int((samples.group == f"{key}_Control").sum())
        n_exposed = int((samples.group == f"{key}_PM").sum())
        contrasts.append({"key": key, "control_group": f"{key}_Control", "exposed_group": f"{key}_PM",
                          "label_en": f"PM2.5 {dose_en} vs control · batch {batch}",
                          "label_es": f"PM2.5 {dose_es} vs control · lote {batch}",
                          "n_control": n_control, "n_exposed": n_exposed, "measured_FDR_hits": len(hits),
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
        raise ValueError("Olfactory bulb coordinates disagree with the anatomical label volume")
    data = {"dataset": DATASET, "donor_sex": "male", "region": "MOB", "region_key": "MOB",
            "region_label_en": "Main olfactory bulb", "region_label_es": "Bulbo olfatorio principal",
            "control_label": "Control", "exposure_label": "PM", "exposure_display": "PM2.5",
            "n_control": contrasts[1]["n_control"], "n_PM": contrasts[1]["n_exposed"],
            "bulk_sample_n": len(samples), "bulk_source": "GSE186404",
            "contrasts": contrasts, "default_contrast": DEFAULT_CONTRAST,
            "bulk_samples": samples.to_dict("records"),
            "study_limit_en": "The unexposed atlas donor is not a matched control for the GSE186404 animals. Each dose was sequenced in its own batch with its own controls (3 mg/kg: 4 control and 3 PM; 10 mg/kg: 3 and 3); doses are separate scenarios and must not be compared as a dose-response. Bulk tissue includes the accessory bulb; the projection covers MOB only.",
            "study_limit_es": "El donante del atlas sin exposición no es un control emparejado de los animales de GSE186404. Cada dosis se secuenció en su propio lote con sus propios controles (3 mg/kg: 4 control y 3 PM; 10 mg/kg: 3 y 3); las dosis son escenarios separados y no deben compararse como dosis-respuesta. El tejido regional incluye el bulbo accesorio; la proyección cubre solo el MOB.",
            "default_gene": defaults[DEFAULT_CONTRAST], "cell_count": len(cells), "genes": entries,
            "type_labels": types, "region_labels": regions, "type_codes": type_codes, "region_codes": region_codes,
            "cell_ids": cells.cell_label.to_numpy(), "x": np.round(cells.z.to_numpy(), 4),
            "y": np.round(cells.x.to_numpy(), 4), "z": np.round(-cells.y.to_numpy(), 4), "meshes": geometry}
    (WEB / "data.js").write_text("window.ATLAS_DATA=" + json.dumps(shared.safe(data), separators=(",", ":"), allow_nan=False) + ";\n")
    cells.to_csv(OUT / "registered_olfactory_bulb_cells.tsv.gz", sep="\t", index=False)
    coverage = pd.DataFrame([{"id": g["id"], "symbol": g["symbol"], "match_method": g["match_method"],
                              "reference_nonzero_cells": g["reference_nonzero_cells"],
                              **{f"significant_{k}": g["contrast_effects"][k]["significant"] for k, *_ in CONTRASTS}}
                             for g in entries])
    coverage.to_csv(OUT / "gene_panel_coverage.tsv", sep="\t", index=False)
    selected_lookup.to_csv(META / "MOB_parcellation_selection.csv", index=False)
    transport_exact = True
    for i, gene in enumerate(genes.itertuples()):
        content = (WEB / "genes" / f"{gene.gene_identifier}.js").read_text()
        payload = json.loads(content.removeprefix("window.receiveAtlasGene(").removesuffix(");\n"))
        decoded = np.frombuffer(gzip.decompress(base64.b64decode(payload["gzip_f32le"])), dtype="<f4")
        transport_exact &= payload["n"] == len(cells) and np.array_equal(decoded, counts[:, i])
    checks = {"unique_cell_identifiers": not cells.cell_label.duplicated().any(),
              "complete_coordinate_annotation_join": True,
              "finite_nonnegative_measured_counts": bool(np.isfinite(counts).all() and (counts >= 0).all()),
              "each_dose_within_one_batch": True,
              "anatomical_coordinate_check_pass": agreement >= .85,
              "all1122_gene_vectors_roundtrip_exactly": bool(transport_exact)}
    summary = {"created_at": datetime.now(timezone.utc).isoformat(), "reference_dataset": DATASET,
               "region": "MOB", "region_definition": "division=OLF and structure=MOB",
               "cells": len(cells), "substructures": cells.substructure.value_counts().to_dict(),
               "cell_classes": len(types), "measured_genes": len(genes),
               "genes_matched_to_bulk_fit": int(sum(bool(g["bulk_counts"]) for g in entries)),
               "contrasts": contrasts, "default_contrast": DEFAULT_CONTRAST,
               "coordinate_parcellation_agreement": agreement, "validation": checks,
               "model": "E_scenario(c,g)=E_reference(c,g)*2**shrunken_log2FC_dose(g), restricted to MOB",
               "limitations": ["One unexposed male reference donor; not a control for the PM2.5 animals",
                               "Uniform regional multiplier per dose; no cell-type-specific exposure effect is identified",
                               "Only the 1122 measured MERFISH genes; absent genes are not imputed",
                               "Each dose is nested in its own sequencing batch; doses are not pooled or compared",
                               "Bulk dissection (whole olfactory bulb) includes AOB; the projection is restricted to MOB"]}
    shared.dump(OUT / "summary.json", summary)
    if not all(checks.values()):
        raise SystemExit(f"Validation failed: {checks}")
    print(json.dumps(shared.safe({k: summary[k] for k in ("cells", "substructures", "genes_matched_to_bulk_fit", "coordinate_parcellation_agreement")}), indent=2))
    for c in contrasts:
        print(c["key"], c["measured_FDR_hits"], "/", c["all_FDR_hits"], c["measured_FDR_hit_symbols"])


if __name__ == "__main__":
    main()
