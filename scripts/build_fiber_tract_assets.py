#!/usr/bin/env python3
"""Build white-matter tract surfaces from the Allen CCF 2020 annotation volume.

The tracts are anatomical context only. They come from the same 25 um
annotation volume already used for the brain and regional surfaces, and are
written to ``docs/assets/viewer/tracts.js`` so that every regional viewer can
draw them. No exposure effect, connectivity strength, or fiber orientation is
measured or implied: a CCF label marks where a named fiber tract lies in the
average adult mouse template.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy.ndimage import binary_closing, gaussian_filter
from skimage.measure import marching_cubes

ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT / "data/reference_atlases/Zhuang_2023"
OUT = ROOT / "results/spatial_tracts"
WEB = ROOT / "docs/assets/viewer"
META = ROOT / "metadata/spatial_tracts"
VOXEL_MM = .025

# key, CCF acronyms (structure or substructure), English, Spanish, colour,
# regional viewers for which the tract is shown by default.
TRACTS = [
    ("cc", ["cc"], "Corpus callosum", "Cuerpo calloso", "#e0a526", ["ACA", "HIP"]),
    ("cing", ["cing"], "Cingulum bundle", "Haz del cíngulo", "#d1495b", ["ACA", "HIP"]),
    ("fornix", ["fx", "df"], "Fornix (column and dorsal fornix)", "Fórnix (columna y fórnix dorsal)", "#8e44ad", ["HY", "HIP"]),
    ("fimbria", ["fi", "alv"], "Fimbria and alveus", "Fimbria y álveo", "#b07cc6", ["HIP"]),
    ("hc", ["dhc", "vhc"], "Hippocampal commissures", "Comisuras hipocampales", "#5e548e", ["HIP"]),
    ("ac", ["aco", "act"], "Anterior commissure", "Comisura anterior", "#2a9d8f", ["ACA", "HY", "MOB"]),
    ("lot", ["lot", "lotd"], "Lateral olfactory tract", "Tracto olfatorio lateral", "#43aa8b", ["MOB"]),
    ("onl", ["onl"], "Olfactory nerve layer", "Capa del nervio olfatorio", "#90be6d", ["MOB"]),
    ("int", ["int"], "Internal capsule", "Cápsula interna", "#457b9d", ["HY"]),
    ("cpd", ["cpd"], "Cerebral peduncle", "Pedúnculo cerebral", "#1d3557", ["HY"]),
    ("mfb", ["mfb"], "Medial forebrain bundle", "Haz prosencefálico medial", "#e76f51", ["HY"]),
    ("st", ["st"], "Stria terminalis", "Estría terminal", "#f4a261", ["HY", "HIP"]),
    ("mtt", ["mtt"], "Mammillothalamic tract", "Tracto mamilotalámico", "#9c6644", ["HY"]),
    ("optic", ["och", "opt"], "Optic chiasm and tract", "Quiasma y tracto óptico", "#6a994e", ["HY"]),
    ("sm", ["sm"], "Stria medullaris", "Estría medular", "#bc6c25", []),
    ("fr", ["fr"], "Fasciculus retroflexus", "Fascículo retroflejo", "#7f5539", []),
]


def first(pattern):
    return next(ATLAS.glob(pattern))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tract_surface(mask, step):
    """Smoothed iso-surface in plotted ML/AP/-DV millimetres (same frame as the viewers)."""
    mask = binary_closing(mask, iterations=1)
    reduced = mask[::step, ::step, ::step].astype(np.float32)
    smooth = gaussian_filter(np.pad(reduced, 2), .7)
    vertices, faces, _, _ = marching_cubes(smooth, .35, spacing=(VOXEL_MM * step,) * 3)
    vertices -= 2 * VOXEL_MM * step  # remove the padding offset
    return {"x": np.round(vertices[:, 2], 2).tolist(), "y": np.round(vertices[:, 0], 2).tolist(),
            "z": np.round(-vertices[:, 1], 2).tolist(), "i": faces[:, 0].tolist(),
            "j": faces[:, 1].tolist(), "k": faces[:, 2].tolist()}


def main():
    for directory in (OUT, WEB, META):
        directory.mkdir(parents=True, exist_ok=True)
    lookup_path = first("metadata/Allen-CCF-2020/*/views/parcellation_to_parcellation_term_membership_acronym.csv")
    volume_path = first("image_volumes/Allen-CCF-2020/*/annotation_25.nii.gz")
    lookup = pd.read_csv(lookup_path)
    volume = np.asarray(nib.load(volume_path).dataobj)
    fiber = lookup.loc[lookup.category.eq("fiber tracts")]
    tracts, rows = [], []
    for key, acronyms, en, es, color, regions in TRACTS:
        selected = fiber.loc[fiber.structure.isin(acronyms) | fiber.substructure.isin(acronyms)]
        if selected.empty:
            raise ValueError(f"No CCF fiber-tract label matches {acronyms}")
        mask = np.isin(volume, selected.parcellation_index.to_numpy())
        voxels = int(mask.sum())
        step = 1 if voxels < 15_000 else 2 if voxels < 100_000 else 3
        mesh = tract_surface(mask, step)
        tracts.append({"key": key, "acronyms": acronyms, "name_en": en, "name_es": es, "color": color,
                       "regions": regions, "voxels_25um": voxels, "volume_mm3": round(voxels * VOXEL_MM ** 3, 4),
                       "surface_step_mm": VOXEL_MM * step, **mesh})
        for r in selected.itertuples():
            rows.append({"tract_key": key, "parcellation_index": r.parcellation_index, "division": r.division,
                         "structure": r.structure, "substructure": r.substructure})
        print(f"{key:8s} {voxels:8d} voxels  {len(mesh['x']):7d} vertices")
    payload = {"source": "Allen CCF 2020 annotation_25 (fiber tracts category)",
               "frame": "plotted ML, AP, -DV in mm; same convention as the regional viewers",
               "tracts": tracts}
    (WEB / "tracts.js").write_text("window.ATLAS_TRACTS=" + json.dumps(payload, separators=(",", ":"), allow_nan=False) + ";\n")
    pd.DataFrame(rows).to_csv(META / "tract_parcellation_selection.csv", index=False)
    summary = {"created_at": datetime.now(timezone.utc).isoformat(),
               "annotation_volume": volume_path.relative_to(ROOT).as_posix(), "annotation_sha256": digest(volume_path),
               "lookup": lookup_path.relative_to(ROOT).as_posix(),
               "tracts": [{k: t[k] for k in ("key", "acronyms", "name_en", "regions", "voxels_25um", "volume_mm3", "surface_step_mm")}
                          for t in tracts],
               "asset_bytes": (WEB / "tracts.js").stat().st_size,
               "method": "Binary CCF label mask, one closing iteration, 1x/2x/3x decimation by tract size, Gaussian sigma 0.7 voxel, marching cubes at 0.35",
               "interpretation": "Anatomical location of named fiber tracts in the average CCF template; not tractography, not connectivity strength, not an exposure measurement",
               "limitations": ["Surfaces are smoothed and simplified for interactive display",
                               "Both hemispheres are drawn although the MERFISH reference cells cover one registered hemisphere",
                               "The CCF fiber-tract labels do not encode fiber orientation or axonal projections between regions"]}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({k: summary[k] for k in ("asset_bytes",)}, indent=2))


if __name__ == "__main__":
    main()
