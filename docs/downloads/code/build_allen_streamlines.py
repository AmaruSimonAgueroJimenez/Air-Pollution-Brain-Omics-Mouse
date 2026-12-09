#!/usr/bin/env python3
"""Fetch Allen Mouse Connectivity streamlines and write a viewer asset.

Experiment metadata (injection structure, mouse line) come from the segment
properties of the community Neuroglancer copy of the Allen mesoscale
connectivity data (gs://allen_neuroglancer_ccf/allen_mesoscale). This is not an
official Allen download route; check that the bucket is still available.
Only wild-type experiments are used. Streamlines are anatomical projection
paths in the average CCF brain; they are not measured in the exposure studies.
"""
from __future__ import annotations

import collections
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import struct
import urllib.request

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://storage.googleapis.com/allen_neuroglancer_ccf/allen_mesoscale"
CACHE = ROOT / "data/reference_atlases/Allen_connectivity_streamlines"
WEB = ROOT / "docs/assets/viewer"
META = ROOT / "metadata/spatial_streamlines"
N_STREAMLINES, STRIDE = 120, 3
HY_PREFERENCE = ["VMH", "DMH", "LHA", "ARH", "PVH", "MPO", "AHN", "PH", "MM", "ZI"]
PALETTE = {"ACA": ["#c0392b", "#e74c3c", "#d35400", "#e67e22", "#f39c12"],
           "HY": ["#1f618d", "#2874a6", "#2e86c1", "#3498db", "#5dade2", "#1abc9c", "#16a085"],
           "HIP": ["#6c3483", "#7d3c98", "#8e44ad", "#a569bd", "#bb8fce", "#d2b4de"],
           "MOB": ["#117a65", "#148f77", "#17a589", "#45b39d"]}


def fetch(url, path):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(urllib.request.urlopen(url, timeout=120).read())
    return path.read_bytes()


def experiments():
    info = json.loads(fetch(f"{BASE}/segment_properties/info", CACHE / "segment_properties_info.json"))["inline"]
    tags = next(p for p in info["properties"] if p["id"] == "tags")
    rows = [(int(i), [tags["tags"][k] for k in v]) for i, v in zip(info["ids"], tags["values"])]
    wt = [(i, [n for n in names if n != "WT"][0]) for i, names in rows if "WT" in names]
    aca = [(i, s) for i, s in wt if s in ("ACAd", "ACAv")]
    hy, used = [], set()
    for target in HY_PREFERENCE:
        hit = next(((i, s) for i, s in wt if s == target), None)
        if hit and target not in used:
            hy.append(hit)
            used.add(target)
    hip, count = [], collections.Counter()
    for i, s in wt:
        if s in ("CA1", "CA3", "DG") and count[s] < 2:
            hip.append((i, s))
            count[s] += 1
    mob = [(i, s) for i, s in wt if s == "MOB"][:4]
    return {"ACA": aca, "HY": hy[:8], "HIP": hip, "MOB": mob}


def skeleton(experiment_id):
    b = fetch(f"{BASE}/skeleton/{experiment_id}", CACHE / "skeleton" / str(experiment_id))
    nv, ne = struct.unpack("<II", b[:8])
    o = 8
    vertices = np.frombuffer(b, "<f4", nv * 3, o).reshape(-1, 3); o += nv * 12  # CCF AP,DV,ML in um
    edges = np.frombuffer(b, "<u4", ne * 2, o).reshape(-1, 2); o += ne * 8
    o += nv * 8  # radius, intensity
    density = np.frombuffer(b, "<f4", nv, o)
    return vertices, edges, density


def polylines(n, edges):
    adjacency = [[] for _ in range(n)]
    for a, b in edges:
        adjacency[a].append(b)
        adjacency[b].append(a)
    seen, out = np.zeros(n, bool), []
    for start in range(n):
        if seen[start] or len(adjacency[start]) > 1:
            continue
        path, prev, cur = [start], -1, start
        seen[start] = True
        while True:
            nxt = [x for x in adjacency[cur] if x != prev and not seen[x]]
            if not nxt:
                break
            prev, cur = cur, nxt[0]
            seen[cur] = True
            path.append(cur)
        if len(path) > 1:
            out.append(path)
    return out


def main():
    WEB.mkdir(parents=True, exist_ok=True)
    META.mkdir(parents=True, exist_ok=True)
    result = []
    for region, chosen in experiments().items():
        for k, (experiment_id, injection) in enumerate(chosen):
            vertices, edges, density = skeleton(experiment_id)
            paths = polylines(len(vertices), edges)
            order = np.argsort(-np.array([density[p].max() for p in paths]))[:N_STREAMLINES]
            x, y, z = [], [], []
            for idx in order:
                p = paths[idx][::STRIDE] + ([paths[idx][-1]] if (len(paths[idx]) - 1) % STRIDE else [])
                mm = vertices[p] / 1000.0
                x += [round(float(v), 2) for v in mm[:, 2]] + [None]
                y += [round(float(v), 2) for v in mm[:, 0]] + [None]
                z += [round(float(-v), 2) for v in mm[:, 1]] + [None]
            result.append({"id": experiment_id, "region": region, "injection": injection,
                           "url": f"https://connectivity.brain-map.org/projection/experiment/{experiment_id}",
                           "n_streamlines_total": len(paths), "n_shown": len(order),
                           "color": PALETTE[region][k % len(PALETTE[region])], "x": x, "y": y, "z": z})
            print(region, experiment_id, injection, len(paths))
    payload = {"source": "Allen Mouse Brain Connectivity Atlas (Oh et al. 2014, Nature 508:207); streamlines via gs://allen_neuroglancer_ccf/allen_mesoscale (community copy, not an official Allen download)",
               "selection": f"Wild-type experiments injected in ACAd/ACAv, hypothalamic nuclei, CA1/CA3/DG or MOB; {N_STREAMLINES} highest-density streamlines per experiment; every {STRIDE}rd vertex",
               "frame": "plotted ML, AP, -DV in mm (CCF); injections recorded in the right hemisphere; the viewer may mirror ML about 5.7 mm",
               "created_at": datetime.now(timezone.utc).isoformat(), "midline_ml_mm": 5.7, "experiments": result}
    text = "window.ATLAS_STREAMLINES=" + json.dumps(payload, separators=(",", ":"), ensure_ascii=False) + ";\n"
    (WEB / "streamlines.js").write_text(text)
    meta = {k: v for k, v in payload.items() if k != "experiments"}
    meta["experiments"] = [{k: e[k] for k in ("id", "region", "injection", "url", "n_streamlines_total", "n_shown", "color")} for e in result]
    meta["asset_sha256"] = hashlib.sha256(text.encode()).hexdigest()
    (META / "streamlines_summary.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
