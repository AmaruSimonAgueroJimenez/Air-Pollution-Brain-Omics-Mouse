#!/usr/bin/env python3
"""Fetch metadata and small processed count tables for the December 2026 GEO candidates.

Only depositor-processed count tables are downloaded; FASTQ files are never
fetched. ENA run inventories are saved as metadata so FASTQ volume can be
documented. Every saved file is listed with its observed size and MD5 in
metadata/<GSE>/download_manifest.csv and metadata/geo_candidates_2026-12_manifest.csv.
GEO publishes no checksums for supplementary files, so the MD5 is the digest of
the bytes received here (a reproducibility receipt, not a depositor checksum).
The main manifest (metadata/download_manifest.*) is left untouched.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import urllib.request

from prepare_manifest import parse_soft

ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = {
    "GSE186404": {"project": "PRJNA773745", "processed": "series"},
    "GSE252133": {"project": "PRJNA1057855", "processed": "samples"},
    "GSE292770": {"project": "PRJNA1241227", "processed": "samples"},
}
MAX_PROCESSED_BYTES = 50_000_000  # refuse anything that is not a small count table
ENA_FIELDS = ["run_accession", "experiment_accession", "sample_accession", "secondary_sample_accession",
              "sample_alias", "sample_title", "scientific_name", "library_strategy", "library_layout",
              "instrument_model", "read_count", "fastq_ftp", "fastq_md5", "fastq_bytes"]


def fetch(url: str) -> bytes:
    if url.startswith("ftp://"):
        url = "https://" + url[6:]
    if not url.startswith("https://"):
        raise ValueError(f"Unexpected scheme: {url}")
    request = urllib.request.Request(url, headers={"User-Agent": "MouseBrainOmicsRepository/1.0"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read()


def save(rows: list, dataset: str, kind: str, url: str, relative: str, data: bytes) -> None:
    destination = ROOT / relative
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(data)
    rows.append({"dataset": dataset, "kind": kind, "path": relative, "url": url.replace("ftp://", "https://"),
                 "bytes": len(data), "md5": hashlib.md5(data).hexdigest()})


def candidate(accession: str, config: dict) -> list[dict]:
    rows: list[dict] = []
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{accession[:-3]}nnn/{accession}"
    url = base + f"/soft/{accession}_family.soft.gz"
    blob = fetch(url)
    save(rows, accession, "metadata", url, f"metadata/{accession}/{accession}_family.soft.gz", blob)
    text = gzip.decompress(blob).decode()
    series, samples = parse_soft(text)
    if any(item.get("!Sample_organism_ch1") != ["Mus musculus"] for item in samples.values()):
        raise ValueError(f"Non-mouse GEO sample in {accession}")
    export = []
    for gsm, item in samples.items():
        export.append({"gsm": gsm, "title": item.get("!Sample_title", [""])[0],
                       "organism": item["!Sample_organism_ch1"][0],
                       "source": item.get("!Sample_source_name_ch1", [""])[0],
                       "description": " | ".join(item.get("!Sample_description", [])),
                       "characteristics": " | ".join(item.get("!Sample_characteristics_ch1", [])),
                       "relations": " | ".join(item.get("!Sample_relation", [])),
                       "supplementary": " | ".join(u for k, v in item.items() if k.startswith("!Sample_supplementary_file")
                                                   for u in v if u.lower() != "none")})
    with (ROOT / f"metadata/{accession}/samples.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(export[0]))
        writer.writeheader()
        writer.writerows(export)
    if config["processed"] == "series":
        urls = [u for u in series.get("!Series_supplementary_file", []) if not u.endswith("_RAW.tar")]
    else:
        urls = [u for record in export for u in record["supplementary"].split(" | ") if u]
        if len(urls) != len(export):
            raise ValueError(f"{accession}: expected one processed table per sample")
    for url in urls:
        data = fetch(url)
        if len(data) > MAX_PROCESSED_BYTES:
            raise ValueError(f"{url} is larger than the small-table limit; not saved")
        save(rows, accession, "processed", url, f"data/{accession}/processed/{url.rsplit('/', 1)[-1]}", data)
    ena = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + config["project"]
           + "&result=read_run&fields=" + ",".join(ENA_FIELDS) + "&format=tsv&download=false")
    save(rows, accession, "metadata", ena, f"metadata/{accession}/ena_all_project_runs.tsv", fetch(ena))
    with (ROOT / f"metadata/{accession}/download_manifest.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def fastq_volume(accession: str) -> tuple[int, int]:
    path = ROOT / f"metadata/{accession}/ena_all_project_runs.tsv"
    records = list(csv.DictReader(io.StringIO(path.read_text()), delimiter="\t"))
    sizes = [int(s) for r in records for s in r["fastq_bytes"].split(";") if re.fullmatch(r"\d+", s)]
    return len(records), sum(sizes)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accessions", nargs="*", default=list(CANDIDATES))
    args = parser.parse_args()
    all_rows = []
    for accession in args.accessions:
        all_rows += candidate(accession, CANDIDATES[accession])
        runs, total = fastq_volume(accession)
        processed = sum(r["bytes"] for r in all_rows if r["dataset"] == accession and r["kind"] == "processed")
        print(f"{accession}: processed {processed:,} bytes; ENA runs {runs}; FASTQ {total / 1e9:.3f} GB (not downloaded)")
    with (ROOT / "metadata/geo_candidates_2026-12_manifest.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(all_rows[0]))
        writer.writeheader()
        writer.writerows(all_rows)


if __name__ == "__main__":
    main()
