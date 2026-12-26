#!/usr/bin/env python3
"""Check whether existing MassBank records contain MS2 peak lists for stereo-collision groups."""
import csv
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "massbank_extracted"
CSV = ROOT / "data" / "processed" / "normalized_annotations.csv"
PEAK_LINE = re.compile(r"^\s+\d+(?:\.\d+)?\s+\d+(?:\.\d+)?", re.M)


def main():
    peak_counts = {}
    n_files = 0
    for p in RAW.glob("**/*.txt"):
        n_files += 1
        text = p.read_text(encoding="utf-8", errors="replace")
        for block in re.split(r"(?=\nACCESSION: )", "\n" + text):
            m = re.search(r"^ACCESSION:\s*(\S+)", block, re.M)
            if not m:
                continue
            if "PK$PEAK" in block:
                sec = block.split("PK$PEAK", 1)[1].split("PK$ANNOTATION", 1)[0]
                peak_counts[m.group(1)] = len(PEAK_LINE.findall(sec))
            else:
                peak_counts[m.group(1)] = 0
    print("files=", n_files, "records=", len(peak_counts),
          "with_ms2=", sum(1 for v in peak_counts.values() if v > 0))
    rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
    bucket_keys = defaultdict(set)
    bucket_ms2_keys = defaultdict(set)
    for r in rows:
        dep = r["inchikey_deposited"].strip().upper()
        if "-" not in dep:
            continue
        l1 = dep.split("-")[0]
        bucket_keys[l1].add(dep)
        if peak_counts.get(r["record_id"], 0) > 0:
            bucket_ms2_keys[l1].add(dep)
    coll = {k: v for k, v in bucket_keys.items() if len(v) >= 2}
    coll_ms2 = {k: bucket_ms2_keys[k] for k in coll if len(bucket_ms2_keys[k]) >= 2}
    n_coll_recs = sum(1 for r in rows if "-" in r["inchikey_deposited"]
                      and r["inchikey_deposited"].split("-")[0] in coll)
    n_coll_ms2_recs = sum(1 for r in rows if "-" in r["inchikey_deposited"]
                          and r["inchikey_deposited"].split("-")[0] in coll_ms2
                          and peak_counts.get(r["record_id"], 0) > 0)
    print("collision_buckets=", len(coll), "records_in_collision=", n_coll_recs)
    print("collision_buckets_with_>=2_MS2_bearing_stereoisomers=", len(coll_ms2),
          "MS2_records_in_those=", n_coll_ms2_recs)


if __name__ == "__main__":
    main()
