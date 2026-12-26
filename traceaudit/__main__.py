#!/usr/bin/env python3
"""CLI for traceaudit.

Examples:
  python -m traceaudit data/raw/massbank_extracted --format massbank --out results/maf_audit.csv
  python -m traceaudit data/raw/metabolights --format maf --out results/metabolights_audit.csv
  python -m traceaudit data/processed/normalized_annotations.csv --format csv \
      --authority data/processed/pubchem_name_lookup.csv \
      --out results/full_audit.csv --summary results/full_audit_summary.json
"""
import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path

from . import __version__
from .core import audit_records, parse_csv, parse_gnps2, parse_maf, parse_massbank


def load_authority(path: Path) -> dict:
    with path.open(encoding="utf-8") as f:
        return {r["clean_name"]: r["pubchem_inchikey"] for r in csv.DictReader(f)}


def main():
    ap = argparse.ArgumentParser(description="Audit HRMS annotation traceability")
    ap.add_argument("inputs", nargs="+", help="Input files or directories")
    ap.add_argument("--format", choices=["auto", "massbank", "gnps2", "maf", "csv"], default="auto")
    ap.add_argument("--authority", help="Optional CSV with clean_name,pubchem_inchikey")
    ap.add_argument("--out", required=True, help="Per-record audit CSV output path")
    ap.add_argument("--summary", help="Summary JSON output path")
    ap.add_argument("--json-out", help="Schema-validatable per-record JSON output path")
    args = ap.parse_args()

    paths = []
    for p in args.inputs:
        q = Path(p)
        if q.is_dir():
            paths.extend(sorted(x for x in q.rglob("*") if x.is_file()))
        else:
            paths.append(q)

    records = []
    for p in paths:
        fmt = args.format
        if fmt == "auto":
            if p.suffix.lower() == ".json":
                fmt = "gnps2"
            elif p.suffix.lower() == ".tsv":
                fmt = "maf"
            elif p.suffix.lower() == ".txt":
                fmt = "massbank"
            else:
                fmt = "csv"
        try:
            if fmt == "massbank":
                records.extend(parse_massbank(p))
            elif fmt == "gnps2":
                records.extend(parse_gnps2(p))
            elif fmt == "maf":
                records.extend(parse_maf(p))
            else:
                records.extend(parse_csv(p))
        except Exception as e:
            print("WARN skip", p, type(e).__name__, str(e)[:100])

    authority = load_authority(Path(args.authority)) if args.authority else None
    audits, summary = audit_records(records, authority)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    cols = ["source", "record_id", "compound_name", "inchikey_deposited", "inchikey_from_smiles",
            "discrepancy", "score", "flags", "field_check"]
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for a in audits:
            w.writerow({**{k: a[k] for k in cols if k not in ("flags", "field_check")},
                        "flags": json.dumps(a["flags"], ensure_ascii=False),
                        "field_check": json.dumps(a["field_check"], ensure_ascii=False)})
    if args.summary:
        sp = Path(args.summary)
        sp.parent.mkdir(parents=True, exist_ok=True)
        sp.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    if args.json_out:
        jp = Path(args.json_out)
        jp.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "1.0",
            "tool_version": __version__,
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "summary": summary,
            "records": audits,
        }
        jp.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print("records=", len(audits), "score_mean=", summary["overall"]["score"]["mean"],
          "discrepancy=", summary["overall"]["discrepancy_counts"])
    if args.summary:
        print("summary ->", sp)
    if args.json_out:
        print("json ->", jp)


if __name__ == "__main__":
    main()
