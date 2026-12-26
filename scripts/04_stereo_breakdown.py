#!/usr/bin/env python3
"""Classify InChIKey layer-2 (stereochemistry) discrepancies and source dependence."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "data" / "processed" / "normalized_annotations.csv"
NO_STEREO = "UHFFFAOYSA"  # InChIKey layer 2 indicating undefined stereochemistry


def calc_key(smiles: str, inchi: str):
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if mol is None and inchi.strip():
        mol = Chem.MolFromInchi(inchi.strip())
    return Chem.MolToInchiKey(mol) if mol else None


def main():
    rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
    cats = Counter()
    stereo_by_prefix = defaultdict(lambda: [0, 0])  # [stereo_drop, stereo_records]
    examples = defaultdict(list)
    for r in rows:
        dep = r["inchikey_deposited"].strip().upper()
        calc = calc_key(r["smiles"], r["inchi"])
        if not dep or not calc or "-" not in dep or "-" not in calc:
            continue
        d2 = dep.split("-")[1]
        c2 = calc.split("-")[1]
        if d2 == c2:
            continue
        if d2 == NO_STEREO and c2 != NO_STEREO:
            cat = "stereo_dropped_in_deposited_inchikey"
        elif d2 != NO_STEREO and c2 == NO_STEREO:
            cat = "stereo_dropped_in_deposited_smiles"
        else:
            cat = "stereo_value_conflict"
        cats[cat] += 1
        if len(examples[cat]) < 5:
            examples[cat].append({"record_id": r["record_id"], "name": r["compound_name"][:100],
                                  "deposited": dep, "computed": calc})
        if r["source"] == "MassBank" and d2 != NO_STEREO:
            pref = r["record_id"].split("-")[1] if "-" in r["record_id"] else "UNKNOWN"
            stereo_by_prefix[pref][1] += 1
            if c2 == NO_STEREO:
                stereo_by_prefix[pref][0] += 1
    out = {
        "categories": dict(cats),
        "examples": dict(examples),
        "stereo_drop_rate_by_massbank_prefix": {
            k: {"dropped": v[0], "stereo_bearing_smiles": v[1], "rate": round(v[0] / v[1], 6)}
            for k, v in sorted(stereo_by_prefix.items(), key=lambda x: -x[1][0])[:25]
        },
    }
    (ROOT / "results" / "stage0_stereo_breakdown.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out["categories"], indent=2))
    print("TOP DROP RATES", json.dumps(dict(list(out["stereo_drop_rate_by_massbank_prefix"].items())[:10]), indent=2))
    for k, v in examples.items():
        print("EXAMPLE", k, v[0])


if __name__ == "__main__":
    main()
