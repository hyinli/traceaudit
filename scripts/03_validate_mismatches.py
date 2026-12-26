#!/usr/bin/env python3
"""Decompose SMILES/InChIKey mismatches and audit for parsing artifacts."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "data" / "processed" / "normalized_annotations.csv"
RES = ROOT / "results"


def calc_key(smiles: str, inchi: str):
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if mol is None and inchi.strip():
        mol = Chem.MolFromInchi(inchi.strip())
    return Chem.MolToInchiKey(mol) if mol else None


def main():
    rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
    types = Counter()
    by_prefix = defaultdict(lambda: [0, 0])
    by_source = defaultdict(lambda: [0, 0])
    samples = []
    for r in rows:
        dep = r["inchikey_deposited"].strip().upper()
        calc = calc_key(r["smiles"], r["inchi"])
        if not dep or not calc:
            continue
        src = r["source"].split(":")[0]
        by_source[src][1] += 1
        if src == "MassBank":
            pref = r["record_id"].split("-")[1] if "-" in r["record_id"] else "UNKNOWN"
            by_prefix[pref][1] += 1
        if calc == dep:
            continue
        by_source[src][0] += 1
        if src == "MassBank":
            by_prefix[pref][0] += 1
        # InChIKey layer 1 = skeleton connectivity+formula; layer 2 = stereochemistry/protonation/isotopes; layer 3 = version
        c1, c2, _ = calc.split("-")
        d1, d2, _ = dep.split("-")
        if c1 == d1:
            t = "layer1_same_stereo_or_protonation_diff"
        else:
            t = "layer1_diff_connectivity_or_formula"
        types[t] += 1
        if len(samples) < 30:
            samples.append({
                "record_id": r["record_id"], "source": src, "name": r["compound_name"][:120],
                "smiles": r["smiles"][:160], "deposited": dep, "computed": calc,
                "type": t, "formula": r["formula"], "license": r["license"],
            })
    out = {
        "mismatch_types": dict(types),
        "by_source": {k: {"mismatch": v[0], "compared": v[1], "rate": round(v[0] / v[1], 6)}
                      for k, v in by_source.items()},
        "by_massbank_prefix": {k: {"mismatch": v[0], "compared": v[1], "rate": round(v[0] / v[1], 6)}
                               for k, v in sorted(by_prefix.items(), key=lambda x: -x[1][0])[:25]},
        "samples": samples,
    }
    (RES / "stage0_mismatch_validation.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TYPES", json.dumps(out["mismatch_types"], indent=2))
    print("BY SOURCE", json.dumps(out["by_source"], indent=2))
    print("TOP PREFIXES", json.dumps(out["by_massbank_prefix"], indent=2))
    for s in samples[:12]:
        print(s["record_id"], s["type"], "|", s["name"][:60], "| dep", s["deposited"], "| calc", s["computed"])


if __name__ == "__main__":
    main()
