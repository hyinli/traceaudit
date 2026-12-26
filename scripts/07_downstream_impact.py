#!/usr/bin/env python3
"""Quantify downstream stereo-collision risk in cross-library annotation propagation.

Scenario: a common workflow deduplicates / indexes reference annotations by the
SMILES-derived InChIKey (connectivity level) rather than the deposited stereochemical
InChIKey. When stored SMILES have lost stereochemistry, distinct stereoisomers collapse
into one connectivity bucket.

Metrics (all with 95% Wilson CI where a proportion):
- connectivity_bucket_collision_rate: fraction of layer-1 (connectivity) InChIKeys that
  correspond to >=2 distinct full (stereo-specific) deposited InChIKeys.
- record_collision_exposure: fraction of records falling in such collision buckets.
- expected_top1_stereo_error: under random tie-breaking among the k distinct full keys
  in a record's connectivity bucket, expected 1 - 1/k; reported as mean over records.
  This is a transparent baseline assumption, not a claim about any specific tool.
- name_level_stereo_ambiguity: fraction of normalized compound names associated with
  >=2 distinct full deposited InChIKeys.

All inputs come from real MassBank + GNPS2 records; no synthetic spectra.
"""
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "data" / "processed" / "normalized_annotations.csv"
KEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
ADDUCT_RE = re.compile(r"(\[[^\]]*\][+-]?\d*|\bM\s*[+-]\s*H\b|\b[Mm]\s*\+\s*\d?H\b)", re.I)
NOISE = re.compile(r"[\[\](){}';,/\\]|\s+")


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, c - h), 6), round(min(1.0, c + h), 6)]


def calc_key(smiles, inchi):
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if mol is None and inchi.strip():
        mol = Chem.MolFromInchi(inchi.strip())
    return Chem.MolToInchiKey(mol) if mol else None


def norm_name(s):
    return NOISE.sub(" ", ADDUCT_RE.sub("", s or "")).strip().lower()


def main():
    rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
    eligible = []
    for r in rows:
        dep = r["inchikey_deposited"].strip().upper()
        calc = calc_key(r["smiles"], r["inchi"])
        if not (KEY_RE.match(dep) and calc and KEY_RE.match(calc)):
            continue
        if dep.split("-")[0] != calc.split("-")[0]:
            continue
        eligible.append((r, dep, calc))

    # Buckets keyed by layer-1 (connectivity) of the deposited stereo key
    buckets = defaultdict(set)
    bucket_records = defaultdict(list)
    for r, dep, calc in eligible:
        l1 = dep.split("-")[0]
        buckets[l1].add(dep)
        bucket_records[l1].append((r, dep, calc))

    n_buckets = len(buckets)
    collided = {k: v for k, v in buckets.items() if len(v) >= 2}
    rec_in_collided = [x for k in collided for x in bucket_records[k]]
    k_values = [len(collided[x[1].split("-")[0]]) for x in rec_in_collided]
    expected_err = sum(1 - 1 / k for k in k_values) / len(k_values) if k_values else None

    # Only records with stereo-bearing deposited key can be mis-annotated at stereo level
    stereo_recs = [(r, dep, calc) for r, dep, calc in rec_in_collided if dep.split("-")[1] != "UHFFFAOYSA"]
    stereo_k = [len(collided[dep.split("-")[0]]) for _, dep, _ in stereo_recs]
    expected_err_stereo = sum(1 - 1 / k for k in stereo_k) / len(stereo_k) if stereo_k else None

    # Name-level stereo ambiguity
    name_keys = defaultdict(set)
    for r, dep, calc in eligible:
        nm = norm_name(r["compound_name"])
        if nm:
            name_keys[nm].add(dep)
    n_names = len(name_keys)
    name_multi = sum(1 for v in name_keys.values() if len(v) >= 2)

    # Direct exposure: deposited stereo key vs SMILES-derived key disagreement
    n_disagree = sum(1 for _, dep, calc in eligible if dep != calc)
    disagree_stereo_loss = sum(1 for _, dep, calc in eligible
                               if dep != calc and dep.split("-")[1] != "UHFFFAOYSA" and calc.split("-")[1] == "UHFFFAOYSA")

    def prop(k, n):
        return {"count": k, "total": n, "rate": round(k / n, 6) if n else None, "ci95_wilson": wilson_ci(k, n)}

    out = {
        "n_records_eligible": len(eligible),
        "n_connectivity_buckets": n_buckets,
        "connectivity_bucket_collision": prop(len(collided), n_buckets),
        "record_collision_exposure": prop(len(rec_in_collided), len(eligible)),
        "stereo_bearing_record_collision_exposure": prop(len(stereo_recs), len(eligible)),
        "expected_top1_stereo_error_all_collided_records": round(expected_err, 6) if expected_err is not None else None,
        "expected_top1_stereo_error_stereo_bearing_records": round(expected_err_stereo, 6) if expected_err_stereo is not None else None,
        "name_level_stereo_ambiguity": prop(name_multi, n_names),
        "deposited_vs_smiles_key_disagreement": prop(n_disagree, len(eligible)),
        "dominant_stereo_loss_in_smiles": prop(disagree_stereo_loss, len(eligible)),
        "assumptions": [
            "Connectivity bucket = first 14 characters (layer 1) of deposited InChIKey.",
            "Expected top-1 error assumes random tie-breaking among the k distinct full InChIKeys in the bucket; "
            "it is a baseline risk indicator, not an empirical error rate of any named annotation tool.",
            "Eligible records require parseable SMILES/InChI and a valid deposited InChIKey with matching layer 1.",
        ],
        "top_collision_examples": [
            {"layer1": k, "n_distinct_full_keys": len(v),
             "full_keys": sorted(v)[:5],
             "example_names": sorted({r["compound_name"][:60] for r, _, _ in bucket_records[k]})[:5]}
            for k, v in sorted(collided.items(), key=lambda x: -len(x[1]))[:10]
        ],
    }
    (ROOT / "results" / "stage1_downstream_impact.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k not in ("top_collision_examples", "assumptions")}, indent=2))


if __name__ == "__main__":
    main()
