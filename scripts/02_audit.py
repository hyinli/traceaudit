#!/usr/bin/env python3
"""Audit traceability of public HRMS annotation records.

All metrics are computed strictly from deposited fields; no external lookup.
Outputs normalized records (CSV) and metrics with 95% Wilson CI (JSON).
"""
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"

INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
ADDUCT_RE = re.compile(r"(\[[^\]]*\][+-]?\d*|\bM\s*[+-]\s*H\b|\b[Mm]\s*\+\s*\d?H\b)", re.I)
NAME_NOISE_RE = re.compile(r"[\[\](){}';,/\\]|\s+")


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def norm_name(s: str) -> str:
    s = ADDUCT_RE.sub("", s or "")
    return NAME_NOISE_RE.sub(" ", s).strip().lower()


def calc_inchikey(smiles: str = "", inchi: str = "") -> str | None:
    mol = None
    if smiles and smiles.strip().upper() not in ("N/A", "NA", "NONE", ""):
        mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None and inchi and inchi.strip().upper() not in ("N/A", "NA", "NONE", ""):
        mol = Chem.MolFromInchi(inchi.strip())
    if mol is None:
        return None
    return Chem.MolToInchiKey(mol)


def parse_massbank(path: Path) -> list[dict]:
    out = []
    text = path.read_text(encoding="utf-8", errors="replace")
    for block in re.split(r"(?=\nACCESSION: )", "\n" + text):
        if "ACCESSION:" not in block:
            continue
        fields = defaultdict(list)
        for line in block.splitlines():
            if ":" in line:
                k, v = line.split(":", 1)
                fields[k.strip()].append(v.strip())
        acc = fields["ACCESSION"][0] if fields["ACCESSION"] else ""
        names = fields.get("CH$NAME", [])
        smiles = fields.get("CH$SMILES", [""])[0]
        inchi = fields.get("CH$IUPAC", [""])[0]
        links = fields.get("CH$LINK", [])
        inchikey = ""
        for lk in links:
            if lk.upper().startswith("INCHIKEY "):
                inchikey = lk.split(None, 1)[1].strip()
        comments = fields.get("COMMENT", [])
        conf = ""
        for c in comments:
            m = re.search(r"CONFIDENCE\s+(.+)", c, re.I)
            if m:
                conf = m.group(1).strip()
        out.append({
            "source": "MassBank",
            "record_id": acc,
            "compound_name": "; ".join(names),
            "smiles": smiles,
            "inchi": inchi,
            "inchikey_deposited": inchikey,
            "confidence_raw": conf,
            "formula": fields.get("CH$FORMULA", [""])[0],
            "exact_mass": fields.get("CH$EXACT_MASS", [""])[0],
            "adduct": "",
            "license": fields.get("LICENSE", [""])[0],
            "original_name": "",
            "preferred_name": "",
            "has_ms2_peaks": any(l.startswith("PK$PEAK") for l in block.splitlines()),
            "has_spectral_match_field": any("MATCH" in l.upper() for l in fields),
        })
    return out


def parse_gnps2(path: Path) -> list[dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    out = []
    for item in data:
        md = item.get("metadata", {})
        if not md:
            # slim metadata format (flat)
            md = {k.upper(): v for k, v in item.items()}
        out.append({
            "source": "GNPS2:" + str(item.get("library", md.get("ORGANISM", ""))),
            "record_id": str(md.get("SPECTRUMID", item.get("spectrum_id", ""))),
            "compound_name": str(md.get("COMPOUND_NAME", item.get("compound_name", "")) or ""),
            "smiles": str(md.get("SMILES", item.get("smiles", "")) or ""),
            "inchi": str(md.get("INCHI", item.get("inchi", "")) or ""),
            "inchikey_deposited": str(
                md.get("CHEMONT_INPUT_INCHIKEY", "")
                or md.get("NPCLASSIFIER_INPUT_INCHIKEY", "")
                or md.get("INCHIKEY", "")
                or item.get("inchikey", "")
                or ""
            ),
            "confidence_raw": str(md.get("LIBRARYQUALITY", md.get("LIBRARY_CLASS", "")) or ""),
            "formula": str(md.get("FORMULA", item.get("formula", "")) or ""),
            "exact_mass": str(md.get("EXACTMASS", item.get("exact_mass", "")) or ""),
            "adduct": str(md.get("ADDUCT", item.get("adduct", "")) or ""),
            "license": "",
            "original_name": str(md.get("ORIGINAL_COMPOUND_NAME", "") or ""),
            "preferred_name": str(md.get("PREFERRED_NAME", "") or ""),
            "has_ms2_peaks": bool(item.get("peaks") or item.get("peaks_json")),
            "has_spectral_match_field": any("MATCH" in k.upper() for k in md),
        })
    return out


def evaluate(records: list[dict], label: str) -> dict:
    n = len(records)
    c = lambda k: {"count": k, "total": n, "rate": round(k / n, 6) if n else None,
                   "ci95_wilson": [round(x, 6) for x in wilson_ci(k, n)]}

    r_name = sum(bool(r["compound_name"].strip()) for r in records)
    r_id = sum(bool(r["smiles"].strip() or r["inchi"].strip() or INCHIKEY_RE.match(r["inchikey_deposited"])) for r in records)
    r_valid_inchikey = sum(bool(INCHIKEY_RE.match(r["inchikey_deposited"])) for r in records)
    r_mismatch = r_missing_calc = r_compared = 0
    for r in records:
        calc = calc_inchikey(r["smiles"], r["inchi"])
        dep = r["inchikey_deposited"].strip()
        if calc:
            r_missing_calc += 0
            if dep:
                r_compared += 1
                if calc.upper() != dep.upper():
                    r_mismatch += 1
        elif not dep:
            r_missing_calc += 1

    r_adduct = sum(bool(ADDUCT_RE.search(r["compound_name"])) for r in records)
    r_conf = sum(bool(r["confidence_raw"].strip()) for r in records)
    r_mass = sum(bool(r["exact_mass"].strip()) for r in records)
    r_formula = sum(bool(r["formula"].strip()) for r in records)

    # internal name<->structure consistency (on records with both fields)
    name_to_keys = defaultdict(set)
    key_to_names = defaultdict(set)
    for r in records:
        nm = norm_name(r["compound_name"])
        key = calc_inchikey(r["smiles"], r["inchi"]) or r["inchikey_deposited"].strip().upper()
        if nm and INCHIKEY_RE.match(key):
            name_to_keys[nm].add(key)
            key_to_names[key].add(nm)
    n_mapped = sum(len(v) for v in name_to_keys.values())
    n_name_ambig = sum(len(v) for v in name_to_keys.values() if len(v) > 1)
    n_key_ambig = sum(len(v) for v in key_to_names.values() if len(v) > 1)

    return {
        "label": label,
        "n_records": n,
        "name_present": c(r_name),
        "structure_id_present": c(r_id),
        "valid_inchikey_present": c(r_valid_inchikey),
        "smiles_or_inchikey_mismatch": {"compared": r_compared, **c(r_mismatch)},
        "adduct_contaminated_name": c(r_adduct),
        "confidence_field_present": c(r_conf),
        "exact_mass_present": c(r_mass),
        "formula_present": c(r_formula),
        "name_to_multiple_inchikey": {"name_pairs": n_mapped, **c(n_name_ambig)},
        "inchikey_to_multiple_names": {"key_pairs": len(key_to_names), **c(n_key_ambig)},
    }


def main() -> None:
    PROC.mkdir(exist_ok=True)
    RES.mkdir(exist_ok=True)
    all_records = []
    for p in sorted(RAW.glob("massbank_extracted/**/*.txt")):
        all_records.extend(parse_massbank(p))
    for p in sorted(RAW.glob("gnps2_*.json")):
        all_records.extend(parse_gnps2(p))
    if not all_records:
        raise SystemExit("No parsed records; run 01_download_sources.py first")

    cols = ["source", "record_id", "compound_name", "smiles", "inchi",
            "inchikey_deposited", "confidence_raw", "formula", "exact_mass",
            "adduct", "license", "original_name", "preferred_name",
            "has_ms2_peaks", "has_spectral_match_field"]
    with (PROC / "normalized_annotations.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows({k: r.get(k, "") for k in cols} for r in all_records)

    by_source = defaultdict(list)
    for r in all_records:
        by_source[r["source"].split(":")[0]].append(r)
    metrics = {
        "overall": evaluate(all_records, "ALL"),
        "by_source": {k: evaluate(v, k) for k, v in by_source.items()},
        "by_gnps_library": {
            lib: evaluate([r for r in all_records if r["source"] == "GNPS2:" + lib], lib)
            for lib in sorted({r["source"].split(":", 1)[1] for r in all_records
                               if r["source"].startswith("GNPS2:")})
        },
    }
    (RES / "stage0_metrics.json").write_text(json.dumps(metrics, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(metrics["overall"], indent=2, ensure_ascii=False))
    for k, v in metrics["by_source"].items():
        print(k, "n=", v["n_records"], "id=", v["structure_id_present"]["rate"],
              "conf=", v["confidence_field_present"]["rate"],
              "adduct=", v["adduct_contaminated_name"]["rate"],
              "mismatch=", v["smiles_or_inchikey_mismatch"]["rate"])


if __name__ == "__main__":
    main()
