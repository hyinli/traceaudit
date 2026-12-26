#!/usr/bin/env python3
"""Deterministic core rules for HRMS annotation traceability auditing.

Design principles:
- All rules are declared and fixed before evaluation; no external lookup is required for
  the base audit (an optional authoritative name->InChIKey map can be supplied).
- Every record yields explicit boolean flags, a discrepancy category, a minimal-reporting
  field checklist, and a 0-100 traceability score with a fixed weight scheme.
"""
import csv
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
ADDUCT_RE = re.compile(r"(\[[^\]]*\][+-]?\d*|\bM\s*[+-]\s*H\b|\b[Mm]\s*\+\s*\d?H\b)", re.I)
NAME_NOISE_RE = re.compile(r"[\[\](){}';,/\\]|\s+")
NO_STEREO_LAYER2 = "UHFFFAOYSA"
CONFIDENCE_RE = re.compile(r"CONFIDENCE|LIBRARYQUALITY|LIBRARY_CLASS|RELIABILITY|IDENTIFICATION_LEVEL|MSI_LEVEL", re.I)

# Fixed scoring weights (sum = 100)
WEIGHTS = {
    "structure_id_parseable": 20,
    "valid_inchikey": 20,
    "inchikey_smiles_consistent": 30,
    "clean_name": 10,
    "evidence_or_confidence": 10,
    "minimal_reporting_fields": 10,
}

MINIMAL_FIELDS = [
    "compound_name", "smiles_or_inchi", "inchikey_deposited", "formula",
    "exact_mass", "confidence_or_evidence", "ms2_or_retention_evidence", "adduct",
]


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list:
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, c - h), 6), round(min(1.0, c + h), 6)]


def clean_name(s: str) -> str:
    s = (s or "").split(";")[0].strip()
    s = ADDUCT_RE.sub("", s)
    s = re.sub(r"\s*\([^)]*\)\s*", " ", s)
    s = re.sub(r"[\"'`]", "", s)
    return re.sub(r"\s+", " ", s).strip()


def norm_name(s: str) -> str:
    return NAME_NOISE_RE.sub(" ", ADDUCT_RE.sub("", s or "")).strip().lower()


def calc_inchikey(smiles: str = "", inchi: str = "") -> str | None:
    mol = None
    if smiles and smiles.strip().upper() not in ("N/A", "NA", "NONE", ""):
        mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None and inchi and inchi.strip().upper() not in ("N/A", "NA", "NONE", ""):
        mol = Chem.MolFromInchi(inchi.strip())
    return Chem.MolToInchiKey(mol) if mol is not None else None


def classify_discrepancy(dep: str, calc: str | None) -> str:
    dep = (dep or "").strip().upper()
    calc = (calc or "").strip().upper()
    if not calc:
        return "structure_not_parseable"
    if not INCHIKEY_RE.match(dep):
        return "inchikey_missing_or_invalid"
    if dep == calc:
        return "consistent"
    if dep.split("-")[0] != calc.split("-")[0]:
        return "layer1_connectivity_or_formula_conflict"
    d2, c2 = dep.split("-")[1], calc.split("-")[1]
    if d2 == NO_STEREO_LAYER2 and c2 != NO_STEREO_LAYER2:
        return "stereo_lost_in_deposited_inchikey"
    if d2 != NO_STEREO_LAYER2 and c2 == NO_STEREO_LAYER2:
        return "stereo_lost_in_deposited_smiles"
    return "stereo_value_conflict"


EVIDENCE_SOURCES = ("confidence_raw", "reliability", "identification_confidence",
                    "MSI_level", "confidence_level")


def minimal_reporting(r: dict, field_check: dict) -> dict:
    """Return the eight minimal reporting fields (string value or null).

    Field names are fixed by the project's minimal-reporting specification and
    are the single source of truth for the JSON Schema and mzTab-M mapping.
    """
    nm = clean_name(str(r.get("compound_name") or ""))
    conf = next((str(r.get(k)).strip() for k in EVIDENCE_SOURCES
                 if str(r.get(k) or "").strip()), "")
    ev = []
    if r.get("has_ms2_peaks"):
        ev.append("ms2_peaks")
    if r.get("has_spectral_match_field"):
        ev.append("spectral_match")
    if r.get("has_retention_time") or str(r.get("retention_time") or "").strip():
        ev.append("retention_time")
    struct = (str(r.get("smiles") or "").strip()
              or str(r.get("inchi") or "").strip())
    def s(field: str, raw: str) -> str | None:
        v = str(r.get(raw) or "").strip()
        return (v or None) if field_check.get(field) else None
    return {
        "compound_name": (nm or None) if field_check.get("compound_name") else None,
        "smiles_or_inchi": (struct or None) if field_check.get("smiles_or_inchi") else None,
        "inchikey_deposited": s("inchikey_deposited", "inchikey_deposited"),
        "formula": s("formula", "formula"),
        "exact_mass": s("exact_mass", "exact_mass"),
        "confidence_or_evidence": (conf or None) if field_check.get("confidence_or_evidence") else None,
        "ms2_or_retention_evidence": ("|".join(ev) or None) if field_check.get("ms2_or_retention_evidence") else None,
        "adduct": s("adduct", "adduct"),
    }


def audit_record(r: dict, authority_map: dict | None = None) -> dict:
    """Return per-record audit flags and traceability score.

    Expected input keys (missing keys treated as empty):
      source, record_id, compound_name, smiles, inchi, inchikey_deposited,
      confidence_raw, formula, exact_mass, adduct, has_ms2_peaks,
      has_spectral_match_field, has_retention_time
    """
    nm = str(r.get("compound_name") or "")
    smiles = str(r.get("smiles") or "")
    inchi = str(r.get("inchi") or "")
    dep = str(r.get("inchikey_deposited") or "").strip().upper()
    calc = calc_inchikey(smiles, inchi)
    discrepancy = classify_discrepancy(dep, calc)

    f = {
        "name_present": bool(nm.strip()),
        "structure_id_present": bool(smiles.strip() or inchi.strip() or INCHIKEY_RE.match(dep)),
        "structure_id_parseable": bool(calc),
        "valid_inchikey": bool(INCHIKEY_RE.match(dep)),
        "inchikey_smiles_consistent": discrepancy == "consistent",
        "clean_name": bool(nm.strip()) and not bool(ADDUCT_RE.search(nm)),
        "adduct_contaminated_name": bool(ADDUCT_RE.search(nm)),
        "evidence_or_confidence": any(
            bool(str(r.get(k) or "").strip())
            for k in ("confidence_raw", "reliability", "identification_confidence", "MSI_level", "confidence_level")
        ),
        "ms2_or_retention_evidence": bool(r.get("has_ms2_peaks") or r.get("has_spectral_match_field")
                                          or r.get("has_retention_time") or str(r.get("retention_time") or "").strip()),
    }
    field_check = {
        "compound_name": f["name_present"],
        "smiles_or_inchi": bool(smiles.strip() or inchi.strip()),
        "inchikey_deposited": f["valid_inchikey"],
        "formula": bool(str(r.get("formula") or "").strip()),
        "exact_mass": bool(str(r.get("exact_mass") or "").strip()),
        "confidence_or_evidence": f["evidence_or_confidence"],
        "ms2_or_retention_evidence": f["ms2_or_retention_evidence"],
        "adduct": bool(str(r.get("adduct") or "").strip()),
    }
    f["minimal_reporting_fields"] = sum(field_check.values()) >= 6
    score = sum(w for k, w in WEIGHTS.items() if f[k])
    f["authority_match"] = "not_checked"
    if authority_map is not None:
        key = clean_name(nm)
        ref = authority_map.get(key)
        if ref is None or ref == "UNRESOLVED" or str(ref).startswith("AMBIGUOUS:"):
            f["authority_match"] = "indeterminate"
        else:
            if ref == dep:
                f["authority_match"] = "deposited_inchikey"
            elif ref == calc:
                f["authority_match"] = "smiles_computed_inchikey"
            else:
                f["authority_match"] = "both_disagree"
    return {
        "source": str(r.get("source") or ""),
        "record_id": str(r.get("record_id") or ""),
        "compound_name": nm,
        "inchikey_deposited": dep,
        "inchikey_from_smiles": calc or "",
        "discrepancy": discrepancy,
        "score": score,
        "flags": f,
        "field_check": field_check,
        "minimal_reporting": minimal_reporting(r, field_check),
    }


def summarize(audits: list[dict], label: str = "ALL") -> dict:
    n = len(audits)
    c = lambda k: {"count": k, "total": n, "rate": round(k / n, 6) if n else None,
                   "ci95_wilson": wilson_ci(k, n)}
    out = {"label": label, "n_records": n}
    for flag in list(WEIGHTS) + ["adduct_contaminated_name", "name_present"]:
        out[flag] = c(sum(1 for a in audits if a["flags"].get(flag)))
    out["discrepancy_counts"] = dict(Counter(a["discrepancy"] for a in audits))
    out["minimal_fields_completeness"] = c(sum(1 for a in audits if a["flags"]["minimal_reporting_fields"]))
    scores = [a["score"] for a in audits]
    out["score"] = {
        "mean": round(sum(scores) / n, 3) if n else None,
        "median": sorted(scores)[n // 2] if n else None,
        "min": min(scores) if n else None,
        "max": max(scores) if n else None,
        "pct_below_70": c(sum(1 for s in scores if s < 70)),
    }
    out["authority_match_counts"] = dict(Counter(a["flags"]["authority_match"] for a in audits))
    return out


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
        inchikey = ""
        for lk in fields.get("CH$LINK", []):
            if lk.upper().startswith("INCHIKEY "):
                inchikey = lk.split(None, 1)[1].strip()
        conf = ""
        for cm in fields.get("COMMENT", []):
            m = re.search(r"CONFIDENCE\s+(.+)", cm, re.I)
            if m:
                conf = m.group(1).strip()
        out.append({
            "source": "MassBank", "record_id": fields["ACCESSION"][0] if fields["ACCESSION"] else "",
            "compound_name": "; ".join(fields.get("CH$NAME", [])),
            "smiles": fields.get("CH$SMILES", [""])[0],
            "inchi": fields.get("CH$IUPAC", [""])[0],
            "inchikey_deposited": inchikey, "confidence_raw": conf,
            "formula": fields.get("CH$FORMULA", [""])[0],
            "exact_mass": fields.get("CH$EXACT_MASS", [""])[0],
            "adduct": "", "has_ms2_peaks": any(l.startswith("PK$PEAK") for l in block.splitlines()),
            "has_spectral_match_field": any("MATCH" in l.upper() for l in fields),
        })
    return out


def parse_gnps2(path: Path) -> list[dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    out = []
    for item in data:
        md = item.get("metadata", {}) or {k.upper(): v for k, v in item.items()}
        out.append({
            "source": "GNPS2:" + str(item.get("library", md.get("ORGANISM", ""))),
            "record_id": str(md.get("SPECTRUMID", item.get("spectrum_id", ""))),
            "compound_name": str(md.get("COMPOUND_NAME", item.get("compound_name", "")) or ""),
            "smiles": str(md.get("SMILES", item.get("smiles", "")) or ""),
            "inchi": str(md.get("INCHI", item.get("inchi", "")) or ""),
            "inchikey_deposited": str(md.get("CHEMONT_INPUT_INCHIKEY", "") or md.get("INCHIKEY", "") or item.get("inchikey", "") or ""),
            "confidence_raw": str(md.get("LIBRARYQUALITY", md.get("LIBRARY_CLASS", "")) or ""),
            "formula": str(md.get("FORMULA", item.get("formula", "")) or ""),
            "exact_mass": str(md.get("EXACTMASS", item.get("exact_mass", "")) or ""),
            "adduct": str(md.get("ADDUCT", item.get("adduct", "")) or ""),
            "has_ms2_peaks": bool(item.get("peaks") or item.get("peaks_json")),
            "has_spectral_match_field": any("MATCH" in k.upper() for k in md),
        })
    return out


def parse_maf(path: Path) -> list[dict]:
    """Parse MetaboLights metabolite assignment file (v2 MAF TSV)."""
    out = []
    with path.open(encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for i, row in enumerate(reader, 1):
            g = lambda *keys: next((str(row[k]).strip() for k in keys if k in row and row[k] is not None and str(row[k]).strip()), "")
            ident = g("metabolite_identification", "metabolite_identification_curated")
            # MAF stores one structure per row; multi-candidate rows are separated by ';'
            smiles = g("smiles")
            inchi = g("inchi")
            out.append({
                "source": "MetaboLights:" + path.name.split("__")[0],
                "record_id": f"{path.stem}#{i}",
                "compound_name": ident,
                "smiles": smiles.split(";")[0].strip() if smiles else "",
                "inchi": inchi.split(";")[0].strip() if inchi else "",
                "inchikey_deposited": g("database_identifier") if INCHIKEY_RE.match(g("database_identifier")) else "",
                "confidence_raw": g("reliability", "identification_confidence", "MSI_level"),
                "formula": g("chemical_formula"),
                "exact_mass": "",
                "adduct": g("modifications"),
                "has_retention_time": bool(g("retention_time")),
                "has_spectral_match_field": bool(g("fragmentation", "search_engine_score")),
                "uri": g("uri"),
            })
    return out


def parse_csv(path: Path) -> list[dict]:
    out = []
    with path.open(encoding="utf-8", errors="replace", newline="") as f:
        for i, row in enumerate(csv.DictReader(f), 1):
            out.append({
                "source": "CSV:" + path.name, "record_id": str(row.get("record_id") or i),
                "compound_name": str(row.get("compound_name") or ""),
                "smiles": str(row.get("smiles") or ""), "inchi": str(row.get("inchi") or ""),
                "inchikey_deposited": str(row.get("inchikey_deposited") or ""),
                "confidence_raw": str(row.get("confidence_raw") or ""),
                "formula": str(row.get("formula") or ""), "exact_mass": str(row.get("exact_mass") or ""),
                "adduct": str(row.get("adduct") or ""),
                "has_ms2_peaks": str(row.get("has_ms2_peaks") or "").lower() in ("1", "true", "yes"),
                "has_spectral_match_field": str(row.get("has_spectral_match_field") or "").lower() in ("1", "true", "yes"),
                "has_retention_time": str(row.get("has_retention_time") or "").lower() in ("1", "true", "yes"),
            })
    return out


def audit_records(records: list[dict], authority_map: dict | None = None) -> tuple[list[dict], dict]:
    audits = [audit_record(r, authority_map) for r in records]
    by_src = defaultdict(list)
    for a in audits:
        by_src[a["source"].split(":")[0]].append(a)
    summary = {
        "overall": summarize(audits, "ALL"),
        "by_source": {k: summarize(v, k) for k, v in sorted(by_src.items())},
        "weights": WEIGHTS,
    }
    return audits, summary
