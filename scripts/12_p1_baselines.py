#!/usr/bin/env python3
"""P1 deep enhancement: quantitative comparison against incumbent validation baselines.

Baselines reconstructed from documented real-world rules (no invented tools):
  B1  MassBank validator identity rule (GitHub issue #63, maintainer statement):
      checks molecular sum formula + InChIKey format, NOT InChI/SMILES identity.
  B2  Connectivity-layer-only key comparison (two-layer structural key framework,
      Metabolites 2026, 16(7):435): first-14-character InChIKey block.
  B3  PubChem name->structure standardization / remediation coverage
      (matchms/Librarian-style PubChem lookup), on authority-resolvable records.
  B4  Format-level reporting check on published MetaboLights MAF annotation tables
      vs traceaudit minimal reporting fields.
"""
import csv
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from importlib.machinery import SourceFileLoader

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
ta = SourceFileLoader("ta", str(ROOT / "traceaudit" / "core.py")).load_module()
RDLogger.DisableLog("rdApp.*")

NORM = ROOT / "data" / "processed" / "normalized_annotations.csv"
AUTH = ROOT / "data" / "processed" / "pubchem_name_lookup.csv"
RES = ROOT / "results"
MAF_DIR = ROOT / "data" / "raw" / "metabolights"


def prop(k, n):
    return {"count": k, "total": n, "rate": round(k / n, 6) if n else None,
            "ci95_wilson": ta.wilson_ci(k, n)}


def norm_formula(s):
    return re.sub(r"\s+", "", s or "")


def formula_from_smiles(s):
    mol = Chem.MolFromSmiles(s.strip()) if s and s.strip() else None
    return rdMolDescriptors.CalcMolFormula(mol) if mol is not None else ""


def formula_from_inchi(s):
    if not s or not s.strip().upper().startswith("INCHI="):
        return ""
    mol = Chem.MolFromInchi(s.strip())
    return rdMolDescriptors.CalcMolFormula(mol) if mol is not None else ""


def main():
    rows = list(csv.DictReader(NORM.open(encoding="utf-8")))
    massbank = [r for r in rows if r["source"] == "MassBank"]
    print("MassBank rows", len(massbank), flush=True)

    # Compute discrepancy category with traceaudit rules
    audited = [ta.audit_record(r) for r in massbank]
    conflict = [a for a in audited if a["discrepancy"] != "consistent"]
    main_cls = [a for a in audited if a["discrepancy"] == "stereo_lost_in_deposited_smiles"]
    print("conflicts", len(conflict), "main_class", len(main_cls), flush=True)

    # B1: MassBank validator rule (formula match + valid InChIKey format)
    b1 = {}
    for r, a in zip(massbank, audited):
        f = norm_formula(r["formula"])
        fs = norm_formula(formula_from_smiles(r["smiles"]))
        fi = norm_formula(formula_from_inchi(r["inchi"]))
        formula_ok = bool(f) and (f == fs or f == fi)
        b1[a["record_id"]] = bool(ta.INCHIKEY_RE.match(a["inchikey_deposited"])) and formula_ok

    b1_on_all = prop(sum(b1[a["record_id"]] for a in audited), len(audited))
    b1_on_conflict = prop(sum(b1[a["record_id"]] for a in conflict), len(conflict))
    b1_on_main = prop(sum(b1[a["record_id"]] for a in main_cls), len(main_cls))
    print("B1 pass all", b1_on_all["rate"], "on conflicts", b1_on_conflict["rate"],
          "on main", b1_on_main["rate"], flush=True)

    # B2: connectivity-layer-only agreement (first 14 chars)
    b2_on_conflict = sum(1 for a in conflict if a["inchikey_deposited"].split("-")[0] ==
                         a["inchikey_from_smiles"].split("-")[0])
    b2_on_main = sum(1 for a in main_cls if a["inchikey_deposited"].split("-")[0] ==
                     a["inchikey_from_smiles"].split("-")[0])
    print("B2 layer1 match conflicts", b2_on_conflict, "/", len(conflict), flush=True)

    # B3: PubChem remediation coverage on authority-resolvable records
    pub = json.loads((RES / "stage1_pubchem_validation.json").read_text(encoding="utf-8"))
    st = pub["strata"]["stereo_loss_in_smiles"]
    n_det = st["pubchem_agrees_with_deposited"]["total"]
    dep_ok = st["pubchem_agrees_with_deposited"]["count"]
    smi_ok = st["pubchem_agrees_with_smiles_computed"]["count"]
    both_bad = n_det - dep_ok - smi_ok
    b3 = {
        "n_authority_resolvable_main_class_records": n_det,
        "deposited_key_matches_pubchem_no_remediation_needed": prop(dep_ok, n_det),
        "smiles_key_matches_pubchem_remediation_by_smiles_recompute": prop(smi_ok, n_det),
        "both_disagree_unresolved_by_name_lookup": prop(both_bad, n_det),
        "note": "Deposited-key match means the SMILES is the defective field; recomputing InChIKey from SMILES would corrupt the correct stereo key.",
    }

    # B4: published MAF format-level check vs traceaudit minimal reporting
    maf_files = sorted(MAF_DIR.glob("*.tsv"))
    maf_rows, format_ok = [], 0
    for p in maf_files:
        with p.open(encoding="utf-8", errors="replace", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            cols = set(reader.fieldnames or [])
            # MAF v2 required core columns
            required = {"metabolite_identification", "chemical_formula", "smiles", "inchi",
                        "database_identifier", "uri", "reliability"}
            for raw in reader:
                format_ok += int(required.issubset(cols))
    maf_recs = []
    for p in maf_files:
        maf_recs.extend(ta.parse_maf(p))
    maf_audits = [ta.audit_record(r) for r in maf_recs]
    b4 = {
        "n_maf_rows": len(maf_recs),
        "format_level_required_columns_present": prop(format_ok, len(maf_recs)),
        "valid_inchikey": prop(sum(1 for a in maf_audits if a["flags"]["valid_inchikey"]), len(maf_audits)),
        "parseable_structure_id": prop(sum(1 for a in maf_audits if a["flags"]["structure_id_parseable"]), len(maf_audits)),
        "explicit_confidence": prop(sum(1 for a in maf_audits if a["flags"]["evidence_or_confidence"]), len(maf_audits)),
        "minimal_reporting_fields": prop(sum(1 for a in maf_audits if a["flags"]["minimal_reporting_fields"]), len(maf_audits)),
        "mean_traceaudit_score": round(sum(a["score"] for a in maf_audits) / len(maf_audits), 3),
    }

    # E: overlap of MAF names with existing PubChem lookup map (lower bound)
    auth_map = {}
    with AUTH.open(encoding="utf-8", errors="replace", newline="") as f:
        for row in csv.DictReader(f):
            k = row.get("clean_name")
            v = row.get("pubchem_inchikey")
            if k and v:
                auth_map[k.strip()] = v.strip()
    resolved_maf = sum(1 for r in maf_recs
                       if auth_map.get(ta.clean_name(r["compound_name"])) not in (None, "", "UNRESOLVED")
                       and not str(auth_map.get(ta.clean_name(r["compound_name"]))).startswith("AMBIGUOUS:"))
    b4["maf_rows_with_name_in_existing_pubchem_map"] = prop(resolved_maf, len(maf_recs))
    b4["pubchem_map_lookup_note"] = "Lower bound: lookup map was built from MassBank names only."

    out = {
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "hypothesis": "H2: traceaudit detects stereo/metadata defects missed by incumbent format/formula-level checks",
        "baselines": {
            "B1_massbank_formula_only_validator": {
                "source": "MassBank-data issue #63 (2019), maintainer: only molecular sum formula compared; InChI/SMILES identity not checked",
                "pass_all_massbank": b1_on_all,
                "pass_conflict_records": b1_on_conflict,
                "pass_main_class_smiles_stereo_loss": b1_on_main,
                "traceaudit_flags_main_class": prop(len(main_cls), len(main_cls)),
            },
            "B2_connectivity_layer_only": {
                "source": "Metabolites 2026, 16(7):435 two-layer structural key framework (stereo key / connectivity key)",
                "layer1_agreement_on_conflicts": prop(b2_on_conflict, len(conflict)),
                "layer1_agreement_on_main_class": prop(b2_on_main, len(main_cls)),
                "interpretation": "Connectivity-level key validation is blind to the stereo-layer defect by construction; it is a complementary organization layer, not an audit.",
            },
            "B3_pubchem_name_lookup_remediation": b3,
            "B4_maf_format_vs_traceability": b4,
        },
    }
    (RES / "stage3_p1_baselines.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out["baselines"]["B1_massbank_formula_only_validator"], indent=2, ensure_ascii=False))
    print(json.dumps(out["baselines"]["B4_maf_format_vs_traceability"], indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
