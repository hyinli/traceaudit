"""Compute pre-registered R_repro (cross-resource annotation reproducibility).

Definition (PROJECT_BRIEF.md §2.5): fraction of concordant annotations when the
same InChIKey/name appears in >=2 sources. Operationalization here avoids
circular matching by anchoring cross-resource pairs on the InChIKey connectivity
layer (first 14 characters) and then testing agreement of (a) the stereochemical
layer of the full InChIKey and (b) the normalized compound name.

Source S1 = MassBank GitHub main (144,947 records).
Source S2 = GNPS2 All_GNPS slim metadata, grouped by `library`.
  - Primary analysis: all GNPS2 libraries EXCEPT MASSBANK, MASSBANKEU, MONA
    (known direct imports from MassBank / MoNA, excluded to avoid dependence).
  - Separate control: MASSBANK / MASSBANKEU / MONA import-propagation analysis.
"""
import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import ijson
from rdkit import Chem, RDLogger

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

_spec = importlib.util.spec_from_file_location("audit02", Path(__file__).resolve().parent / "02_audit.py")
a02 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(a02)

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"
GNPS_ALL = RAW / "gnps2_all_spectra.json"
IMPORT_LIBS = {"MASSBANK", "MASSBANKEU", "MONA"}
IK_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")


def prop(k, n):
    if n == 0:
        return {"count": 0, "total": 0, "rate": None, "ci95_wilson": [None, None]}
    lo, hi = a02.wilson_ci(k, n)
    return {"count": k, "total": n, "rate": round(k / n, 6),
            "ci95_wilson": [round(lo, 6), round(hi, 6)]}


def key_of(s):
    s = (s or "").strip().upper()
    return s if IK_RE.match(s) else ""


def main():
    # ---------- S1: MassBank ----------
    mb_conn_names = defaultdict(set)
    mb_conn_keys = defaultdict(set)   # conn -> set of full stereo keys (first 25 chars)
    mb_defect_conns = set()  # conn with >=1 primary-defect record (SMILES stereo loss)
    mb_records = 0
    with (PROC / "normalized_annotations.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["source"] != "MassBank":
                continue
            mb_records += 1
            dep = key_of(r["inchikey_deposited"])
            calc = key_of(a02.calc_inchikey(r["smiles"], r["inchi"])) if (r["smiles"] or r["inchi"]) else ""
            key = dep or calc
            if not key:
                continue
            conn = key.split("-")[0]
            mb_conn_keys[conn].add(key[:25])
            nm = a02.norm_name(r["compound_name"])
            if nm:
                mb_conn_names[conn].add(nm)
            if dep and calc and dep[:14] == calc[:14] and dep != calc and dep[15:25] != "UHFFFAOYSA" and calc[15:25] == "UHFFFAOYSA":
                mb_defect_conns.add(conn)
    mb_conns = set(mb_conn_keys)
    print(f"S1 MassBank records={mb_records} unique_conn={len(mb_conns)} defect_conn={len(mb_defect_conns)}", flush=True)

    # ---------- S2: GNPS2 full slim metadata (streaming) ----------
    gnps_conn_keys = defaultdict(lambda: defaultdict(set))   # lib -> conn -> set(key[:14])
    gnps_conn_names = defaultdict(lambda: defaultdict(set))
    gnps_lib_records = defaultdict(int)
    gnps_lib_matched = defaultdict(int)
    defect_in_gnps = defaultdict(lambda: defaultdict(set))   # lib -> conn -> set(key[:14])
    n_total = 0
    with GNPS_ALL.open("rb") as f:
        for item in ijson.items(f, "item"):
            n_total += 1
            lib = str(item.get("library") or "UNKNOWN")
            gnps_lib_records[lib] += 1
            dep = key_of(item.get("inchikey"))
            if not dep:
                continue
            conn = dep.split("-")[0]
            if conn not in mb_conns:
                continue
            gnps_lib_matched[lib] += 1
            k25 = dep[:25]
            gnps_conn_keys[lib][conn].add(k25)
            nm = a02.norm_name(str(item.get("compound_name") or ""))
            if nm:
                gnps_conn_names[lib][conn].add(nm)
            if conn in mb_defect_conns:
                defect_in_gnps[lib][conn].add(k25)
    print(f"S2 GNPS2 records={n_total} libs={len(gnps_lib_records)} matched={sum(gnps_lib_matched.values())}", flush=True)

    def eval_map(label, kmap, nmap, conns, matched_spectra=0):
        n = len(conns)
        stereo_any = stereo_exact = name_any = full = 0
        for c in conns:
            a = mb_conn_keys[c]
            b = kmap.get(c, set())
            if not b:
                continue
            s_any = bool(a & b)
            s_exact = (a == b)
            na = mb_conn_names.get(c, set())
            nb = nmap.get(c, set())
            n_any = bool(na & nb) if (na and nb) else False
            stereo_any += int(s_any)
            stereo_exact += int(s_exact)
            name_any += int(n_any)
            full += int(s_any and n_any)
        return {
            "library": label,
            "is_import_library": label in IMPORT_LIBS,
            "n_shared_connectivity_keys": n,
            "n_gnps2_matched_spectra": matched_spectra,
            "R_repro_stereo": prop(stereo_any, n),
            "R_repro_stereo_exact_set": prop(stereo_exact, n),
            "R_repro_name": prop(name_any, n),
            "R_repro_full": prop(full, n),
        }

    def eval_lib(lib):
        conns = set(gnps_conn_keys[lib]) & mb_conns
        return eval_map(lib, gnps_conn_keys[lib], gnps_conn_names[lib], conns, gnps_lib_matched[lib])

    def aggregate(libs):
        kmap = defaultdict(set)
        nmap = defaultdict(set)
        for lib in libs:
            for c, ks in gnps_conn_keys[lib].items():
                kmap[c].update(ks)
            for c, ns in gnps_conn_names[lib].items():
                nmap[c].update(ns)
        conns = set(kmap) & mb_conns
        label = "INDEPENDENT_LIBS" if not (set(libs) & IMPORT_LIBS) else "IMPORT_LIBS"
        res = eval_map(label, kmap, nmap, conns, sum(gnps_lib_matched[l] for l in libs))
        res["libraries_included"] = sorted(libs)
        return res

    indep_libs = [l for l in gnps_conn_keys if l not in IMPORT_LIBS]
    imp_libs = [l for l in gnps_conn_keys if l in IMPORT_LIBS]
    by_lib = {l: eval_lib(l) for l in gnps_conn_keys}
    out = {
        "definition": {
            "unit": "unique InChIKey connectivity layer (first 14 chars) shared between S1=MassBank and S2=GNPS2 library",
            "R_repro_stereo": "fraction of shared connectivity keys with >=1 identical full InChIKey (first 14 chars) across sources",
            "R_repro_stereo_exact_set": "fraction where the set of stereo keys is identical on both sides",
            "R_repro_name": "fraction with >=1 identical normalized compound name across sources",
            "R_repro_full": "fraction with both R_repro_stereo and R_repro_name",
            "caveat": "Measures cross-source reproducibility, NOT chemical correctness; GNPS2 inchikey may be derived internally from its SMILES, so agreement is an upper bound on independent corroboration.",
        },
        "s1_massbank": {"records": mb_records, "unique_connectivity_keys": len(mb_conns),
                        "primary_defect_connectivity_keys": len(mb_defect_conns)},
        "s2_gnps2": {"records": n_total, "libraries_total": len(gnps_lib_records),
                     "libraries_with_legal_inchikey_matching_s1": len(gnps_conn_keys),
                     "records_with_legal_inchikey_matching_s1": sum(gnps_lib_matched.values())},
        "primary_independent": aggregate(indep_libs),
        "import_propagation_control": aggregate(imp_libs),
        "defect_propagation": {},
        "by_library": dict(sorted(by_lib.items(), key=lambda kv: -kv[1]["n_shared_connectivity_keys"])),
    }
    for label, libs in [("independent", indep_libs), ("import_control", imp_libs)]:
        keys = set()
        for l in libs:
            keys.update(defect_in_gnps[l].keys())
        # among MassBank primary-defect conns observed in GNPS2, fraction whose GNPS2 key matches MB deposited (stereo-bearing) vs stripped key
        stereo_kept = stripped = neither = 0
        for c in keys:
            mb_stereo = {k for k in mb_conn_keys[c] if k[15:25] != "UHFFFAOYSA"}
            mb_stripped = {k for k in mb_conn_keys[c] if k[15:25] == "UHFFFAOYSA"}
            g = set()
            for l in libs:
                g.update(defect_in_gnps[l].get(c, set()))
            if g & mb_stereo:
                stereo_kept += 1
            elif g & mb_stripped:
                stripped += 1
            else:
                neither += 1
        out["defect_propagation"][label] = {
            "n_defect_conns_observed_in_gnps2": len(keys),
            "gnps2_matches_massbank_stereo_bearing_key": prop(stereo_kept, len(keys)),
            "gnps2_matches_massbank_stereo_stripped_key": prop(stripped, len(keys)),
            "gnps2_matches_neither": prop(neither, len(keys)),
        }

    p = RES / "stage4_r_repro.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("WROTE", p)
    print("PRIMARY", out["primary_independent"]["R_repro_stereo"], out["primary_independent"]["R_repro_name"])
    print("IMPORT", out["import_propagation_control"]["R_repro_stereo"], out["import_propagation_control"]["R_repro_name"])
    print("DEFECT", out["defect_propagation"])


if __name__ == "__main__":
    main()
