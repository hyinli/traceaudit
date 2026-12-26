#!/usr/bin/env python3
"""External authoritative validation of MassBank name-structure traceability via PubChem PUG-REST.

Stratified sample of unique cleaned names from three pre-defined discrepancy strata plus
an exact-match control stratum. PubCHEM InChIKey (name -> CID -> InChIKey) is an
independent external reference, unlike GNPS2's internally derived InChIKey.

All API results are cached to data/raw/pubchem_name_cache.json for exact reproducibility.
"""
import argparse
import csv
import json
import math
import random
import re
import threading
import time
import urllib.parse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import requests
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "data" / "processed" / "normalized_annotations.csv"
RES = ROOT / "results"
CACHE = ROOT / "data" / "raw" / "pubchem_name_cache.json"
URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/InChIKey,IsomericSMILES,ConnectivitySMILES,IUPACName/JSON"
NO_STEREO = "UHFFFAOYSA"
ADDUCT_RE = re.compile(r"(\[[^\]]*\][+-]?\d*|\bM\s*[+-]\s*H\b|\b[Mm]\s*\+\s*\d?H\b)", re.I)
RATE = 4.0  # requests per second, below PubChem 5 req/s limit
N_PER_GROUP = 200
SEED = 42


def wilson_ci(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, c - h), 6), round(min(1.0, c + h), 6)]


def calc_key(smiles: str, inchi: str):
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if mol is None and inchi.strip():
        mol = Chem.MolFromInchi(inchi.strip())
    return Chem.MolToInchiKey(mol) if mol else None


def clean_name(s: str) -> str:
    s = (s or "").split(";")[0].strip()
    s = ADDUCT_RE.sub("", s)
    s = re.sub(r"\s*\([^)]*\)\s*", " ", s)
    s = re.sub(r"[\"'`]", "", s)
    return re.sub(r"\s+", " ", s).strip()


def strata_of(r: dict):
    dep = r["inchikey_deposited"].strip().upper()
    calc = calc_key(r["smiles"], r["inchi"])
    if not dep or not calc or "-" not in dep or "-" not in calc:
        return None
    if dep.split("-")[0] != calc.split("-")[0]:
        return None
    d2, c2 = dep.split("-")[1], calc.split("-")[1]
    if d2 == c2:
        return "control_exact_match"
    if d2 != NO_STEREO and c2 == NO_STEREO:
        return "stereo_loss_in_smiles"
    if d2 == NO_STEREO and c2 != NO_STEREO:
        return "stereo_loss_in_inchikey"
    return "stereo_value_conflict"


class Limiter:
    def __init__(self, rate):
        self.rate = rate
        self.lock = threading.Lock()
        self.times = []

    def wait(self):
        with self.lock:
            now = time.time()
            self.times = [t for t in self.times if now - t < 1.0]
            if len(self.times) >= self.rate:
                delay = 1.0 - (now - self.times[0]) + 0.01
                if delay > 0:
                    time.sleep(delay)
                now = time.time()
                self.times = [t for t in self.times if now - t < 1.0]
            self.times.append(now)


def query_one(name: str, limiter: Limiter, cache: dict):
    if name in cache:
        return name, cache[name]
    url = URL.format(name=urllib.parse.quote(name, safe=""))
    last_err = None
    for attempt in range(4):
        limiter.wait()
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200:
                props = r.json().get("PropertyTable", {}).get("Properties", [])
                keys = sorted({p.get("InChIKey", "") for p in props if p.get("InChIKey")})
                res = {"status": "ok", "n_cids": len(props), "inchikeys": keys, "cids": [p.get("CID") for p in props]}
                cache[name] = res
                return name, res
            if r.status_code == 404:
                res = {"status": "not_found", "n_cids": 0, "inchikeys": [], "cids": []}
                cache[name] = res
                return name, res
            last_err = f"HTTP {r.status_code}"
        except Exception as e:
            last_err = f"{type(e).__name__}: {str(e)[:80]}"
        time.sleep(1.5 * (attempt + 1))
    res = {"status": "error", "error": last_err, "n_cids": 0, "inchikeys": [], "cids": []}
    cache[name] = res
    return name, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-main", action="store_true", help="Query all unique names in the dominant stereo_loss_in_smiles stratum")
    args = ap.parse_args()
    rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
    by_stratum = defaultdict(lambda: defaultdict(list))
    for r in rows:
        st = strata_of(r)
        nm = clean_name(r["compound_name"])
        if st and len(nm) >= 3:
            by_stratum[st][nm].append(r)
    rng = random.Random(SEED)
    cache = json.loads(CACHE.read_text(encoding="utf-8")) if CACHE.exists() else {}
    selected = {}
    for st in sorted(by_stratum):
        names = sorted(by_stratum[st])
        if args.all_main and st == "stereo_loss_in_smiles":
            selected[st] = names
        else:
            k = min(N_PER_GROUP, len(names))
            selected[st] = rng.sample(names, k)
        print("STRATUM", st, "unique_names=", len(names), "sampled=", len(selected[st]), "records=",
              sum(len(by_stratum[st][n]) for n in selected[st]), flush=True)
    all_names = sorted({n for ns in selected.values() for n in ns})
    print("API QUERIES", len(all_names), "cached=", sum(n in cache for n in all_names))
    limiter = Limiter(RATE)
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(query_one, n, limiter, cache) for n in all_names if n not in cache]
        for i, fut in enumerate(as_completed(futs), 1):
            if i % 50 == 0:
                print("  progress", i, "/", len(futs), flush=True)
    CACHE.write_text(json.dumps(cache, indent=2, ensure_ascii=False), encoding="utf-8")

    # name-level resolution
    name_lookup = {}
    for n in all_names:
        v = cache.get(n, {})
        keys = v.get("inchikeys", [])
        if v.get("status") == "ok" and keys:
            name_lookup[n] = keys[0] if len(keys) == 1 else "AMBIGUOUS:" + "|".join(keys)
        else:
            name_lookup[n] = "UNRESOLVED"

    out = {
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "source": "PubChem PUG-REST compound/name/property/InChIKey",
        "seed": SEED, "n_per_stratum": N_PER_GROUP,
        "n_names_queried": len(all_names),
        "n_names_resolved_unique": sum(1 for v in name_lookup.values() if v not in ("UNRESOLVED",) and not v.startswith("AMBIGUOUS:")),
        "n_names_ambiguous": sum(1 for v in name_lookup.values() if v.startswith("AMBIGUOUS:")),
        "strata": {},
        "examples": defaultdict(list),
    }
    for st, names in selected.items():
        recs = [r for n in names for r in by_stratum[st][n] if name_lookup.get(n) not in ("UNRESOLVED",) and not name_lookup.get(n, "").startswith("AMBIGUOUS:")]
        tot = len(recs)
        agree_dep = agree_calc = layer1_same = pubchem_stereo = 0
        for r in recs:
            pk = name_lookup[clean_name(r["compound_name"])]
            dep = r["inchikey_deposited"].strip().upper()
            calc = calc_key(r["smiles"], r["inchi"])
            if pk == dep:
                agree_dep += 1
            if pk == calc:
                agree_calc += 1
            if pk.split("-")[0] == dep.split("-")[0]:
                layer1_same += 1
            if pk.split("-")[1] == NO_STEREO:
                pubchem_stereo += 1
            if len(out["examples"][st]) < 6:
                out["examples"][st].append({
                    "name": r["compound_name"][:90], "record_id": r["record_id"],
                    "pubchem_inchikey": pk, "deposited_inchikey": dep, "smiles_computed_inchikey": calc,
                })
        out["strata"][st] = {
            "n_unique_names_sampled": len(names),
            "n_records_total": sum(len(by_stratum[st][n]) for n in names),
            "n_records_with_unambiguous_pubchem_key": tot,
            "pubchem_agrees_with_deposited": {"count": agree_dep, "total": tot, "rate": round(agree_dep / tot, 6) if tot else None,
                                              "ci95_wilson": wilson_ci(agree_dep, tot)},
            "pubchem_agrees_with_smiles_computed": {"count": agree_calc, "total": tot, "rate": round(agree_calc / tot, 6) if tot else None,
                                                    "ci95_wilson": wilson_ci(agree_calc, tot)},
            "pubchem_layer1_matches_deposited": {"count": layer1_same, "total": tot, "rate": round(layer1_same / tot, 6) if tot else None,
                                                 "ci95_wilson": wilson_ci(layer1_same, tot)},
            "pubchem_key_has_undefined_stereo": {"count": pubchem_stereo, "total": tot, "rate": round(pubchem_stereo / tot, 6) if tot else None,
                                                 "ci95_wilson": wilson_ci(pubchem_stereo, tot)},
        }
    out["examples"] = dict(out["examples"])
    (RES / "stage1_pubchem_validation.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    with (ROOT / "data" / "processed" / "pubchem_name_lookup.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["clean_name", "pubchem_inchikey"])
        w.writerows(sorted(name_lookup.items()))
    print(json.dumps({k: v["pubchem_agrees_with_deposited"] for k, v in out["strata"].items()}, indent=2))


if __name__ == "__main__":
    main()
