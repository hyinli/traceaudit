#!/usr/bin/env python3
"""P0 supplement: numeric collision-energy-matched stratum (baseline configuration)."""
import csv
import json
import random
import re
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from importlib.machinery import SourceFileLoader

ROOT = Path(__file__).resolve().parents[1]
m11 = SourceFileLoader("m11", str(ROOT / "scripts" / "11_p0_sensitivity.py")).load_module()
m09 = m11.m09

RAW = m11.RAW
NORM = m11.NORM
RES = m11.RES
KEY_RE = m11.KEY_RE
SEED = m11.SEED
MAX_PER_KEY = m11.MAX_PER_KEY

CE_NUM = re.compile(r"(\d+(?:\.\d+)?)")


def norm_ce(s):
    m = CE_NUM.search(s or "")
    if not m:
        return ""
    return m.group(1)


def main():
    rows = list(csv.DictReader(NORM.open(encoding="utf-8")))
    key_by_acc = {r["record_id"]: r["inchikey_deposited"].strip().upper() for r in rows}
    bucket_fullkeys = defaultdict(set)
    for r in rows:
        d = r["inchikey_deposited"].strip().upper()
        if KEY_RE.match(d):
            bucket_fullkeys[d.split("-")[0]].add(d)
    collision_l1 = {k for k, v in bucket_fullkeys.items() if len(v) >= 2}
    recs = []
    for p in RAW.glob("**/*.txt"):
        text = p.read_text(encoding="utf-8", errors="replace")
        for block in re.split(r"(?=\nACCESSION: )", "\n" + text):
            m = re.search(r"^ACCESSION:\s*(\S+)", block, re.M)
            if not m:
                continue
            acc = m.group(1)
            dep = key_by_acc.get(acc, "")
            if not KEY_RE.match(dep) or dep.split("-")[0] not in collision_l1:
                continue
            peaks = m11.parse_peaks(block)
            if peaks is None:
                continue
            ce = m11.field(block, "AC$MASS_SPECTROMETRY: COLLISION_ENERGY")
            recs.append({"record_id": acc, "deposited_key": dep, "peaks": peaks,
                         "ion_mode": m11.field(block, "AC$MASS_SPECTROMETRY: ION_MODE"),
                         "precursor_type": m11.field(block, "MS$FOCUSED_ION: PRECURSOR_TYPE"),
                         "ce_num": norm_ce(ce),
                         "instrument_type": m11.field(block, "AC$INSTRUMENT_TYPE")})
    rng = random.Random(SEED)
    groups0 = defaultdict(list)
    for sp in recs:
        groups0[(sp["deposited_key"].split("-")[0], sp["ion_mode"], sp["precursor_type"])].append(sp)
    retained = []
    for gk, arr in groups0.items():
        by_key = defaultdict(list)
        for sp in arr:
            by_key[sp["deposited_key"]].append(sp)
        for key, lst in by_key.items():
            retained.extend(rng.sample(lst, min(MAX_PER_KEY, len(lst))) if len(lst) > MAX_PER_KEY else lst)
    retained.sort(key=lambda x: x["record_id"])
    for i, sp in enumerate(retained):
        sp["idx"] = i
    m11.arr_id_key = {sp["idx"]: sp["deposited_key"] for sp in retained}
    u_rng = random.Random(SEED)
    u_draws = {sp["idx"]: u_rng.random() for sp in retained}
    vecs = {sp["idx"]: m11.vectorize(sp["peaks"], 0.01, "sqrt") for sp in retained}
    ce_groups = defaultdict(list)
    for sp in retained:
        if sp["ce_num"]:
            ce_groups[(sp["deposited_key"].split("-")[0], sp["ion_mode"], sp["precursor_type"], sp["ce_num"])].append(sp)
    res = m11.evaluate(ce_groups, vecs, u_draws)
    print("numeric_CE_matched", json.dumps(res, indent=2, ensure_ascii=False), flush=True)
    out = {"date_utc": datetime.now(timezone.utc).isoformat(),
           "definition": "Same (layer-1 key, ion mode, precursor type, numeric collision energy); first numeric token of COLLISION_ENERGY field",
           "result": res}
    (RES / "stage3_p0_ce_stratum.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
