#!/usr/bin/env python3
"""P0 deep enhancement: parameter sensitivity of the MS2 leave-one-out result.

Tests H1: the 16.65 pp top-1 accuracy drop caused by stereo stripping is a
metadata effect, not an artifact of one cosine configuration.

Grid: m/z bin (0.005 / 0.01 / 0.02 Da) x intensity transform (sqrt / raw / log1p)
with plain cosine; plus modified cosine (precursor-m/z-shift alignment) at the
baseline configuration; plus CE-matched and instrument-matched strata.
Random tie-break draws are fixed once (seed=42) across all configurations so
only the similarity metric changes.
"""
import csv
import json
import math
import random
import re
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from importlib.machinery import SourceFileLoader

ROOT = Path(__file__).resolve().parents[1]
m09 = SourceFileLoader("m09", str(ROOT / "scripts" / "09_ms2_stereo_empirical.py")).load_module()

RAW = ROOT / "data" / "raw" / "massbank_extracted"
NORM = ROOT / "data" / "processed" / "normalized_annotations.csv"
RES = ROOT / "results"
PEAK_LINE = m09.PEAK_LINE
KEY_RE = m09.KEY_RE
SEED = 42
MAX_PER_KEY = 8


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, c - h), 6), round(min(1.0, c + h), 6)]


def prop(k, n):
    return {"count": k, "total": n, "rate": round(k / n, 6) if n else None,
            "ci95_wilson": wilson_ci(k, n)}


def mcnemar_p(b, c):
    n = b + c
    if n == 0:
        return None
    k = min(b, c)
    terms = [math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) - n * math.log(2)
             for i in range(k + 1)]
    M = max(terms)
    lp = math.log(2) + M + math.log(sum(math.exp(t - M) for t in terms))
    return float(f"{math.exp(lp):.3e}") if lp > -745 else 0.0


def field(block, prefix):
    m = re.search(r"^" + re.escape(prefix) + r":\s*(.+)$", block, re.M)
    return m.group(1).strip() if m else ""


def parse_peaks(block):
    if "PK$PEAK" not in block:
        return None
    sec = block.split("PK$PEAK", 1)[1].split("PK$ANNOTATION", 1)[0].split("//", 1)[0]
    peaks = [(float(mz), float(inten)) for mz, inten in PEAK_LINE.findall(sec)]
    if len(peaks) < 3:
        return None
    return peaks


def vectorize(peaks, bin_da, transform):
    bins = defaultdict(float)
    for mz, inten in peaks:
        if inten <= 0:
            continue
        if transform == "sqrt":
            v = math.sqrt(inten)
        elif transform == "raw":
            v = inten
        else:  # log1p
            v = math.log1p(inten)
        bins[int(round(mz / bin_da))] += v
    norm = math.sqrt(sum(v * v for v in bins.values()))
    return {k: v / norm for k, v in bins.items()}


def cosine(a, b):
    common = a.keys() & b.keys()
    if not common:
        return 0.0
    return sum(a[k] * b[k] for k in common)


def shifted_cosine(a, b, shift_bins):
    """Modified-cosine approximation: best cosine over precursor-derived shifts."""
    best = 0.0
    for s in shift_bins:
        if s == 0:
            c = cosine(a, b)
        elif s > 0:
            c = sum(v * b.get(k + s, 0.0) for k, v in a.items())
        else:
            c = sum(v * b.get(k + s, 0.0) for k, v in a.items())
        if c > best:
            best = c
    return best


def evaluate(groups, vecs, u_draws, modified=False, precursor_mz=None):
    """Symmetric pairwise LOO evaluation; returns accuracy for two indexing schemes."""
    correct_ret = correct_rand = n = 0
    both = ret_only = rand_only = neither = 0
    cross_sims, same_sims = [], []
    for gk, arr in groups.items():
        idxs = [x["idx"] for x in arr]
        keys = {x["deposited_key"] for x in arr}
        if len(keys) < 2:
            continue
        # candidate key sets excluding same accession
        cand_keys = {}
        for pos, x in enumerate(arr):
            cand_keys[x["idx"]] = {y["deposited_key"] for j, y in enumerate(arr) if j != pos}
        scores = defaultdict(lambda: defaultdict(float))
        for ii in range(len(arr)):
            a = arr[ii]; ia = a["idx"]
            for jj in range(ii + 1, len(arr)):
                b = arr[jj]; ib = b["idx"]
                if modified:
                    pa, pb = precursor_mz[ia], precursor_mz[ib]
                    shifts = {0}
                    if pa and pb:
                        # precursor mass difference in bins (0.01 Da)
                        s = int(round((pa - pb) / 0.01))
                        if abs(s) <= 200:
                            shifts.add(s)
                    c = shifted_cosine(vecs[ia], vecs[ib], shifts)
                else:
                    c = cosine(vecs[ia], vecs[ib])
                if c <= 0:
                    continue
                if a["deposited_key"] == b["deposited_key"]:
                    same_sims.append(c)
                else:
                    cross_sims.append(c)
                scores[ia][b["deposited_key"]] = max(scores[ia][b["deposited_key"]], c)
                scores[ib][a["deposited_key"]] = max(scores[ib][a["deposited_key"]], c)
        for ia in idxs:
            sc = scores.get(ia)
            if not sc or len(set(sc) & cand_keys[ia]) < 2:
                continue
            n += 1
            top_ret = max(sc, key=sc.get)
            ck = sorted(set(sc) & cand_keys[ia])
            u = u_draws[ia]
            top_rand = ck[min(len(ck) - 1, int(u * len(ck)))]
            r_ok = top_ret == arr_id_key[ia]
            s_ok = top_rand == arr_id_key[ia]
            correct_ret += int(r_ok)
            correct_rand += int(s_ok)
            if r_ok and s_ok:
                both += 1
            elif r_ok:
                ret_only += 1
            elif s_ok:
                rand_only += 1
            else:
                neither += 1
    return {
        "n_scored_queries": n,
        "stereo_retained_top1_accuracy": prop(correct_ret, n),
        "stereo_stripped_random_tiebreak_accuracy": prop(correct_rand, n),
        "accuracy_drop_pp": round((correct_ret - correct_rand) / n * 100, 3) if n else None,
        "mcnemar_exact_p_two_sided": mcnemar_p(ret_only, rand_only),
        "discordance": {"both_correct": both, "retained_only": ret_only,
                        "stripped_only": rand_only, "neither": neither},
        "experiment_A": {
            "cross_pairs": len(cross_sims),
            "cross_ge_0.80": prop(sum(1 for x in cross_sims if x >= 0.80), len(cross_sims)),
            "same_key_pairs": len(same_sims),
            "same_ge_0.80": prop(sum(1 for x in same_sims if x >= 0.80), len(same_sims)),
        },
    }


def main():
    global arr_id_key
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
            peaks = parse_peaks(block)
            if peaks is None:
                continue
            pm = field(block, "MS$FOCUSED_ION: PRECURSOR_M/Z")
            recs.append({
                "record_id": acc, "deposited_key": dep, "peaks": peaks,
                "precursor_mz": float(pm) if re.fullmatch(r"\d+(?:\.\d+)?", pm) else None,
                "ion_mode": field(block, "AC$MASS_SPECTROMETRY: ION_MODE"),
                "precursor_type": field(block, "MS$FOCUSED_ION: PRECURSOR_TYPE"),
                "collision_energy": field(block, "AC$MASS_SPECTROMETRY: COLLISION_ENERGY"),
                "instrument_type": field(block, "AC$INSTRUMENT_TYPE"),
            })
    print("parsed_collision_spectra=", len(recs), flush=True)

    # Same deterministic subset as stage 2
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
    arr_id_key = {sp["idx"]: sp["deposited_key"] for sp in retained}
    precursor_mz = {sp["idx"]: sp["precursor_mz"] for sp in retained}
    u_rng = random.Random(SEED)
    u_draws = {sp["idx"]: u_rng.random() for sp in retained}
    groups = defaultdict(list)
    for sp in retained:
        groups[(sp["deposited_key"].split("-")[0], sp["ion_mode"], sp["precursor_type"])].append(sp)
    print("retained_spectra=", len(retained), "groups=", len(groups), flush=True)

    configs = []
    results = {}
    for bin_da in (0.005, 0.01, 0.02):
        for transform in ("sqrt", "raw", "log1p"):
            name = f"cosine_bin{bin_da}_{transform}"
            vecs = {sp["idx"]: vectorize(sp["peaks"], bin_da, transform) for sp in retained}
            res = evaluate(groups, vecs, u_draws)
            results[name] = res
            configs.append(name)
            print(name, res["n_scored_queries"], res["stereo_retained_top1_accuracy"]["rate"],
                  res["stereo_stripped_random_tiebreak_accuracy"]["rate"],
                  res["accuracy_drop_pp"], flush=True)

    # Modified cosine at baseline bin/transform
    vecs_base = {sp["idx"]: vectorize(sp["peaks"], 0.01, "sqrt") for sp in retained}
    res = evaluate(groups, vecs_base, u_draws, modified=True, precursor_mz=precursor_mz)
    results["modified_cosine_bin0.01_sqrt"] = res
    print("modified_cosine_bin0.01_sqrt", res["n_scored_queries"],
          res["stereo_retained_top1_accuracy"]["rate"],
          res["stereo_stripped_random_tiebreak_accuracy"]["rate"], res["accuracy_drop_pp"], flush=True)

    # CE-matched and instrument-matched strata at baseline
    strata = {}
    for label, attr in (("ce_matched", "collision_energy"), ("instrument_matched", "instrument_type")):
        sub = defaultdict(list)
        for gk, arr in groups.items():
            for sp in arr:
                v = sp[attr]
                if v:
                    sub[(gk, v)].append(sp)
        res = evaluate(sub, vecs_base, u_draws)
        strata[label] = res
        print(label, res["n_scored_queries"], res["stereo_retained_top1_accuracy"]["rate"],
              res["stereo_stripped_random_tiebreak_accuracy"]["rate"], res["accuracy_drop_pp"], flush=True)

    drops = [results[c]["accuracy_drop_pp"] for c in configs if results[c]["accuracy_drop_pp"] is not None]
    out = {
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "hypothesis": "H1: stereo-stripping accuracy drop is independent of spectral similarity parameters",
        "n_retained_spectra": len(retained),
        "seed": SEED,
        "configs": results,
        "strata_baseline": strata,
        "summary": {
            "n_configs": len(configs),
            "drop_pp_min": min(drops), "drop_pp_max": max(drops),
            "drop_pp_mean": round(sum(drops) / len(drops), 3),
            "all_configs_significant": all(
                results[c]["mcnemar_exact_p_two_sided"] is not None
                and results[c]["mcnemar_exact_p_two_sided"] < 0.001 for c in configs),
        },
    }
    (RES / "stage3_p0_sensitivity.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("SUMMARY", json.dumps(out["summary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
