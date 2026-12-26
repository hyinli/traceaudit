#!/usr/bin/env python3
"""Empirical MS2 test of stereochemical traceability breakage (stage 2).

Two experiments on real MassBank MS2 spectra within connectivity (layer-1) buckets
containing >=2 distinct stereospecific deposited InChIKeys:

A. Spectral indistinguishability: cosine similarity between MS2 spectra of distinct
   stereoisomers (same ion mode & precursor type), calibrated against same-full-key
   replicate similarity.

B. Leave-one-out library search: for each query spectrum, identify the top-1 full
   InChIKey by maximum spectral cosine under two reference-index schemes:
     1) stereo_retained  = deposited InChIKey (full stereo)
     2) stereo_stripped  = SMILES-derived InChIKey (connectivity level, stereo lost)
   Difference in top-1 full-key accuracy isolates the metadata consequence.
"""
import csv
import json
import math
import random
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "massbank_extracted"
NORM = ROOT / "data" / "processed" / "normalized_annotations.csv"
RES = ROOT / "results"
KEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
PEAK_LINE = re.compile(r"^\s+(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)", re.M)
BIN_DA = 0.01
RANDOM_SEED = 42
MAX_SPECTRA_PER_KEY = 8


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, c - h), 6), round(min(1.0, c + h), 6)]


def prop(k, n):
    return {"count": k, "total": n, "rate": round(k / n, 6) if n else None, "ci95_wilson": wilson_ci(k, n)}


def quantiles(vals):
    if not vals:
        return None
    s = sorted(vals)
    q = lambda p: s[min(len(s) - 1, int(p * (len(s) - 1)))]
    return {"n": len(s), "min": round(s[0], 4), "q25": round(q(0.25), 4),
            "median": round(q(0.5), 4), "q75": round(q(0.75), 4), "max": round(s[-1], 4),
            "mean": round(sum(s) / len(s), 4)}


def cosine(a: dict, b: dict) -> float | None:
    common = a.keys() & b.keys()
    if not common:
        return None
    dot = sum(a[k] * b[k] for k in common)
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return dot / (na * nb) if na and nb else None


def parse_spectrum(block: str):
    if "PK$PEAK" not in block:
        return None
    sec = block.split("PK$PEAK", 1)[1].split("PK$ANNOTATION", 1)[0].split("//", 1)[0]
    peaks = [(float(mz), float(inten)) for mz, inten in PEAK_LINE.findall(sec)]
    if len(peaks) < 3:
        return None
    bins = defaultdict(float)
    for mz, inten in peaks:
        if inten > 0:
            bins[int(round(mz / BIN_DA))] += math.sqrt(inten)
    def field(prefix):
        m = re.search(r"^" + re.escape(prefix) + r":\s*(.+)$", block, re.M)
        return m.group(1).strip() if m else ""
    return {
        "precursor_mz": field("MS$FOCUSED_ION: PRECURSOR_M/Z"),
        "precursor_type": field("MS$FOCUSED_ION: PRECURSOR_TYPE"),
        "ion_mode": field("AC$MASS_SPECTROMETRY: ION_MODE"),
        "collision_energy": field("AC$MASS_SPECTROMETRY: COLLISION_ENERGY"),
        "n_peaks": len(peaks),
        "vec": dict(bins),
    }


def main():
    rows = list(csv.DictReader(NORM.open(encoding="utf-8")))
    key_by_acc = {r["record_id"]: r["inchikey_deposited"].strip().upper() for r in rows}

    bucket_fullkeys = defaultdict(set)
    for r in rows:
        d = r["inchikey_deposited"].strip().upper()
        if KEY_RE.match(d):
            bucket_fullkeys[d.split("-")[0]].add(d)
    collision_l1 = {k for k, v in bucket_fullkeys.items() if len(v) >= 2}
    print("collision_l1_buckets=", len(collision_l1), flush=True)

    # Parse only records belonging to collision buckets
    records = []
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
            sp = parse_spectrum(block)
            if sp is None:
                continue
            sp["record_id"] = acc
            sp["deposited_key"] = dep
            sp["stripped_key"] = dep.split("-")[0] + "-UHFFFAOYSA-N"
            records.append(sp)
    print("parsed_collision_spectra=", len(records), flush=True)

    # Group by (layer1, ion_mode, precursor_type)
    groups = defaultdict(list)
    for sp in records:
        groups[(sp["deposited_key"].split("-")[0], sp["ion_mode"], sp["precursor_type"])].append(sp)

    rng = random.Random(RANDOM_SEED)
    # Cap spectra per (group, full key) to bound pairwise cost
    retained = []
    for gk, arr in groups.items():
        by_key = defaultdict(list)
        for sp in arr:
            by_key[sp["deposited_key"]].append(sp)
        for key, lst in by_key.items():
            if len(lst) > MAX_SPECTRA_PER_KEY:
                lst = rng.sample(lst, MAX_SPECTRA_PER_KEY)
            retained.extend(lst)
    groups2 = defaultdict(list)
    for sp in retained:
        groups2[(sp["deposited_key"].split("-")[0], sp["ion_mode"], sp["precursor_type"])].append(sp)

    cross_sims, same_sims = [], []
    for gk, arr in groups2.items():
        n = len(arr)
        for i in range(n):
            for j in range(i + 1, n):
                c = cosine(arr[i]["vec"], arr[j]["vec"])
                if c is None:
                    continue
                if arr[i]["deposited_key"] == arr[j]["deposited_key"]:
                    same_sims.append(c)
                else:
                    cross_sims.append(c)

    # Experiment B: leave-one-out top-1 full-key accuracy under two indexing schemes
    # stereo_retained: top-1 by max cosine among full (stereo-specific) keys
    # stereo_stripped: references collapsed to one connectivity key; downstream
    #   stereoisomer recovery can only be arbitrary -> evaluate seeded uniform
    #   tie-break and deterministic lexicographically-first dedup behavior.
    correct_ret = correct_rand = correct_first = 0
    n_loo = 0
    applicable = 0
    both_correct = ret_only = rand_only = neither = 0
    best_cos = []
    for gk, arr in groups2.items():
        distinct_keys = {sp["deposited_key"] for sp in arr}
        if len(distinct_keys) < 2:
            continue
        for q in arr:
            cand = [sp for sp in arr if sp["record_id"] != q["record_id"]]
            if not {sp["deposited_key"] for sp in cand} - {q["deposited_key"]}:
                continue
            applicable += 1
            scores_ret = defaultdict(float)
            for sp in cand:
                c = cosine(q["vec"], sp["vec"])
                if c is None:
                    continue
                scores_ret[sp["deposited_key"]] = max(scores_ret[sp["deposited_key"]], c)
            if not scores_ret:
                continue
            n_loo += 1
            keys = sorted(scores_ret)
            top_ret = max(scores_ret, key=scores_ret.get)
            top_rand = rng.choice(keys)
            top_first = keys[0]
            best_cos.append(max(scores_ret.values()))
            r_ok = top_ret == q["deposited_key"]
            s_ok = top_rand == q["deposited_key"]
            correct_ret += int(r_ok)
            correct_rand += int(s_ok)
            correct_first += int(top_first == q["deposited_key"])
            if r_ok and s_ok:
                both_correct += 1
            elif r_ok:
                ret_only += 1
            elif s_ok:
                rand_only += 1
            else:
                neither += 1

    out = {
        "date_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "data": "MassBank MS2 peak lists (PK$PEAK), restricted to 1,789 connectivity collision buckets",
        "bin_da": BIN_DA, "max_spectra_per_key": MAX_SPECTRA_PER_KEY, "seed": RANDOM_SEED,
        "n_collision_buckets": len(collision_l1),
        "n_parsed_spectra": len(records), "n_retained_spectra": len(retained),
        "n_comparison_groups": len(groups2),
        "experiment_A_cosine": {
            "cross_stereoisomer_pairs": quantiles(cross_sims),
            "cross_ge_0.80": prop(sum(1 for x in cross_sims if x >= 0.80), len(cross_sims)),
            "cross_ge_0.90": prop(sum(1 for x in cross_sims if x >= 0.90), len(cross_sims)),
            "cross_ge_0.95": prop(sum(1 for x in cross_sims if x >= 0.95), len(cross_sims)),
            "same_full_key_replicates": quantiles(same_sims),
            "same_ge_0.80": prop(sum(1 for x in same_sims if x >= 0.80), len(same_sims)),
        },
        "experiment_B_leave_one_out": {
            "n_applicable_queries": applicable,
            "n_scored_queries": n_loo,
            "best_match_cosine": quantiles(best_cos),
            "stereo_retained_top1_accuracy": prop(correct_ret, n_loo),
            "stereo_stripped_random_tiebreak_accuracy": prop(correct_rand, n_loo),
            "stereo_stripped_first_alphabetical_accuracy": prop(correct_first, n_loo),
            "accuracy_drop_retained_vs_random": round((correct_ret - correct_rand) / n_loo, 6) if n_loo else None,
            "discordance": {"both_correct": both_correct, "retained_only": ret_only,
                            "stripped_only": rand_only, "neither": neither,
                            "mcnemar_exact_p_two_sided": None,
                            "mcnemar_exact_p_display": None},
        },
        "assumptions": [
            "Spectral cosine uses 0.01 Da m/z bins and sqrt-transformed intensities; comparisons are restricted to identical (layer-1 key, ion mode, precursor type) groups.",
            "Under stereo_stripped indexing, all stereoisomers in a connectivity bucket share one reference key; this reproduces the dominant observed MassBank SMILES stereo-loss defect.",
            "Leave-one-out removes the identical accession but keeps other spectra of the same compound; reported accuracy is for stereospecific full InChIKey recovery.",
        ],
    }
    # Exact two-sided McNemar test on discordant pairs (log-space to avoid underflow)
    n_disc = ret_only + rand_only
    if n_disc > 0:
        k = min(ret_only, rand_only)
        # stable: 2 * sum_{i=0..k} C(n,i) * 2^-n  via log-sum-exp
        terms = [math.lgamma(n_disc + 1) - math.lgamma(i + 1) - math.lgamma(n_disc - i + 1) - n_disc * math.log(2)
                 for i in range(k + 1)]
        m = max(terms)
        log_p = math.log(2) + m + math.log(sum(math.exp(t - m) for t in terms))
        out["experiment_B_leave_one_out"]["discordance"]["mcnemar_exact_p_two_sided"] = (
            float(f"{math.exp(log_p):.3e}") if log_p > -745 else 0.0)
        out["experiment_B_leave_one_out"]["discordance"]["mcnemar_exact_p_display"] = (
            f"{math.exp(log_p):.3e}" if log_p > -745 else "< 1e-300")
    (RES / "stage2_ms2_stereo_empirical.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "assumptions"}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
