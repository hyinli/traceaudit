"""A1: Calibrate traceaudit score / discrepancy against empirical MS2 misannotation.

Reproduces the exact stage-3 baseline leave-one-out configuration
(0.01 Da / sqrt / cosine, seed=42, MAX_PER_KEY=8, strict denominator >=2 candidate
keys) and writes per-query CSV so every label is auditable. Then aligns each query
with its stage-1 traceaudit score and discrepancy class and reports:
  - misannotation rate by discrepancy class (Wilson CI, McNemar on retained vs stripped)
  - calibration / screening trade-off by score threshold (coverage, error rate, AUC, Brier)
"""
import csv
import importlib.util
import json
import math
import random
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
_spec = importlib.util.spec_from_file_location("p0", ROOT / "scripts" / "11_p0_sensitivity.py")
p0 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(p0)
p0.global_arr_id_key = None  # not used here; we compute per-query explicitly

BIN_DA, TRANSFORM, SEED, MAX_PER_KEY = 0.01, "sqrt", 42, 8


def main():
    # ---------- audit alignment ----------
    audit = {}
    with (RES / "stage1_full_audit.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            audit[r["record_id"]] = r
    print("audit records", len(audit), flush=True)

    # ---------- reproduce P0 retained spectra ----------
    rows = list(csv.DictReader(p0.NORM.open(encoding="utf-8")))
    key_by_acc = {r["record_id"]: r["inchikey_deposited"].strip().upper() for r in rows}
    bucket_fullkeys = defaultdict(set)
    for r in rows:
        d = r["inchikey_deposited"].strip().upper()
        if p0.KEY_RE.match(d):
            bucket_fullkeys[d.split("-")[0]].add(d)
    collision_l1 = {k for k, v in bucket_fullkeys.items() if len(v) >= 2}

    recs = []
    for p in p0.RAW.glob("**/*.txt"):
        text = p.read_text(encoding="utf-8", errors="replace")
        for block in re.split(r"(?=\nACCESSION: )", "\n" + text):
            m = re.search(r"^ACCESSION:\s*(\S+)", block, re.M)
            if not m:
                continue
            acc = m.group(1)
            dep = key_by_acc.get(acc, "")
            if not p0.KEY_RE.match(dep) or dep.split("-")[0] not in collision_l1:
                continue
            peaks = p0.parse_peaks(block)
            if peaks is None:
                continue
            pm = p0.field(block, "MS$FOCUSED_ION: PRECURSOR_M/Z")
            recs.append({
                "record_id": acc, "deposited_key": dep, "peaks": peaks,
                "precursor_mz": float(pm) if re.fullmatch(r"\d+(?:\.\d+)?", pm) else None,
                "ion_mode": p0.field(block, "AC$MASS_SPECTROMETRY: ION_MODE"),
                "precursor_type": p0.field(block, "MS$FOCUSED_ION: PRECURSOR_TYPE"),
            })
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
    groups = defaultdict(list)
    for sp in retained:
        groups[(sp["deposited_key"].split("-")[0], sp["ion_mode"], sp["precursor_type"])].append(sp)
    vecs = {sp["idx"]: p0.vectorize(sp["peaks"], BIN_DA, TRANSFORM) for sp in retained}
    u_rng = random.Random(SEED)
    u_draws = {sp["idx"]: u_rng.random() for sp in retained}
    print("retained", len(retained), "groups", len(groups), flush=True)

    # ---------- per-query leave-one-out ----------
    queries = []
    for gk, arr in groups.items():
        if len({x["deposited_key"] for x in arr}) < 2:
            continue
        scores = defaultdict(lambda: defaultdict(float))
        for ii in range(len(arr)):
            a = arr[ii]
            for jj in range(ii + 1, len(arr)):
                b = arr[jj]
                c = p0.cosine(vecs[a["idx"]], vecs[b["idx"]])
                if c <= 0:
                    continue
                scores[a["idx"]][b["deposited_key"]] = max(scores[a["idx"]][b["deposited_key"]], c)
                scores[b["idx"]][a["deposited_key"]] = max(scores[b["idx"]][a["deposited_key"]], c)
        for q in arr:
            ia = q["idx"]
            sc = scores.get(ia)
            if not sc:
                continue
            cand = {y["deposited_key"] for y in arr if y["idx"] != ia}
            ck = sorted(set(sc) & cand)
            if len(ck) < 2:
                continue
            top_ret = max(sc, key=sc.get)
            u = u_draws[ia]
            top_rand = ck[min(len(ck) - 1, int(u * len(ck)))]
            a = audit.get(q["record_id"], {})
            flags = json.loads(a.get("flags") or "{}")
            r_ok = int(top_ret == q["deposited_key"])
            s_ok = int(top_rand == q["deposited_key"])
            queries.append({
                "record_id": q["record_id"],
                "connectivity_key": q["deposited_key"].split("-")[0],
                "deposited_key": q["deposited_key"],
                "n_candidate_keys": len(ck),
                "best_cosine": round(max(sc.values()), 6),
                "top_retained_key": top_ret,
                "retained_correct": r_ok,
                "top_stripped_key": top_rand,
                "stripped_correct": s_ok,
                "new_misannotation_from_stripping": int(bool(r_ok) and not bool(s_ok)),
                "score": int(a["score"]) if a.get("score") else None,
                "discrepancy": a.get("discrepancy") or "missing",
                "evidence_or_confidence": int(bool(flags.get("evidence_or_confidence"))),
                "clean_name": int(bool(flags.get("clean_name"))),
                "minimal_reporting_fields": int(bool(flags.get("minimal_reporting_fields"))),
            })
    qpath = RES / "stage5_a1_queries.csv"
    with qpath.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(queries[0].keys()))
        w.writeheader()
        w.writerows(queries)
    n = len(queries)
    print("scored queries", n, flush=True)

    def prop(k, d):
        return p0.prop(k, d)

    def strat(subset):
        m = len(subset)
        er = sum(1 - q["retained_correct"] for q in subset)
        es = sum(1 - q["stripped_correct"] for q in subset)
        new_err = sum(1 for q in subset if q["retained_correct"] and not q["stripped_correct"])
        fixed = sum(1 for q in subset if not q["retained_correct"] and q["stripped_correct"])
        return {
            "n": m,
            "retained_misannotation": prop(er, m),
            "stripped_misannotation": prop(es, m),
            "new_misannotation_from_stripping": prop(new_err, m),
            "corrected_by_stripping": prop(fixed, m),
            "net_drop_pp": round((es - er) / m * 100, 3) if m else None,
            "mcnemar_exact_p_two_sided": p0.mcnemar_p(new_err, fixed),
        }

    by_disc = {}
    for d in sorted({q["discrepancy"] for q in queries}):
        by_disc[d] = strat([q for q in queries if q["discrepancy"] == d])

    # ---------- score calibration & screening trade-off ----------
    def auc_low_score(items, event_fn):
        """AUC of low traceaudit score (-score) for predicting a binary error event."""
        y = np.array([event_fn(q) for q in items], dtype=float)
        s = np.array([-(q["score"] if q["score"] is not None else -1) for q in items], dtype=float)
        pos = y == 1
        neg = y == 0
        n1, n0 = int(pos.sum()), int(neg.sum())
        if n1 == 0 or n0 == 0:
            return None
        # rank-based with ties
        order = np.argsort(s)
        ranks = np.empty(len(s), dtype=float)
        sorted_s = s[order]
        i = 0
        while i < len(s):
            j = i + 1
            while j < len(s) and sorted_s[j] == sorted_s[i]:
                j += 1
            ranks[order[i:j]] = (i + 1 + j) / 2.0
            i = j
        u = ranks[pos].sum() - n1 * (n1 + 1) / 2.0
        return round(u / (n1 * n0), 6)

    def brier(items, event_fn):
        ys = np.array([event_fn(q) for q in items], dtype=float)
        # empirical calibration: event rate per observed score level
        bys = defaultdict(list)
        for q in items:
            bys[q["score"]].append(event_fn(q))
        prob = {k: sum(v) / len(v) for k, v in bys.items()}
        ps = np.array([prob[q["score"]] for q in items], dtype=float)
        return round(float(np.mean((ps - ys) ** 2)), 6)

    scored = [q for q in queries if q["score"] is not None]
    by_score = {}
    for s in sorted({q["score"] for q in scored}):
        sub = [q for q in scored if q["score"] == s]
        by_score[str(s)] = strat(sub)

    thresholds = []
    for T in (100, 90, 80, 70, 60):
        keep = [q for q in scored if q["score"] >= T]
        excl = [q for q in scored if q["score"] < T]
        if not keep:
            continue
        thresholds.append({
            "min_score": T,
            "coverage": prop(len(keep), len(scored)),
            "kept_stripped_misannotation": prop(sum(1 - q["stripped_correct"] for q in keep), len(keep)),
            "excluded_stripped_misannotation": prop(sum(1 - q["stripped_correct"] for q in excl), len(excl)) if excl else prop(0, 0),
            "kept_retained_misannotation": prop(sum(1 - q["retained_correct"] for q in keep), len(keep)),
            "kept_new_misannotation_from_stripping": prop(
                sum(1 for q in keep if q["retained_correct"] and not q["stripped_correct"]), len(keep)),
        })

    out = {
        "configuration": {"bin_da": BIN_DA, "transform": TRANSFORM, "seed": SEED,
                          "max_spectra_per_key": MAX_PER_KEY,
                          "denominator": "strict: >=2 distinct candidate keys after leave-one-out",
                          "alignment_key": "MassBank ACCESSION (record_id)"},
        "n_queries": n,
        "n_aligned_with_audit": len(scored),
        "overall": strat(queries),
        "by_discrepancy": by_disc,
        "by_score": by_score,
        "screening_thresholds": thresholds,
        "predictive_performance": {
            "auc_low_score_for_stripped_misannotation": auc_low_score(scored, lambda q: 1 - q["stripped_correct"]),
            "auc_low_score_for_retained_misannotation": auc_low_score(scored, lambda q: 1 - q["retained_correct"]),
            "auc_low_score_for_new_misannotation_from_stripping": auc_low_score(
                scored, lambda q: q["new_misannotation_from_stripping"]),
            "brier_empirical_score_bins_stripped_misannotation": brier(scored, lambda q: 1 - q["stripped_correct"]),
        },
        "interpretation_caveat": "Audit scores reflect metadata completeness, not MS2 spectral quality; a low score may flag correct stereo keys whose SMILES lost stereo, so screening must be evaluated on measured misannotation, not assumed beneficial.",
    }
    p = RES / "stage5_a1_calibration.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("WROTE", p)
    print("OVERALL", out["overall"])
    print("BY DISCREPANCY", json.dumps(by_disc, indent=2))
    print("THRESHOLDS", json.dumps(thresholds, indent=2))
    print("PERF", out["predictive_performance"])


if __name__ == "__main__":
    main()
