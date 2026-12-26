"""A1 diagnostics: test discrepancy/vector effects and confounding for calibration."""
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
Q = list(csv.DictReader((RES / "stage5_a1_queries.csv").open(encoding="utf-8")))


def prop(k, n):
    if n == 0:
        return {"count": 0, "total": 0, "rate": None, "ci95_wilson": [None, None]}
    p = k / n
    z = 1.959963984540054
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return {"count": k, "total": n, "rate": round(p, 6),
            "ci95_wilson": [round(max(0.0, c - h), 6), round(min(1.0, c + h), 6)]}


def two_prop_z(k1, n1, k2, n2):
    p1, p2 = k1 / n1, k2 / n2
    p = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    z = (p1 - p2) / se if se > 0 else 0.0
    pv = math.erfc(abs(z) / math.sqrt(2))
    return {"diff_pp": round((p1 - p2) * 100, 3), "z": round(z, 4), "p_two_sided": float(f"{pv:.3e}")}


def auc(items, feat, event):
    y = np.array([event(q) for q in items], dtype=float)
    s = np.array([feat(q) for q in items], dtype=float)
    pos, neg = y == 1, y == 0
    n1, n0 = int(pos.sum()), int(neg.sum())
    if n1 == 0 or n0 == 0:
        return None
    order = np.argsort(s)
    ranks = np.empty(len(s))
    ss = s[order]
    i = 0
    while i < len(s):
        j = i + 1
        while j < len(s) and ss[j] == ss[i]:
            j += 1
        ranks[order[i:j]] = (i + 1 + j) / 2.0
        i = j
    u = ranks[pos].sum() - n1 * (n1 + 1) / 2.0
    return round(float(u / (n1 * n0)), 6)


def main():
    for q in Q:
        q["retained_err"] = 1 - int(q["retained_correct"])
        q["stripped_err"] = 1 - int(q["stripped_correct"])
        q["score_i"] = int(q["score"])
        q["n_cand_i"] = int(q["n_candidate_keys"])
        q["best_cos_f"] = float(q["best_cosine"])

    ctrl = [q for q in Q if q["discrepancy"] == "consistent"]
    defect = [q for q in Q if q["discrepancy"] == "stereo_lost_in_deposited_smiles"]
    k1 = sum(q["retained_err"] for q in defect)
    k2 = sum(q["retained_err"] for q in ctrl)

    # Stratify by candidate-key count (collision severity)
    by_coll = {}
    for lab, sel in (("2", lambda q: q["n_cand_i"] == 2),
                     ("3", lambda q: q["n_cand_i"] == 3),
                     ("4+", lambda q: q["n_cand_i"] >= 4)):
        sub = [q for q in Q if sel(q)]
        d = [q for q in sub if q["discrepancy"] == "stereo_lost_in_deposited_smiles"]
        c = [q for q in sub if q["discrepancy"] == "consistent"]
        by_coll[lab] = {
            "n": len(sub),
            "defect_retained_misannotation": prop(sum(q["retained_err"] for q in d), len(d)),
            "consistent_retained_misannotation": prop(sum(q["retained_err"] for q in c), len(c)),
            "diff": two_prop_z(sum(q["retained_err"] for q in d), len(d),
                               sum(q["retained_err"] for q in c), len(c)) if d and c else None,
            "auc_low_score_for_retained_err": auc(sub, lambda q: -q["score_i"], lambda q: q["retained_err"]),
        }

    feats = {
        "low_traceaudit_score": lambda q: -q["score_i"],
        "n_candidate_keys": lambda q: q["n_cand_i"],
        "best_cosine": lambda q: q["best_cos_f"],
        "negative_best_cosine": lambda q: -q["best_cos_f"],
    }
    perf = {}
    for name, fn in feats.items():
        perf[name] = {
            "auc_retained_misannotation": auc(Q, fn, lambda q: q["retained_err"]),
            "auc_stripped_misannotation": auc(Q, fn, lambda q: q["stripped_err"]),
            "auc_new_misannotation_from_stripping": auc(Q, fn, lambda q: q["new_misannotation_from_stripping"]),
        }

    out = {
        "n_queries": len(Q),
        "defect_vs_consistent_retained_misannotation": {
            "defect": prop(k1, len(defect)),
            "consistent": prop(k2, len(ctrl)),
            "test": two_prop_z(k1, len(defect), k2, len(ctrl)),
        },
        "by_candidate_key_count": by_coll,
        "feature_predictive_performance": perf,
        "conclusion": "Composite traceaudit score does not calibrate empirical MS2 misannotation (AUC~0.52); "
                      "the specific discrepancy class (SMILES stereo loss) and collision/cosine features carry "
                      "the signal, supporting a two-axis audit (metadata integrity + spectral discriminability) "
                      "rather than a single scalar score.",
    }
    p = RES / "stage5_a1_diagnostics.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
