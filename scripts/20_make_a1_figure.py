"""Figure 7: A1 calibration — discrepancy-stratified misannotation and score screening."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
A = json.loads((ROOT / "results" / "stage5_a1_calibration.json").read_text(encoding="utf-8"))
D = json.loads((ROOT / "results" / "stage5_a1_diagnostics.json").read_text(encoding="utf-8"))
OUT = ROOT / "figures"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300})


def err(m):
    lo, hi = m["ci95_wilson"]
    r = m["rate"]
    return np.array([[max(0.0, r - lo)], [max(0.0, hi - r)]]) * 100


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), gridspec_kw={"width_ratios": [1.15, 1]})
w = 0.36

# Panel A: by discrepancy class
order = ["consistent", "stereo_lost_in_deposited_smiles", "stereo_value_conflict"]
labels = ["Consistent\n(n=12,350)", "SMILES stereo loss\n(n=1,663)", "Stereo value conflict\n(n=122)"]
x = np.arange(len(order))
ret = [A["by_discrepancy"][k]["retained_misannotation"] for k in order]
stp = [A["by_discrepancy"][k]["stripped_misannotation"] for k in order]
ax1.bar(x - w / 2, [m["rate"] * 100 for m in ret], w, yerr=np.hstack([err(m) for m in ret]),
        color="#2b6cb0", capsize=2.5, error_kw={"lw": 0.8}, label="Stereo-retained index")
ax1.bar(x + w / 2, [m["rate"] * 100 for m in stp], w, yerr=np.hstack([err(m) for m in stp]),
        color="#dd6b20", capsize=2.5, error_kw={"lw": 0.8}, label="Stereo-stripped index")
ax1.set_xticks(x)
ax1.set_xticklabels(labels, fontsize=7.8)
ax1.set_ylim(0, 82)
ax1.set_ylabel("Top-1 stereospecific misannotation (%)")
ax1.set_title("A  Misannotation by discrepancy class (95% Wilson CI)", loc="left", fontweight="bold")
ax1.legend(frameon=False, fontsize=7.5, loc="upper left")
ax1.grid(axis="y", alpha=0.2)

# Panel B: score threshold screening trade-off
T = A["screening_thresholds"]
ts = [str(t["min_score"]) for t in T]
cov = [t["coverage"]["rate"] * 100 for t in T]
mis = [t["kept_stripped_misannotation"]["rate"] * 100 for t in T]
ax2.plot(ts, cov, "o-", color="#2b6cb0", lw=1.6, label="Coverage (kept fraction)")
ax2.plot(ts, mis, "s--", color="#dd6b20", lw=1.6, label="Misannotation in kept set")
ax2.set_ylim(0, 105)
ax2.set_xlabel("Minimum traceaudit score threshold")
ax2.set_ylabel("Percent (%)")
ax2.set_title("B  Score screening fails to separate misannotation", loc="left", fontweight="bold")
ax2.legend(frameon=False, fontsize=7.5, loc="upper right")
ax2.grid(alpha=0.2)
auc = D["feature_predictive_performance"]["low_traceaudit_score"]["auc_retained_misannotation"]
auc_n = D["feature_predictive_performance"]["n_candidate_keys"]["auc_retained_misannotation"]
ax2.text(0.03, 0.05, f"AUC(low score) = {auc:.3f}\nAUC(candidate keys) = {auc_n:.3f}",
         transform=ax2.transAxes, fontsize=7.5, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cbd5e0"))

fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(OUT / f"fig7_a1_calibration.{ext}", dpi=300, bbox_inches="tight")
print("WROTE fig7_a1_calibration.png|pdf")
