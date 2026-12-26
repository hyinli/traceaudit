#!/usr/bin/env python3
"""Generate stage 3 figure: P0 sensitivity and P1 incumbent-baseline comparison."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = ROOT / "figures"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.linewidth": 0.9, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})
BLUE, ORANGE, GRAY, RED = "#2C6E9B", "#E07B39", "#9AA5AE", "#B83B3B"


def main():
    p0 = json.loads((RES / "stage3_p0_sensitivity.json").read_text(encoding="utf-8"))
    p1 = json.loads((RES / "stage3_p1_baselines.json").read_text(encoding="utf-8"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.1))

    names = [k for k in p0["configs"] if k.startswith("cosine_")]
    drops = [p0["configs"][k]["accuracy_drop_pp"] for k in names]
    labels = [k.replace("cosine_bin", "b").replace("_", " / ") for k in names]
    x = np.arange(len(names))
    ax1.bar(x, drops, color=BLUE, width=0.68)
    ax1.axhline(p0["strata_baseline"]["instrument_matched"]["accuracy_drop_pp"],
                color=RED, ls="--", lw=1.3,
                label="Instrument-matched stratum (17.2 pp)")
    ax1.set_xticks(x, labels, rotation=45, ha="right", fontsize=7.2)
    ax1.set_ylabel("Top-1 accuracy drop (percentage points)")
    ax1.set_ylim(0, 31)
    ax1.set_title("A  P0: robustness across 9 cosine configurations", loc="left", fontweight="bold")
    ax1.legend(frameon=False, fontsize=7.5, loc="upper left")
    for xi, v in zip(x, drops):
        ax1.text(xi, v + 0.5, f"{v:.1f}", ha="center", fontsize=7)

    b1 = p1["baselines"]["B1_massbank_formula_only_validator"]
    b4 = p1["baselines"]["B4_maf_format_vs_traceability"]
    groups = ["MassBank main class\n(8,512 records)", "MetaboLights MAF\n(14,333 rows)"]
    inc = [b1["pass_main_class_smiles_stereo_loss"]["rate"] * 100,
           b4["format_level_required_columns_present"]["rate"] * 100]
    new = [b1["traceaudit_flags_main_class"]["rate"] * 100,
           (1 - b4["minimal_reporting_fields"]["rate"]) * 100]
    x2 = np.arange(2); w = 0.34
    ax2.bar(x2 - w / 2, inc, w, color=GRAY, label="Incumbent format/formula check (pass)")
    ax2.bar(x2 + w / 2, new, w, color=RED, label="traceaudit defect detection")
    for i in range(2):
        ax2.text(x2[i] - w / 2, inc[i] + 2, f"{inc[i]:.1f}%", ha="center", fontsize=8)
        ax2.text(x2[i] + w / 2, new[i] + 2, f"{new[i]:.1f}%", ha="center", fontsize=8)
    ax2.set_xticks(x2, groups, fontsize=8)
    ax2.set_ylabel("Record fraction (%)")
    ax2.set_ylim(0, 132)
    ax2.set_title("B  P1: incremental detection over incumbent checks", loc="left", fontweight="bold")
    ax2.legend(frameon=False, fontsize=7.2, loc="upper center", ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "fig5_stage3_enhancement.png")
    fig.savefig(FIG / "fig5_stage3_enhancement.pdf")
    plt.close(fig)
    print("figure -> fig5_stage3_enhancement")


if __name__ == "__main__":
    main()
