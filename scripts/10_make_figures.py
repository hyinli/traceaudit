#!/usr/bin/env python3
"""Generate publication-ready figures from stage 0-2 results (300 dpi PNG + PDF)."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.linewidth": 0.9, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})
BLUE, ORANGE, GRAY, RED = "#2C6E9B", "#E07B39", "#9AA5AE", "#B83B3B"


def save(fig, name):
    fig.savefig(FIG / (name + ".png"))
    fig.savefig(FIG / (name + ".pdf"))
    plt.close(fig)
    print("figure ->", name)


def ci_err(metric):
    lo, hi = metric["ci95_wilson"]
    r = metric["rate"]
    return np.array([max(0.0, r - lo), max(0.0, hi - r)])


def fig1_discrepancy():
    s0 = json.loads((RES / "stage0_stereo_breakdown.json").read_text(encoding="utf-8"))
    full = json.loads((RES / "stage1_full_audit_summary.json").read_text(encoding="utf-8"))["overall"]
    cats = full["discrepancy_counts"]
    order = ["consistent", "stereo_lost_in_deposited_smiles", "stereo_value_conflict",
             "stereo_lost_in_deposited_inchikey", "inchikey_missing_or_invalid", "structure_not_parseable"]
    labels = ["Consistent", "SMILES stereo lost", "Stereo value conflict",
              "InChIKey stereo lost", "Invalid/missing InChIKey", "Unparseable structure"]
    vals = [cats.get(k, 0) for k in order]
    top = s0["stereo_drop_rate_by_massbank_prefix"]
    insts = list(top.items())[:10]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), gridspec_kw={"width_ratios": [1.05, 1]})
    y = np.arange(len(order))[::-1]
    colors = [GRAY, RED, ORANGE, ORANGE, BLUE, BLUE]
    ax1.barh(y, vals, color=colors, height=0.68)
    ax1.set_yticks(y, labels)
    ax1.set_xlabel("Number of annotations (n = 146,624)")
    ax1.set_title("A  InChIKey–SMILES discrepancy categories", loc="left", fontweight="bold")
    for yi, v in zip(y, vals):
        ax1.text(v + 1200, yi, f"{v:,}", va="center", fontsize=8)
    ax1.set_xlim(0, max(vals) * 1.20)

    names = [k.replace("_", " ") for k, _ in insts][::-1]
    rates = [v["rate"] * 100 for _, v in insts][::-1]
    y2 = np.arange(len(names))
    ax2.barh(y2, rates, color=BLUE, height=0.68)
    ax2.set_yticks(y2, [n[:22] for n in names], fontsize=7.5)
    ax2.set_xlabel("SMILES stereo-loss rate among stereo-bearing records (%)")
    ax2.set_title("B  Institutional concentration (top 10)", loc="left", fontweight="bold")
    ax2.axvline(100, color=RED, lw=0.8, ls="--")
    ax2.set_xlim(0, 112)
    for yi, v in zip(y2, rates):
        ax2.text(v + 1.2, yi, f"{v:.0f}%", va="center", fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig1_discrepancy_and_institutions")


def fig2_pubchem():
    d = json.loads((RES / "stage1_pubchem_validation.json").read_text(encoding="utf-8"))
    order = [("control_exact_match", "Control\n(internally consistent)"),
             ("stereo_loss_in_smiles", "SMILES stereo loss\n(dominant class)"),
             ("stereo_value_conflict", "Stereo value conflict"),
             ("stereo_loss_in_inchikey", "InChIKey stereo loss")]
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    x = np.arange(len(order))
    w = 0.35
    for i, (k, lab) in enumerate(order):
        st = d["strata"][k]
        m1 = st["pubchem_agrees_with_deposited"]
        m2 = st["pubchem_agrees_with_smiles_computed"]
        ax.bar(x[i] - w / 2, m1["rate"] * 100, w, yerr=ci_err(m1).reshape(2, 1) * 100,
               color=BLUE, capsize=3, error_kw={"lw": 0.8})
        ax.bar(x[i] + w / 2, m2["rate"] * 100, w, yerr=ci_err(m2).reshape(2, 1) * 100,
               color=ORANGE, capsize=3, error_kw={"lw": 0.8})
        ax.text(x[i] - w / 2, m1["rate"] * 100 + 3, f"{m1['rate']*100:.1f}%", ha="center", fontsize=7.5)
        ax.text(x[i] + w / 2, m2["rate"] * 100 + 3, f"{m2['rate']*100:.1f}%", ha="center", fontsize=7.5)
    ax.set_xticks(x, [lab for _, lab in order], fontsize=8)
    ax.set_ylabel("Agreement with PubChem InChIKey (%, 95% Wilson CI)")
    ax.set_ylim(0, 92)
    ax.legend(["Matches deposited InChIKey", "Matches SMILES-derived InChIKey"], frameon=False, fontsize=8)
    ax.set_title("External authoritative validation (PubChem PUG-REST)", loc="left", fontweight="bold")
    fig.tight_layout()
    save(fig, "fig2_pubchem_validation")


def fig3_ms2():
    d = json.loads((RES / "stage2_ms2_stereo_empirical.json").read_text(encoding="utf-8"))
    a = d["experiment_A_cosine"]
    b = d["experiment_B_leave_one_out"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    # schematic bar of cosine thresholds (exact histogram bin data not stored; show calibrated proportions)
    thr = ["cosine ≥ 0.80", "cosine ≥ 0.90", "cosine ≥ 0.95"]
    cross = [a["cross_ge_0.80"]["rate"] * 100, a["cross_ge_0.90"]["rate"] * 100, a["cross_ge_0.95"]["rate"] * 100]
    same = a["same_ge_0.80"]["rate"] * 100
    x = np.arange(3)
    ax1.bar(x, cross, color=RED, width=0.55, label="Distinct stereoisomers")
    ax1.axhline(same, color=BLUE, ls="--", lw=1.5, label=f"Same-key replicates (≥0.80): {same:.1f}%")
    ax1.set_xticks(x, thr)
    ax1.set_ylabel("Pair fraction (%)")
    ax1.set_ylim(0, 26)
    ax1.set_title("A  MS2 spectral similarity (n = 44,541 cross pairs)", loc="left", fontweight="bold")
    ax1.legend(frameon=False, fontsize=8)
    for xi, v in zip(x, cross):
        ax1.text(xi, v + 0.5, f"{v:.1f}%", ha="center", fontsize=8)

    names = ["Stereo-retained\nindex", "Stereo-stripped\n(random tie-break)", "Stereo-stripped\n(first alphabetical)"]
    ms = [b["stereo_retained_top1_accuracy"], b["stereo_stripped_random_tiebreak_accuracy"],
          b["stereo_stripped_first_alphabetical_accuracy"]]
    vals = [m["rate"] * 100 for m in ms]
    err = np.array([ci_err(m) for m in ms]).T * 100
    bx = np.arange(3)
    ax2.bar(bx, vals, color=[BLUE, ORANGE, GRAY], width=0.55, yerr=err, capsize=3, error_kw={"lw": 0.9})
    ax2.set_xticks(bx, names, fontsize=8)
    ax2.set_ylabel("LOO top-1 full-InChIKey accuracy (%, 95% Wilson CI)")
    ax2.set_ylim(0, 82)
    ax2.set_title("B  Leave-one-out library search (n = 18,277)", loc="left", fontweight="bold")
    for xi, v in zip(bx, vals):
        ax2.text(xi, v + 2.5, f"{v:.1f}%", ha="center", fontsize=8.5)
    ax2.text(0.5, 0.05, f"Δ = {b['accuracy_drop_retained_vs_random']*100:.1f} pp; McNemar p = {b['discordance']['mcnemar_exact_p_display']}",
             transform=ax2.transAxes, ha="center", fontsize=8,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=GRAY, lw=0.7))
    fig.tight_layout()
    save(fig, "fig3_ms2_empirical")


def fig4_metabolights():
    rows = list(csv.DictReader((RES / "stage1_metabolights_audit.csv").open(encoding="utf-8")))
    g = defaultdict(lambda: [0, 0, 0, 0])
    for r in rows:
        s = r["source"].split(":")[1]
        f = json.loads(r["flags"])
        g[s][0] += 1
        g[s][1] += int(f["structure_id_parseable"])
        g[s][2] += int(f["valid_inchikey"])
        g[s][3] += int(f["evidence_or_confidence"])
    studies = sorted(g)
    fig, ax = plt.subplots(figsize=(7.0, 3.7))
    x = np.arange(len(studies))
    w = 0.25
    for j, (idx, lab, col) in enumerate([(1, "Parseable SMILES/InChI", BLUE),
                                         (2, "Valid InChIKey", RED),
                                         (3, "Explicit confidence/reliability", ORANGE)]):
        vals = [g[s][idx] / g[s][0] * 100 for s in studies]
        ax.bar(x + (j - 1) * w, vals, w, color=col, label=lab)
        for xi, v in zip(x + (j - 1) * w, vals):
            ax.text(xi, v + 1.5, f"{v:.1f}%", ha="center", fontsize=7)
    ax.set_xticks(x, studies)
    ax.set_ylabel("Annotation records (%)")
    ax.set_ylim(0, 104)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.set_title("Published study annotation tables (n = 14,333 MAF rows)", loc="left", fontweight="bold")
    fig.tight_layout()
    save(fig, "fig4_metabolights")


if __name__ == "__main__":
    fig1_discrepancy()
    fig2_pubchem()
    fig3_ms2()
    fig4_metabolights()
