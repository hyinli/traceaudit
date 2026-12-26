"""Figure 6: R_repro across GNPS2 libraries and defect propagation."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
D = json.loads((ROOT / "results" / "stage4_r_repro.json").read_text(encoding="utf-8"))
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300})


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), gridspec_kw={"width_ratios": [1.45, 1]})

# Panel A: aggregate metrics + top libraries
libs = [(k, v) for k, v in D["by_library"].items() if k not in ("MASSBANK", "MASSBANKEU", "MONA")][:8]
w = 0.36
y = np.arange(len(libs))
ax1.barh(y + w / 2, [v["R_repro_stereo"]["rate"] * 100 for _, v in libs], w, color="#2b6cb0", label="Stereo-key agreement")
ax1.barh(y - w / 2, [v["R_repro_name"]["rate"] * 100 for _, v in libs], w, color="#dd6b20", label="Name agreement")
ax1.set_yticks(y)
ax1.set_yticklabels([k[:28] for k, _ in libs], fontsize=7.5)
ax1.invert_yaxis()
ax1.set_xlim(0, 105)
ax1.set_xlabel("Cross-source reproducibility (%)")
ax1.set_title("A  R_repro by GNPS2 library (excluding direct imports)", loc="left", fontweight="bold")
ax1.legend(frameon=False, fontsize=7.5, loc="upper right", bbox_to_anchor=(1.0, 1.13), ncol=2)
ax1.grid(axis="x", alpha=0.2)

# Panel B: defect propagation
cats = ["MassBank\nstereo-bearing key", "MassBank\nstereo-stripped key", "Neither"]
ind = D["defect_propagation"]["independent"]
imp = D["defect_propagation"]["import_control"]
x2 = np.arange(3)
b1 = [ind["gnps2_matches_massbank_stereo_bearing_key"]["rate"] * 100,
      ind["gnps2_matches_massbank_stereo_stripped_key"]["rate"] * 100,
      ind["gnps2_matches_neither"]["rate"] * 100]
b2 = [imp["gnps2_matches_massbank_stereo_bearing_key"]["rate"] * 100,
      imp["gnps2_matches_massbank_stereo_stripped_key"]["rate"] * 100,
      imp["gnps2_matches_neither"]["rate"] * 100]
ax2.bar(x2 - w / 2, b1, w, color="#2b6cb0", label="Independent GNPS2 libs")
ax2.bar(x2 + w / 2, b2, w, color="#718096", label="GNPS2 import libs")
ax2.set_xticks(x2)
ax2.set_xticklabels(cats, fontsize=7.5)
ax2.set_ylim(0, 100)
ax2.set_ylabel("Fraction of shared connectivity keys (%)")
ax2.set_title("B  Fate of MassBank SMILES-stereo-loss defects", loc="left", fontweight="bold")
ax2.legend(frameon=False, fontsize=7.5, loc="upper right")
ax2.grid(axis="y", alpha=0.2)

fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(OUT / f"fig6_r_repro.{ext}", dpi=300, bbox_inches="tight")
print("WROTE fig6_r_repro.png|pdf")
