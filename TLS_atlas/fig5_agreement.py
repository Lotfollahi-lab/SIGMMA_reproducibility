"""Figure 5: does letting every model vote help, or does per-category eligibility?

Compares two context-aware consensus rules on identical cells:
  all-vote    every eligible model votes on every category; winner needs >=2 votes
  eligibility a model may only count toward or against a category its label space can
              express; support = votes / eligible voters
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, pandas as pd, sys
from matplotlib.transforms import blended_transform_factory

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
D = sys.argv[2] if len(sys.argv) > 2 else \
    "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation_final"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7.5, "axes.titlesize": 8,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "figure.dpi": 300, "savefig.dpi": 400, "savefig.bbox": "tight",
})
BASE, ELIG, WARN, MUTE, INK = "#b9bdc4", "#1b6ca8", "#c1272d", "#5c6169", "#1a1a1a"
AGREE_C = "#2f6f4e"
NICE = {"CTCL": "CTCL", "liver": "Liver", "renal_cell_carcinoma": "Renal cell carcinoma",
        "skin": "Skin, AD/psoriasis", "glioblastoma": "Glioblastoma",
        "adrenocortical_carcinoma": "Adrenocortical", "pediatric_ovary": "Ovary, paediatric"}

b = pd.read_csv(f"{D}/agreement_baseline_allvote.tsv", sep="\t").set_index("cohort")
e = pd.read_csv(f"{D}/agreement_manual_vs_context_eligible.tsv", sep="\t").set_index("cohort")
coh = [c for c in e.index if e.loc[c, "comparable"] > 0]
coh = sorted(coh, key=lambda c: -e.loc[c, "cells"])

fig = plt.figure(figsize=(7.2, 4.9))
gs = fig.add_gridspec(2, 1, height_ratios=[1.55, 1.0], hspace=0.55)

# ---- A: one fixed denominator, every cell in the cohort. Nothing can move underneath.
ax = fig.add_subplot(gs[0])
DIS, UND = "#c1272d", "#dfe2e6"
rules = [("all-vote", b, BASE), ("eligibility-aware", e, ELIG)]
y, lab = [], []
pos = 0.0
for c in coh:
    for k, (rname, tab, _col) in enumerate(rules):
        n = tab.loc[c, "cells"]; ag = tab.loc[c, "agree"]
        dis = max(tab.loc[c, "comparable"] - ag, 0)
        und = n - ag - dis
        x = 0.0
        for v, col in ((100*ag/n, AGREE_C), (100*dis/n, DIS), (100*und/n, UND)):
            ax.barh(pos, v, left=x, height=0.62, color=col, edgecolor="none")
            if v >= 9:
                ax.text(x + v/2, pos, f"{v:.0f}", va="center", ha="center", fontsize=5.8,
                        color="white" if col in (AGREE_C, DIS) else MUTE)
            x += v
        ax.text(101.5, pos, f"{ag:,}", va="center", fontsize=5.7,
                color=INK if k else MUTE)
        y.append(pos); lab.append(rname)
        pos -= 1.0
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    ax.text(-0.205, pos + 1.5, NICE.get(c, c), transform=tr, ha="right", va="center",
            fontsize=7, color=INK)
    pos -= 0.55
ax.set_yticks(y); ax.set_yticklabels([l.replace("eligibility-aware", "eligibility") for l in lab],
                                      fontsize=6.2, color=MUTE)
ax.set_xlim(0, 100); ax.set_xlabel("Percentage of all cells in the cohort")
ax.tick_params(axis="y", length=0)
ax.set_ylim(pos + 0.4, 0.7)
ax.text(101.5, 0.72, "cells agreeing", fontsize=6.2, color=INK, va="center")
ax.set_title("Agreement with manual, over every cell in the cohort", loc="left", pad=6)
hh = [Rectangle((0,0),1,1, fc=k, ec="none") for k in (AGREE_C, DIS, UND)]
ax.legend(hh, ["agree", "disagree", "undecided or manual not comparable"],
          frameon=False, loc="upper center", ncol=3, bbox_to_anchor=(0.45, -0.13),
          handlelength=1.1, handleheight=0.9, columnspacing=1.5)
ax.text(-0.30, 1.04, "A", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

# ---- B: the cost of the fix
ax = fig.add_subplot(gs[1])
yy = np.arange(len(coh))[::-1]
frac = [100*e.loc[c, "sole_source"]/e.loc[c, "cells"] for c in coh]
ax.barh(yy, frac, height=0.6, color=[WARN if v > 40 else ELIG for v in frac])
for i, (c, v) in zip(yy, zip(coh, frac)):
    ax.text(v + 1.2, i, f"{v:.0f}%   {int(e.loc[c,'sole_source']):,} cells", va="center",
            fontsize=5.8, color=WARN if v > 40 else MUTE)
ax.set_yticks(yy); ax.set_yticklabels([NICE.get(c, c) for c in coh])
ax.set_xlim(0, 100); ax.set_xlabel("Calls resting on a single eligible model (%)")
ax.tick_params(axis="y", length=0)
ax.set_title("Cost of eligibility: where one model decides alone", loc="left", pad=6)
ax.text(-0.30, 1.06, "B", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

fig.text(0.08, -0.02,
         "Both rules use the same role-assigned models per cohort; Cells_Human_Tonsil is recorded but never votes.\n"
         "One denominator throughout: every cell in the cohort. Eligibility converts undecided cells into calls, so the\n"
         "grey shrinks and both green and red grow. Glioblastoma gains 720k agreeing cells, but 66% of its calls then\n"
         "rest on Developing_Human_Brain alone, which matches only 389 of the panel's genes.",
         fontsize=5.7, color=MUTE, va="top")

fig.savefig(f"{OUT}/fig5_agreement.pdf")
fig.savefig(f"{OUT}/fig5_agreement.png")
print("fig5 rewritten")
