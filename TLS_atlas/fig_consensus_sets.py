"""Two figures, one per named cell set.

  fig_consensus_core.pdf       CONSENSUS_CORE      3 annotations, >=2 agree
  fig_consensus_extended.pdf   CONSENSUS_EXTENDED  >=2 annotations, >=2 agree
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, pandas as pd, os, sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
D = sys.argv[2] if len(sys.argv) > 2 else \
    "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/consensus_sets"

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
IN, EXTRA, OUTC, INK, MUTE = "#2f6f4e", "#1b6ca8", "#dfe2e6", "#1a1a1a", "#5c6169"
NICE = {"liver": "Liver", "renal_cell_carcinoma": "Renal cell carcinoma",
        "glioblastoma": "Glioblastoma", "skin": "Skin, AD/psoriasis", "CTCL": "CTCL",
        "lung": "Lung", "adrenocortical_carcinoma": "Adrenocortical",
        "pediatric_ovary": "Ovary, paediatric"}
PAL = {"T": "#1b6ca8", "B": "#2f6f4e", "plasma": "#7fb069", "NK/ILC": "#5bc0be",
       "monocyte/macrophage": "#e8a33d", "DC": "#f2c14e", "mast": "#d9a5b3",
       "epithelial/keratinocyte": "#c1272d", "fibroblast": "#8a6fa8",
       "endothelial": "#4a7ba7", "neural/glial": "#6b4f3f", "muscle": "#a89f91",
       "erythroid": "#e07a5f", "progenitor/stem": "#b0b7c3", "other": "#c9ccd1"}

s = pd.read_csv(f"{D}/consensus_sets_summary.tsv", sep="\t")
comp = pd.read_csv(f"{D}/consensus_composition.tsv", sep="\t")
s = s.sort_values("cells", ascending=False).reset_index(drop=True)


def draw(setname, col_in, title, fname, split_core=False):
    sub = s.copy()
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.18, 1.0], wspace=0.30)

    # A: how much of each cohort is in the set
    ax = fig.add_subplot(gs[0])
    y = np.arange(len(sub))[::-1]
    for i, r in zip(y, sub.itertuples()):
        n = r.cells
        if split_core:
            a, b = r.core, r.extended_only
        else:
            a, b = getattr(r, col_in), 0
        rest = n - a - b
        x = 0.0
        for v, c in ((100*a/n, IN), (100*b/n, EXTRA), (100*rest/n, OUTC)):
            if v > 0:
                ax.barh(i, v, left=x, height=0.62, color=c, edgecolor="none")
                if v >= 10:
                    ax.text(x + v/2, i, f"{v:.0f}", va="center", ha="center", fontsize=5.9,
                            color="white" if c is not OUTC else MUTE)
                x += v
        tot = a + b
        ax.text(101.5, i, f"{tot:,}", va="center", fontsize=5.9,
                color=INK if tot else MUTE)
    ax.set_yticks(y); ax.set_yticklabels([NICE.get(c, c) for c in sub["cohort"]])
    ax.set_ylim(-0.7, len(sub) - 0.3)
    ax.set_xlim(0, 100); ax.set_xlabel("Percentage of cells in cohort")
    ax.tick_params(axis="y", length=0)
    ax.text(101.5, len(sub) - 0.35, "cells in set", fontsize=6.2, color=INK, va="center")
    ax.set_title(f"{setname}: coverage", loc="left", pad=6)
    if split_core:
        hh = [Rectangle((0,0),1,1, fc=c, ec="none") for c in (IN, EXTRA, OUTC)]
        lab = ["also in CONSENSUS_CORE", "added by CONSENSUS_EXTENDED", "no agreement"]
    else:
        hh = [Rectangle((0,0),1,1, fc=c, ec="none") for c in (IN, OUTC)]
        lab = ["in set", "not in set"]
    ax.legend(hh, lab, frameon=False, loc="upper center", ncol=1,
              bbox_to_anchor=(0.42, -0.12), handlelength=1.1, handleheight=0.9)
    ax.text(-0.40, 1.05, "A", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

    # B: what cell types the set contains
    ax = fig.add_subplot(gs[1])
    cc = comp[comp["set"] == ("core" if not split_core else "extended")]
    piv = cc.pivot_table(index="cohort", columns="broad", values="cells",
                         aggfunc="sum").fillna(0)
    # same row order and count as panel A, so the two panels read across
    piv = piv.reindex(sub["cohort"].tolist()).fillna(0.0)
    order = piv.sum(axis=0).sort_values(ascending=False).index.tolist()
    piv = piv[order]
    tot = piv.sum(axis=1)
    pct = piv.div(tot.where(tot > 0, 1), axis=0) * 100
    yy = np.arange(len(pct))[::-1]
    for i, (cname, row) in zip(yy, pct.iterrows()):
        if tot[cname] == 0:
            ax.text(50, i, "not in this set", va="center", ha="center",
                    fontsize=5.8, color=MUTE)
            continue
        x = 0.0
        for b in order:
            v = row[b]
            if v <= 0: continue
            ax.barh(i, v, left=x, height=0.62, color=PAL.get(b, "#c9ccd1"), edgecolor="none")
            if v >= 12:
                ax.text(x + v/2, i, f"{v:.0f}", va="center", ha="center", fontsize=5.6,
                        color="white")
            x += v
    ax.set_yticks(yy); ax.set_yticklabels([])
    ax.set_ylim(-0.7, len(pct) - 0.3)
    ax.set_xlim(0, 100); ax.set_xlabel("Composition of the set (%)")
    ax.tick_params(axis="y", length=0)
    ax.set_title("Cell types in the set", loc="left", pad=6)
    hh = [Rectangle((0,0),1,1, fc=PAL.get(b, "#c9ccd1"), ec="none") for b in order[:10]]
    ax.legend(hh, order[:10], frameon=False, loc="upper center", ncol=2,
              bbox_to_anchor=(0.5, -0.12), handlelength=1.0, handleheight=0.9,
              columnspacing=0.9, labelspacing=0.28, fontsize=6.0)
    ax.text(-0.08, 1.05, "B", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

    fig.suptitle(title, x=0.09, ha="left", fontsize=9, y=1.02)
    fig.savefig(f"{OUT}/{fname}.pdf")
    fig.savefig(f"{OUT}/{fname}.png")
    plt.close(fig)
    print("wrote", fname)


draw("CONSENSUS_CORE", "core",
     "CONSENSUS_CORE  ·  three annotations present, at least two agree",
     "fig_consensus_core")
draw("CONSENSUS_EXTENDED", "extended",
     "CONSENSUS_EXTENDED  ·  at least two annotations present, at least two agree",
     "fig_consensus_extended", split_core=True)


# ---------------------------------------------------------------- CONSENSUS_USABLE
# Different question from CORE/EXTENDED: not "do the methods agree" but "what annotation do we
# actually have to work with". Panel A therefore splits by SOURCE (manual vs CellTypist fill),
# not by agreement.
fig = plt.figure(figsize=(7.2, 4.6))
gs = fig.add_gridspec(1, 2, width_ratios=[1.18, 1.0], wspace=0.30)
MAN_C, CT_C = "#2f6f4e", "#e8a33d"

ax = fig.add_subplot(gs[0])
y = np.arange(len(s))[::-1]
for i, r in zip(y, s.itertuples()):
    n = r.cells
    a, b = r.usable_manual, r.usable_celltypist
    rest = n - a - b
    x = 0.0
    for v, c in ((100*a/n, MAN_C), (100*b/n, CT_C), (100*rest/n, OUTC)):
        if v > 0:
            ax.barh(i, v, left=x, height=0.62, color=c, edgecolor="none")
            if v >= 10:
                ax.text(x + v/2, i, f"{v:.0f}", va="center", ha="center", fontsize=5.9,
                        color="white" if c is not OUTC else MUTE)
            x += v
    ax.text(101.5, i, f"{a+b:,}", va="center", fontsize=5.9,
            color=INK if (a+b) else MUTE)
ax.set_yticks(y); ax.set_yticklabels([NICE.get(c, c) for c in s["cohort"]])
ax.set_ylim(-0.7, len(s) - 0.3)
ax.set_xlim(0, 100); ax.set_xlabel("Percentage of cells in cohort")
ax.tick_params(axis="y", length=0)
ax.text(101.5, len(s) - 0.35, "cells in set", fontsize=6.2, color=INK, va="center")
ax.set_title("CONSENSUS_USABLE: coverage and source", loc="left", pad=6)
hh = [Rectangle((0,0),1,1, fc=c, ec="none") for c in (MAN_C, CT_C, OUTC)]
ax.legend(hh, ["manual annotation, taken as given",
               "no manual, filled by CellTypist agreement",
               "no usable annotation"],
          frameon=False, loc="upper center", ncol=1, bbox_to_anchor=(0.42, -0.12),
          handlelength=1.1, handleheight=0.9)
ax.text(-0.40, 1.05, "A", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

ax = fig.add_subplot(gs[1])
cc = comp[comp["set"] == "usable"]
piv = cc.pivot_table(index="cohort", columns="broad", values="cells", aggfunc="sum").fillna(0)
piv = piv.reindex(s["cohort"].tolist()).fillna(0.0)
order = piv.sum(axis=0).sort_values(ascending=False).index.tolist()
piv = piv[order]
tot = piv.sum(axis=1)
pct = piv.div(tot.where(tot > 0, 1), axis=0) * 100
yy = np.arange(len(pct))[::-1]
for i, (cname, row) in zip(yy, pct.iterrows()):
    if tot[cname] == 0:
        ax.text(50, i, "not in this set", va="center", ha="center", fontsize=5.8, color=MUTE)
        continue
    x = 0.0
    for b in order:
        v = row[b]
        if v <= 0: continue
        ax.barh(i, v, left=x, height=0.62, color=PAL.get(b, "#c9ccd1"), edgecolor="none")
        if v >= 12:
            ax.text(x + v/2, i, f"{v:.0f}", va="center", ha="center", fontsize=5.6, color="white")
        x += v
ax.set_yticks(yy); ax.set_yticklabels([])
ax.set_ylim(-0.7, len(pct) - 0.3)
ax.set_xlim(0, 100); ax.set_xlabel("Composition of the set (%)")
ax.tick_params(axis="y", length=0)
ax.set_title("Cell types in the set", loc="left", pad=6)
hh = [Rectangle((0,0),1,1, fc=PAL.get(b, "#c9ccd1"), ec="none") for b in order[:10]]
ax.legend(hh, order[:10], frameon=False, loc="upper center", ncol=2,
          bbox_to_anchor=(0.5, -0.12), handlelength=1.0, handleheight=0.9,
          columnspacing=0.9, labelspacing=0.28, fontsize=6.0)
ax.text(-0.08, 1.05, "B", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

fig.suptitle("CONSENSUS_USABLE  \u00b7  every manually annotated cell, plus every cell "
             "CellTypist is confident about", x=0.09, ha="left", fontsize=9, y=1.02)
fig.savefig(f"{OUT}/fig_consensus_usable.pdf")
fig.savefig(f"{OUT}/fig_consensus_usable.png")
plt.close(fig)
print("wrote fig_consensus_usable")
