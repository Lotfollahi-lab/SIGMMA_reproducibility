"""Figure 8: gene panel size for every Xenium section we hold.

Panel size is the hard limit on this project. It is not a preference: a CellTypist model built
on a ~2,000-feature scRNA reference degrades badly when only 200-300 of its features are on the
panel, and that is what produced the ovary result where 69% of the tissue was called
macrophage. One dot per section, so within-cohort splits are visible rather than averaged away.
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, json, sys, collections

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
JS = sys.argv[2] if len(sys.argv) > 2 else \
    "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/panel_sizes.json"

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
BIG, SMALL, MUTE, INK = "#1b6ca8", "#c1272d", "#5c6169", "#1a1a1a"
THRESH = 4000
NICE = {"renal_cell_carcinoma": "Renal cell carcinoma", "pediatric_ovary": "Ovary, paediatric",
        "adrenocortical_carcinoma": "Adrenocortical", "whole_embryo": "Whole embryo",
        "glioblastoma": "Glioblastoma", "CTCL": "CTCL", "liver": "Liver", "lung": "Lung",
        "skin": "Skin, AD/psoriasis", "pancreas": "Pancreas, fetal",
        "hest_IDC": "Breast, HEST IDC", "hest_PAAD": "Pancreas, HEST PAAD",
        "hest_LUAD": "Lung, HEST LUAD", "hest_SKCM": "Melanoma, HEST SKCM"}

d = json.load(open(JS))
tis = sorted(d, key=lambda t: -sum(s["cells"] for s in d[t]))
rng = np.random.default_rng(0)

fig = plt.figure(figsize=(7.2, 4.8))
gs = fig.add_gridspec(1, 2, width_ratios=[2.0, 1.0], wspace=0.06)

ax = fig.add_subplot(gs[0])
y = np.arange(len(tis))[::-1]
for i, t in zip(y, tis):
    g = np.array([s["genes"] for s in d[t]], float)
    c = np.array([s["cells"] for s in d[t]], float)
    jit = rng.uniform(-0.17, 0.17, len(g))
    sz = 4 + 26 * (c / max(c.max(), 1))
    ax.scatter(g, i + jit, s=sz, c=[BIG if v >= THRESH else SMALL for v in g],
               alpha=0.75, linewidths=0)
ax.axvline(THRESH, color=INK, lw=0.7, ls="--")
ax.text(THRESH * 0.93, -0.55, "4,000 genes: our CellTypist threshold",
        fontsize=5.9, color=INK, va="bottom", ha="right")
ax.set_xscale("log")
ax.set_xticks([200, 400, 1000, 2000, 5000])
ax.set_xticklabels(["200", "400", "1,000", "2,000", "5,000"])
ax.set_xlim(180, 8000)
ax.set_yticks(y); ax.set_yticklabels([NICE.get(t, t) for t in tis])
ax.set_ylim(-0.7, len(tis) - 0.3)
ax.set_xlabel("Genes on the panel (one dot per section, sized by cells)")
ax.tick_params(axis="y", length=0)
ax.set_title("Gene panel per section", loc="left", pad=6)
hh = [plt.Line2D([], [], marker="o", ls="", color=BIG, ms=5),
      plt.Line2D([], [], marker="o", ls="", color=SMALL, ms=5)]
ax.legend(hh, [f"≥{THRESH:,} genes", f"<{THRESH:,} genes"], frameon=False,
          loc="lower right", handletextpad=0.2)
ax.text(-0.30, 1.05, "A", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

ax = fig.add_subplot(gs[1])
for i, t in zip(y, tis):
    v = d[t]
    tot = sum(s["cells"] for s in v)
    big = sum(s["cells"] for s in v if s["genes"] >= THRESH)
    p = 100 * big / max(tot, 1)
    ax.barh(i, p, height=0.62, color=BIG if p > 0 else SMALL, edgecolor="none")
    ax.barh(i, 100 - p, left=p, height=0.62, color="#e9ebee", edgecolor="none")
    ax.text(102, i, f"{big/1e6:5.2f}M of {tot/1e6:.2f}M", fontsize=5.7, va="center",
            color=INK if p > 0 else MUTE)
ax.set_yticks(y); ax.set_yticklabels([])
ax.set_ylim(-0.7, len(tis) - 0.3)
ax.set_xlim(0, 100); ax.set_xlabel("Cells on a ≥4,000-gene panel (%)")
ax.tick_params(axis="y", length=0)
ax.set_title("Usable fraction", loc="left", pad=6)
ax.text(-0.05, 1.05, "B", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

fig.text(0.08, -0.02,
         "The threshold is ours and it applies to CellTypist, not to annotation in general: its "
         "models are built on ~2,000-feature scRNA references and\ndegrade when only 200-300 of "
         "those features are present. A 400-gene Xenium panel is a normal panel and a person "
         "annotating from markers can use it.\nWhat it cannot support is our automated pipeline "
         "— on the 477-gene ovary, CellTypist called 69% of the tissue macrophage.",
         fontsize=5.7, color=MUTE, va="top")

fig.savefig(f"{OUT}/fig8_gene_panels.pdf")
fig.savefig(f"{OUT}/fig8_gene_panels.png")
print("fig8 written for", len(tis), "tissues")
