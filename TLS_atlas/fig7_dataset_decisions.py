"""Figure 7: every dataset in the corpus, what annotation it has, which consensus set it
reaches, and the reason when it reaches none.

The point of the figure is the RIGHT-HAND COLUMN. Every exclusion here is a measured fact with
a cause, not a choice, and the causes are different from each other: a missing annotation, a
broken join, a gene panel too small, or cells that were never in the inherited run.
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, pandas as pd, os, sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
SUM = sys.argv[2] if len(sys.argv) > 2 else \
    "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/consensus_sets/consensus_sets_summary.tsv"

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
OK, NO, MUTE, INK = "#2f6f4e", "#c9ccd1", "#5c6169", "#1a1a1a"
C_CORE, C_EXT, C_USE = "#2f6f4e", "#1b6ca8", "#e8a33d"

# name, corpus cells, (manual, allmodels, context), reason it is not in CONSENSUS_CORE
DATASETS = [
 ("Pancreas, fetal",        20056774, (0,0,0), "no annotation; owner's object path is dead;\nTERRA embargo on all but 12 samples"),
 ("Lung",                   12392549, (0,1,1), "manual is of DIFFERENT physical sections\n(serial cuts); 14 of 16 sections are 289 genes"),
 ("Liver, AIH/PBC/PSC",     10077413, (1,1,1), ""),
 ("Whole embryo",            7682438, (0,0,0), "no annotation; matches am74's run only at\ndonor level, not section"),
 ("Ovary, paediatric",       6378731, (0,0,1), "no manual annotation and no owner;\n477-gene panel in all 55 sections"),
 ("Glioblastoma",            6375063, (1,1,1), ""),
 ("Renal cell carcinoma",    4543275, (1,1,1), ""),
 ("CTCL, mycosis fungoides", 2926601, (1,1,1), ""),
 ("Adrenocortical",          2020107, (0,0,1), "manual covers 4 of 22 sections and its cell ids\nare a row index that does not join to ours"),
 ("Breast, HEST IDC",        1727997, (0,0,0), "public data, no annotation; 272-302 genes"),
 ("Skin, AD/psoriasis",      1170102, (1,1,1), ""),
 ("Pancreas, HEST PAAD",      513237, (0,0,0), "public data, no annotation; 371-468 genes"),
 ("Lung, HEST LUAD",          305495, (0,0,0), "public data, no annotation; 372-470 genes"),
 ("Melanoma, HEST SKCM",      192628, (0,0,0), "public data, no annotation; 278-376 genes"),
]
KEY = {"Liver, AIH/PBC/PSC": "liver", "Renal cell carcinoma": "renal_cell_carcinoma",
       "Glioblastoma": "glioblastoma", "Skin, AD/psoriasis": "skin",
       "CTCL, mycosis fungoides": "CTCL", "Lung": "lung",
       "Adrenocortical": "adrenocortical_carcinoma", "Ovary, paediatric": "pediatric_ovary"}

s = pd.read_csv(SUM, sep="\t").set_index("cohort")

fig = plt.figure(figsize=(7.2, 5.0))
ax = fig.add_axes([0.0, 0.0, 1.0, 1.0]); ax.set_axis_off()
n = len(DATASETS)
y0, dy = 0.855, 0.056
X_DOT = [0.335, 0.362, 0.389]
X_BAR, BARW = 0.435, 0.16
X_REASON = 0.635

ax.text(0.305, y0 + 0.055, "annotations", fontsize=6.6, color=INK, ha="center")
for x, lab in zip(X_DOT, ["man", "all", "ctx"]):
    ax.text(x, y0 + 0.030, lab, fontsize=5.8, color=MUTE, ha="center")
ax.text(X_BAR, y0 + 0.055, "% of cells reaching each set", fontsize=6.6, color=INK)
ax.text(X_REASON, y0 + 0.055, "why it does not reach CONSENSUS_CORE", fontsize=6.6, color=INK)

for i, (name, cells, av, reason) in enumerate(DATASETS):
    y = y0 - i * dy
    ax.text(0.285, y, name, fontsize=7, ha="right", va="center", color=INK)
    ax.text(0.285, y - 0.020, f"{cells:,} cells", fontsize=5.6, ha="right",
            va="center", color=MUTE)
    for x, a in zip(X_DOT, av):
        ax.plot(x, y, marker="o", ms=5.2, mfc=OK if a else "white",
                mec=OK if a else "#b0b5bd", mew=0.8)
    k = KEY.get(name)
    if k and k in s.index:
        r = s.loc[k]
        for j, (col, c) in enumerate((("core_pct", C_CORE), ("extended_pct", C_EXT),
                                      ("usable_pct", C_USE))):
            v = float(r[col]) if pd.notna(r[col]) else 0.0
            yy = y + 0.017 - j * 0.017
            ax.add_patch(Rectangle((X_BAR, yy - 0.006), BARW * v / 100, 0.012,
                                   fc=c, ec="none"))
            ax.text(X_BAR + BARW * v / 100 + 0.004, yy, f"{v:.0f}", fontsize=5.2,
                    va="center", color=c if v >= 1 else "#b0b5bd")
    else:
        ax.text(X_BAR, y, "not run", fontsize=5.8, va="center", color=MUTE, style="italic")
    if reason:
        ax.text(X_REASON, y, reason, fontsize=5.6, va="center", color="#c1272d")
    else:
        ax.text(X_REASON, y, "in all three sets", fontsize=5.8, va="center", color=OK)

yb = y0 - n * dy - 0.045
ax.plot(X_DOT[0], yb, marker="o", ms=5.2, mfc=OK, mec=OK, mew=0.8)
ax.text(X_DOT[0] + 0.012, yb, "annotation present", fontsize=6, va="center", color=MUTE)
ax.plot(X_DOT[0] + 0.205, yb, marker="o", ms=5.2, mfc="white", mec="#b0b5bd", mew=0.8)
ax.text(X_DOT[0] + 0.217, yb, "absent", fontsize=6, va="center", color=MUTE)
y2 = yb - 0.032
for k, (c, lab) in enumerate(((C_CORE, "CONSENSUS_CORE"), (C_EXT, "CONSENSUS_EXTENDED"),
                              (C_USE, "CONSENSUS_USABLE"))):
    x = X_DOT[0] - 0.06 + k * 0.205
    ax.add_patch(Rectangle((x, y2 - 0.006), 0.020, 0.012, fc=c, ec="none"))
    ax.text(x + 0.026, y2, lab, fontsize=6, va="center", color=MUTE)
ax.text(0.02, y2 - 0.038,
        "man = manual annotation   all = naive vote over all CellTypist models   "
        "ctx = context-aware consensus\n"
        "Six datasets were never run: four are public HEST sets with no annotation and small "
        "panels, one is under embargo, one has no annotation and no owner.",
        fontsize=5.7, color=MUTE, va="top")
ax.text(0.02, 0.995, "Every dataset in the corpus, and why each is or is not usable",
        fontsize=9.5, color=INK, va="top", fontweight="bold")
ax.set_xlim(0, 1); ax.set_ylim(yb - 0.115, 1.01)

fig.savefig(f"{OUT}/fig7_dataset_decisions.pdf")
fig.savefig(f"{OUT}/fig7_dataset_decisions.png")
print("fig7 written")
