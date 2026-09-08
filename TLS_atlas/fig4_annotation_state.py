"""Figure 4: one stacked bar per cohort - manual, CellTypist agreement, or nothing.

Reads annotation_final/annotation_summary.tsv where a run exists, so it refreshes itself as
cohorts complete. Cohorts with no CellTypist run fall back to DECLARED, whose every number is
sourced in the comment beside it.
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, pandas as pd, os, sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
SUMMARY = sys.argv[2] if len(sys.argv) > 2 else \
    "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation_final/annotation_summary.tsv"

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
MANUAL, AGREE, NONE = "#2f6f4e", "#1b6ca8", "#dfe2e6"
INK, MUTE = "#1a1a1a", "#5c6169"

# display name, key in the summary, population, manual, agreement, none, note
# population = the object the pipeline will consume for that cohort; corpus cells where none.
DECLARED = [
 ("Liver, AIH/PBC/PSC",      "liver",                10436039, None, None, None, "L3_annot, 28 labels"),
 ("CTCL, mycosis fungoides", "CTCL",                  3789030, None, None, None, "majority_reference, 58"),
 ("Renal cell carcinoma",    "renal_cell_carcinoma",  3092679, None, None, None, "level_3_cell_type, 24"),
 ("Skin, AD/psoriasis",      "skin",                   910640, None, None, None, "lvl5_annotation, 92"),
 ("Lung",                    None,                   28335185, 28335185, 0, 0, "cellassign, no CellTypist run"),
 ("Glioblastoma",            None,                    1749542,  1749542, 0, 0, "label transfer, no run"),
 ("Adrenocortical",          None,                     472111,   472111, 0, 0, "broad, 5 labels, no run"),
 ("Pancreas, fetal",         None,                   20056774,        0, 0, 20056774, "no annotation"),
 ("Whole embryo",            None,                    7682438,        0, 0,  7682438, "no annotation"),
 ("Ovary, paediatric",       None,                    6378731,        0, 0,  6378731, "no annotation"),
 ("Breast, HEST IDC",        None,                    1727997,        0, 0,  1727997, "no annotation"),
 ("Pancreas, HEST PAAD",     None,                     513237,        0, 0,   513237, "no annotation"),
 ("Lung, HEST LUAD",         None,                     305495,        0, 0,   305495, "no annotation"),
 ("Melanoma, HEST SKCM",     None,                     192628,        0, 0,   192628, "no annotation"),
]

live = {}
if os.path.exists(SUMMARY):
    s = pd.read_csv(SUMMARY, sep="\t")
    for _, r in s.iterrows():
        live[r["cohort"]] = (int(r["cells"]), int(r["manual"]),
                             int(r["celltypist_agreement"]), int(r["none"]))
    print("loaded", len(live), "cohorts from", SUMMARY)
else:
    print("NO SUMMARY at", SUMMARY, "- run cohorts shown as pending")

ROWS, PENDING = [], []
for name, key, pop, man, agr, non, note in DECLARED:
    if key and key in live:
        pop, man, agr, non = live[key]
    elif key:
        PENDING.append(name); man = agr = non = None
    ROWS.append((name, pop, man, agr, non, note))

fig, ax = plt.subplots(figsize=(7.2, 3.9))
y = np.arange(len(ROWS))[::-1]
XT = 103

for i, (name, pop, man, agr, non, note) in zip(y, ROWS):
    if man is None:
        ax.barh(i, 100, height=0.62, color="white", edgecolor="#c3c7cd",
                linewidth=0.5, hatch="////", zorder=2)
        ax.text(XT, i, f"{pop:,}   run pending", va="center", fontsize=5.9, color=MUTE)
        continue
    pm, pa, pn = 100*man/pop, 100*agr/pop, 100*non/pop
    ax.barh(i, pm, height=0.62, color=MANUAL, edgecolor="none", zorder=3)
    ax.barh(i, pa, left=pm, height=0.62, color=AGREE, edgecolor="none", zorder=3)
    ax.barh(i, pn, left=pm+pa, height=0.62, color=NONE, edgecolor="none", zorder=3)
    for v, x0, c in ((pm, 0, "white"), (pa, pm, "white"), (pn, pm+pa, MUTE)):
        if v >= 7:
            ax.text(x0 + v/2, i, f"{v:.0f}%", va="center", ha="center",
                    fontsize=5.9, color=c, zorder=4)
    ax.text(XT, i, f"{pop:,}   {note}", va="center", fontsize=5.9, color=INK)

ax.set_yticks(y); ax.set_yticklabels([r[0] for r in ROWS])
ax.set_xlim(0, 100); ax.set_xlabel("Percentage of cells")
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xticklabels(["0", "25", "50", "75", "100"])
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.7, len(ROWS) - 0.3)
ax.text(XT, len(ROWS) - 0.35, "cells in cohort", fontsize=6.2, color=INK, va="center")
ax.set_title("Annotation available per cohort", loc="left", pad=6)

hh = [Rectangle((0,0),1,1, fc=c, ec="none") for c in (MANUAL, AGREE, NONE)] + \
     [Rectangle((0,0),1,1, fc="white", ec="#c3c7cd", lw=0.5, hatch="////")]
fig.legend(hh, ["manual annotation", "CellTypist model agreement",
                "no annotation", "CellTypist run pending"],
           frameon=False, loc="lower center", ncol=4, bbox_to_anchor=(0.45, -0.13),
           handlelength=1.1, handleheight=0.9, columnspacing=1.5)
fig.text(0.08, -0.125,
         "Agreement = ≥2 of the primary models land on the same broad class. "
         "Cells_Human_Tonsil is recorded but never votes.\n"
         "Manual is never overwritten. Cohort size is the object the pipeline consumes, "
         "or corpus cells where there is no annotation object.",
         fontsize=5.7, color=MUTE, va="top")

fig.savefig(f"{OUT}/fig4_annotation_state.pdf")
fig.savefig(f"{OUT}/fig4_annotation_state.png")
print("fig4 done; pending:", PENDING)
