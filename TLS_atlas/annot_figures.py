"""Three figures on the annotation state of the 14-tissue Xenium corpus.

Every number is measured, sourced as follows:
  corpus cells/sections   corpus_sections_all.csv (D29), count_cells.py
  manual annotation       manual_labels_by_tissue.py, DATA_SUMMARY.md 2026-09-02/03
  CellTypist coverage     celltypist/coverage.tsv (am74's 49-model run)
  section overlap         exact name match, corpus_sections_all.csv x coverage.tsv
  relevant-model run      celltypist_ctcl_smoke.parquet
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "."

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7.5, "axes.titlesize": 8,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "figure.dpi": 300, "savefig.dpi": 400, "savefig.bbox": "tight",
})

USABLE, ZERO, UNRES, NONE = "#1b6ca8", "#c1272d", "#e8a33d", "#c9ccd1"
GREY, INK, MUTE = "#8a8f98", "#1a1a1a", "#5c6169"

def lab(ax, s, x=-0.16, y=1.06):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9.5, fontweight="bold",
            va="bottom", ha="right", color=INK)

def M(v):
    return f"{v/1e6:.2f}M" if v >= 1e6 else (f"{v/1e3:.0f}k" if v >= 1e3 else str(int(v)))

# ---------------------------------------------------------------- data
# name, sections, corpus cells, manual cells, label column, n labels, B cells, lymphoid %, status
COH = [
 ("Pancreas, fetal",        51, 20056774,        0, "none",              0,   None, None, NONE),
 ("Lung",                   16, 12392549, 28335185, "cellassign_pred_max",38, 1548252, 30.5, USABLE),
 ("Liver, AIH/PBC/PSC",     40, 10077413, 10436039, "L3_annot",          28,   53751, 8.18, USABLE),
 ("Whole embryo",           20,  7682438,        0, "none",              0,   None, None, NONE),
 ("Ovary, paediatric",      55,  6378731,        0, "none",              0,   None, None, NONE),
 ("Glioblastoma",           19,  6375063,  1749542, "label transfer",    24,       0, 0.0, ZERO),
 ("Renal cell carcinoma",   54,  4543275,  2476918, "level_3_cell_type", 24,   24542, 8.6, USABLE),
 ("CTCL, mycosis fungoides",78,  2926601,  3788850, "majority_reference",58,  116241, 32.45, USABLE),
 ("Adrenocortical",         22,  2020107,   472111, "broad",              5,   None, 0.94, UNRES),
 ("Breast, HEST IDC",        4,  1727997,        0, "none",              0,   None, None, NONE),
 ("Skin, AD/psoriasis",     84,  1170102,   439793, "lvl5_annotation",   92,      80, 0.01, ZERO),
 ("Pancreas, HEST PAAD",     3,   513237,        0, "none",              0,   None, None, NONE),
 ("Lung, HEST LUAD",         2,   305495,        0, "none",              0,   None, None, NONE),
 ("Melanoma, HEST SKCM",     2,   192628,        0, "none",              0,   None, None, NONE),
]
NAMES = [c[0] for c in COH]
y = np.arange(len(COH))[::-1]

# ================================================================ FIGURE 1
fig = plt.figure(figsize=(7.2, 4.3))
gs = fig.add_gridspec(1, 3, width_ratios=[3.05, 0.95, 1.1], wspace=0.14)

ax = fig.add_subplot(gs[0])
h = 0.58
XA = 22.6
ax.barh(y, [c[2]/1e6 for c in COH], height=h, color="#e4e7ea",
        edgecolor="#c3c7cd", linewidth=0.4, zorder=2)
for i, c in zip(y, COH):
    corpus, annot = c[2], c[3]
    frac = min(annot / corpus, 1.0)
    if annot:
        ax.barh(i, corpus / 1e6 * frac, height=h, color=c[8], edgecolor="none", zorder=3)
    pct = 100 * annot / corpus
    if annot == 0:
        s = "no annotation"; col = MUTE
    elif pct > 100:
        s = f"{annot:,}   \u2265100%"; col = c[8]
    else:
        s = f"{annot:,}   {pct:.0f}%"; col = c[8]
    ax.text(XA, i, s, va="center", fontsize=6.0, color=col)
    ax.text(XA - 1.1, i, M(corpus), va="center", ha="right", fontsize=5.7, color=MUTE)
ax.set_yticks(y); ax.set_yticklabels(NAMES)
ax.set_xlabel("Cells in corpus (millions)"); ax.set_xlim(0, 34.5)
ax.set_xticks([0, 5, 10, 15, 20]); ax.spines["bottom"].set_bounds(0, 20.5)
ax.tick_params(axis="y", length=0)
ax.set_title("Corpus size and annotated fraction", loc="left", pad=6)
ax.text(XA, len(COH) - 0.35, "cells annotated", fontsize=6.2, color=INK, va="center")
ax.text(XA - 1.1, len(COH) - 0.35, "in corpus", fontsize=6.2, ha="right", color=INK, va="center")

lab(ax, "A", x=-0.44)

ax = fig.add_subplot(gs[1])
ax.barh(y, [c[5] for c in COH], height=0.6, color=[c[8] for c in COH], edgecolor="none")
for i, c in zip(y, COH):
    if c[5]:
        ax.text(c[5] + 2, i, str(c[5]), va="center", fontsize=5.8, color=c[8])
ax.set_yticks(y); ax.set_yticklabels([])
ax.set_xlabel("Cell-type labels"); ax.set_xlim(0, 108)
ax.tick_params(axis="y", length=0)
ax.set_title("Annotation depth", loc="left", pad=6)
lab(ax, "B", x=-0.12)

ax = fig.add_subplot(gs[2])
vals, cols, txt = [], [], []
for c in COH:
    cols.append(c[8])
    if c[6] is None:
        vals.append(0.0)
        txt.append("no annotation" if c[8] is NONE else "not resolved")
    else:
        vals.append(float(c[6])); txt.append(f"{c[6]:,}")
ax.barh(y, vals, height=0.6, color=cols, edgecolor="none")
ax.set_xscale("symlog", linthresh=1)
for i, (v, t, c) in zip(y, zip(vals, txt, cols)):
    ax.text(v * 2.2 if v > 1 else 1.4, i, t, va="center", fontsize=5.8,
            color=c if t[0].isdigit() else MUTE)
ax.set_yticks(y); ax.set_yticklabels([])
ax.set_xlabel("B cells (log)"); ax.set_xlim(0, 3e7)
ax.set_xticks([0, 1e2, 1e4, 1e6]); ax.set_xticklabels(["0", "$10^2$", "$10^4$", "$10^6$"])
ax.tick_params(axis="y", length=0)
ax.set_title("B-cell compartment", loc="left", pad=6)
lab(ax, "C", x=-0.12)

hh = [Rectangle((0,0),1,1, fc=k, ec="none") for k in (USABLE, ZERO, UNRES, NONE)]
fig.legend(hh, ["B compartment usable", "measured, near zero",
                "B not resolved", "no annotation"],
           frameon=False, loc="lower center", ncol=4, bbox_to_anchor=(0.55, -0.08),
           handlelength=1.1, handleheight=0.9, columnspacing=1.6)
fig.text(0.09, -0.075, "\u2265100%: the annotation object is not nested in our corpus, "
                       "so it also holds cells we do not have.",
         fontsize=5.8, color=MUTE, va="top")

fig.savefig(f"{OUT}/fig1_manual_annotation.pdf")
fig.savefig(f"{OUT}/fig1_manual_annotation.png")
plt.close(fig)
print("fig1 done")

# ================================================================ FIGURE 2
# am74's 49-model run, in HIS tissue vocabulary
CT = [("Liver", 9727756, 5, True), ("Kidney", 7966316, 46, True),
      ("Embryo", 7720260, 20, True), ("Pancreas", 4550363, 3, True),
      ("Brain", 3443886, 10, True), ("Skin", 2266732, 140, True),
      ("Lung", 1951596, 3, True), ("Ovary", 1553979, 3, True),
      ("Cervix", 777955, 1, False), ("Breast", 569435, 1, False),
      ("Prostate", 184400, 1, False)]

# relevant models per cohort, drawn from the 49 that am74's run actually loaded
ROLES = ["Tissue reference", "Immune broad", "Immune fine", "Follicle reference"]
REL = {
 "CTCL, mycosis fungoides":("Adult_Human_Skin","Immune_All_High","Immune_All_Low","Cells_Human_Tonsil"),
 "Skin, AD/psoriasis":     ("Adult_Human_Skin","Immune_All_High","Immune_All_Low","Cells_Human_Tonsil"),
 "Lung":                   ("Human_Lung_Atlas","Immune_All_High","Immune_All_Low","Cells_Human_Tonsil"),
 "Liver, AIH/PBC/PSC":     ("Healthy_Human_Liver","Immune_All_High","Immune_All_Low","Cells_Human_Tonsil"),
 "Renal cell carcinoma":   (None,"Immune_All_High","Immune_All_Low","Cells_Human_Tonsil"),
 "Glioblastoma":           ("Developing_Human_Brain","Immune_All_High","Immune_All_Low",None),
 "Adrenocortical":         ("Fetal_Human_AdrenalGlands","Immune_All_High","Immune_All_Low",None),
 "Pancreas, fetal":        ("Fetal_Human_Pancreas","Immune_All_High","Immune_All_Low",None),
 "Whole embryo":           ("Developing_Human_Organs","Pan_Fetal_Human","Immune_All_Low",None),
 "Ovary, paediatric":      ("Developing_Human_Gonads","Immune_All_High","Immune_All_Low","Cells_Human_Tonsil"),
 "Breast, HEST IDC":       ("Cells_Adult_Breast","Immune_All_High","Immune_All_Low",None),
 "Lung, HEST LUAD":        ("Human_Lung_Atlas","Immune_All_High","Immune_All_Low",None),
 "Pancreas, HEST PAAD":    ("Adult_Human_PancreaticIslet","Immune_All_High","Immune_All_Low",None),
 "Melanoma, HEST SKCM":    ("Adult_Human_Skin","Immune_All_High","Immune_All_Low",None),
}
DONE = {"CTCL, mycosis fungoides"}
PANEL_TOO_SMALL = {"Breast, HEST IDC", "Lung, HEST LUAD", "Pancreas, HEST PAAD", "Melanoma, HEST SKCM"}

fig = plt.figure(figsize=(7.2, 5.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.28], width_ratios=[1.0, 1.0],
                      hspace=0.52, wspace=0.30)

ax = fig.add_subplot(gs[0, 0])
yc = np.arange(len(CT))[::-1]
ax.barh(yc, [c[1]/1e6 for c in CT], height=0.62,
        color=["#b9bdc4" if c[3] else "#e6e8eb" for c in CT],
        edgecolor="#8a8f98", linewidth=0.4, hatch="////")
for i, c in zip(yc, CT):
    ax.text(c[1]/1e6 + 0.18, i, f"{M(c[1])}  ({c[2]} section{'s' if c[2]>1 else ''})", va="center", fontsize=5.8, color=MUTE)
ax.set_yticks(yc); ax.set_yticklabels([c[0] for c in CT])
ax.set_xlim(0, 17.5); ax.set_xlabel("Cells (millions)")
ax.tick_params(axis="y", length=0)
ax.set_title("49-model run inherited from am74\n40.7M cells, labels do not decode",
             loc="left", pad=6, color=MUTE)
lab(ax, "A", x=-0.42)

ax = fig.add_subplot(gs[0, 1])
ax.set_axis_off()
ax.set_title("Annotated with role-assigned models", loc="left", pad=6)
bars = [("Corpus", 76350000, "#dfe2e6"), ("CTCL cohort", 3788850, "#b9bdc4"),
        ("Annotated so far", 9344, USABLE)]
for k, (nm, v, c) in enumerate(bars):
    ax.add_patch(Rectangle((0.0, 0.80 - k*0.17), max(v/76350000, 0.005) * 0.80, 0.075,
                           transform=ax.transAxes, fc=c, ec="none", clip_on=False))
    ax.text(0.0, 0.885 - k*0.17, nm, transform=ax.transAxes, fontsize=6.5, color=MUTE)
    ax.text(0.83, 0.838 - k*0.17, f"{v:,}", transform=ax.transAxes, fontsize=6.5,
            va="center", color=c if k == 2 else MUTE)
ax.text(0.0, 0.30, "0.012% of the corpus", transform=ax.transAxes,
        fontsize=9, color=USABLE, fontweight="bold")
ax.text(0.0, 0.19, "One section, DG43-SKI-0-FFPE-1-s2, four models,\n"
                   "probabilities retained, 2 min 24 s.",
        transform=ax.transAxes, fontsize=6.3, color=MUTE, va="top")
lab(ax, "B", x=-0.08)

ax = fig.add_subplot(gs[1, :])
order = [c[0] for c in COH]
X = np.arange(len(ROLES)) * 1.18; Y = np.arange(len(order))[::-1]
for j, nm in zip(Y, order):
    for i, role in enumerate(ROLES):
        m = REL[nm][i]; xp = X[i]
        if m is None:
            ax.plot(xp, j, marker="x", ms=4.2, mew=0.9, color="#c1272d", zorder=3)
        else:
            filled = nm in DONE
            ax.plot(xp, j, marker="o", ms=6.0, zorder=3,
                    mfc=USABLE if filled else "white",
                    mec=USABLE if filled else "#9aa0a8", mew=0.8)
            ax.text(xp + 0.10, j, m.replace("_", " "), fontsize=5.1, va="center",
                    color=INK if filled else MUTE)
ax.set_xticks(X); ax.set_xticklabels(ROLES)
ax.set_yticks(Y); ax.set_yticklabels(
    [n + ("  †" if n in PANEL_TOO_SMALL else "") for n in order])
ax.set_xlim(-0.30, 4.72); ax.set_ylim(-0.7, len(order) - 0.3)
ax.tick_params(axis="both", length=0)
for s in ("left", "bottom"): ax.spines[s].set_visible(False)
ax.grid(axis="y", color="#eef0f2", lw=0.5, zorder=0)
ax.set_axisbelow(True)
ax.set_title("Which of the 49 models is the relevant one, by cohort and role",
             loc="left", pad=6)
hh = [plt.Line2D([],[],marker="o",ls="",mfc=USABLE,mec=USABLE,ms=5.5),
      plt.Line2D([],[],marker="o",ls="",mfc="white",mec="#9aa0a8",ms=5.5),
      plt.Line2D([],[],marker="x",ls="",color="#c1272d",ms=5.0,mew=0.9)]
ax.legend(hh, ["run", "available, not run", "no suitable model exists"],
          frameon=False, loc="lower right", ncol=3, handletextpad=0.2,
          columnspacing=1.0, bbox_to_anchor=(1.0, -0.30))
ax.text(0.0, -0.30, "† panel 272–470 genes, below the 4,000-gene threshold for cell-level work",
        transform=ax.transAxes, fontsize=5.6, color=MUTE)
lab(ax, "C", x=-0.115, y=1.02)

fig.savefig(f"{OUT}/fig2_celltypist.pdf")
fig.savefig(f"{OUT}/fig2_celltypist.png")
plt.close(fig)
print("fig2 done")

# ================================================================ FIGURE 3
# name, manual cells, celltypist cells (tissue-name match), proven-common sections, proven-common cells, why
OV = [
 ("Renal cell carcinoma", 2476918, 7966316, 54, 41, 2797315, "our section names"),
 ("Glioblastoma",         1749542, 3443886, 19,  4, 1881019, "our section names"),
 ("Liver, AIH/PBC/PSC", 10436039, 9727756, 40,  0,       0, "instrument-run names"),
 ("Lung",                28335185, 1951596, 16,  0,       0, "instrument-run names"),
 ("Skin, AD/psoriasis",    439793, 2266732, 84,  0,       0, "anonymous batch names"),
 ("CTCL, mycosis fungoides",3788850,     0, 78,  0,       0, "absent from the run"),
 ("Adrenocortical",        472111,       0, 22,  0,       0, "absent from the run"),
 ("Pancreas, fetal",            0, 4550363, 51,  0,       0, "instrument-run names"),
 ("Whole embryo",               0, 7720260, 20,  0,       0, "no manual annotation"),
 ("Ovary, paediatric",          0, 1553979, 55,  0,       0, "public 10x sample"),
 ("Breast, HEST IDC",           0,  569435,  4,  0,       0, "public 10x sample"),
]

fig = plt.figure(figsize=(7.2, 4.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1.32, 1.0], width_ratios=[1.55, 1.0],
                      hspace=0.65, wspace=0.28)

ax = fig.add_subplot(gs[0, :])
yo = np.arange(len(OV))[::-1]
hb = 0.26
ax.barh(yo + hb + 0.03, [o[1]/1e6 for o in OV], height=hb, color="#2f6f4e",
        edgecolor="none", label="manual annotation")
ax.barh(yo,             [o[2]/1e6 for o in OV], height=hb, color="#b9bdc4",
        edgecolor="#8a8f98", lw=0.4, hatch="////", label="CellTypist, 49-model run")
ax.barh(yo - hb - 0.03, [o[5]/1e6 for o in OV], height=hb, color=USABLE,
        edgecolor="none", label="same sections, both sets")
XT = 29.6
for i, o in zip(yo, OV):
    if o[5]:
        ax.text(XT, i, f"{o[5]:,} cells, {o[4]} of {o[3]} sections",
                va="center", fontsize=5.9, color=USABLE)
    else:
        ax.text(XT, i, f"0    {o[6]}", va="center", fontsize=5.9, color="#c1272d")
ax.set_yticks(yo); ax.set_yticklabels([o[0] for o in OV])
ax.set_xlabel("Cells (millions)"); ax.set_xlim(0, 41)
ax.set_xticks([0, 5, 10, 15, 20, 25])
ax.spines["bottom"].set_bounds(0, 28.5)
ax.tick_params(axis="y", length=0)
ax.text(XT, len(OV) - 0.35, "cells in both sets", fontsize=6.2, color=INK, va="center")
ax.legend(frameon=False, loc="center right", handlelength=1.1, handleheight=0.9,
          bbox_to_anchor=(0.68, 0.28))
ax.set_title("Cells carrying a manual label, a CellTypist label, or both", loc="left", pad=6)
lab(ax, "A", x=-0.235)

ax = fig.add_subplot(gs[1, 0])
ax.set_axis_off()
ax.set_title("Sections", loc="left", pad=4)
rows = [("Our corpus", 450, "#dfe2e6"), ("49-model run", 138, "#b9bdc4"),
        ("Matched by name", 45, USABLE)]
for k, (nm, v, c) in enumerate(rows):
    ax.add_patch(Rectangle((0.0, 0.72 - k*0.21), v/450 * 0.74, 0.095,
                           transform=ax.transAxes, fc=c, ec="none", clip_on=False))
    ax.text(0.0, 0.835 - k*0.21, nm, transform=ax.transAxes, fontsize=6.5, color=MUTE)
    ax.text(v/450*0.74 + 0.015, 0.768 - k*0.21, str(v), transform=ax.transAxes,
            fontsize=6.5, va="center", color=c if k == 2 else MUTE)
ax.text(0.0, 0.05, "10% of our sections, 2 of 14 cohorts", transform=ax.transAxes,
        fontsize=7.5, color=USABLE, fontweight="bold")
lab(ax, "B", x=-0.12)

ax = fig.add_subplot(gs[1, 1])
ax.set_axis_off()
ax.set_title("Cells comparable today", loc="left", pad=4)
ax.text(0.0, 0.66, "9,344", transform=ax.transAxes, fontsize=20,
        fontweight="bold", color=USABLE, va="center")
ax.text(0.0, 0.40, "of 76,350,000", transform=ax.transAxes, fontsize=7, color=MUTE)
ax.text(0.0, 0.20, "The 4.68M section-matched cells carry\n"
                   "undecodable labels; only the CTCL smoke\n"
                   "test has both a real label and a cell-level join.",
        transform=ax.transAxes, fontsize=6.2, color=INK, va="top")
lab(ax, "C", x=-0.10)

fig.savefig(f"{OUT}/fig3_overlap.pdf")
fig.savefig(f"{OUT}/fig3_overlap.png")
plt.close(fig)
print("fig3 done")
