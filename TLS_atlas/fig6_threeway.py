"""Figure 6: does averaging 49 CellTypist models beat choosing a few relevant ones?

Everything is computed on the SAME cells: those where the manual label, the naive all-model
consensus and the context-aware consensus all exist. Comparing methods across different
denominators is what made the earlier version of this analysis misleading.
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, pandas as pd, glob, os, sys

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
NAIVE, CTX, INK, MUTE = "#b9bdc4", "#1b6ca8", "#1a1a1a", "#5c6169"
G_COL = {"all_three_agree": "#2f6f4e",
         "manual_context_agree_allmodels_differs": "#1b6ca8",
         "manual_allmodels_agree_context_differs": "#8a8f98",
         "celltypist_methods_agree_manual_differs": "#e8a33d",
         "all_three_differ": "#c1272d"}
G_LAB = {"all_three_agree": "all three agree",
         "manual_context_agree_allmodels_differs": "manual + context",
         "manual_allmodels_agree_context_differs": "manual + all-models",
         "celltypist_methods_agree_manual_differs": "both CellTypist, not manual",
         "all_three_differ": "all three differ"}
NICE = {"skin": "Skin, AD/psoriasis", "liver": "Liver", "glioblastoma": "Glioblastoma",
        "renal_cell_carcinoma": "Renal cell carcinoma"}

files = sorted(glob.glob(os.path.join(D, "*_threeway.parquet")))
if not files:
    sys.exit("no threeway parquets yet")

dat = {}
for f in files:
    c = os.path.basename(f)[:-len("_threeway.parquet")]
    d = pd.read_parquet(f, columns=["manual_broad", "celltypist_allmodels_broad",
                                    "celltypist_context_broad",
                                    "celltypist_allmodels_vote_fraction",
                                    "celltypist_allmodels_entropy",
                                    "annotation_comparison_group"])
    m = d[["manual_broad", "celltypist_allmodels_broad", "celltypist_context_broad"]].notna().all(axis=1)
    if int(m.sum()) == 0:
        # a cohort with no usable manual annotation (lung) has nothing to compare against, and
        # would otherwise draw an empty row plus a legend entry with no line
        print(f"  skipped {c}: no cell has all three annotations")
        continue
    dat[c] = d[m]
coh = sorted(dat, key=lambda c: -len(dat[c]))

fig = plt.figure(figsize=(7.2, 5.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], width_ratios=[1.0, 1.0],
                      hspace=0.78, wspace=0.30)

# A: head to head on identical cells
ax = fig.add_subplot(gs[0, 0])
y = np.arange(len(coh))[::-1]; h = 0.34
for i, c in zip(y, coh):
    d = dat[c]
    a = 100 * (d["manual_broad"] == d["celltypist_allmodels_broad"]).mean()
    b = 100 * (d["manual_broad"] == d["celltypist_context_broad"]).mean()
    ax.barh(i + h/2, a, height=h, color=NAIVE)
    ax.barh(i - h/2, b, height=h, color=CTX)
    ax.text(a + 1, i + h/2, f"{a:.1f}", va="center", fontsize=5.9, color=MUTE)
    ax.text(b + 1, i - h/2, f"{b:.1f}", va="center", fontsize=5.9, color=CTX)
    ax.text(max(a, b) + 12.5, i, f"n={len(d):,}", va="center", fontsize=5.5, color=MUTE)
ax.set_yticks(y); ax.set_yticklabels([NICE.get(c, c) for c in coh])
ax.set_xlim(0, 118); ax.set_xlabel("Agreement with manual (%)")
ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.spines["bottom"].set_bounds(0, 100)
ax.tick_params(axis="y", length=0)
hh = [Rectangle((0,0),1,1, fc=k, ec="none") for k in (NAIVE, CTX)]
ax.legend(hh, ["all 49 models, naive vote", "context-aware, eligible models"],
          frameon=False, loc="upper center", ncol=1, bbox_to_anchor=(0.55, -0.24),
          handlelength=1.1, handleheight=0.9)
ax.set_title("Head to head, identical cells", loc="left", pad=6)
ax.text(-0.52, 1.06, "A", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

# B: where the three methods land
ax = fig.add_subplot(gs[0, 1])
order = ["all_three_agree", "manual_context_agree_allmodels_differs",
         "manual_allmodels_agree_context_differs",
         "celltypist_methods_agree_manual_differs", "all_three_differ"]
for i, c in zip(y, coh):
    vc = dat[c]["annotation_comparison_group"].value_counts(normalize=True) * 100
    x = 0.0
    for g in order:
        v = float(vc.get(g, 0.0))
        if v <= 0: continue
        ax.barh(i, v, left=x, height=0.6, color=G_COL[g], edgecolor="none")
        if v >= 9:
            ax.text(x + v/2, i, f"{v:.0f}", va="center", ha="center", fontsize=5.8, color="white")
        x += v
ax.set_yticks(y); ax.set_yticklabels([])
ax.set_xlim(0, 100); ax.set_xlabel("Percentage of comparable cells")
ax.tick_params(axis="y", length=0)
hh = [Rectangle((0,0),1,1, fc=G_COL[g], ec="none") for g in order]
ax.legend(hh, [G_LAB[g] for g in order], frameon=False, loc="upper center", ncol=2,
          bbox_to_anchor=(0.46, -0.22), handlelength=1.1, handleheight=0.9,
          labelspacing=0.28, columnspacing=1.0, fontsize=6.0)
ax.set_title("Which methods agree with which", loc="left", pad=6)
ax.text(-0.10, 1.06, "B", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

# C: how sure the naive vote is
ax = fig.add_subplot(gs[1, 0])
for c in coh:
    v = dat[c]["celltypist_allmodels_vote_fraction"].to_numpy()
    hh_, ed = np.histogram(v, bins=40, range=(0, 1), density=True)
    ax.plot((ed[:-1]+ed[1:])/2, hh_, lw=1.0, label=NICE.get(c, c))
ax.axvline(0.5, color="#c1272d", lw=0.7, ls="--")
ax.text(0.51, ax.get_ylim()[1]*0.92, "half the models", fontsize=5.8, color="#c1272d")
ax.set_xlabel("Fraction of the 49 models backing the winner")
ax.set_ylabel("Density"); ax.set_xlim(0, 1)
ax.legend(frameon=False, loc="upper right", handlelength=1.2)
ax.set_title("How sure the naive vote is", loc="left", pad=6)
ax.text(-0.22, 1.06, "C", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

# D: accuracy vs how sure it was
ax = fig.add_subplot(gs[1, 1])
bins = np.arange(0, 1.01, 0.1)
for c in coh:
    d = dat[c]
    v = d["celltypist_allmodels_vote_fraction"].to_numpy()
    hit = (d["manual_broad"] == d["celltypist_allmodels_broad"]).to_numpy()
    idx = np.digitize(v, bins) - 1
    xs, ys = [], []
    for k in range(len(bins)-1):
        m = idx == k
        if m.sum() >= 500:
            xs.append((bins[k]+bins[k+1])/2); ys.append(100*hit[m].mean())
    ax.plot(xs, ys, marker="o", ms=2.5, lw=1.0, label=NICE.get(c, c))
ax.set_xlabel("Fraction of models backing the winner")
ax.set_ylabel("Agreement with manual (%)")
ax.set_xlim(0, 1); ax.set_ylim(0, 100)
ax.set_title("Does a bigger majority mean a better call?", loc="left", pad=6)
ax.text(-0.22, 1.06, "D", transform=ax.transAxes, fontsize=9.5, fontweight="bold", ha="right")

fig.text(0.08, -0.03,
         "All panels use only cells where all three annotations exist, so the denominators are identical.\n"
         "Labels from all 49 models are mapped through the shared (model, label) ontology before any vote is counted.\n"
         "Cells_Human_Tonsil is recorded but never votes in the context-aware rule.",
         fontsize=5.7, color=MUTE, va="top")

fig.savefig(f"{OUT}/fig6_threeway.pdf")
fig.savefig(f"{OUT}/fig6_threeway.png")
print("fig6 written for:", coh)
