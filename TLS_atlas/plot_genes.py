"""One panel per marker gene for a section, so you can see which genes carry the signal.

The detector averages 17 genes into a single score. This unpacks that average: if the
score fires somewhere the B and T fractions do not, this shows which gene is responsible.
CD74, PTGDS, CD52 and CD1D are the contaminants D4 names — CD74 marks any APC or tumour
cell, PTGDS marks fibroblasts and brain.

Tile level by default. At cell level a single Xenium gene is mostly zeros (a few hundred
counts spread over 5,001 genes), so per-cell panels are salt-and-pepper; --cells is there
for when you specifically want to see whether positive cells are spatially clustered,
which averaging hides.

  python plot_genes.py --section CV1_KID_0_FT_2 --tissue renal_cell_carcinoma
  python plot_genes.py --section CV1_KID_0_FT_2 --tissue renal_cell_carcinoma \
      --genes MS4A1,CD3E,CXCL13,CR2 --cells
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

import tls_common as tc

CONTAMINANT = {"CD74", "PTGDS", "CD52", "CD1D"}      # D4
ORGANISER = {"CXCL13", "CXCR5", "CR2", "FCER2", "PDCD1", "CCL19", "CCL21", "LTA", "LTB"}
# the grader's markers. BCL6 and MKI67 are in NEITHER shipped signature, so they are
# otherwise unplottable. AICDA is the GC alternative to BCL6 suggested by D20.
MATURITY = ["CR2", "FCER2", "BCL6", "MKI67", "AICDA"]
MATURITY_ROLE = {"CR2": "step 1 · FDC, primary follicle", "FCER2": "step 1 · FDC, mature",
                 "BCL6": "step 2 · GC  [runs backwards, D20]", "MKI67": "step 2 · proliferation",
                 "AICDA": "GC alternative to BCL6"}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--section", required=True)
    p.add_argument("--tissue", required=True)
    p.add_argument("--signature", default="lymphoid",
                   choices=["lymphoid", "tls", "maturity"])
    p.add_argument("--genes", help="comma-separated, overrides --signature")
    p.add_argument("--cells", action="store_true", help="per cell instead of per tile")
    p.add_argument("--min-cells", type=int, default=5, help="tiles below this are drawn grey")
    p.add_argument("--shared-scale", action="store_true",
                   help="one colour scale across every gene, so panels are comparable in "
                        "MAGNITUDE. Off by default because abundance spans orders of "
                        "magnitude and the rare genes vanish; on, it shows what actually "
                        "drives the mean the detector scores on")
    p.add_argument("--out")
    args = p.parse_args()

    corpus = tc.load_corpus()
    cands = {args.section, args.section.replace("_", "-"), args.section.replace("-", "_")}
    row = corpus[corpus["sample_name"].isin(cands)]
    if row.empty:
        raise SystemExit(f"{args.section} not in corpus_sections.csv")
    row = row.iloc[0]
    section = row["sample_name"]

    xy, names, X = tc.read_spatial(row["spatial_h5"])
    want = ([g.strip() for g in args.genes.split(",")] if args.genes
            else MATURITY if args.signature == "maturity"
            else tc.load_tls_signature(args.signature))
    genes = [g for g in want if g in set(names)]
    missing = [g for g in want if g not in set(names)]
    print(f"{section}: {len(xy):,} cells · {len(genes)} of {len(want)} genes on the panel")
    if missing:
        print(f"  not on this panel: {', '.join(missing)}")

    det_p = tc.resolve("detections", f"{section}.parquet")
    det = pd.read_parquet(det_p) if det_p.exists() else pd.DataFrame()
    print(f"  {len(det)} detected regions")

    gi = {g: names.index(g) for g in genes}
    if args.cells:
        px, py = xy[:, 0], xy[:, 1]
        vals = {g: np.asarray(X[:, gi[g]].todense()).ravel() if hasattr(X, "todense")
                else np.asarray(X[:, gi[g]]).ravel() for g in genes}
        note = "per cell (log1p counts)"
    else:
        tx = (xy[:, 0] // tc.fov).astype(int) * tc.fov
        ty = (xy[:, 1] // tc.fov).astype(int) * tc.fov
        sub = X[:, [gi[g] for g in genes]]
        d = pd.DataFrame(np.asarray(sub.todense()) if hasattr(sub, "todense") else np.asarray(sub),
                         columns=genes)
        d["tx"], d["ty"] = tx, ty
        g_ = d.groupby(["tx", "ty"])
        t = g_.mean().reset_index()
        t["n"] = g_.size().to_numpy()
        keep = t["n"] >= args.min_cells
        px, py = t.tx.to_numpy() + tc.fov/2, t.ty.to_numpy() + tc.fov/2
        vals = {g: np.where(keep, t[g].to_numpy(), np.nan) for g in genes}
        note = f"per tile, mean of >= {args.min_cells} cells"
        print(f"  {len(t):,} tiles ({int((~keep).sum()):,} below the cell minimum)")

    # each gene's mean over the section — what it contributes to the unweighted mean score
    contrib = pd.Series({g: float(np.nanmean(vals[g])) for g in genes}).sort_values(ascending=False)
    print("\nmean expression per gene (the score is an unweighted mean, so this is "
          "each gene's pull on it):")
    for g, v in contrib.items():
        tag = "contaminant" if g in CONTAMINANT else ("organiser" if g in ORGANISER else "")
        print(f"  {g:10s} {v:8.4f}  {tag}")
    share = contrib[[g for g in contrib.index if g in CONTAMINANT]].sum() / max(contrib.sum(), 1e-9)
    if any(g in CONTAMINANT for g in genes):
        print(f"\n  contaminants (CD74/PTGDS/CD52/CD1D) are {100*share:.0f}% of the total signal")

    gmax = float(np.nanpercentile(np.concatenate([vals[g] for g in genes]), 99.5))
    n = len(genes) + 1                       # +1 for the contribution panel
    ncol = 5 if n > 8 else min(n, 4)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.6*ncol, 3.5*nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax, g in zip(axes, genes):
        v = vals[g]
        ok = ~np.isnan(v)
        hi = gmax if args.shared_scale else (np.nanpercentile(v, 99) if ok.any() else 1)
        ax.scatter(px[~ok], py[~ok], s=2, c="#EEE9E7", marker="s", linewidths=0)
        sc = ax.scatter(px[ok], py[ok], s=2 if args.cells else 5, c=v[ok], marker="s",
                        cmap="magma_r", vmin=0, vmax=max(hi, 1e-6), linewidths=0)
        plt.colorbar(sc, ax=ax, fraction=0.04, pad=0.02)
        for r in det.itertuples():
            ax.add_patch(Rectangle((r.x0, r.y0), r.x1-r.x0, r.y1-r.y0,
                                   fill=False, ec="#2C5F2D", lw=1.0))
        tag = ("  [contaminant]" if g in CONTAMINANT
               else f"\n{MATURITY_ROLE[g]}" if args.signature == "maturity" and g in MATURITY_ROLE
               else "  [organiser]" if g in ORGANISER else "")
        ax.set_title(f"{g}{tag}", fontsize=10,
                     color="#B85042" if g in CONTAMINANT else
                           ("#6D2E46" if g in ORGANISER else "black"))
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([])
    bx = axes[len(genes)]
    cols = ["#B85042" if g in CONTAMINANT else "#6D2E46" if g in ORGANISER else "#A9A2A6"
            for g in contrib.index]
    bx.barh(range(len(contrib))[::-1], contrib.to_numpy(), color=cols)
    bx.set_yticks(range(len(contrib))[::-1]); bx.set_yticklabels(contrib.index, fontsize=8)
    bx.set_title("mean expression\n(pull on the score)", fontsize=10)
    bx.tick_params(labelsize=7); bx.spines[["top", "right"]].set_visible(False)
    for ax in axes[n:]:
        ax.axis("off")
    fig.suptitle(f"{section} · {args.signature} signature · {note} · "
                 + ("ONE shared colour scale — panels comparable in magnitude"
                    if args.shared_scale
                    else "each panel scaled to its own 99th percentile — patterns "
                         "comparable, magnitudes NOT"), fontsize=12)
    fig.tight_layout()
    lvl = "cells" if args.cells else "tiles"
    sc_tag = "_shared" if args.shared_scale else ""
    out = args.out or str(tc.out_root / "plots" / "genes" /
                          f"{section}_{args.signature}_{lvl}{sc_tag}.png")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
