"""Call aggregate patches from tile composition AND marker score — Mo's design, 2026-09-04.

Replaces the KMeans-top-cluster caller behind `detections/`, which had three faults measured
this week: a WITHIN-SECTION RELATIVE threshold (D4), so it returns regions whether or not any
exist and its output is not comparable across organs; 19.6% recall of reference lymphoid
areas; and rho 0.211 with B-cell content against 0.649 with lymphoid density, i.e. it finds
T-rich fields rather than follicles.

The rule, per 128 um tile:

  marker       signature score over the tile's transcripts. `lymphoid` + `mean` is the variant
               score_sweep.md measured best (AUROC 0.771 against expert composition, against
               0.541 for the score_genes variant the old detections actually used).
  composition  lymphoid fraction among LABELLED cells, but only where the tile carries
               >= --min-labelled of them. Median labelled cells per CTCL tile is 14, so a
               fraction on a sparse tile is noise, and composition must be able to veto a
               tile without being required to pass it.
  patch        8-connected components of positive tiles. This is the contiguous physical
               unit a niche is not (A10).

WHY BOTH TERMS. Composition alone gives median 3 cells per patch on CTCL, because a 14-cell
tile with 7 lymphocytes clears any fraction threshold. Markers use every transcript in the
tile regardless of whether cells were labelled, which is most tiles. They fail in opposite
directions, which is the point.

THE THRESHOLD IS ABSOLUTE AND MUST BE CALIBRATED ONCE, not per section — that is the whole
correction to D4. `--calibrate` sweeps it against expert-derived reference areas on a tissue
that has labels and prints the value to then pass as `--sig-thr` everywhere.

DIFFUSE TISSUE IS FLAGGED, NOT DROPPED. In mycosis fungoides the dermis is lymphoid
throughout, so connected components merge: one CTCL patch reached 276,124 cells over 1,140
tiles, which is the lesion and not an aggregate. Patches above --max-tiles are written with
`diffuse = True` so they can be excluded explicitly rather than vanishing.

  # calibrate on a tissue with expert labels
  python patch_call.py --tissue renal_cell_carcinoma \
      --cells archetype/cells_renal_cell_carcinoma.parquet --calibrate

  # then call, with that absolute threshold, on any tissue
  python patch_call.py --tissue CTCL --cells archetype/cells_CTCL.parquet \
      --sig-thr 0.42 --out patches
"""
import argparse

import numpy as np
import pandas as pd
from scipy import ndimage

import tls_common as tc
from celltype_map import CROSS_ORGAN, load_map
from detect_tls_section import signature_score
from plot_section import cell_ids
from validate_detections import CONN8, expert_areas, tile_composition

CONTEXT = ["epithelial", "tumour", "neural", "other"]


def _in(path):
    return str(path) if str(path).startswith("/") else str(tc.resolve(str(path)))


def tile_table(section, xy, names, X, cells, signature, score, seed, min_labelled):
    """One row per tile: marker score, and composition where enough cells are labelled."""
    tx = (xy[:, 0] // tc.fov).astype(int) * tc.fov
    ty = (xy[:, 1] // tc.fov).astype(int) * tc.fov

    genes = [g for g in tc.load_tls_signature(signature) if g in set(names)]
    per_cell = signature_score(X, names, genes, score, seed)
    d = pd.DataFrame({"tile_x": tx, "tile_y": ty, "sig": per_cell})
    t = d.groupby(["tile_x", "tile_y"]).agg(sig=("sig", "mean"), n=("sig", "size"))

    c = cells[cells.section == section]
    if len(c):
        ass = c[c.category.isin(CROSS_ORGAN + CONTEXT)]
        lab = ass.groupby(["tile_x", "tile_y"]).size().rename("n_lab")
        ly = (ass[ass.category.isin(["B", "T", "plasma"])]
              .groupby(["tile_x", "tile_y"]).size().rename("n_lymph"))
        b = ass[ass.category == "B"].groupby(["tile_x", "tile_y"]).size().rename("n_B")
        t = t.join(lab).join(ly).join(b)
    for col in ("n_lab", "n_lymph", "n_B"):
        if col not in t:
            t[col] = 0
    t = t.fillna({"n_lab": 0, "n_lymph": 0, "n_B": 0})
    # composition only where it is measurable; NaN means "no opinion", not "negative"
    t["lymph_frac"] = np.where(t.n_lab >= min_labelled, t.n_lymph / t.n_lab.clip(lower=1),
                               np.nan)
    return t.reset_index(), genes


def call_patches(t, sig_thr, frac_thr, min_labelled):
    """Positive tiles -> 8-connected patches. Composition vetoes; markers select."""
    comp_ok = t.lymph_frac.isna() | (t.lymph_frac >= frac_thr)
    pos = t[(t.sig >= sig_thr) & comp_ok]
    if pos.empty:
        return pos.assign(patch=pd.Series(dtype=str))
    gx = (pos.tile_x // tc.fov).astype(int)
    gy = (pos.tile_y // tc.fov).astype(int)
    img = np.zeros((gy.max() + 2, gx.max() + 2), bool)
    img[gy, gx] = True
    lab, _ = ndimage.label(img, structure=CONN8)
    return pos.assign(patch=[int(lab[y, x]) for x, y in zip(gx, gy)])


def summarise(pos, section, max_tiles):
    if pos.empty:
        return pd.DataFrame()
    g = pos.groupby("patch")
    s = pd.DataFrame({
        "patch_id": [f"{section}:{p}" for p in g.size().index],
        "section": section,
        "n_tiles": g.size().values,
        "n_cells": g["n"].sum().values,
        "n_lab": g["n_lab"].sum().values,
        "n_lymph": g["n_lymph"].sum().values,
        "n_B": g["n_B"].sum().values,
        "x0": g["tile_x"].min().values, "y0": g["tile_y"].min().values,
        "x1": (g["tile_x"].max() + tc.fov).values,
        "y1": (g["tile_y"].max() + tc.fov).values,
        "mean_sig": g["sig"].mean().values,
    })
    s["lymph_frac"] = s.n_lymph / s.n_lab.replace(0, np.nan)
    s["diffuse"] = s.n_tiles > max_tiles
    return s


def calibrate(rows, cells, a):
    """Sweep --sig-thr against expert-derived reference areas. Absolute, once, not per section.

    Reports, per candidate threshold pooled over sections: the fraction of called patches
    whose own labelled cells are lymphoid-rich (precision), and the fraction of reference
    areas any patch touches (recall). Pick a threshold from this table; do not let the code
    pick, because the trade-off is a scientific choice.
    """
    out = []
    for thr in a.sweep:
        tp = fp = 0
        hit = tot = 0
        for section, t, xy, cl in rows:
            pos = call_patches(t, thr, a.lymph_frac, a.min_labelled)
            s = summarise(pos, section, a.max_tiles)
            tiles = tile_composition(xy, cl, a.min_labelled)
            areas = expert_areas(tiles, a.ref_frac)
            if not s.empty:
                keep = s[(s.n_cells >= a.min_patch_cells) & (s.n_B >= a.min_patch_b)
                         & ~s.diffuse]
                ev = keep[keep.n_lab >= a.min_labelled]
                tp += int((ev.lymph_frac >= a.ref_frac).sum())
                fp += int((ev.lymph_frac < a.ref_frac).sum())
                pt = {p: set(map(tuple, g[["tile_x", "tile_y"]].values))
                      for p, g in pos.groupby("patch")}
                kept_ids = {int(i.split(":")[-1]) for i in keep.patch_id}
                covered = set().union(*[v for k, v in pt.items() if k in kept_ids]) \
                    if kept_ids else set()
            else:
                covered = set()
            hit += sum(bool(covered & ar) for ar in areas)
            tot += len(areas)
        out.append(dict(sig_thr=thr, patches=tp + fp,
                        precision=tp / (tp + fp) if tp + fp else np.nan,
                        recall=hit / tot if tot else np.nan,
                        ref_areas=tot))
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tissue", required=True)
    ap.add_argument("--cells", required=True, help="per-cell parquet from cell_tile_join.py")
    ap.add_argument("--map", default="docs/CELLTYPE_MAP.tsv")
    ap.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"])
    ap.add_argument("--score", default="mean",
                    choices=["score_genes", "mean", "score_genes_prop"],
                    help="D19/score_sweep: `mean` is the best variant (AUROC 0.771)")
    ap.add_argument("--sig-thr", type=float,
                    help="ABSOLUTE marker threshold, calibrated once. Required unless --calibrate")
    ap.add_argument("--calibrate", action="store_true")
    ap.add_argument("--sweep", type=float, nargs="+",
                    default=[0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0])
    ap.add_argument("--lymph-frac", type=float, default=0.5,
                    help="tile-level VETO: a tile with enough labelled cells must be at least "
                         "this lymphoid. Tuning knob")
    ap.add_argument("--ref-frac", type=float, default=0.5,
                    help="how a REFERENCE area is defined, for scoring only. Keep at 0.5: it "
                         "is what validate_detections used, and moving it changes the "
                         "denominator so recall stops being comparable to the old detector's "
                         "19.6%")
    ap.add_argument("--min-labelled", type=int, default=10,
                    help="labelled cells a tile needs before its composition is trusted")
    ap.add_argument("--min-patch-cells", type=int, default=200)
    ap.add_argument("--min-patch-b", type=int, default=5,
                    help="B cells a patch must contain. Composition alone gives median 3 "
                         "cells per patch; this is what makes the caller find follicles")
    ap.add_argument("--max-tiles", type=int, default=100,
                    help="above this a patch is flagged diffuse, not dropped")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="patches")
    a = ap.parse_args()
    if not a.calibrate and a.sig_thr is None:
        raise SystemExit("--sig-thr is required (or run --calibrate first). It is deliberately "
                         "absolute and has no default: a per-section threshold is D4's bug.")

    cells = pd.read_parquet(_in(a.cells))
    cmap = load_map(a.map).set_index(["tissue", "source_label"])
    cells = cells.join(cmap[["category"]], on=["tissue", "source_label"])

    corpus = tc.load_corpus()
    rows = corpus[(corpus.tissue == a.tissue)
                  & corpus.sample_name.isin(cells.section.unique())]
    print(f"  {len(rows)} sections of {a.tissue} with joined cells")

    loaded, summ = [], []
    for r in rows.itertuples():
        xy, names, X = tc.read_spatial(r.spatial_h5)
        ids = cell_ids(r.spatial_h5)
        sub = cells[cells.section == r.sample_name].set_index("cell_id").source_label
        dup = int(sub.index.duplicated().sum())
        if dup:
            # ccRCC repeats cell_id WITHIN a section (CTCL repeats it across sections). Keep
            # the first and say how many, rather than letting reindex raise or dropping
            # silently -- a duplicated id means one cell carries two labels somewhere.
            print(f"    {r.sample_name}: {dup:,} duplicate cell_ids, keeping first")
            sub = sub[~sub.index.duplicated()]
        lab = sub.reindex(ids).to_numpy()
        t, genes = tile_table(r.sample_name, xy, names, X, cells, a.signature, a.score,
                              a.seed, a.min_labelled)
        loaded.append((r.sample_name, t, xy, lab))
        if not a.calibrate:
            pos = call_patches(t, a.sig_thr, a.lymph_frac, a.min_labelled)
            s = summarise(pos, r.sample_name, a.max_tiles)
            if not s.empty:
                s = s[(s.n_cells >= a.min_patch_cells) & (s.n_B >= a.min_patch_b)]
                summ.append(s)
                pos[pos.patch.isin([int(i.split(":")[-1]) for i in s.patch_id])] \
                    .assign(section=r.sample_name).to_parquet(
                        tc.out_path(f"{a.out}/{r.sample_name}.parquet"), index=False)
            print(f"    {r.sample_name}: {len(t):,} tiles, "
                  f"{0 if s.empty else len(s)} patches")

    if a.calibrate:
        tab = calibrate(loaded, cells, a)
        p = tc.out_path(f"{a.out}_calibration_{a.tissue}.tsv")
        tab.to_csv(p, sep="\t", index=False)
        print("\n" + tab.to_string(index=False))
        print(f"\n  wrote {p}")
        print("  Pick --sig-thr from this table yourself. Precision and recall trade off, "
              "and which side to favour is a scientific choice, not a default.")
        return

    if not summ:
        raise SystemExit("no patch survived the filters; lower --sig-thr or --min-patch-b")
    S = pd.concat(summ, ignore_index=True)
    p = tc.out_path(f"{a.out}_summary_{a.tissue}.tsv")
    S.to_csv(p, sep="\t", index=False)
    print(f"\n  {len(S):,} patches over {S.section.nunique()} sections")
    print(f"    cells/patch  median {S.n_cells.median():,.0f}  p90 "
          f"{S.n_cells.quantile(.9):,.0f}  max {S.n_cells.max():,}")
    print(f"    >= 2,500 cells: {(S.n_cells >= 2500).sum():,}   "
          f"flagged diffuse (> {a.max_tiles} tiles): {int(S.diffuse.sum()):,}")
    print(f"  wrote {p}")


if __name__ == "__main__":
    main()
