"""Do the DETECTED regions land where the expert annotation says lymphocytes are?

The third leg of validation, and the one that was missing. Distinguish carefully:

  score_sweep.py   the continuous SCORE, tile by tile, vs expert composition  (AUROC 0.771)
  plot_section.py  the detected REGIONS drawn over expert composition          (by eye)
  this script      the detected REGIONS vs expert composition, as a number

Everything downstream of the score is untested by the sweep: KMeans keeping the top cluster
of 5, 8-connectivity, the 10,000 um^2 floor. A good score can still yield bad regions if the
threshold is too generous or the blobs fragment.

Reported per section (never pooled -- 90% of ccRCC's aggregate tiles sit in two sections):

  precision   fraction of detected regions that are genuinely lymphoid-rich, judged on the
              region's OWN member cells and on its bounding box (both, because the box
              overstates an irregular blob and the difference is worth seeing)
  recall      fraction of expert-defined lymphoid areas that any detection hits
  null        the same two numbers for boxes of matched size placed at random on tissue

The null is not optional. The detector always keeps the top KMeans cluster, so it returns
regions whether or not any exist (D4); and one ccRCC section is 65.8% aggregate tiles, where
a randomly thrown box lands on lymphocytes most of the time. Precision of 0.8 means nothing
if random placement scores 0.7. Compare precision_bbox against the null: both are measured
on boxes, so it is like for like.

Component membership is not persisted in detections/*.parquet, so it is re-derived by
re-running detect_tls_section.detect() with the same parameters -- the same trick
grade_tls_section.py uses. Pass the SAME --signature/--score/--grid-px/--smooth/--k/--n-top
/--min-area-um2/--seed the detections were called with, or the recovered ids will not match
and the script will say so.

  python validate_detections.py --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad \
      --out results/validation_rcc.md

  # one section, with the confirmed-TLS figure
  python validate_detections.py --section CV1-KID-0-FT-2 --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad --figure
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy import ndimage

import tls_common as tc
from detect_tls_section import detect, mpp, signature_score
from plot_section import B_PAT, LYMPH_PAT, cell_ids, h5_obs

CONN8 = np.ones((3, 3), bool)


def tile_composition(xy, lab, min_labelled):
    """Per 256px tile: cell count, labelled count, lymphoid and B fraction."""
    tx = (xy[:, 0] // tc.fov).astype(int) * tc.fov
    ty = (xy[:, 1] // tc.fov).astype(int) * tc.fov
    d = pd.DataFrame({"tx": tx, "ty": ty, "lab": lab})
    d["is_lymph"] = d["lab"].fillna("").astype(str).str.contains(LYMPH_PAT)
    d["is_B"] = d["lab"].fillna("").astype(str).str.contains(B_PAT)
    g = d.groupby(["tx", "ty"])
    t = pd.DataFrame({"n": g.size(),
                      "n_lab": g["lab"].apply(lambda s: s.notna().sum()),
                      "n_lymph": g["is_lymph"].sum(),
                      "n_B": g["is_B"].sum()}).reset_index()
    enough = t["n_lab"] >= min_labelled
    t["lymph_frac"] = np.where(enough, t["n_lymph"] / t["n_lab"].clip(lower=1), np.nan)
    t["B_frac"] = np.where(enough, t["n_B"] / t["n_lab"].clip(lower=1), np.nan)
    return t


def expert_areas(tiles, thr):
    """Connected components of aggregate tiles -> list of (tx,ty) sets. Ground truth."""
    agg = tiles[tiles["lymph_frac"] >= thr]
    if agg.empty:
        return []
    gx, gy = (agg.tx // tc.fov).astype(int), (agg.ty // tc.fov).astype(int)
    img = np.zeros((gy.max() + 2, gx.max() + 2), bool)
    img[gy, gx] = True
    lab, n = ndimage.label(img, structure=CONN8)
    out = []
    for c in range(1, n + 1):
        ys, xs = np.where(lab == c)
        out.append({(int(x) * tc.fov, int(y) * tc.fov) for x, y in zip(xs, ys)})
    return out


def frac_in(mask, is_lymph, labelled):
    """Lymphoid fraction among LABELLED cells inside mask; None if too few."""
    n_lab = int((mask & labelled).sum())
    if n_lab == 0:
        return np.nan, 0
    return float((mask & labelled & is_lymph).sum()) / n_lab, n_lab


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tissue", required=True)
    p.add_argument("--section", help="one section; default every section of --tissue")
    p.add_argument("--donated", required=True)
    p.add_argument("--section-col", default="batch_renamed")
    p.add_argument("--label-col", default="level_3_cell_type")
    p.add_argument("--cell-id-col", default="cell_id")
    # must match the detection run being validated
    p.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"])
    p.add_argument("--score", default="score_genes",
                   choices=["score_genes", "mean", "score_genes_prop"],
                   help="D19 resolved to `mean`, but the existing regions used score_genes")
    p.add_argument("--grid-px", type=int, default=32)
    p.add_argument("--smooth", type=float, default=1.0)
    p.add_argument("--k", type=int, default=5)
    p.add_argument("--n-top", type=int, default=1)
    p.add_argument("--min-area-um2", type=float, default=10000.0)
    p.add_argument("--seed", type=int, default=0)
    # validation knobs
    p.add_argument("--lymphoid-frac", type=float, default=0.5,
                   help="a region/tile is lymphoid-rich at or above this fraction")
    p.add_argument("--min-labelled", type=int, default=20,
                   help="fewer labelled cells than this and the region is UNEVALUABLE")
    p.add_argument("--n-null", type=int, default=200)
    p.add_argument("--figure", action="store_true", help="write the per-section figure")
    p.add_argument("--zoom", help="tls_id to zoom on; default the best true positive")
    p.add_argument("--out", help="markdown report path")
    args = p.parse_args()

    corpus = tc.load_corpus()
    rows = corpus[corpus["tissue"] == args.tissue]
    if args.section:
        cands = {args.section, args.section.replace("_", "-"), args.section.replace("-", "_")}
        rows = rows[rows["sample_name"].isin(cands)]
        if rows.empty:
            raise SystemExit(f"{args.section} not in corpus_sections.csv for {args.tissue}")

    d_sec = h5_obs(args.donated, args.section_col)
    d_lab = h5_obs(args.donated, args.label_col)
    d_cid = h5_obs(args.donated, args.cell_id_col)
    if d_sec is None or d_lab is None or d_cid is None:
        raise SystemExit(f"donated object lacks one of {args.section_col}/"
                         f"{args.label_col}/{args.cell_id_col}")

    out_md, per_section = [], []

    def say(s=""):
        print(s)
        out_md.append(s)

    say(f"# Detection vs expert annotation — {args.tissue}")
    say()
    say(f"signature `{args.signature}` · score `{args.score}` · lymphoid-rich at "
        f">= {args.lymphoid_frac:.2f} · >= {args.min_labelled} labelled cells to evaluate · "
        f"{args.n_null} null placements")
    say()

    n_empty = 0
    for r in rows.itertuples():
        section = r.sample_name
        det_p = tc.resolve("detections", f"{section}.parquet")
        if not det_p.exists():
            continue
        det = pd.read_parquet(det_p)
        # A section with zero detections was written as an empty frame with NO columns at
        # all, so `det["tls_id"]` raises KeyError rather than returning nothing. Those
        # sections carry real information -- the detector found nothing -- so count them
        # and move on instead of dying on the first one.
        if det.empty or "tls_id" not in det.columns:
            n_empty += 1
            continue
        m = d_sec == section
        if not m.sum():
            print(f"  {section}: no cells in the donated object -- skipped")
            continue

        xy, names, X = tc.read_spatial(r.spatial_h5)
        lab_ser = pd.Series(d_lab[m], index=d_cid[m])
        lab_ser = lab_ser[~lab_ser.index.duplicated()]
        cl = lab_ser.reindex(cell_ids(r.spatial_h5)).values
        labelled = pd.notna(cl)
        is_lymph = pd.Series(cl).fillna("").astype(str).str.contains(LYMPH_PAT).to_numpy()

        # --- re-derive component membership with the detection parameters
        genes = [g for g in tc.load_tls_signature(args.signature) if g in set(names)]
        score = signature_score(X, names, genes, args.score, args.seed)
        min_cells = max(1, int(round(args.min_area_um2 / (args.grid_px * mpp) ** 2)))
        grid, cell_comp, ncomp = detect(xy, score, args.grid_px, args.smooth,
                                        args.k, args.n_top, min_cells)
        kept = [c for c in range(1, ncomp + 1) if (grid == c).sum() >= min_cells]
        recovered = {f"{section}:{c}" for c in kept}
        stored = set(det["tls_id"])
        if recovered != stored:
            print(f"  {section}: MEMBERSHIP MISMATCH -- recovered {len(recovered)} regions, "
                  f"stored {len(stored)}. The --signature/--score/grid parameters do not "
                  f"match the run that produced detections/. Skipping this section rather "
                  f"than validating the wrong footprints.")
            continue

        tiles = tile_composition(xy, cl, args.min_labelled)
        occupied = list(zip(tiles.tx, tiles.ty))
        areas = expert_areas(tiles, args.lymphoid_frac)

        # --- precision, two ways
        recs = []
        for c in kept:
            member = cell_comp == c
            f_exact, n_exact = frac_in(member, is_lymph, labelled)
            x0, y0 = int(xy[member, 0].min()), int(xy[member, 1].min())
            x1, y1 = int(xy[member, 0].max()), int(xy[member, 1].max())
            box = ((xy[:, 0] >= x0) & (xy[:, 0] <= x1) &
                   (xy[:, 1] >= y0) & (xy[:, 1] <= y1))
            f_box, n_box = frac_in(box, is_lymph, labelled)
            recs.append({"tls_id": f"{section}:{c}", "n_cells": int(member.sum()),
                         "frac_exact": f_exact, "n_lab_exact": n_exact,
                         "frac_bbox": f_box, "n_lab_bbox": n_box,
                         "w_tiles": max(1, (x1 - x0) // tc.fov + 1),
                         "h_tiles": max(1, (y1 - y0) // tc.fov + 1),
                         "x0": x0, "y0": y0, "x1": x1, "y1": y1})
        R = pd.DataFrame(recs)
        ev = R["n_lab_exact"] >= args.min_labelled
        prec_exact = float((R.loc[ev, "frac_exact"] >= args.lymphoid_frac).mean()) if ev.any() else np.nan
        evb = R["n_lab_bbox"] >= args.min_labelled
        prec_bbox = float((R.loc[evb, "frac_bbox"] >= args.lymphoid_frac).mean()) if evb.any() else np.nan

        # --- recall: does any detected region touch each expert area?
        hit = []
        for a in areas:
            got = False
            for c in kept:
                member = cell_comp == c
                mt = {(int(x) // tc.fov * tc.fov, int(y) // tc.fov * tc.fov)
                      for x, y in xy[member]}
                if mt & a:
                    got = True
                    break
            hit.append(got)
        recall = float(np.mean(hit)) if areas else np.nan

        # --- null: boxes of the SAME sizes thrown at random onto occupied tissue
        rg = np.random.default_rng(args.seed)
        null_p, null_r = [], []
        for _ in range(args.n_null):
            boxes = []
            for _, row_r in R.iterrows():
                tx, ty = occupied[rg.integers(len(occupied))]
                boxes.append((tx, ty, tx + row_r.w_tiles * tc.fov, ty + row_r.h_tiles * tc.fov))
            ok = []
            covered = set()
            for x0, y0, x1, y1 in boxes:
                sel = ((xy[:, 0] >= x0) & (xy[:, 0] < x1) &
                       (xy[:, 1] >= y0) & (xy[:, 1] < y1))
                f, n = frac_in(sel, is_lymph, labelled)
                if n >= args.min_labelled:
                    ok.append(f >= args.lymphoid_frac)
                covered |= {(int(x) // tc.fov * tc.fov, int(y) // tc.fov * tc.fov)
                            for x, y in xy[sel]}
            null_p.append(np.mean(ok) if ok else np.nan)
            null_r.append(np.mean([bool(covered & a) for a in areas]) if areas else np.nan)
        np_m, np_s = np.nanmean(null_p), np.nanstd(null_p)
        nr_m, nr_s = np.nanmean(null_r), np.nanstd(null_r)

        per_section.append({
            "section": section, "regions": len(R), "unevaluable": int((~ev).sum()),
            "expert_areas": len(areas), "prec_exact": prec_exact, "prec_bbox": prec_bbox,
            "null_prec": np_m, "null_prec_sd": np_s,
            "recall": recall, "null_recall": nr_m, "null_recall_sd": nr_s})
        print(f"  {section}: {len(R)} regions, {len(areas)} expert areas, "
              f"precision {prec_bbox:.2f} vs null {np_m:.2f}, recall {recall:.2f}")

        if args.figure:
            figure(section, r, xy, cl, labelled, is_lymph, tiles, R, areas, hit,
                   args, per_section[-1])

    if not per_section:
        raise SystemExit("no section could be validated -- see the messages above")

    S = pd.DataFrame(per_section)
    say("## Per section")
    say()
    say("| section | regions | unevaluable | expert areas | precision (members) | "
        "precision (bbox) | null | recall | null |")
    say("|---|---|---|---|---|---|---|---|---|")
    for s in S.itertuples():
        say(f"| `{s.section}` | {s.regions} | {s.unevaluable} | {s.expert_areas} | "
            f"{s.prec_exact:.3f} | {s.prec_bbox:.3f} | "
            f"{s.null_prec:.3f} ± {s.null_prec_sd:.3f} | {s.recall:.3f} | "
            f"{s.null_recall:.3f} ± {s.null_recall_sd:.3f} |")
    say()
    z = (S.prec_bbox - S.null_prec) / S.null_prec_sd.replace(0, np.nan)
    if n_empty:
        say(f"{n_empty} sections had zero stored detections and are not in the table. "
            "The detector finding nothing is a result, not a gap.")
        say()
    say(f"**Precision above its null in {int((z > 2).sum())} of {len(S)} sections** "
        f"(z > 2). Sections where the expert annotation gives no lymphoid area at all "
        f"have `recall = nan` and carry no information either way.")
    say()
    say("**Read precision (bbox) against the null, not precision (members).** The null is "
        "measured on boxes, so only the bbox column is like for like. The members column is "
        "the truer estimate of the region itself; the gap between the two columns is the "
        "bounding-box dilution.")
    say()
    say("**Unevaluable regions are excluded, not counted as wrong.** A region whose cells "
        f"carry fewer than {args.min_labelled} expert labels cannot be judged; the count is "
        "in the table so it never hides.")

    out = Path(args.out or f"results/validation_{args.tissue}.md")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(out_md) + "\n")
    print(f"\nwrote {out}")


def figure(section, row, xy, cl, labelled, is_lymph, tiles, R, areas, hit, args, summary):
    """Whole section with hits/misses, plus a zoom on one confirmed region."""
    he, he_W, he_H = None, None, None
    if isinstance(getattr(row, "he_zarr", None), str):
        try:
            z = tc.open_he(row.he_zarr)
            he_H, he_W = int(z.shape[1]), int(z.shape[2])
            he = np.transpose(np.asarray(z[:, ::32, ::32]), (1, 2, 0))
        except Exception as e:
            print(f"    H&E unavailable ({e})")

    # which region to zoom on: the requested one, else the best true positive
    ev = R["n_lab_exact"] >= args.min_labelled
    tp = R[ev & (R["frac_exact"] >= args.lymphoid_frac)].sort_values("frac_exact",
                                                                    ascending=False)
    if args.zoom and (R["tls_id"] == args.zoom).any():
        zoom = R[R["tls_id"] == args.zoom].iloc[0]
    elif len(tp):
        zoom = tp.iloc[0]
    else:
        zoom = R.sort_values("n_cells", ascending=False).iloc[0]

    fig = plt.figure(figsize=(17, 10.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.35, 1])

    def outlines(ax):
        for a in areas:                                   # expert ground truth, dashed
            xs = [p[0] for p in a]; ys = [p[1] for p in a]
            ax.add_patch(Rectangle((min(xs), min(ys)),
                                   max(xs) - min(xs) + tc.fov, max(ys) - min(ys) + tc.fov,
                                   fill=False, ec="#1E6B52", lw=1.3, ls="--"))
        for rr in R.itertuples():                         # detections, TP green / FP red
            good = (rr.n_lab_exact >= args.min_labelled
                    and pd.notna(rr.frac_exact)
                    and rr.frac_exact >= args.lymphoid_frac)
            unev = rr.n_lab_exact < args.min_labelled
            c = "#9B96A0" if unev else ("#6D2E46" if good else "#A82F2F")
            ax.add_patch(Rectangle((rr.x0, rr.y0), rr.x1 - rr.x0, rr.y1 - rr.y0,
                                   fill=False, ec=c, lw=1.9))

    pad = 3 * tc.fov
    xlim = (0, he_W) if he is not None else (xy[:, 0].min() - pad, xy[:, 0].max() + pad)
    ylim = (he_H, 0) if he is not None else (xy[:, 1].max() + pad, xy[:, 1].min() - pad)

    # --- top row: whole section. Track axes explicitly: plt.colorbar appends its
    # own axes to fig.axes, so fig.axes is NOT the list of panels I created.
    top_axes, bot_axes = [], []
    ax = fig.add_subplot(gs[0, 0])
    top_axes.append(ax)
    if he is not None:
        ax.imshow(he, extent=[0, he_W, he_H, 0], interpolation="nearest")
    else:
        ax.scatter(xy[:, 0], xy[:, 1], s=.5, c="#E7E3E6", linewidths=0)
    outlines(ax); ax.set_title("H&E · detections and expert areas", fontsize=11)

    for j, (col, ttl) in enumerate([("lymph_frac", "expert lymphoid fraction"),
                                    ("B_frac", "expert B-cell fraction")]):
        ax = fig.add_subplot(gs[0, j + 1])
        top_axes.append(ax)
        v = tiles[col].to_numpy()
        ok = ~np.isnan(v)
        ax.scatter(tiles.tx[~ok] + tc.fov / 2, tiles.ty[~ok] + tc.fov / 2, s=6,
                   c="#EEE9E7", marker="s", linewidths=0)
        sc = ax.scatter(tiles.tx[ok] + tc.fov / 2, tiles.ty[ok] + tc.fov / 2, s=6,
                        c=v[ok], marker="s", cmap="magma_r", vmin=0,
                        vmax=max(np.nanpercentile(v, 99), 1e-6), linewidths=0)
        plt.colorbar(sc, ax=ax, fraction=.035, pad=.02)
        outlines(ax); ax.set_title(ttl, fontsize=11)

    for ax in top_axes:
        ax.set_xlim(*xlim); ax.set_ylim(*ylim)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])

    # --- bottom row: zoom on the confirmed region
    zpad = 2 * tc.fov
    zx0, zy0 = zoom.x0 - zpad, zoom.y0 - zpad
    zx1, zy1 = zoom.x1 + zpad, zoom.y1 + zpad
    ax = fig.add_subplot(gs[1, 0])
    bot_axes.append(ax)
    if isinstance(getattr(row, "he_zarr", None), str):
        try:
            crop, cx0, cy0 = tc.he_crop(tc.open_he(row.he_zarr), zx0, zy0,
                                        zx1 - zx0, zy1 - zy0)
            ax.imshow(crop, extent=[cx0, cx0 + crop.shape[1], cy0 + crop.shape[0], cy0],
                      interpolation="nearest")
        except Exception:
            pass
    ax.add_patch(Rectangle((zoom.x0, zoom.y0), zoom.x1 - zoom.x0, zoom.y1 - zoom.y0,
                           fill=False, ec="#6D2E46", lw=2.2))
    ax.set_title(f"ZOOM  {zoom.tls_id}  ·  H&E", fontsize=11)

    sel = ((xy[:, 0] >= zx0) & (xy[:, 0] <= zx1) & (xy[:, 1] >= zy0) & (xy[:, 1] <= zy1))
    for j, (mask, ttl, c) in enumerate([
            (labelled & is_lymph, "lymphoid cells (expert)", "#6D2E46"),
            (labelled & pd.Series(cl).fillna("").astype(str).str.contains(B_PAT).to_numpy(),
             "B cells (expert)", "#1E2761")]):
        ax = fig.add_subplot(gs[1, j + 1])
        bot_axes.append(ax)
        ax.scatter(xy[sel, 0], xy[sel, 1], s=4, c="#E7E3E6", linewidths=0, label="other cells")
        k = sel & mask
        ax.scatter(xy[k, 0], xy[k, 1], s=8, c=c, linewidths=0, label=f"{ttl} ({k.sum():,})")
        ax.add_patch(Rectangle((zoom.x0, zoom.y0), zoom.x1 - zoom.x0, zoom.y1 - zoom.y0,
                               fill=False, ec="#6D2E46", lw=2.2))
        ax.legend(fontsize=8, markerscale=2, frameon=False, loc="upper right")
        ax.set_title(f"ZOOM  ·  {ttl}", fontsize=11)

    for ax in bot_axes:
        ax.set_xlim(zx0, zx1); ax.set_ylim(zy1, zy0)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])

    fig.suptitle(
        f"{section}   ·   {summary['regions']} detected regions, "
        f"{summary['expert_areas']} expert lymphoid areas   ·   "
        f"precision {summary['prec_bbox']:.2f} (null {summary['null_prec']:.2f})   ·   "
        f"recall {summary['recall']:.2f} (null {summary['null_recall']:.2f})", fontsize=13)
    fig.text(0.012, 0.005,
             "solid boxes = detected regions, coloured by whether their own cells are "
             f">= {args.lymphoid_frac:.0%} lymphoid (dark = yes, red = no, grey = too few "
             "expert labels to judge)   ·   dashed green = expert lymphoid areas "
             "(connected aggregate tiles)\nboxes are bounding boxes of irregular blobs, "
             "so they overstate the region — that is why precision is reported on member "
             "cells as well",
             fontsize=9, style="italic", color="#6E6A72")
    fig.tight_layout(rect=[0, 0.035, 1, 0.965])
    out = tc.out_root / "plots" / "validation" / f"{section}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print(f"    wrote {out}")


if __name__ == "__main__":
    main()
