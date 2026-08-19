"""Everything we know about one section, side by side, in real space.

Built for the by-eye validation slide (Carlo, 2026-08-19: CV1_KID_0_FT_2 in ccRCC has a
TLS visible in H&E). The point is to hold the detector, the two graders and the expert
cell labels against a slide where the answer is known by eye.

Panels: H&E thumbnail | tiles by lymphoid fraction | tiles by B-cell fraction
Detected regions are outlined on all three, coloured by gene grade where available.

Every layer degrades gracefully — a missing grader or annotation just drops that layer
and says so, so this still runs on sections with no donated labels.

  python plot_section.py --section CV1-KID-0-FT-2 --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad \
      --label-col level_3_cell_type --section-col batch_renamed
"""
import argparse
import re
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

import tls_common as tc
from detect_tls_section import signature_score

B_PAT = re.compile(r"(^|[^a-z])B[ _-]?(lymph|cell)", re.I)   # plasma counted separately
PLASMA_PAT = re.compile(r"plasma", re.I)
T_PAT = re.compile(r"(^|[^a-z])T[ _-]?(lymph|cell)|CD4|CD8|Treg|Tfh", re.I)
LYMPH_PAT = re.compile(r"(B lymph|T lymph|plasma|B cell|T cell|lymphocyte|NK)", re.I)
GRADE_COL = C_GRADE = None


def h5_obs(path, col):
    with h5py.File(path, "r") as h:
        if col not in h["obs"]:
            return None
        n = h["obs"][col]
        if isinstance(n, h5py.Group):
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in n["categories"][:]]
            return np.array([cats[c] if 0 <= c < len(cats) else "" for c in n["codes"][:]])
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in n[:]])


def cell_ids(spatial_h5):
    with h5py.File(spatial_h5, "r") as h:
        k = h["obs"].attrs.get("_index", "_index")
        k = k.decode() if isinstance(k, bytes) else k
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in h["obs"][k][:]])


def find_grades(section):
    """Gene grade per tls_id, from whatever grade_tls_corpus.py wrote."""
    roots = [tc.out_root] + ([tc.in_root] if str(tc.in_root) else [])
    cands = [q for r in roots for q in sorted(r.glob("grade*")) + sorted(r.glob("*/grade*"))]
    for p in cands:
        if p.suffix not in (".csv", ".parquet", ".tsv"):
            continue
        try:
            d = pd.read_parquet(p) if p.suffix == ".parquet" else pd.read_csv(p, sep=None, engine="python")
        except Exception:
            continue
        gcol = next((c for c in d.columns if re.fullmatch(r"grade(_st)?", str(c), re.I)), None)
        if gcol and "tls_id" in d.columns:
            d = d[d["tls_id"].astype(str).str.startswith(section + ":")]
            if len(d):
                return d.rename(columns={gcol: "grade"}).set_index("tls_id"), p.name
    return pd.DataFrame(), None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--section", required=True)
    p.add_argument("--tissue", required=True)
    p.add_argument("--donated")
    p.add_argument("--section-col", default="batch_renamed")
    p.add_argument("--label-col", default="level_3_cell_type")
    p.add_argument("--cell-id-col", default="cell_id")
    p.add_argument("--he-step", type=int, default=32, help="H&E downsample stride")
    p.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"],
                   help="which marker list the pipeline score panel uses")
    p.add_argument("--score", default="score_genes",
                   choices=["score_genes", "mean", "score_genes_prop"],
                   help="D19: score_genes is ours, mean is the atlas's")
    p.add_argument("--state-col", help="an obs column in the donated object to highlight at "
                   "CELL level, e.g. Annotation_Merged — reproduces Carlo-style state maps in "
                   "our coordinate frame (their um x2 = our px, verified 2026-08-19)")
    p.add_argument("--states", help="comma-separated values of --state-col to colour; "
                   "everything else is grey. Default: the 6 commonest")
    p.add_argument("--crop", action="store_true",
                   help="frame to the tissue rather than the whole slide")
    p.add_argument("--min-labelled", type=int, default=10,
                   help="tiles with fewer labelled cells are drawn grey, not scored")
    p.add_argument("--out")
    args = p.parse_args()

    corpus = tc.load_corpus()
    # accept CV1_KID_0_FT_2 or CV1-KID-0-FT-2
    cands = {args.section, args.section.replace("_", "-"), args.section.replace("-", "_")}
    row = corpus[corpus["sample_name"].isin(cands)]
    if row.empty:
        hits = corpus[corpus["sample_name"].str.replace("[-_]", "", regex=True)
                      .str.contains(args.section.replace("_", "").replace("-", ""), case=False)]
        raise SystemExit(f"{args.section} not in corpus_sections.csv."
                         + (f" Close matches: {list(hits['sample_name'])}" if len(hits) else ""))
    row = row.iloc[0]
    section = row["sample_name"]
    print(f"section {section}   tissue {row['tissue']}")

    # ---- cells, and per-tile composition
    xy, names, X = tc.read_spatial(row["spatial_h5"])
    print(f"  {len(xy):,} cells")
    tx = (xy[:, 0] // tc.fov).astype(int) * tc.fov
    ty = (xy[:, 1] // tc.fov).astype(int) * tc.fov
    genes = [g for g in tc.load_tls_signature(args.signature) if g in set(names)]
    cell_score = signature_score(X, names, genes, args.score, 0)
    absent = [g for g in tc.load_tls_signature(args.signature) if g not in set(names)]
    print(f"  pipeline score: {len(genes)} of "
          f"{len(tc.load_tls_signature(args.signature))} {args.signature} genes on this "
          f"panel, via {args.score}")
    if absent:
        print(f"  NOT on this section's panel: {', '.join(absent)}")
    df = pd.DataFrame({"tx": tx, "ty": ty, "score": cell_score})

    have_labels = False
    if args.donated:
        d_sec = h5_obs(args.donated, args.section_col)
        d_lab = h5_obs(args.donated, args.label_col)
        d_cid = h5_obs(args.donated, args.cell_id_col)
        if d_sec is not None and d_lab is not None and d_cid is not None:
            m = d_sec == section
            if m.sum():
                lab = pd.Series(d_lab[m], index=d_cid[m])
                lab = lab[~lab.index.duplicated()]
                cid_order = cell_ids(row["spatial_h5"])
                df["lab"] = lab.reindex(cid_order).values
                if args.state_col:
                    sv = h5_obs(args.donated, args.state_col)
                    if sv is not None:
                        st = pd.Series(sv[m], index=d_cid[m])
                        df["state"] = st[~st.index.duplicated()].reindex(cid_order).values
                        print(f"  state column `{args.state_col}`: "
                              f"{df['state'].notna().sum():,} cells")
                    else:
                        print(f"  no `{args.state_col}` in the donated obs")
                have_labels = df["lab"].notna().any()
                print(f"  {int(df['lab'].notna().sum()):,} cells carry an expert label "
                      f"({100*df['lab'].notna().mean():.0f}%)")
            else:
                print(f"  no cells for `{section}` in the donated object under `{args.section_col}`")
    if not have_labels:
        print("  no expert labels — composition panels will be blank")
        df["lab"] = np.nan

    df["is_lymph"] = df["lab"].fillna("").str.contains(LYMPH_PAT)
    df["is_B"] = df["lab"].fillna("").str.contains(B_PAT)
    df["is_T"] = df["lab"].fillna("").str.contains(T_PAT)
    df["is_P"] = df["lab"].fillna("").str.contains(PLASMA_PAT)

    # exactly which labels went into each class, straight from the data
    lv = df["lab"].dropna().astype(str)
    def members(pat):
        u = sorted({x for x in lv.unique() if pat.search(x)})
        return u, int(lv.isin(u).sum())
    cls = {"lymphoid": members(LYMPH_PAT), "B": members(B_PAT),
           "T": members(T_PAT), "plasma": members(PLASMA_PAT)}
    for k, (u, n) in cls.items():
        print(f"  {k:9s} n={n:7,}  = {' u '.join(u) if u else '(none on this section)'}")
    g = df.groupby(["tx", "ty"])
    tiles = pd.DataFrame({
        "n": g.size(), "n_lab": g["lab"].apply(lambda s: s.notna().sum()),
        "n_lymph": g["is_lymph"].sum(), "n_B": g["is_B"].sum(), "n_T": g["is_T"].sum(),
        "n_P": g["is_P"].sum(), "sig_score": g["score"].mean(),
    }).reset_index()
    enough = tiles["n_lab"] >= args.min_labelled
    for c, d in (("lymph_frac", "n_lymph"), ("B_frac", "n_B"),
                 ("T_frac", "n_T"), ("P_frac", "n_P")):
        tiles[c] = np.where(enough, tiles[d] / tiles["n_lab"].clip(lower=1), np.nan)
    print(f"  {int(enough.sum()):,} tiles with >= {args.min_labelled} labelled cells "
          f"({int((~enough).sum()):,} drawn grey)")
    print(f"  {len(tiles):,} tiles")

    # ---- detected regions, and both grades
    det_p = tc.resolve("detections", f"{section}.parquet")
    det = pd.read_parquet(det_p) if det_p.exists() else pd.DataFrame()
    print(f"  {len(det)} detected regions"
          + (f"  [{det_p}]" if det_p.exists() else f"  (no file at {det_p})"))
    sub_p = tc.resolve("subtypes", f"{section}.parquet")
    yolo = {}
    if sub_p.exists():
        s = pd.read_parquet(sub_p)
        if "tls_subtype" in s.columns:
            yolo = dict(zip(s["tls_id"], s["tls_subtype"]))
    gdf, gsrc = find_grades(section)
    gene_grade = gdf["grade"].to_dict() if len(gdf) else {}
    print(f"  YOLO grades: {len(yolo)}   gene grades: {len(gene_grade)}"
          + (f" (from {gsrc})" if gsrc else ""))

    # ---- H&E thumbnail
    he = None
    if isinstance(row.get("he_zarr"), str):
        try:
            z = tc.open_he(row["he_zarr"])
            he_H, he_W = int(z.shape[1]), int(z.shape[2])      # (C, H, W) at 0.5 um/px
            he = np.transpose(np.asarray(z[:, ::args.he_step, ::args.he_step]), (1, 2, 0))
            print(f"  H&E {z.shape} -> thumbnail {he.shape}  (extent 0-{he_W} x 0-{he_H} px)")
        except Exception as e:
            print(f"  H&E unavailable ({e})")

    # ---- plot
    grade_col = {"S": "#6D2E46", "P": "#A26769", "E": "#C9A227",
                 "mature": "#6D2E46", "early": "#C9A227"}
    if args.crop or he is None:
        pad = 3 * tc.fov
        xlim = (xy[:, 0].min() - pad, xy[:, 0].max() + pad)
        ylim = (xy[:, 1].max() + pad, xy[:, 1].min() - pad)
    elif he is not None:
        xlim, ylim = (0, he_W), (he_H, 0)
    fig, axes = plt.subplots(2, 3, figsize=(19.5, 12.4))
    axes = axes.ravel()
    panels = [("H&E", None),
              (f"PIPELINE SCORE  ({args.signature}, {args.score})", "sig_score"),
              ("lymphoid fraction  (B+T+plasma+NK)", "lymph_frac"),
              ("T cell fraction", "T_frac"),
              ("B cell fraction  (plasma excluded)", "B_frac"),
              (f"cells by {args.state_col}" if args.state_col else "plasma cell fraction",
               "__state__" if args.state_col else "P_frac")]
    for ax, (title, col) in zip(axes, panels):
        if col is None:
            if he is not None:
                ax.imshow(he, extent=[0, he_W, he_H, 0], interpolation="nearest")
            else:
                ax.text(.5, .5, "no H&E", ha="center", transform=ax.transAxes, color="grey")
        elif col == "__state__":
            sv = df["state"] if "state" in df else pd.Series(index=df.index, dtype=object)
            wanted = ([w.strip() for w in args.states.split(",")] if args.states
                      else list(sv.value_counts().index[:6]))
            ax.scatter(xy[:, 0], xy[:, 1], s=1, c="#E7E3E6", linewidths=0)
            pal = ["#6D2E46", "#A26769", "#2C5F2D", "#C9A227", "#1E2761", "#B85042"]
            for w, c in zip(wanted, pal):
                k = (sv == w).to_numpy()
                if k.any():
                    ax.scatter(xy[k, 0], xy[k, 1], s=3.5, c=c, linewidths=0,
                               label=f"{w}  ({k.sum():,})")
            ax.legend(fontsize=7, markerscale=2.4, frameon=False, loc="upper right")
        else:
            v = tiles[col].to_numpy()
            ok = ~np.isnan(v)
            ax.scatter(tiles.tx[~ok] + tc.fov/2, tiles.ty[~ok] + tc.fov/2,
                       s=6, c="#EEE9E7", marker="s", linewidths=0)
            sc = ax.scatter(tiles.tx[ok] + tc.fov/2, tiles.ty[ok] + tc.fov/2, s=6, c=v[ok],
                            marker="s", cmap="rocket_r" if "rocket_r" in plt.colormaps() else "magma_r",
                            vmin=np.nanpercentile(v, 1) if col == "sig_score" else 0,
                            vmax=max(np.nanpercentile(v, 99), 1e-6), linewidths=0)
            plt.colorbar(sc, ax=ax, fraction=0.035, pad=0.02)
        for r in det.itertuples():
            gg = gene_grade.get(r.tls_id)
            yy = str(yolo.get(r.tls_id, "")).replace("-TLS", "")
            c = grade_col.get(str(gg), grade_col.get(yy, "#2C5F2D"))
            ax.add_patch(Rectangle((r.x0, r.y0), r.x1-r.x0, r.y1-r.y0,
                                   fill=False, ec=c, lw=1.6))
            if col == "sig_score":
                ax.annotate(f"{gg or '·'}/{yy or '·'}", (r.x0, r.y0-40), fontsize=7, color=c)
        ax.set_title(title, fontsize=11)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim)      # y high->low: image orientation
        ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"{section}   ·   {len(det)} regions detected by detect_tls_section.py",
                 fontsize=14)

    from matplotlib.lines import Line2D
    seen = [(k, v) for k, v in (("mature / S-TLS", "#6D2E46"), ("P-TLS", "#A26769"),
                                ("early / E-TLS", "#C9A227"), ("ungraded", "#2C5F2D"))]
    fig.legend([Line2D([0], [0], color=c, lw=2.4) for _, c in seen], [k for k, _ in seen],
               loc="upper right", bbox_to_anchor=(0.995, 0.975), frameon=False,
               fontsize=10, title="rectangle colour = maturity grade", title_fontsize=10,
               ncol=4)

    # what each composition class actually contains, on this section, from these labels
    defs = []
    for k in ("lymphoid", "B", "T", "plasma"):
        u, n = cls[k]
        rhs = "  \u222a  ".join(u) if u else "(no cells with this label)"
        defs.append(f"{k:>8s}  (n={n:,})   =   {rhs}")
    fig.text(0.012, 0.028, "\n".join(defs), fontsize=10.5, family="monospace",
             va="bottom", ha="left", color="#2B1B2E")
    caption = (
        f"one cell carries exactly one label ({args.label_col}); the classes are nested, "
        f"not overlapping   ·   tiles with < {args.min_labelled} labelled cells drawn grey\n"
        f"rectangles are BOUNDING BOXES of irregular blobs, not the blob outlines — "
        f"area_px therefore overstates the region   ·   text by each box = geneGrade/yoloGrade\n"
        f"pipeline score uses {len(genes)} of "
        f"{len(tc.load_tls_signature(args.signature))} {args.signature} genes present on this "
        f"section's panel"
        + (f"; ABSENT: {', '.join(absent)}" if absent else ""))
    fig.text(0.012, 0.004, caption, fontsize=9.5, style="italic",
             va="bottom", ha="left", color="#6E6A72")
    fig.tight_layout(rect=[0, 0.135, 1, 0.955])
    out = args.out or str(tc.out_root / "plots" / "sections" / f"{section}.png")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=170, bbox_inches="tight")
    print(f"\nwrote {out}")

    if len(det):
        det2 = det.copy()
        det2["gene_grade"] = det2["tls_id"].map(gene_grade)
        det2["yolo"] = det2["tls_id"].map(yolo)
        # the marker values the gene grader actually decided on
        mk = [c for c in gdf.columns if re.search(r"(CR2|FCER2|BCL6|MKI67|AICDA)$", str(c))]
        for c in mk:
            det2[c] = det2["tls_id"].map(gdf[c])
        cols = ([c for c in ("tls_id", "n_cells", "area_px", "tls_score", "gene_grade", "yolo")
                 if c in det2.columns] + mk)
        print("\n" + det2[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
        if mk:
            print("\nstep 1 (E vs mature) splits on CR2/FCER2; step 2 (P vs S) on BCL6/MKI67 "
                  "-- D20: BCL6 runs backwards, MKI67 carries the split")


if __name__ == "__main__":
    main()
