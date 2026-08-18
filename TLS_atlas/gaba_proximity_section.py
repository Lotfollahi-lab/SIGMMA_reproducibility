"""Per-TLS GABA-neighbourhood covariates for one section.

Tests the Hernandez-Verdin et al. 2026 (Cancer Cell 44:1685) claim in our own data:
GABA-producing cancer cells sitting NEXT TO a TLS impair the B cell compartment inside
it. See papers/INDEX.md ("Your neighbors matter.pdf") for the mechanism.

For each TLS already detected by detect_tls_section.py, this measures

  outside  ->  how much GABA-synthesis signal is in the surrounding rings of tissue
  inside   ->  how B-cell-rich / germinal-centre-like / GABA-receptive the TLS is

and writes one row per TLS. The test is then a regression across TLS (section as a
grouping factor): does inside-B-cell content fall as outside-GABA rises?

Written for renal_cell_carcinoma. ccRCC is the tumour type in the paper and derives from
proximal tubule, so the proposed PT-like producer state plausibly exists here. Do not read
this out in skin: no candidate malignant producer, and the skin object has 80 B cells in
910k, so there is nothing to suppress (see docs/RUNBOOK.md).

Method notes / limitations, all deliberate:

* Panel proxy, not the metabolite. Xenium cannot see GABA (a 103 Da metabolite). GAD1/GAD2
  mark the CAPACITY to make it; the metabolite itself needs MALDI/DESI mass-spec imaging.
  GAD1 has 3 probe sets and GAD2 only 2, so scores are aggregated over a neighbourhood and
  never thresholded per cell.
* Footprint = the stored bbox. detect_tls_section.py does not persist per-cell component
  membership, so "inside" means inside (x0,y0,x1,y1) — the same footprint the YOLO subtyper
  crops. Coarser than the true component; identical across all TLS, so it does not bias the
  proximity comparison.
* Producer calls are expression-only by default, so this runs without the annotation join
  (which is still blocked on which label column is final). Pass --annot-h5ad/--annot-col to
  use donated labels instead.
* Ig genes are NOT on the 5K panel, so class switching and antibody output — the paper's
  actual functional readout — cannot be measured. AICDA is the closest proxy available.

Coords are H&E zarr pixels at 0.5 um/px (mpp), so um = px * 0.5. Runs in sigmma2.

  python gaba_proximity_section.py --idx 1
"""
import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.spatial import cKDTree

import tls_common as tc

mpp = 0.5

# All verified present in the Xenium Human 5K panel (hAtlas_v1.1) — see docs/RUNBOOK.md.
GENE_SETS = {
    # GABA synthesis: the producer signal. This is what we look for OUTSIDE the TLS.
    "gaba_synth": ["GAD1", "GAD2"],
    # GABA_B receptor: the receiving side, the receptor the paper pharmacologically blocked.
    "gaba_recv": ["GABBR1", "GABBR2"],
    # supporting GABA machinery, reported for context only
    "gaba_other": ["ABAT", "SLC6A1", "SLC6A12", "GLS"],
    # B cell identity
    "bcell": ["MS4A1", "CD79A", "CD79B", "CD19"],
    # germinal-centre / maturation. AICDA is our only class-switch proxy (no Ig on panel).
    "gc": ["AICDA", "BCL6", "CR2", "FCER2"],
    # T cell, used to keep lymphocytes out of the producer call
    "tcell": ["CD3E", "CD4", "CD8A"],
    # plasma cell (no JCHAIN on panel)
    "plasma": ["MZB1", "XBP1", "SDC1"],
}


def score_set(adata, genes, name, seed):
    """Background-subtracted signature score, matching detect_tls_section.py's default
    (--score score_genes): mean of the set minus mean of an expression-bin-matched control
    set drawn within this section. Returns zeros if no gene survives."""
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros(adata.n_obs, np.float32), []
    sc.tl.score_genes(adata, present, score_name=name, random_state=seed)
    return adata.obs[name].to_numpy().astype(np.float32), present


def marker_positive(adata, genes):
    """Any nonzero transcript across the marker set. Robust at Xenium sensitivity and
    threshold-free, which matters for low-probe genes."""
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros(adata.n_obs, bool)
    return np.asarray((adata[:, present].X > 0).sum(axis=1)).ravel() > 0


def rect_distance(xy, x0, y0, x1, y1):
    """Euclidean distance from each point to the axis-aligned rectangle; 0 inside."""
    dx = np.maximum.reduce([x0 - xy[:, 0], np.zeros(len(xy)), xy[:, 0] - x1])
    dy = np.maximum.reduce([y0 - xy[:, 1], np.zeros(len(xy)), xy[:, 1] - y1])
    return np.hypot(dx, dy)


def call_producers(scores, pos, args):
    """Producer = high GABA-synthesis score AND not a lymphocyte.

    The percentile is per-section, so this is a relative call — it identifies the local
    top of the GABA distribution, not an absolute expression level. That is intentional:
    absolute cross-section comparison of a 3-probe gene is not defensible."""
    lymphoid = pos["bcell"] | pos["tcell"] | pos["plasma"]
    cut = np.percentile(scores["gaba_synth"][~lymphoid], args.producer_pct)
    return (scores["gaba_synth"] >= cut) & ~lymphoid, float(cut)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--idx", type=int, required=True, help="1-based row in corpus_sections.csv")
    p.add_argument("--rings-um", default="0-50,50-100,100-200",
                   help="annuli outside the TLS bbox, in um")
    p.add_argument("--producer-pct", type=float, default=90.0,
                   help="per-section percentile of gaba_synth defining a producer cell")
    p.add_argument("--annot-h5ad", default=None,
                   help="donated object; if given, producers come from labels not expression")
    p.add_argument("--annot-col", default="Annotation_Merged")
    p.add_argument("--producer-labels", default="",
                   help="comma-separated labels treated as producers, e.g. 'PT-like,Tumour'")
    p.add_argument("--tissue", default="renal_cell_carcinoma",
                   help="only run sections of this tissue; '' disables the guard")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--overwrite", action="store_true")
    args = p.parse_args()

    rings = []
    for r in args.rings_um.split(","):
        lo, hi = r.split("-")
        rings.append((float(lo), float(hi)))

    df = tc.load_corpus()
    row = df.iloc[args.idx - 1]
    section = row["sample_name"]
    # Guard: the mechanism is tumour-specific. Skin has no candidate malignant producer and
    # ~80 B cells in 910k, so a null there would mean nothing. Opt in explicitly with --tissue ''.
    if args.tissue and row["tissue"] != args.tissue:
        print(f"[{args.idx}] {section}: tissue={row['tissue']} != {args.tissue}, skipping")
        return
    out_pq = tc.out_root / "gaba_proximity" / f"{section}.parquet"
    out_pq.parent.mkdir(parents=True, exist_ok=True)
    if out_pq.exists() and not args.overwrite:
        print(f"[{args.idx}] {section}: gaba_proximity exists, skipping")
        return

    # TLS come from detection; subtypes are joined when the YOLO pass has run.
    det_pq = tc.out_root / "detections" / f"{section}.parquet"
    if not det_pq.exists():
        print(f"[{args.idx}] {section}: no detections — run detect_tls_section.py first")
        return
    det = pd.read_parquet(det_pq)
    sub_pq = tc.out_root / "subtypes" / f"{section}.parquet"
    if sub_pq.exists():
        sub = pd.read_parquet(sub_pq)
        keep = [c for c in ("tls_id", "tls_subtype", "step1_conf") if c in sub.columns]
        det = det.merge(sub[keep], on="tls_id", how="left")
    if len(det) == 0:
        pd.DataFrame().to_parquet(out_pq, index=False)
        print(f"[{args.idx}] {section}: no TLS")
        return

    xy, names, X = tc.read_spatial(row["spatial_h5"])
    adata = ad.AnnData(X)
    adata.var_names = names

    scores, used = {}, {}
    for name, genes in GENE_SETS.items():
        scores[name], used[name] = score_set(adata, genes, name, args.seed)
    pos = {name: marker_positive(adata, genes) for name, genes in GENE_SETS.items()}

    if args.annot_h5ad:
        from check_join import obs_col, obs_names
        labels = pd.Series(obs_col(args.annot_h5ad, args.annot_col),
                           index=obs_names(args.annot_h5ad))
        # spatial_h5 obs index is the join key (98.2% overlap for ccRCC; see RUNBOOK)
        import h5py
        with h5py.File(row["spatial_h5"], "r") as h:
            key = h["obs"].attrs.get("_index", "_index")
            key = key.decode() if isinstance(key, bytes) else key
            ids = [x.decode() if isinstance(x, bytes) else str(x) for x in h["obs"][key][:]]
        lab = labels.reindex(ids).to_numpy()
        wanted = {s.strip() for s in args.producer_labels.split(",") if s.strip()}
        producer = np.isin(lab, list(wanted))
        cut = np.nan
        producer_src = f"labels:{args.annot_col}"
    else:
        producer, cut = call_producers(scores, pos, args)
        producer_src = f"expression:p{args.producer_pct:g}"

    ptree = cKDTree(xy[producer]) if producer.any() else None
    sec_mean_gaba = float(scores["gaba_synth"].mean())

    out = []
    for r in det.itertuples():
        d = rect_distance(xy, r.x0, r.y0, r.x1, r.y1)
        inside = d == 0
        n_in = int(inside.sum())

        rec = {
            "tls_id": r.tls_id, "section": section, "tissue": r.tissue,
            "disease": r.disease, "patient_id": getattr(r, "patient_id", None),
            "tls_subtype": getattr(r, "tls_subtype", None),
            "tls_score": r.tls_score, "n_cells_det": r.n_cells,
            "area_um2": float(r.area_px * mpp ** 2),
            "n_cells_bbox": n_in,
            # ---- inside the TLS: the outcome variables
            "b_frac": float(pos["bcell"][inside].mean()) if n_in else np.nan,
            "plasma_frac": float(pos["plasma"][inside].mean()) if n_in else np.nan,
            "t_frac": float(pos["tcell"][inside].mean()) if n_in else np.nan,
            "gc_score": float(scores["gc"][inside].mean()) if n_in else np.nan,
            "aicda_frac": float(marker_positive(adata, ["AICDA"])[inside].mean())
                          if n_in else np.nan,
            # GABA receptor on the B cells specifically — the receiving side
            "gaba_recv_b": float(scores["gaba_recv"][inside & pos["bcell"]].mean())
                           if (inside & pos["bcell"]).any() else np.nan,
            "gaba_synth_in": float(scores["gaba_synth"][inside].mean()) if n_in else np.nan,
            # ---- outside the TLS: the exposure variable
            "dist_nearest_producer_um": (float(ptree.query(np.array([[r.cx, r.cy]]))[0][0] * mpp)
                                         if ptree is not None else np.nan),
            "sec_mean_gaba_synth": sec_mean_gaba,
            "producer_source": producer_src,
            "producer_cut": cut,
            "n_producers_section": int(producer.sum()),
        }
        for lo, hi in rings:
            ring = (d > lo / mpp) & (d <= hi / mpp)
            tag = f"{lo:g}_{hi:g}"
            rec[f"gaba_ring_{tag}"] = (float(scores["gaba_synth"][ring].mean())
                                       if ring.any() else np.nan)
            rec[f"prod_frac_ring_{tag}"] = (float(producer[ring].mean())
                                            if ring.any() else np.nan)
            rec[f"n_ring_{tag}"] = int(ring.sum())
        out.append(rec)

    res = pd.DataFrame(out)
    res.to_parquet(out_pq, index=False)
    first = f"{rings[0][0]:g}_{rings[0][1]:g}"
    print(f"[{args.idx}] {section}: {len(res)} TLS | "
          f"{int(producer.sum()):,}/{len(xy):,} producer cells ({producer_src}) | "
          f"genes used: gaba_synth={used['gaba_synth']} bcell={used['bcell']} | "
          f"median b_frac={res['b_frac'].median():.3f} "
          f"median gaba_ring_{first}={res[f'gaba_ring_{first}'].median():.3f} "
          f"-> {out_pq}", flush=True)


if __name__ == "__main__":
    main()
