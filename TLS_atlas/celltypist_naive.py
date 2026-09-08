"""Naive all-model consensus from am74's existing 49-model predictions, joined to our cells.

THE JOIN. am74's cell ids (`1002_batch68_0`) are not ours, and his liver/kidney/brain cells
come from raw instrument runs rather than the QC'd objects our manual labels sit on. So the
bridge is the expression fingerprint: the SET of genes non-zero in a cell, over genes common
to both objects. Any monotone transform (his log1pnorm, our counts) preserves it. Measured
collision rate inside our objects is 0.00%, and the same test proved am74's unnamed `skin`
bucket is our skin (857,611 matches) and contains no CTCL at all (0 of 3.1M).

THE CONSENSUS. All 49 model labels are mapped through the shared ontology first, per
(model, label), because the models do not share a label space and `GC` means different things
in a tonsil model and a brain model. Only then are votes counted. This is deliberately the
NAIVE rule your section 3 asks for: every model votes on every category, no eligibility, no
tissue relevance. It is the baseline the context-aware rule is measured against, not a
recommendation.
"""
from __future__ import annotations

import argparse, collections, csv, glob, hashlib, os, re, sys
import h5py, numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import celltypist_ontology as onto
import celltypist_cohorts as C

SHARD_DIR = ("/lustre/scratch126/cellgen/lotfollahi/am74/"
             "merged_expression_from_corpus110m_commongenes")
RESULTS = f"{SHARD_DIR}/celltypist_results"
MIN_GENES = 40
CHUNK = 200_000

# our cohort -> am74's tissue value, and the object our manual labels live in
COHORT_TISSUE = {
    "liver": "liver",
    "renal_cell_carcinoma": "kidney",
    "glioblastoma": "brain",
    "skin": "skin",
}


def _s(x): return x.decode() if isinstance(x, bytes) else str(x)


def genes_of(f):
    v = f["var"]; k = _s(v.attrs.get("_index", "_index"))
    if k not in v:
        k = "gene_name" if "gene_name" in v else list(v)[0]
    return np.array([_s(g) for g in v[k][:]], dtype=object)


def cat_col(o, name):
    x = o[name]
    if isinstance(x, h5py.Group) and "categories" in x:
        c = np.array([_s(s) for s in x["categories"][:]], dtype=object)
        return c, x["codes"][:]
    v = np.array([_s(s) for s in x[:]], dtype=object)
    u, inv = np.unique(v, return_inverse=True)
    return u, inv


def fingerprints(grp, gene_pos, rows=None, chunk=CHUNK):
    """(hash, row_index) for every cell expressing >= MIN_GENES of the common genes."""
    hs, ix = [], []
    n = grp["indptr"].shape[0] - 1
    for a in range(0, n, chunk):
        b = min(a + chunk, n)
        ip = grp["indptr"][a:b + 1]
        idx = grp["indices"][int(ip[0]):int(ip[-1])]
        off = ip - int(ip[0])
        for i in range(b - a):
            r = a + i
            if rows is not None and not rows[r]:
                continue
            g = gene_pos[idx[off[i]:off[i + 1]]]
            g = np.sort(g[g >= 0])
            if len(g) < MIN_GENES:
                continue
            hs.append(hashlib.blake2b(g.astype(np.int32).tobytes(), digest_size=8).digest())
            ix.append(r)
    return hs, np.array(ix, dtype=np.int64)


def our_sources(spec):
    """Our side may be one h5ad or many. Order MUST match celltypist_cohort_run.py, because
    the `row` index written here indexes into that run's concatenated output."""
    if "path" in spec:
        return [spec["path"]]
    if "files_glob" in spec:
        ex = spec.get("files_exclude")
        return sorted(f for f in glob.glob(spec["files_glob"]) if not (ex and ex in f))
    if "from_corpus" in spec:
        out, seen = [], set()
        with open(C.CORPUS_CSV) as fh:
            for r in csv.DictReader(fh):
                if r["tissue"] == spec["from_corpus"] and r.get("spatial_h5") \
                        and r["sample_name"] not in seen:
                    seen.add(r["sample_name"]); out.append(r["spatial_h5"])
        return out
    raise SystemExit("cohort spec names no source")


def model_order(used_csv):
    """The 49 models in the column order am74's labels csv actually uses."""
    rows = sorted(csv.DictReader(open(used_csv)), key=lambda r: int(r["col_block"]))
    return [re.sub(r"\.pkl$", "", r["model"]) for r in rows]


def read_shard_labels(shard_stem, models):
    """cell_id + one predicted_labels column per model, read positionally.

    The header repeats `predicted_labels` 49 times, so pandas cannot address them by name.
    Columns are cell_id then (predicted_labels, over_clustering, majority_voting) per model,
    hence positions 1, 4, 7, ... and 1 + 3n in general.
    """
    path = f"{RESULTS}/{shard_stem}_labels.csv"
    cols = [0] + [1 + 3 * i for i in range(len(models))]
    df = pd.read_csv(path, header=0, usecols=cols, names=["cell_id"] + models,
                     dtype=str, engine="c", low_memory=False)
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cohort", choices=sorted(COHORT_TISSUE))
    ap.add_argument("--used-csv", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/"
                                          "celltypist_models_used.csv")
    ap.add_argument("--onto", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/docs/"
                                      "CELLTYPIST_ONTOLOGY.tsv")
    ap.add_argument("--out", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/naive")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    cohort = a.cohort
    tissue = COHORT_TISSUE[cohort]
    spec = C.COHORTS[cohort]
    models = model_order(a.used_csv)
    print(f"{cohort}: am74 tissue '{tissue}', {len(models)} models", flush=True)

    # (model,label) -> broad, so `GC` resolves differently per model
    lab2broad = {}
    for r in csv.DictReader(open(a.onto), delimiter="\t"):
        lab2broad[(r["model"], r["label"])] = r["broad"]

    # ---- common gene space
    with h5py.File(sorted(glob.glob(f"{SHARD_DIR}/shard_*.h5ad"))[0], "r") as f:
        common = set(genes_of(f).tolist())
    our_files = our_sources(spec)
    with h5py.File(our_files[0], "r") as f:
        common &= set(genes_of(f).tolist())
    common = sorted(common)
    pos = {g: i for i, g in enumerate(common)}
    print(f"  common genes: {len(common):,}", flush=True)

    # ---- am74 side: fingerprint + 49 labels
    parts = []
    for p in sorted(glob.glob(f"{SHARD_DIR}/shard_*.h5ad")):
        stem = os.path.basename(p)[:-5]
        with h5py.File(p, "r") as f:
            o = f["obs"]
            tc, tcod = cat_col(o, "tissue")
            if tissue not in tc:
                continue
            m = tcod == list(tc).index(tissue)
            if not m.any():
                continue
            gp = np.array([pos.get(g, -1) for g in genes_of(f)], dtype=np.int32)
            hs, ix = fingerprints(f["X"], gp, rows=m)
            cid_c, cid_cod = cat_col(o, "cell_id")
            cids = cid_c[cid_cod[ix]]
        lab = read_shard_labels(stem, models).set_index("cell_id")
        keep = lab.reindex(pd.Index(cids))
        keep.insert(0, "fp", hs)
        parts.append(keep.reset_index(drop=True))
        print(f"  {stem}: {int(m.sum()):,} {tissue} cells, {len(hs):,} fingerprinted", flush=True)
    if not parts:
        sys.exit(f"no {tissue} cells found in any shard")
    am = pd.concat(parts, ignore_index=True)
    am = am.drop_duplicates("fp", keep=False)      # ambiguous fingerprints help nobody
    print(f"  am74 {tissue}: {len(am):,} uniquely fingerprinted cells", flush=True)

    # ---- our side: fingerprint keyed to the row index of the concatenated cohort run
    all_h, all_i, offset = [], [], 0
    for f_i, fp_path in enumerate(our_files):
        with h5py.File(fp_path, "r") as f:
            gp = np.array([pos.get(g, -1) for g in genes_of(f)], dtype=np.int32)
            lay = spec.get("counts_layer")
            grp = f["layers"][lay] if (lay and "layers" in f and lay in f["layers"]) else f["X"]
            h, i = fingerprints(grp, gp)
            n_here = grp["indptr"].shape[0] - 1
        all_h += h
        all_i.append(i + offset)
        offset += n_here
        if len(our_files) > 1:
            print(f"    [{f_i+1}/{len(our_files)}] {os.path.basename(fp_path)[:40]:40s} "
                  f"{n_here:>9,} cells", flush=True)
    ours = pd.DataFrame({"fp": all_h, "row": np.concatenate(all_i)}
                        ).drop_duplicates("fp", keep=False)
    print(f"  our {cohort}: {len(ours):,} uniquely fingerprinted cells", flush=True)

    j = ours.merge(am, on="fp", how="inner")
    print(f"  JOINED: {len(j):,} cells "
          f"({100*len(j)/max(len(ours),1):.1f}% of our object)", flush=True)
    if not len(j):
        sys.exit("no join, stopping rather than writing an empty table")

    # ---- naive consensus over all 49, after ontology mapping
    B = pd.DataFrame(index=j.index)
    for m in models:
        s = j[m].astype(str)
        u = pd.Index(s.unique())
        B[m] = s.map({x: lab2broad.get((m, x), "other") for x in u})
    B = B.where(~B.isin(["other", "unknown", "ambiguous"]))

    cats = sorted({c for c in pd.unique(B.values.ravel()) if isinstance(c, str)})
    cnt = np.stack([(B == c).sum(axis=1).to_numpy() for c in cats], axis=1).astype(float)
    nvote = B.notna().sum(axis=1).to_numpy()
    best = cnt.argmax(axis=1)
    nbest = cnt[np.arange(len(j)), best]
    frac = np.divide(nbest, np.where(nvote == 0, 1, nvote))
    tot = cnt.sum(axis=1, keepdims=True)
    p = np.divide(cnt, np.where(tot == 0, 1, tot))
    with np.errstate(divide="ignore", invalid="ignore"):
        ent = -(p * np.where(p > 0, np.log2(p), 0.0)).sum(axis=1)
    second = np.sort(cnt, axis=1)[:, -2] if cnt.shape[1] > 1 else np.zeros(len(j))

    out = pd.DataFrame({
        "row": j["row"].to_numpy(),
        "celltypist_allmodels_broad": np.where(nvote > 0,
                                               np.array(cats, dtype=object)[best], "unknown"),
        "celltypist_allmodels_n_models": nvote,
        "celltypist_allmodels_vote_fraction": frac,
        "celltypist_allmodels_entropy": ent,
        "celltypist_allmodels_runnerup_votes": second,
    })
    path = os.path.join(a.out, f"{cohort}.parquet")
    out.to_parquet(path, index=False)
    print(f"wrote {path}  {len(out):,} rows", flush=True)
    vc = out["celltypist_allmodels_broad"].value_counts()
    print("  naive consensus:", " | ".join(f"{k} {v:,}" for k, v in vc.head(8).items()))
    print(f"  median vote fraction {np.median(frac):.3f}  median entropy {np.median(ent):.3f}")


if __name__ == "__main__":
    main()
