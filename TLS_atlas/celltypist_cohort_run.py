"""Run the role-assigned CellTypist models over one cohort, in row chunks.

Handles three kinds of cohort, because the corpus stores them three different ways:
  * one annotated h5ad          CTCL, liver, ccRCC, skin
  * a directory of per-section h5ads   glioblastoma (gd11's files)
  * dj16's per-section spatial_data_processed.h5, located via corpus_sections_all.csv
    adrenocortical, pediatric ovary, and every other cohort with no annotated object

CellTypist needs EXPRESSION, not an annotation, so a cohort with no manual labels still runs.
Only the manual half of the comparison is missing.

Why chunked: liver is 10.4M x 5,101; reading its counts layer whole needs >100 GB. Chunks are
sliced straight out of the on-disk CSR, so only the current block is in memory.

Why no majority_voting: over_clustering clusters span chunk boundaries, so voting inside a
chunk silently differs from voting over the cohort. The agreement we want is BETWEEN MODELS,
which is per-cell and chunk-invariant. Per-cell probabilities are kept, so unlike am74's run a
real confidence exists.
"""
from __future__ import annotations

import argparse, csv, glob, os, sys, time
import h5py, numpy as np, pandas as pd
import scipy.sparse as sp
import anndata as ad
import celltypist
from celltypist import models as ct_models

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import celltypist_cohorts as C
import celltypist_config as cfg


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def read_str_col(obs, name):
    """One obs column as strings, categorical or not, without loading the frame."""
    if name is None or name not in obs:
        return None
    node = obs[name]
    if isinstance(node, h5py.Group) and "categories" in node:
        cats = np.array([_s(c) for c in node["categories"][:]], dtype=object)
        codes = node["codes"][:]
        out = np.full(codes.shape[0], "", dtype=object)
        ok = codes >= 0                      # anndata stores NaN as -1
        out[ok] = cats[codes[ok]]
        return out
    return np.array([_s(x) for x in node[:]], dtype=object)


def csr_chunk(grp, a, b, n_var):
    indptr = grp["indptr"][a:b + 1]
    lo, hi = int(indptr[0]), int(indptr[-1])
    return sp.csr_matrix((grp["data"][lo:hi].astype(np.float32),
                          grp["indices"][lo:hi],
                          indptr - lo), shape=(b - a, n_var))


def sources(spec):
    """(section_name, path) pairs for this cohort, in a stable order."""
    if "path" in spec:
        return [(None, spec["path"])]
    if "files_glob" in spec:
        ex = spec.get("files_exclude")
        fs = sorted(f for f in glob.glob(spec["files_glob"]) if not (ex and ex in f))
        return [(os.path.basename(f)[:-5], f) for f in fs]
    if "from_corpus" in spec:
        out = []
        with open(C.CORPUS_CSV) as fh:
            for r in csv.DictReader(fh):
                if r["tissue"] == spec["from_corpus"] and r.get("spatial_h5"):
                    out.append((r["sample_name"], r["spatial_h5"]))
        seen, uniq = set(), []
        for s, p in out:                      # the csv has one duplicate row
            if s not in seen:
                seen.add(s); uniq.append((s, p))
        return uniq
    raise SystemExit("cohort spec names no source")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=sorted(C.COHORTS))
    p.add_argument("--out", default=C.OUT_DIR)
    p.add_argument("--chunk", type=int, default=C.CHUNK)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--max-files", type=int, default=0)
    p.add_argument("--models", default="",
                   help="override the cohort's model list. 'all_human' uses every human model "
                        "in CELLTYPIST_MODELS.tsv; or a comma-separated list of names.")
    p.add_argument("--models-tsv",
                   default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/docs/CELLTYPIST_MODELS.tsv")
    a = p.parse_args()

    spec = C.COHORTS[a.cohort]
    os.makedirs(a.out, exist_ok=True)
    ct_models.models_path = C.MODEL_DIR
    available = ct_models.get_all_models()

    if a.models == "all_human":
        # every human model. The 13 non-human ones are excluded by species, which is detected
        # from the model name and vocabulary in celltypist_ontology.py, not hand-listed.
        import csv as _csv
        want_names = [r["model"] for r in _csv.DictReader(open(a.models_tsv), delimiter="\t")
                      if r["species"] == "human"]
        print(f"  --models all_human: {len(want_names)} models", flush=True)
    elif a.models:
        want_names = [x.strip() for x in a.models.split(",") if x.strip()]
    else:
        want_names = spec["models"]

    wanted = []
    for m in want_names:
        r = cfg.resolve_model(m, available)
        if r is None:
            print(f"  MODEL MISSING, skipped: {m}", flush=True)
        else:
            wanted.append(r)
    if not wanted:
        sys.exit(f"no usable models for {a.cohort}")
    print(f"{a.cohort}: models = {wanted}", flush=True)
    loaded = {m: ct_models.Model.load(cfg.model_file(m)) for m in wanted}

    srcs = sources(spec)
    if a.max_files:
        srcs = srcs[:a.max_files]
    print(f"  {len(srcs)} source file(s)", flush=True)

    parts, total, t0 = [], 0, time.time()
    for si, (sec_name, path) in enumerate(srcs):
        if not os.path.exists(path):
            print(f"  MISSING FILE, skipped: {path}", flush=True); continue
        with h5py.File(path, "r") as f:
            var = f["var"]
            vk = spec.get("var_key")
            if not vk or vk not in var:
                vk = _s(var.attrs.get("_index", "_index"))
            genes = np.array([_s(g) for g in var[vk][:]], dtype=object)
            n_var = len(genes)

            obs = f["obs"]
            oidx = _s(obs.attrs.get("_index", "_index"))
            cell_ids = read_str_col(obs, oidx)
            n_obs = len(cell_ids)
            section = read_str_col(obs, spec.get("section_col"))
            manual = read_str_col(obs, spec.get("manual_col"))

            lay = spec.get("counts_layer")
            grp = f["layers"][lay] if (lay and "layers" in f and lay in f["layers"]) else f["X"]
            src = f"layers/{lay}" if (lay and grp is not f["X"]) else "X"

            # Guard against double log-transform: a counts matrix is integral, a log1p one is
            # not and is small. Refusing here is better than silently log-logging a cohort.
            xform = spec.get("x_transform")
            probe = grp["data"][:200000] if "data" in grp else np.array([1.0])
            mx, integral = float(probe.max()), bool(np.allclose(probe, np.round(probe)))
            if xform == "log1p_counts":
                # expm1 must land back on integers, or the source is not log1p(counts)
                back = np.expm1(probe)
                if not np.allclose(back, np.round(back), atol=1e-3):
                    sys.exit(f"{path}: x_transform=log1p_counts but expm1 is not integral")
            elif not integral and mx < 20:
                sys.exit(f"{path}: {src} looks already log-normalised "
                         f"(max {mx:.2f}, non-integer). Name a counts layer.")
            if si == 0:
                print(f"  reading {src}  max {mx:.1f} integral={integral} "
                      f"transform={xform or 'none'}", flush=True)

            end = min(n_obs, a.limit) if a.limit else n_obs
            for start in range(0, end, a.chunk):
                stop = min(start + a.chunk, end)
                X = csr_chunk(grp, start, stop, n_var)
                if xform == "log1p_counts":
                    X.data = np.expm1(X.data)
                sub = ad.AnnData(X=X, var=pd.DataFrame(index=genes))
                tot = np.asarray(sub.X.sum(axis=1)).ravel()
                tot[tot == 0] = 1.0
                sub.X = sp.diags(1e4 / tot) @ sub.X
                sub.X.data = np.log1p(sub.X.data)

                block = {"cell_id": cell_ids[start:stop]}
                block["section"] = (section[start:stop] if section is not None
                                    else np.full(stop - start, sec_name or "", dtype=object))
                if manual is not None:
                    block["manual_celltype"] = manual[start:stop]
                for m in wanted:
                    res = celltypist.annotate(sub, model=loaded[m], majority_voting=False)
                    block[f"{m}__label"] = res.predicted_labels["predicted_labels"].to_numpy()
                    block[f"{m}__prob"] = res.probability_matrix.to_numpy().max(axis=1).astype(np.float32)
                parts.append(pd.DataFrame(block))
                total += stop - start
            el = time.time() - t0
            print(f"  [{si+1}/{len(srcs)}] {os.path.basename(path)[:44]:44s} "
                  f"{n_obs:>9,} cells  total {total:>10,}  {el:6.0f}s", flush=True)

    df = pd.concat(parts, ignore_index=True)
    out = os.path.join(a.out, f"{a.cohort}.parquet")
    df.to_parquet(out, index=False)
    print(f"wrote {out}  {df.shape[0]:,} x {df.shape[1]}  in {time.time()-t0:.0f}s", flush=True)
    for m in wanted:
        vc = df[f"{m}__label"].value_counts().head(5)
        print(f"  {m}: {df[f'{m}__label'].nunique()} labels | " +
              " | ".join(f"{k} {v:,}" for k, v in vc.items()), flush=True)


if __name__ == "__main__":
    main()
