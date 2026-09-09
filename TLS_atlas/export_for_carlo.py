"""Build the h5ad Carlo asked for: annotated and un-annotated cells in one object per cohort,
with the request stated explicitly in obs and uns.

Design follows his words - "a H5ad with the annotated and the not-annotated, explicing where
you would like an annotation (which condition etc.)". So each file mixes sections that already
have a label with sections that do not, so label transfer within the cohort is possible, and
every cell carries:

  annotation_status     'annotated' | 'NEEDS ANNOTATION'
  existing_annotation   the label we already have, or '' if none
  annotation_source     who produced the existing label
  celltypist_context    our own automated call (role-assigned models)
  celltypist_allmodels  our own automated call (all 48 human models), where it exists
  annotation_request    plain text saying what we are asking for on that cell

One file per cohort rather than one merged file, because the gene panels differ by an order of
magnitude (ovary 477 genes, adrenocortical ~4,940) and merging on the intersection would throw
away the panel that makes the larger cohorts annotatable.

X is RAW COUNTS. dj16's spatial_h5 stores log1p(counts) with no library-size normalisation
(expm1 row sums track obs.total_counts), so counts are recovered with expm1 and handed over
raw, which is what any annotation workflow will want to normalise itself.
"""
from __future__ import annotations

import argparse, csv, collections, os, sys
import h5py, numpy as np, pandas as pd
import scipy.sparse as sp
import anndata as ad

CORPUS = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/corpus_sections_all.csv"
ACC_CSV = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotations/xenium_5k_broad_cell_annotations.csv"
GBM_DIR = "/lustre/scratch126/cellgen/lotfollahi/ms83/gbm/xenium"
CONS = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/consensus_sets"

REQUESTS = {
    "pediatric_ovary": dict(
        condition="Paediatric ovarian tissue with metastatic disease. CAF-rich; immune "
                  "composition never characterised.",
        ask="Everything. No manual annotation exists for this cohort and no owner has been "
            "found. We most need the lymphoid compartment resolved: B vs T vs plasma vs "
            "NK/ILC, rather than a single 'lymphoid' class.",
        caveat="477-gene panel in ALL 55 sections. CellTypist matched only 186-277 features "
               "and returned implausible calls (69% of the cohort as macrophages), so our "
               "automated annotation for this cohort is not trustworthy and is included only "
               "to show what NOT to rely on.",
    ),
    "adrenocortical_carcinoma": dict(
        condition="Adrenocortical carcinoma, plus benign and normal adrenal, paediatric and "
                  "adult, two studies (Rahbari 20/0041, Martincorena 19/0026). Mostly "
                  "Paxgene-fixed for WGS, which degrades RNA; PD69153a is the one "
                  "fresh-frozen case.",
        ask="The 16 sections with no annotation at all, and finer immune labels on the 6 that "
            "have them. The existing annotation has a single 'Lymphoid' class of 714 cells, "
            "which cannot show a B compartment. B vs T vs plasma is what we need.",
        caveat="The existing labels come from the Rahbari group and cover 6 of 22 sections. "
               "Their cell ids are a row index into their own object and do not join to ours, "
               "so the labels shown here are section-level context, not a per-cell join.",
    ),
    "glioblastoma": dict(
        condition="Glioblastoma, an immune-privileged site. Used in our work as a specificity "
                  "control: lymphoid aggregates should be rare or absent.",
        ask="The 9 sections with no annotation. The 10 annotated ones came from gd11 as "
            "tumour-state labels (AC-progenitor-like, OPC-like, Hypoxic), which are useful "
            "but carry no immune detail. Any immune breakdown would help.",
        caveat="Our automated annotation here is weak: the only brain model available "
               "(Developing_Human_Brain) matches just 389 of the panel's genes.",
    ),
}


def _s(x): return x.decode() if isinstance(x, bytes) else str(x)


def sections_for(tissue):
    out, seen = [], set()
    for r in csv.DictReader(open(CORPUS)):
        if r["tissue"] == tissue and r["sample_name"] not in seen and r.get("spatial_h5"):
            seen.add(r["sample_name"]); out.append((r["sample_name"], r["spatial_h5"],
                                                    r.get("disease", "")))
    return out


def annotated_sections(tissue):
    if tissue == "adrenocortical_carcinoma":
        s = set()
        for r in csv.DictReader(open(ACC_CSV)):
            v = r.get("sample_name")
            if v:
                s.add(v.split("__")[0])
        return s
    if tissue == "glioblastoma":
        import glob
        return {os.path.basename(f)[:-5] for f in glob.glob(f"{GBM_DIR}/*.h5ad")
                if "_with_visium_niches" not in f}
    return set()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cohort", choices=sorted(REQUESTS))
    ap.add_argument("--per-cohort", type=int, default=150_000,
                    help="cells to keep, stratified across sections")
    ap.add_argument("--out", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/for_carlo")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(0)

    spec = REQUESTS[a.cohort]
    secs = sections_for(a.cohort)
    ann = annotated_sections(a.cohort)
    print(f"{a.cohort}: {len(secs)} sections, {len(ann)} with an existing annotation",
          flush=True)

    # our own automated calls, positional per cohort (see the consensus-to-tile-join note:
    # consensus row i is obs row i, never a cell_id join)
    cons = None
    cp = os.path.join(CONS, f"{a.cohort}.parquet")
    if os.path.exists(cp):
        cons = pd.read_parquet(cp, columns=["celltypist_context_broad",
                                            "celltypist_allmodels_broad", "consensus_broad"])
        print(f"  consensus table: {len(cons):,} rows (positional)", flush=True)

    per = max(1, a.per_cohort // max(len(secs), 1))
    blocks, offset = [], 0
    for name, path, disease in secs:
        if not os.path.exists(path):
            offset_skip = None
            print(f"  MISSING {name}"); continue
        with h5py.File(path, "r") as f:
            genes = np.array([_s(g) for g in f["var"]["gene_name"][:]], dtype=object)
            n = f["obs"]["cell_id"].shape[0]
            take = np.sort(rng.choice(n, min(per, n), replace=False))
            g = f["X"]
            ip = g["indptr"][:]
            rows_, cols_, vals_ = [], [], []
            for j, i in enumerate(take):
                lo, hi = int(ip[i]), int(ip[i + 1])
                idx = g["indices"][lo:hi]
                dat = np.expm1(g["data"][lo:hi])          # stored as log1p(counts)
                rows_.append(np.full(len(idx), j)); cols_.append(idx); vals_.append(dat)
            X = sp.csr_matrix((np.concatenate(vals_), (np.concatenate(rows_),
                               np.concatenate(cols_))), shape=(len(take), len(genes)))
            cid = np.array([_s(c) for c in f["obs"]["cell_id"][:][take]], dtype=object)
            xy = f["obsm"]["spatial"][:][take]

        is_ann = name.split("_")[0] in ann if a.cohort == "adrenocortical_carcinoma" else name in ann
        obs = pd.DataFrame({
            "cell_id": cid,
            "section": name,
            "cohort": a.cohort,
            "condition": disease or spec["condition"][:60],
            "annotation_status": "annotated" if is_ann else "NEEDS ANNOTATION",
            "existing_annotation": "",
            "annotation_source": ("Rahbari group, broad only" if is_ann and a.cohort ==
                                  "adrenocortical_carcinoma" else
                                  "gd11, tumour states" if is_ann else ""),
            "annotation_request": spec["ask"] if not is_ann else "finer immune labels welcome",
        })
        if cons is not None and offset + n <= len(cons):
            sub = cons.iloc[offset + take]
            obs["celltypist_context"] = sub["celltypist_context_broad"].to_numpy()
            obs["celltypist_allmodels"] = sub["celltypist_allmodels_broad"].to_numpy()
            obs["our_consensus"] = sub["consensus_broad"].to_numpy()
        offset += n

        A = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
        A.obsm["spatial"] = xy
        blocks.append(A)
        print(f"  {name:<40} {n:>9,} cells -> {len(take):,} kept  "
              f"{'ANNOTATED' if is_ann else 'needs annotation'}", flush=True)

    # INNER join on genes, deliberately. Sections within a cohort can have different panels
    # (glioblastoma is 4,949 genes in 4 sections and 431 in the other 15). An outer join would
    # fill the missing genes with 0, which reads as "not expressed" when the truth is
    # "not measured" - the single most misleading thing we could hand someone to annotate from.
    out = ad.concat(blocks, join="inner", index_unique=None)
    out.obs_names_make_unique()
    out.uns["request"] = {
        "from": "Shadi Shafighi (ss69), Lotfollahi group",
        "cohort": a.cohort,
        "condition": spec["condition"],
        "what_we_need": spec["ask"],
        "caveat": spec["caveat"],
        "X": "raw counts (recovered from dj16 log1p storage with expm1); not normalised",
        "subsampled": f"{len(out):,} of the cohort's cells, stratified across all sections",
        "genes": "intersection of the panels present in this cohort, so every gene here was "
                 "measured in every cell. Sections with a larger panel have had their extra "
                 "genes dropped rather than other sections padded with false zeros.",
        "our_automated_calls": "celltypist_context / celltypist_allmodels / our_consensus are "
                               "OUR OWN CellTypist output, provided as a starting point only. "
                               "They are not ground truth and should not constrain you.",
    }
    path = os.path.join(a.out, f"{a.cohort}_for_annotation.h5ad")
    out.write_h5ad(path, compression="gzip")
    print(f"\nwrote {path}  {out.n_obs:,} cells x {out.n_vars:,} genes", flush=True)
    print(out.obs["annotation_status"].value_counts().to_string())


if __name__ == "__main__":
    main()
