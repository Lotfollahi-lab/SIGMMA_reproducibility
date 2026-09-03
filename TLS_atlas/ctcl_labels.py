"""What the CTCL annotation actually contains, and whether it joins to our sections.

Ciro's zarr (`...--integration=3d675be33d.zarr`) has arrived as an h5ad under our own space:
  /lustre/scratch126/cellgen/lotfollahi/ss69/mf_xe_v2_20260825_3d675be33d.h5ad

Three things need answering before CTCL can join lung and ccRCC as an aggregate cohort:

  1. WHICH COLUMN holds the cell type. The label column was never named, only "TBC - run
     inspect_zarr.py; filter on the `disease` column".
  2. WHETHER THERE IS A B COMPARTMENT. That is the D30 test, and it is what decides whether
     the cross-organ claim is two tissues or three. skin passed this test with 80 B cells,
     which is to say it failed.
  3. WHETHER THE CELL IDS JOIN to our 78 CTCL sections.

Read through ANNDATA, never our own h5py categorical reader. That reader has now misread
categoricals twice in this project (the CellTypist labels as integer codes, and a scare over
liver's L3_annot), so anything that decides a cohort goes through the library.

Read `obs` and NOTHING ELSE. `read_h5ad(backed='r')` was tried first and died: backed mode
keeps only X on disk, and this object has layers/obsm that anndata loads eagerly, so it hit
`sparse_dataset(elem).to_memory()` and blew past 16G (job 9088). `read_elem` on the obs group
uses anndata's own decoder, so categoricals still decode correctly, but nothing outside obs
is touched.

  bsub < ctcl_labels.sh
"""
import argparse
import collections

import h5py
import pandas as pd

# anndata moved read_elem twice; accept whichever this env has.
try:
    from anndata.io import read_elem
except ImportError:
    try:
        from anndata.experimental import read_elem
    except ImportError:
        from anndata._io.specs import read_elem

# Same vocabulary as manual_labels_by_tissue.py, so CTCL is judged by the rule that ruled
# skin and adrenocortical out rather than a friendlier one invented for it.
LYMPH = ("b cell", "b-cell", "bcell", "b lymph", "plasma", "t cell", "t-cell", "t lymph",
         "cd4", "cd8", "treg", "tfh", "trm", "nk ", "nk cell", "nkt", "lymphoid",
         "lymphocyte", "th1", "th2", "th17", "tcm", "tem", "naive t", "germinal")
B_ONLY = ("b cell", "b-cell", "bcell", "b lymph", "germinal", "follicular b", "memory b",
          "naive b", "plasmablast")
PLASMA = ("plasma",)


def is_lymphoid(s):
    return any(k in s.lower() for k in LYMPH)


def matches(s, keys):
    return any(k in s.lower() for k in keys)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--path",
                   default="/lustre/scratch126/cellgen/lotfollahi/ss69/"
                           "mf_xe_v2_20260825_3d675be33d.h5ad")
    p.add_argument("--max-cats", type=int, default=250,
                   help="skip columns with more levels than this; they are ids, not labels")
    p.add_argument("--top", type=int, default=40)
    a = p.parse_args()

    with h5py.File(a.path, "r") as f:
        obs = read_elem(f["obs"])
        n_var = len(read_elem(f["var"]).index) if "var" in f else -1
        top = sorted(f.keys())
    print(f"{a.path}\n{len(obs):,} cells x {n_var:,} genes")
    print(f"top-level groups: {top}\n")

    print("=== obs columns ===")
    for c in obs.columns:
        print(f"  {c:<45} {obs[c].dtype}")

    print("\n=== cell ids (does this join to our sections?) ===")
    print("  index name:", obs.index.name)
    for v in list(obs.index[:5]):
        print("   ", v)

    # Every low-cardinality column, with its lymphoid fraction. The label column is not
    # named anywhere, so let the data say which column is a cell-type annotation: the one
    # whose vocabulary contains T and B cells.
    print("\n=== candidate label columns ===")
    ranked = []
    for c in obs.columns:
        try:
            vc = obs[c].astype(str).value_counts()
        except Exception as e:                      # object columns holding odd types
            print(f"  {c}: unreadable ({e})")
            continue
        if len(vc) < 2 or len(vc) > a.max_cats:
            continue
        n_lymph = sum(v for k, v in vc.items() if is_lymphoid(k))
        ranked.append((n_lymph / vc.sum(), len(vc), c, vc))

    ranked.sort(reverse=True)
    for frac, ncat, c, vc in ranked:
        flag = "  <-- looks like the cell type column" if frac > 0.01 else ""
        print(f"\n  {c}  ({ncat} levels, {frac:.1%} lymphoid){flag}")
        for k, v in vc.head(a.top).items():
            mark = " *" if is_lymphoid(k) else ""
            print(f"     {k:<50} {v:>10,}{mark}")
        if len(vc) > a.top:
            print(f"     ... {len(vc) - a.top} more levels")

    if not ranked:
        raise SystemExit("no column with 2..max_cats levels; nothing here is a label column")

    # D30 test on the best candidate.
    frac, ncat, best, vc = ranked[0]
    print(f"\n=== D30 test on `{best}` ===")
    tot = int(vc.sum())
    nb = int(sum(v for k, v in vc.items() if matches(k, B_ONLY)))
    npl = int(sum(v for k, v in vc.items() if matches(k, PLASMA)))
    nly = int(sum(v for k, v in vc.items() if is_lymphoid(k)))
    print(f"  labelled cells  {tot:>12,}")
    print(f"  labels          {ncat:>12,}")
    print(f"  lymphoid        {nly:>12,}  {nly/tot:6.2%}")
    print(f"  B cells         {nb:>12,}")
    print(f"  plasma          {npl:>12,}")
    print("\n  B labels counted:",
          [k for k in vc.index if matches(k, B_ONLY)] or "NONE")
    print("  verdict:", "usable B compartment" if nb >= 1000 else
          "NO usable B compartment - CTCL cannot carry the aggregate analysis")

    # The inventory says to filter on `disease`; check it exists and is not degenerate,
    # because a mycosis fungoides object may well carry healthy controls too.
    for c in ("disease", "condition", "diagnosis", "sample_type"):
        if c in obs.columns:
            print(f"\n=== `{c}` (filter before counting anything) ===")
            print(obs[c].astype(str).value_counts().to_string())


if __name__ == "__main__":
    main()
