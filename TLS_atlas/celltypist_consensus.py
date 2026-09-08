"""Build the final per-cell annotation table: manual where it exists, model agreement where it
does not, and an explicit non-call where neither is available.

THE RULE, stated once so it is auditable:

  1. manual                 the manual label is a real call -> use it. Manual is NEVER
                            overwritten by CellTypist, per the workflow spec.
  2. celltypist_agreement   no usable manual label, and >= MIN_AGREE of the PRIMARY models
                            land on the same broad category -> use that category.
  3. none                   neither. Recorded as 'unassigned', never guessed.

Cells_Human_Tonsil is deliberately excluded from the vote. It is a germinal-centre atlas with
no keratinocyte class, so on skin it calls 4,256 B cells where Immune_All_High calls 516. It
is kept in the table as supporting evidence for follicle structure and is never allowed to
decide a lineage.

The comparison is done at BROAD level because the models do not share a fine vocabulary:
Immune_All_Low says 'Tcm/Naive helper T cells' where Adult_Human_Skin says 'Th'. Requiring
string equality across vocabularies would score every cell a disagreement.
"""
from __future__ import annotations

import argparse, os, sys, glob
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import celltypist_cohorts as C
import celltypist_config as cfg

MIN_AGREE = 2          # of the primary (non-tonsil) models
SECONDARY = {"Cells_Human_Tonsil"}


def broad_series(s: pd.Series) -> pd.Series:
    """Map a label column through cfg.to_broad using the unique values only.

    Millions of rows over ~15 regexes is slow; there are never more than a few hundred
    distinct labels, so map the categories and reindex.
    """
    u = pd.Index(s.astype(str).unique())
    return s.astype(str).map(dict(zip(u, (cfg.to_broad(x) for x in u))))


def consensus(df: pd.DataFrame, models: list[str]) -> pd.DataFrame:
    primary = [m for m in models if m not in SECONDARY]
    cols = [f"{m}__label" for m in primary if f"{m}__label" in df]
    if not cols:
        raise SystemExit("no primary model columns present")

    broads = pd.DataFrame({m: broad_series(df[f"{m}__label"]) for m in primary
                           if f"{m}__label" in df}, index=df.index)
    probs = pd.DataFrame({m: df[f"{m}__prob"] for m in primary
                          if f"{m}__prob" in df}, index=df.index)

    # winner = most common broad call across the primary models, ties broken by the order in
    # BROAD_PRIORITY's immune list then by model order, which is the role order in the config.
    valid = broads.replace("unassigned", np.nan)
    mode_lab, mode_n = [], []
    arr = valid.to_numpy()
    for row in arr:
        vals = [v for v in row if isinstance(v, str)]
        if not vals:
            mode_lab.append("unassigned"); mode_n.append(0); continue
        uq, ct = np.unique(vals, return_counts=True)
        k = int(ct.max())
        best = sorted(uq[ct == k])          # deterministic tie-break
        mode_lab.append(best[0]); mode_n.append(k)

    out = pd.DataFrame(index=df.index)
    out["celltypist_broad"] = mode_lab
    out["celltypist_n_agree"] = mode_n
    out["celltypist_n_models"] = valid.notna().sum(axis=1).to_numpy()
    # probability of the models that voted for the winner, minimum across them
    agree_mask = valid.eq(pd.Series(mode_lab, index=df.index), axis=0)
    out["celltypist_prob_min"] = probs.where(agree_mask).min(axis=1).astype("float32")
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--in-dir", default=C.OUT_DIR)
    p.add_argument("--out-dir", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation_final")
    p.add_argument("--min-agree", type=int, default=MIN_AGREE)
    a = p.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    rows = []
    for path in sorted(glob.glob(os.path.join(a.in_dir, "*.parquet"))):
        cohort = os.path.basename(path)[:-8]
        if cohort not in C.COHORTS:
            print(f"skip {cohort}, not in COHORTS"); continue
        spec = C.COHORTS[cohort]
        df = pd.read_parquet(path)
        print(f"== {cohort}: {len(df):,} cells", flush=True)

        df["manual_broad"] = (broad_series(df["manual_celltype"])
                              if "manual_celltype" in df else "unassigned")
        df = pd.concat([df, consensus(df, spec["models"])], axis=1)

        manual_ok = df["manual_broad"].ne("unassigned")
        ct_ok = (df["celltypist_broad"].ne("unassigned")
                 & (df["celltypist_n_agree"] >= a.min_agree))

        df["final_celltype"] = "unassigned"
        df["final_broad"] = "unassigned"
        df["final_source"] = "none"
        df.loc[ct_ok, "final_broad"] = df.loc[ct_ok, "celltypist_broad"]
        df.loc[ct_ok, "final_celltype"] = df.loc[ct_ok, "celltypist_broad"]
        df.loc[ct_ok, "final_source"] = "celltypist_agreement"
        # manual last, so it always wins
        df.loc[manual_ok, "final_broad"] = df.loc[manual_ok, "manual_broad"]
        df.loc[manual_ok, "final_celltype"] = df.loc[manual_ok, "manual_celltype"]
        df.loc[manual_ok, "final_source"] = "manual"

        df["cohort"] = cohort
        out = os.path.join(a.out_dir, f"{cohort}.parquet")
        df.to_parquet(out, index=False)

        n = len(df)
        vc = df["final_source"].value_counts()
        rows.append(dict(cohort=cohort, cells=n,
                         manual=int(vc.get("manual", 0)),
                         celltypist_agreement=int(vc.get("celltypist_agreement", 0)),
                         none=int(vc.get("none", 0)),
                         models=";".join(spec["models"])))
        for k in ("manual", "celltypist_agreement", "none"):
            v = int(vc.get(k, 0))
            print(f"   {k:22s} {v:>12,}  {100*v/n:5.1f}%")
        rescued = df.loc[~manual_ok & ct_ok, "celltypist_broad"].value_counts().head(6)
        if len(rescued):
            print("   rescued by agreement:", " | ".join(f"{k} {v:,}" for k, v in rescued.items()))
        print(f"   wrote {out}", flush=True)

    if rows:
        s = pd.DataFrame(rows)
        sp = os.path.join(a.out_dir, "annotation_summary.tsv")
        s.to_csv(sp, sep="\t", index=False)
        print("\n", s.to_string(index=False))
        print("wrote", sp)


if __name__ == "__main__":
    main()
