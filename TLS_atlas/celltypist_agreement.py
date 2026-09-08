"""Manual vs context-aware CellTypist agreement, per cohort, at broad level.

Uses the role-based runs in celltypist_cohorts/. Both annotations are mapped through the
same ontology (celltypist_ontology), so the comparison is like-for-like. The all-model
consensus is NOT here: those predictions live in am74's shards and need the fingerprint
join first.

Context consensus rule, per your spec:
  * tonsil and any 'secondary' model is recorded but never votes
  * a model may only vote on a cell's compartment if it can name a non-immune cell
  * immune-only models vote on immune SUBTYPE, and only for cells already called immune
  * winner needs >= MIN_AGREE votes, otherwise 'no_consensus'
"""
from __future__ import annotations
import argparse, glob, os, re, sys, csv, collections
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import celltypist_ontology as onto
import celltypist_cohorts as C

SECONDARY = {"Cells_Human_Tonsil"}
# STRICT majority of the eligible models. 0.5 was too lenient: with two eligible voters a
# 1-1 split scored 0.5, passed, and was resolved by tie-break, which is how renal cell
# carcinoma ended up with zero undecided cells. Requiring > 0.5 means two eligible voters
# must both agree, three need two, and a sole eligible voter still decides at 1/1.
MIN_SUPPORT = 0.5     # support must be STRICTLY greater than this
IMMUNE = onto.IMMUNE


def model_categories(path):
    """model -> set of broad categories that model can actually emit.

    A model may only count toward OR AGAINST a category its label space can express. Without
    this, glioblastoma is decided by two immune models that have no neural class: they outvote
    Developing_Human_Brain 2:1 on every neuron, and `neural/glial` becomes arithmetically
    unreachable in a brain tumour. Support is therefore votes / eligible-voters, per category.
    """
    out = collections.defaultdict(set)
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["broad"] not in ("other", "unknown", "ambiguous"):
            out[r["model"]].add(r["broad"])
    return out


def load_model_meta(path):
    meta = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        meta[r["model"]] = dict(
            immune_only=r["immune_only"] == "True",
            can_compartment=r["can_call_compartment"] == "True",
            tissue=r["tissue"], role=r["role_default"])
    return meta


def map_col(s: pd.Series, tissue: str) -> pd.Series:
    """Map a label column to broad via the unique values only (millions of rows, ~100 labels)."""
    u = pd.Index(s.astype(str).unique())
    m = {x: onto.to_broad(x, tissue)[0] for x in u}
    return s.astype(str).map(m)


def entropy(counts: np.ndarray) -> np.ndarray:
    tot = counts.sum(axis=1, keepdims=True)
    p = np.divide(counts, np.where(tot == 0, 1, tot))
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.where(p > 0, np.log2(p), 0.0)
    return -(p * lg).sum(axis=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-dir", default=C.OUT_DIR)
    ap.add_argument("--meta", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/docs/CELLTYPIST_MODELS.tsv")
    ap.add_argument("--out", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation_final")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    meta = load_model_meta(a.meta)
    mcats = model_categories(a.meta.replace("CELLTYPIST_MODELS.tsv", "CELLTYPIST_ONTOLOGY.tsv"))

    rows, conf_rows = [], []
    for path in sorted(glob.glob(os.path.join(a.in_dir, "*.parquet"))):
        cohort = os.path.basename(path)[:-8]
        df = pd.read_parquet(path)
        # parquet columns keep the `.pkl` suffix celltypist resolves models by; the metadata
        # table is keyed on bare stems. Strip it, or every lookup misses and tonsil votes.
        colof = {re.sub(r"\.pkl$", "", c[:-7]): c[:-7]
                 for c in df.columns if c.endswith("__label")}
        models = sorted(colof)
        print(f"== {cohort}: {len(df):,} cells, models {models}", flush=True)

        missing = [m for m in models if m not in meta]
        if missing:
            print(f"   WARNING: no metadata row for {missing}", flush=True)
        broad = {}
        for m in models:
            broad[m] = map_col(df[f"{colof[m]}__label"], meta.get(m, {}).get("tissue", "unknown"))

        voters = [m for m in models
                  if m not in SECONDARY and meta.get(m, {}).get("can_compartment", False)]
        immune_only = [m for m in models if meta.get(m, {}).get("immune_only", False)]
        if not voters:                      # ccRCC has no tissue model; fall back to any primary
            voters = [m for m in models if m not in SECONDARY]
        assert not (set(voters) & SECONDARY), "a secondary model reached the vote"
        print(f"   compartment voters: {voters}")
        print(f"   immune-only (subtype only): {immune_only or 'none'}")

        V = pd.DataFrame({m: broad[m] for m in voters})
        V = V.where(~V.isin(["unknown", "ambiguous"]))

        # every category any eligible voter can express, not just those actually emitted
        cats = sorted(set().union(*[mcats.get(m, set()) for m in voters]) |
                      {c for c in pd.unique(V.values.ravel()) if isinstance(c, str)})
        elig = np.array([max(sum(1 for m in voters if c in mcats.get(m, set())), 1)
                         for c in cats], dtype=float)
        cnt = np.stack([(V == c).sum(axis=1).to_numpy() for c in cats], axis=1).astype(float)
        support = cnt / elig                      # broadcast over cells
        score = support + 1e-6 * cnt              # deterministic tie-break, more votes wins
        best = score.argmax(axis=1)
        rows_i = np.arange(len(df))
        nbest = cnt[rows_i, best]
        sbest = support[rows_i, best]
        ebest = elig[best]
        nvote = V.notna().sum(axis=1).to_numpy()

        ctx = np.array(cats, dtype=object)[best]
        ctx = np.where((sbest > MIN_SUPPORT) & (nbest >= 1), ctx, "no_consensus")
        df["celltypist_context_broad"] = ctx
        df["celltypist_context_n_models"] = nvote
        df["celltypist_context_n_eligible"] = ebest.astype(int)
        df["celltypist_context_vote_fraction"] = sbest
        df["celltypist_context_sole_source"] = (ebest == 1) & (ctx != "no_consensus")
        df["celltypist_context_entropy"] = entropy(cnt)
        df["celltypist_context_models_used"] = ";".join(voters)
        print("   eligible voters per category: " +
              ", ".join(f"{c}:{int(e)}" for c, e in zip(cats, elig)), flush=True)

        if "manual_celltype" in df:
            df["manual_broad"] = map_col(df["manual_celltype"], "manual")
        else:
            df["manual_broad"] = "unknown"

        ok = df["manual_broad"].isin(list(IMMUNE | onto.STRUCTURAL) + ["plasma", "erythroid",
                                                                      "progenitor/stem", "other"])
        ok &= df["celltypist_context_broad"].ne("no_consensus")
        agree = (df["manual_broad"] == df["celltypist_context_broad"]) & ok
        df["manual_vs_context_agree"] = np.where(ok, agree, pd.NA)

        n_cmp = int(ok.sum())
        rows.append(dict(cohort=cohort, cells=len(df),
                         models=";".join(models), voters=";".join(voters),
                         comparable=n_cmp,
                         agree=int(agree.sum()),
                         agree_pct=round(100 * agree.sum() / n_cmp, 2) if n_cmp else np.nan,
                         no_consensus=int((df["celltypist_context_broad"] == "no_consensus").sum()),
                         manual_unusable=int((~df["manual_broad"].isin(
                             list(IMMUNE | onto.STRUCTURAL))).sum()),
                         sole_source=int(df["celltypist_context_sole_source"].sum()),
                         median_vote_frac=round(float(df["celltypist_context_vote_fraction"].median()), 3),
                         median_entropy=round(float(df["celltypist_context_entropy"].median()), 3)))
        print(f"   comparable {n_cmp:,} | agree {int(agree.sum()):,} "
              f"({100*agree.sum()/max(n_cmp,1):.1f}%) | no_consensus "
              f"{int((df['celltypist_context_broad']=='no_consensus').sum()):,}", flush=True)

        ct = pd.crosstab(df.loc[ok, "manual_broad"], df.loc[ok, "celltypist_context_broad"])
        ct.insert(0, "cohort", cohort)
        conf_rows.append(ct.reset_index())

        df.to_parquet(os.path.join(a.out, f"{cohort}.parquet"), index=False)

    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(a.out, "agreement_manual_vs_context_eligible.tsv"), sep="\t", index=False)
    pd.concat(conf_rows, ignore_index=True).to_csv(
        os.path.join(a.out, "confusion_manual_vs_context_eligible.tsv"), sep="\t", index=False)
    print("\n", s[["cohort", "cells", "comparable", "agree_pct", "no_consensus",
                   "sole_source", "median_vote_frac"]].to_string(index=False))


if __name__ == "__main__":
    main()
