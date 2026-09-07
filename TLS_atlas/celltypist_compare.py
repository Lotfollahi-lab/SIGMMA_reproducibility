"""Manual CTCL annotation versus CellTypist: agreement, cluster summaries, disagreements, plots.

TWO LEVELS, because the vocabularies are not commensurable. At BROAD level both sides are
mapped onto cfg.BROAD_CATEGORIES and agreement is a fair number. At FINE level no accuracy is
computed at all - Lloyd Steele's `Th/TRM prolif` and Immune_All_Low's `Tem/Trm cytotoxic T
cells` are not the same vocabulary and scoring them as right or wrong would be meaningless.
Fine level gets cross-tabulation and composition instead.

`unassigned` is excluded from agreement rather than counted as a disagreement: a 'Low quality'
or empty label is a missing call, not a wrong one, and counting it either way is a lie about
the denominator.

MALIGNANT T CELLS. Agreement is reported separately inside and outside
cfg.CTCL_MALIGNANT_MANUAL, because CellTypist cannot call malignancy and disagreement there is
expected rather than informative.

  python celltypist_compare.py --annot <annotated.parquet> --out results/celltypist_ctcl
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import celltypist_config as cfg


# ------------------------------------------------------------------ helpers

def find_cluster_col(obs: pd.DataFrame, explicit: str | None = None) -> str | None:
    """The cluster column, named explicitly or detected. Returns None rather than guessing wildly."""
    if explicit:
        if explicit not in obs.columns:
            raise SystemExit(f"--cluster {explicit!r} is not a column; have "
                             f"{[c for c in obs.columns if 'leiden' in c.lower()][:8]}")
        return explicit
    for c in cfg.CTCL_CLUSTER_CANDIDATES:
        if c in obs.columns:
            return c
    hits = [c for c in obs.columns if "leiden" in c.lower() or "cluster" in c.lower()]
    if len(hits) == 1:
        return hits[0]
    if hits:
        print(f"  !! several cluster-like columns {hits[:6]}; pass --cluster to choose. "
              f"Cluster summaries skipped.")
    return None


def entropy(counts: pd.Series) -> float:
    """Shannon entropy in bits of a label distribution. 0 = one label, high = mixed."""
    p = counts.values.astype(float)
    p = p[p > 0] / p.sum()
    return float(-(p * np.log2(p)).sum()) if len(p) else 0.0


def _scored(df: pd.DataFrame) -> pd.DataFrame:
    """Rows where BOTH sides made a call. The honest denominator for agreement."""
    return df[(df[cfg.COLS["manual_broad"]] != "unassigned")
              & (df[cfg.COLS["broad"]] != "unassigned")]


# ------------------------------------------------------------------ A. broad

def broad_agreement(df: pd.DataFrame) -> dict:
    d = _scored(df)
    agree = d[cfg.COLS["manual_broad"]] == d[cfg.COLS["broad"]]
    mal = d[cfg.COLS["manual"]].astype(str).isin(cfg.CTCL_MALIGNANT_MANUAL)
    return {
        "n_cells": len(df),
        "n_scored": len(d),
        "n_excluded_unassigned": len(df) - len(d),
        "overall_agreement": float(agree.mean()) if len(d) else np.nan,
        "n_disagree": int((~agree).sum()),
        "agreement_malignant_T_compartment": float(agree[mal].mean()) if mal.any() else np.nan,
        "n_malignant_T_compartment": int(mal.sum()),
        "agreement_outside_malignant_T": float(agree[~mal].mean()) if (~mal).any() else np.nan,
    }


def agreement_by_manual(df: pd.DataFrame) -> pd.DataFrame:
    d = _scored(df).copy()
    d["_agree"] = d[cfg.COLS["manual_broad"]] == d[cfg.COLS["broad"]]
    g = d.groupby(cfg.COLS["manual"], observed=True).agg(
        n=("_agree", "size"), agreement=("_agree", "mean"))
    g["is_malignant_compartment"] = g.index.astype(str).isin(cfg.CTCL_MALIGNANT_MANUAL)
    return g.sort_values("n", ascending=False)


def broad_confusion(df: pd.DataFrame) -> pd.DataFrame:
    d = _scored(df)
    return pd.crosstab(d[cfg.COLS["manual_broad"]], d[cfg.COLS["broad"]])


# ------------------------------------------------------------------ B. fine

def fine_crosstab(df: pd.DataFrame, ct_col: str | None = None) -> pd.DataFrame:
    ct_col = ct_col or cfg.COLS["fine"]
    d = df[df[cfg.COLS["manual"]].notna() & df[ct_col].notna()]
    return pd.crosstab(d[cfg.COLS["manual"]], d[ct_col])


def fine_composition(df: pd.DataFrame, ct_col: str | None = None, top: int = 5) -> pd.DataFrame:
    """Per manual cell type: the top CellTypist labels and what fraction each takes.

    Deliberately NOT an accuracy. It answers 'what does CellTypist call my Th cells', which is
    the only well-posed question when the vocabularies differ.
    """
    ct_col = ct_col or cfg.COLS["fine"]
    d = df[df[cfg.COLS["manual"]].notna() & df[ct_col].notna()]
    rows = []
    for man, sub in d.groupby(cfg.COLS["manual"], observed=True):
        vc = sub[ct_col].value_counts()
        for rank, (lab, n) in enumerate(vc.head(top).items(), start=1):
            rows.append({"manual": man, "n_manual": len(sub), "rank": rank,
                         "celltypist_label": lab, "n": int(n), "fraction": n / len(sub)})
    return pd.DataFrame(rows)


def confidence_by_agreement(df: pd.DataFrame) -> pd.DataFrame:
    """Distribution of the agreement score for agreeing vs disagreeing cells.

    NB this is cfg.CONFIDENCE_SOURCE, not a CellTypist probability - see celltypist_config.
    """
    d = _scored(df).copy()
    d["_agree"] = np.where(d[cfg.COLS["manual_broad"]] == d[cfg.COLS["broad"]],
                           "agree", "disagree")
    return d.groupby("_agree")[cfg.COLS["confidence"]].describe()


# ------------------------------------------------------------------ clusters

def cluster_summary(df: pd.DataFrame, cluster_col: str,
                    model_cols: dict[str, str]) -> pd.DataFrame:
    """One row per cluster, for eyeballing which clusters are the problem ones."""
    rows = []
    for cl, sub in df.groupby(cluster_col, observed=True):
        scored = _scored(sub)
        agree = (scored[cfg.COLS["manual_broad"]] == scored[cfg.COLS["broad"]])
        r = {"cluster": cl, "n_cells": len(sub), "n_scored": len(scored),
             "agreement_broad": float(agree.mean()) if len(scored) else np.nan,
             "median_confidence": float(sub[cfg.COLS["confidence"]].median()),
             "entropy_celltypist_broad": entropy(sub[cfg.COLS["broad"]].value_counts()),
             "entropy_manual": entropy(sub[cfg.COLS["manual"]].value_counts())}
        for name, col in {"manual": cfg.COLS["manual"], **model_cols}.items():
            if col and col in sub.columns:
                vc = sub[col].value_counts()
                r[f"dominant_{name}"] = vc.index[0] if len(vc) else pd.NA
                r[f"dominant_{name}_frac"] = float(vc.iloc[0] / len(sub)) if len(vc) else np.nan
        rows.append(r)
    return pd.DataFrame(rows).sort_values("n_cells", ascending=False)


# ------------------------------------------------------------------ disagreements

def disagreement_table(df: pd.DataFrame, cluster_col: str | None,
                       extra_cols: list[str] | None = None) -> pd.DataFrame:
    d = _scored(df)
    d = d[d[cfg.COLS["manual_broad"]] != d[cfg.COLS["broad"]]]
    want = ["cell_key", cluster_col, cfg.COLS["manual"], cfg.COLS["manual_broad"],
            "_broad_skin", "_broad_immune", cfg.COLS["broad"], cfg.COLS["fine"],
            cfg.COLS["tonsil"], cfg.COLS["confidence"], cfg.COLS["model_broad"],
            cfg.COLS["final"], cfg.COLS["final_reason"], cfg.COLS["marker_warning"]]
    want += list(extra_cols or [])
    return d[[c for c in want if c and c in d.columns]].copy()


# ------------------------------------------------------------------ plots

def make_plots(df: pd.DataFrame, outdir: Path, umap: np.ndarray | None,
               cluster_col: str | None, max_labels: int = 25):
    """The eight figures. Silently skips any whose inputs are absent, and says which."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir.mkdir(parents=True, exist_ok=True)
    made, skipped = [], []

    def save(fig, name):
        for ext in ("png", "svg"):
            fig.savefig(outdir / f"{name}.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)
        made.append(name)

    def top_n(s, n=max_labels):
        """Collapse a long-tailed label column so a legend stays readable."""
        keep = s.value_counts().head(n).index
        return s.where(s.isin(keep), "other (tail)")

    if umap is not None:
        for col, name in [(cfg.COLS["manual"], "umap_manual"),
                          (cfg.COLS["broad"], "umap_celltypist_broad"),
                          (cfg.COLS["fine"], "umap_celltypist_fine")]:
            if col not in df.columns:
                skipped.append(name); continue
            lab = top_n(df[col].astype(str))
            cats = list(pd.unique(lab))
            cmap = plt.get_cmap("tab20", max(len(cats), 2))
            fig, ax = plt.subplots(figsize=(9, 8))
            for i, c in enumerate(cats):
                m = (lab == c).values
                ax.scatter(umap[m, 0], umap[m, 1], s=0.4, alpha=0.5,
                           color=cmap(i % cmap.N), label=c, linewidths=0, rasterized=True)
            ax.set_xticks([]); ax.set_yticks([]); ax.set_title(name)
            ax.legend(markerscale=12, fontsize=6, ncol=2, loc="center left",
                      bbox_to_anchor=(1.0, 0.5), frameon=False)
            save(fig, name)

        d = _scored(df)
        if len(d):
            agree = (d[cfg.COLS["manual_broad"]] == d[cfg.COLS["broad"]]).values
            idx = d.index.values
            fig, ax = plt.subplots(figsize=(8, 8))
            ax.scatter(umap[idx][~agree, 0], umap[idx][~agree, 1], s=0.6, alpha=0.6,
                       c="#c0392b", label="disagree", linewidths=0, rasterized=True)
            ax.scatter(umap[idx][agree, 0], umap[idx][agree, 1], s=0.4, alpha=0.35,
                       c="#bdc3c7", label="agree", linewidths=0, rasterized=True)
            ax.set_xticks([]); ax.set_yticks([]); ax.set_title("manual vs CellTypist, broad")
            ax.legend(markerscale=12, frameon=False)
            save(fig, "umap_agreement")
    else:
        skipped += ["umap_manual", "umap_celltypist_broad", "umap_celltypist_fine",
                    "umap_agreement"]

    cm = broad_confusion(df)
    if cm.size:
        cmn = cm.div(cm.sum(axis=1).replace(0, np.nan), axis=0)
        fig, ax = plt.subplots(figsize=(1 + 0.55 * len(cm.columns), 1 + 0.5 * len(cm)))
        im = ax.imshow(cmn.values, cmap="viridis", vmin=0, vmax=1, aspect="auto")
        ax.set_xticks(range(len(cm.columns))); ax.set_xticklabels(cm.columns, rotation=90, fontsize=7)
        ax.set_yticks(range(len(cm.index))); ax.set_yticklabels(cm.index, fontsize=7)
        ax.set_xlabel("CellTypist broad"); ax.set_ylabel("manual broad")
        for i in range(len(cm.index)):
            for j in range(len(cm.columns)):
                if cm.values[i, j]:
                    ax.text(j, i, f"{cm.values[i, j]:,}", ha="center", va="center",
                            fontsize=5, color="w")
        fig.colorbar(im, ax=ax, label="row fraction")
        save(fig, "confusion_broad")

    comp = fine_composition(df)
    if len(comp):
        piv = comp.pivot_table(index="manual", columns="celltypist_label",
                               values="fraction", fill_value=0)
        piv = piv.loc[piv.sum(axis=1).sort_values(ascending=False).index[:max_labels]]
        fig, ax = plt.subplots(figsize=(10, 0.35 * len(piv) + 2))
        bottom = np.zeros(len(piv))
        cmap = plt.get_cmap("tab20", max(piv.shape[1], 2))
        for i, c in enumerate(piv.columns):
            ax.barh(piv.index.astype(str), piv[c].values, left=bottom,
                    color=cmap(i % cmap.N), label=str(c))
            bottom += piv[c].values
        ax.set_xlabel("fraction of manual cell type"); ax.invert_yaxis()
        ax.legend(fontsize=5, ncol=2, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
        save(fig, "stacked_manual_vs_celltypist")

    if cfg.COLS["confidence"] in df.columns:
        d = _scored(df)
        if len(d):
            ag = d[cfg.COLS["manual_broad"]] == d[cfg.COLS["broad"]]
            fig, ax = plt.subplots(figsize=(6, 4))
            ax.hist([d.loc[ag, cfg.COLS["confidence"]], d.loc[~ag, cfg.COLS["confidence"]]],
                    bins=20, label=["agree", "disagree"], color=["#7f8c8d", "#c0392b"])
            ax.set_xlabel(f"{cfg.CONFIDENCE_SOURCE} (NOT a probability)")
            ax.set_ylabel("cells"); ax.legend(frameon=False)
            save(fig, "confidence_distribution")

    if cluster_col and cluster_col in df.columns:
        cs = cluster_summary(df, cluster_col, {})
        cs = cs.sort_values("agreement_broad")
        fig, ax = plt.subplots(figsize=(10, 4))
        ax.bar(range(len(cs)), cs.agreement_broad.values, color="#34495e")
        ax.set_xlabel(f"cluster ({cluster_col}), worst first"); ax.set_ylabel("broad agreement")
        ax.set_xticks([])
        save(fig, "agreement_by_cluster")
    else:
        skipped.append("agreement_by_cluster")

    print(f"  figures written: {made}")
    if skipped:
        print(f"  figures SKIPPED (inputs absent): {skipped}")
