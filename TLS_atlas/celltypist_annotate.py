"""Hierarchical CellTypist annotation for CTCL: broad, then fine, with tonsil kept aside.

THE RULE THIS IMPLEMENTS, in one sentence: the skin model decides whether a cell is immune,
the immune models decide what kind of immune cell it is, the tonsil model is recorded but
never decides, and the other ~45 models are excluded from the logic entirely.

Nothing here votes across all 49 models. See celltypist_config for why that is both
mechanically and biologically wrong.

MALIGNANCY IS NOT A LINEAGE. CellTypist has no malignant class, and a malignant CTCL T cell is
routinely called CD4 memory, Treg-like or TRM by it. So a CellTypist T-cell subtype is never
treated as evidence that a cell is non-malignant, `final_celltype` never encodes malignancy,
and any existing malignancy/TCR/CNV column is preserved untouched and reported alongside.

  python celltypist_annotate.py --labels <shard_labels.csv> --shard <shard.h5ad> \
      --out celltypist/annot
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import celltypist_config as cfg

# One model contributes three consecutive columns, in this order, per shard.
PER_MODEL_COLS = ("predicted_labels", "over_clustering", "majority_voting")


# ------------------------------------------------------------------ models

def model_order(shard_h5ad: str) -> list[str]:
    """The model order for THIS shard, recomputed rather than assumed.

    am74 keeps models overlapping the shard panel by >= MIN_GENES then sorts by overlap
    DESCENDING, so the order differs between shards. Reproducing it exactly is what lets the
    147 anonymous columns be named.
    """
    from celltypist import models
    from celltypist_models import MODEL_NAMES, var_names

    genes = set(var_names(shard_h5ad))
    scored = []
    for n in MODEL_NAMES:
        try:
            m = models.Model.load(model=n)
        except Exception:
            continue
        ov = len(genes & {str(x) for x in m.features})
        if ov >= cfg.MIN_MODEL_GENE_OVERLAP:
            scored.append((n, ov))
    scored.sort(key=lambda t: -t[1])          # stable: ties keep MODEL_NAMES order
    return [n for n, _ in scored]


def role_table(order: list[str]) -> pd.DataFrame:
    """Which models are primary / secondary / ignored, as a table for the record."""
    roles = {}
    for role, wanted in cfg.MODEL_ROLES.items():
        for w in wanted:
            hit = cfg.resolve_model(w, order)
            if hit is None:
                print(f"  !! requested model {w!r} is NOT among this shard's {len(order)} "
                      f"models - it will contribute nothing. Check the name or the panel.")
                continue
            roles[hit] = role
    rows = [{"col_block": i + 1, "model": n,
             "role": roles.get(n, "ignored_for_final_annotation")}
            for i, n in enumerate(order)]
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ labels

def read_predicted_labels(labels_csv: str, order: list[str],
                          usecols: list[str] | None = None,
                          chunksize: int = 500_000) -> pd.DataFrame:
    """The `predicted_labels` column of each model, named by model. Streamed.

    The csv is `cell_id` plus len(order) repeats of PER_MODEL_COLS under three repeating
    names, so position is the only way in: model k owns columns 1+3k .. 3+3k.
    """
    want = set(usecols) if usecols else None
    keep_idx, keep_name = [], []
    for k, model in enumerate(order):
        if want and model not in want:
            continue
        keep_idx.append(1 + 3 * k)            # 0 is the index column
        keep_name.append(model)

    parts = []
    for chunk in pd.read_csv(labels_csv, header=0, chunksize=chunksize, low_memory=False):
        ncol = chunk.shape[1]
        expected = 1 + 3 * len(order)
        if ncol != expected:
            raise SystemExit(
                f"{labels_csv} has {ncol} columns but this shard's model order implies "
                f"{expected} (1 + 3 x {len(order)}). The order was mis-recovered; refusing to "
                f"name columns by position.")
        sub = chunk.iloc[:, [0] + keep_idx].copy()
        sub.columns = ["cell_key"] + keep_name
        parts.append(sub)
    return pd.concat(parts, ignore_index=True)


def read_stability(labels_csv: str, order: list[str], model: str,
                   chunksize: int = 500_000) -> pd.Series:
    """Whether `predicted_labels` survived that model's own majority_voting. NOT a probability.

    See cfg.CONFIDENCE_SOURCE. am74 never saved the probability matrix, so no calibrated
    confidence exists in these results. This is the only per-cell uncertainty signal present,
    and it is comparable WITHIN a model, never across models.
    """
    k = order.index(model)
    pred_i, mv_i = 1 + 3 * k, 3 + 3 * k
    vals = []
    for chunk in pd.read_csv(labels_csv, header=0, chunksize=chunksize, low_memory=False):
        vals.append(chunk.iloc[:, pred_i].astype(str).values
                    == chunk.iloc[:, mv_i].astype(str).values)
    return pd.Series(np.concatenate(vals), name=f"{model}__stable")


# ------------------------------------------------------------------ annotation

def annotate_broad(labels: pd.DataFrame, order: list[str]) -> pd.DataFrame:
    """Broad compartment from the primary_broad models, with the configured priority.

    The skin model decides immune vs non-immune. Inside immune, the immune model outranks it,
    because a skin atlas resolves skin structure and not immune state. Outside immune the skin
    model wins, which is what stops immune labels being forced onto keratinocytes.
    """
    skin = cfg.resolve_model("Adult_Human_Skin", order)
    imm = cfg.resolve_model("Immune_All_High", order)
    out = pd.DataFrame(index=labels.index)

    b_skin = labels[skin].map(cfg.to_broad) if skin in labels else pd.Series("unassigned", index=labels.index)
    b_imm = labels[imm].map(cfg.to_broad) if imm in labels else pd.Series("unassigned", index=labels.index)
    out["_broad_skin"], out["_broad_immune"] = b_skin, b_imm

    is_immune = b_skin.isin(cfg.IMMUNE_BROAD) | b_imm.isin(cfg.IMMUNE_BROAD)
    chosen, source = [], []
    for immune_flag, bs, bi in zip(is_immune, b_skin, b_imm):
        prio = cfg.BROAD_PRIORITY["immune" if immune_flag else "non_immune"]
        vals = {"Adult_Human_Skin": bs, "Immune_All_High": bi}
        pick, who = "unassigned", "none"
        for model_key in prio:
            v = vals.get(model_key, "unassigned")
            if v not in ("unassigned", "other"):
                pick, who = v, model_key
                break
        if pick == "unassigned":                       # fall back to `other` if either gave it
            for model_key in prio:
                if vals.get(model_key) == "other":
                    pick, who = "other", model_key
                    break
        chosen.append(pick)
        source.append(who)

    out[cfg.COLS["broad"]] = chosen
    out[cfg.COLS["model_broad"]] = source
    # Do the two primary models agree? The only cross-model number worth keeping, and it is an
    # agreement rate, not a confidence.
    out[cfg.COLS["confidence"]] = (b_skin == b_imm).astype(float)
    out["celltypist_confidence_is_probability"] = cfg.CONFIDENCE_IS_A_PROBABILITY
    return out


def annotate_fine(labels: pd.DataFrame, broad: pd.Series, order: list[str]) -> pd.DataFrame:
    """Fine immune state from Immune_All_Low, for immune cells ONLY.

    Non-immune cells get NA rather than a forced immune label. That is the point of the
    hierarchy: an immune atlas asked about a keratinocyte will still answer.
    """
    low = cfg.resolve_model("Immune_All_Low", order)
    out = pd.DataFrame(index=labels.index)
    fine = pd.Series(pd.NA, index=labels.index, dtype="object")
    src = pd.Series("not_immune_by_broad", index=labels.index, dtype="object")
    if low in labels:
        m = broad.isin(cfg.IMMUNE_BROAD)
        fine[m] = labels.loc[m, low].values
        src[m] = low
    out[cfg.COLS["fine"]] = fine
    out[cfg.COLS["model_fine"]] = src
    return out


def annotate_tonsil(labels: pd.DataFrame, broad: pd.Series, order: list[str]) -> pd.Series:
    """Tonsil call, kept SEPARATE and restricted to lymphoid cells. Supporting evidence only.

    Recorded for B, plasma, T and NK/ILC. It is never allowed to set `celltypist_broad`,
    `celltypist_fine` or `final_celltype`; a tonsil atlas applied to whole skin would relabel
    keratinocytes as crypt and surface epithelium.
    """
    ton = cfg.resolve_model("Cells_Human_Tonsil", order)
    s = pd.Series(pd.NA, index=labels.index, dtype="object")
    if ton in labels:
        m = broad.isin({"B", "plasma", "T", "NK/ILC"})
        s[m] = labels.loc[m, ton].values
    return s.rename(cfg.COLS["tonsil"])


# ------------------------------------------------------------------ final call

def final_annotation(manual: pd.Series, manual_broad: pd.Series,
                     ct_broad: pd.Series, model_broad: pd.Series) -> pd.DataFrame:
    """Ordered, transparent rules. First match wins; every call carries its reason.

    Manual annotation is NEVER silently replaced: where it exists and the rules do not settle
    a disagreement, the outcome is `manual_review_required` and the manual label is kept.
    """
    lab, why = [], []
    for man, mb, cb, mdl in zip(manual, manual_broad, ct_broad, model_broad):
        has_manual = pd.notna(man) and str(man).strip() != "" and mb != "unassigned"
        if has_manual and str(man) in cfg.CTCL_MALIGNANT_MANUAL:
            # Policy, not inference: CellTypist cannot call malignancy, so inside the
            # malignant T compartment the manual label wins and the disagreement is reported.
            lab.append(man); why.append("manual_CTCL_override")
        elif has_manual and mb == cb:
            lab.append(man); why.append("manual_celltypist_agreement")
        elif has_manual:
            lab.append(man); why.append("manual_review_required")
        elif cb not in ("unassigned", "other"):
            lab.append(cb)
            why.append("skin_model" if mdl == "Adult_Human_Skin" else "immune_model")
        else:
            lab.append(pd.NA); why.append("manual_review_required")
    return pd.DataFrame({cfg.COLS["final"]: lab, cfg.COLS["final_reason"]: why},
                        index=manual.index)


# ------------------------------------------------------------------ markers

def marker_flags(expr: pd.DataFrame, broad: pd.Series) -> pd.Series:
    """Flag cells whose broad call has no supporting marker. FLAG ONLY - never overrides.

    `expr` is cells x genes, any subset of cfg.MARKERS. A cell is flagged when its broad
    group's markers are present in the panel yet the cell expresses none of them. A single
    marker never decides anything; this exists to produce a review list.
    """
    warn = pd.Series(False, index=broad.index)
    for cat, genes in cfg.MARKERS.items():
        present = [g for g in genes if g in expr.columns]
        if not present:
            continue                                   # not assayed: absence is uninformative
        m = broad == cat
        if not m.any():
            continue
        warn[m] = (expr.loc[m, present] > 0).sum(axis=1) == 0
    return warn.rename(cfg.COLS["marker_warning"])
