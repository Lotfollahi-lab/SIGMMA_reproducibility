"""Q2: does the SIGMMA embedding know how mature an aggregate is?

Q1 asked whether the embedding separates aggregate from non-aggregate. This asks the
harder question one level up: among aggregates, does it separate mature from early?

Binary only -- E-TLS vs mature. The P-vs-S arm is dead twice over (D20): the atlas GC
step measures proliferation rather than germinal centres on this corpus, and S-TLS n=14
would be underpowered even if it did not.

Design, and the point of it (D21):

                     gene grade (expression)   YOLO grade (image)
    st_emb_*         same modality             CROSS-MODAL
    image_emb_*      CROSS-MODAL               same modality

  The diagonal is partly self-confirming -- an expression embedding predicting an
  expression-derived label is the D16 circularity again. The off-diagonal is the real
  evidence, so all four cells are reported and the cross-modal ones are marked.

  Scales are reported separately because a tile is 128 um and a TLS is 100-500 um.
  Pre-specified expectation: presence/absence should favour macro (whole structure in
  view), maturity should favour meso/micro (internal organisation -- zoning, a germinal
  centre -- is sub-structure). Stated before looking, so the result means something.

Controls, all reported unconditionally:
  - raw markers: the gene grade is a split on CR2/FCER2, so if the embedding merely
    recovers those genes it has added nothing. q95_CR2 as a 1-D predictor is the floor.
  - TLS size and cell count: bigger aggregates are more likely mature, and both
    embeddings see size. If size alone matches the embedding, that is the whole story.
  - shuffled labels: the empirical chance level for this n and this imbalance.

Held out by SECTION (LeaveOneGroupOut), as in q1_separability.py -- never by TLS, since
TLS from one section are not independent. With --within-tissue the whole analysis runs
per tissue, because the corpus spans 4 tissues and a tissue effect would otherwise
masquerade as a maturity effect.

    python q2_maturity.py --grades grades_st_kmeans_cr2-fcer2_bcl6-mki67.parquet \
        --out q2_maturity.md
"""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler

import tls_common as tc

SCALES = ["micro", "meso", "macro"]
MODALITIES = ["st_emb", "image_emb"]
CROSS = {("st_emb", "yolo"), ("image_emb", "gene")}   # the non-circular cells


def load_pooled():
    files = sorted((tc.out_root / "anndata").glob("*_pooled.h5ad"))
    if not files:
        raise SystemExit(f"no pooled anndata in {tc.out_root / 'anndata'} "
                         "-- run assemble_tls_array.sh first")
    return ad.concat([ad.read_h5ad(f) for f in files], join="outer", index_unique=None)


def auroc_loso(M, y, groups, seed=0):
    """Leave-one-section-out AUROC. Returns (auroc, n_folds) or (nan, 0)."""
    if len(np.unique(y)) < 2:
        return np.nan, 0
    truth, score = [], []
    for tr, te in LeaveOneGroupOut().split(M, y, groups):
        if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
            continue      # a fold with one class contributes no ranking information
        sc = StandardScaler().fit(M[tr])
        clf = LogisticRegression(max_iter=2000, class_weight="balanced",
                                 random_state=seed)
        clf.fit(sc.transform(M[tr]), y[tr])
        truth.append(y[te])
        score.append(clf.predict_proba(sc.transform(M[te]))[:, 1])
    if not truth:
        return np.nan, 0
    return float(roc_auc_score(np.concatenate(truth), np.concatenate(score))), len(truth)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--grades", required=True,
                   help="grades parquet from grade_tls_corpus.py (name or full path)")
    p.add_argument("--markers", default=None,
                   help="marker_stats dir for the raw-marker control; default out_root")
    p.add_argument("--within-tissue", action="store_true",
                   help="run the whole analysis separately per tissue")
    p.add_argument("--min-per-class", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default=None)
    args = p.parse_args()

    gp = Path(args.grades)
    if not gp.is_absolute():
        gp = tc.out_root / "grades" / gp
    grades = pd.read_parquet(gp)

    a = load_pooled()
    obs = a.obs.reset_index(drop=True)
    keep = [c for c in ["tls_id", "section", "tissue", "tls_subtype", "area_px",
                        "n_tiles", "tls_score"] if c in obs.columns]
    obs = obs[keep].merge(
        grades[["tls_id", "grade_st"] + [c for c in grades.columns
                                         if c.startswith("q95_") or c == "n_cells"]],
        on="tls_id", how="left")

    lines = []
    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    say(f"# Q2 — does the embedding separate mature from early aggregates?\n")
    say(f"grades: `{gp.name}`  ·  pooled TLS in bank: {len(obs)}\n")

    obs["y_gene"] = np.where(obs["grade_st"].isna(), np.nan,
                             (obs["grade_st"] != "E-TLS").astype(float))
    obs["y_yolo"] = np.where(obs["tls_subtype"].isna(), np.nan,
                             (obs["tls_subtype"] != "E-TLS").astype(float))

    present = [k for k in (f"{m}_{s}" for m in MODALITIES for s in SCALES)
               if k in a.obsm]
    say(f"representations present: {present}\n")
    if not present:
        raise SystemExit("no embeddings in .obsm -- re-run assemble with the six-key version")

    groups_all = obs["tissue"].unique() if args.within_tissue else ["ALL"]
    for tissue in groups_all:
        sub = obs if tissue == "ALL" else obs[obs["tissue"] == tissue]
        idx = sub.index.to_numpy()
        say(f"\n## {tissue}\n")
        for label, col in (("gene grade (primary, D21)", "y_gene"),
                           ("YOLO grade (comparator)", "y_yolo")):
            ok = idx[np.isfinite(sub[col].to_numpy(dtype=float))]
            y = obs.loc[ok, col].to_numpy(dtype=float).astype(int)
            grp = obs.loc[ok, "section"].to_numpy()
            n1, n0 = int(y.sum()), int((1 - y).sum())
            say(f"### label: {label} — mature {n1}, early {n0}, "
                f"{len(np.unique(grp))} sections\n")
            if min(n1, n0) < args.min_per_class:
                say(f"SKIPPED: fewer than {args.min_per_class} in the smaller class. "
                    "Not underpowered-but-reportable; simply not enough.\n")
                continue

            rows = []
            for key in present:
                modality = "st_emb" if key.startswith("st_emb") else "image_emb"
                src = "gene" if col == "y_gene" else "yolo"
                mark = " **cross-modal**" if (modality, src) in CROSS else " _(same modality)_"
                auc, nf = auroc_loso(a.obsm[key][ok], y, grp, args.seed)
                rows.append((f"`{key}`{mark}", auc, nf))

            ctl = {}
            for c in ("q95_CR2", "q95_FCER2", "area_px", "n_cells", "n_tiles"):
                if c in obs.columns:
                    v = obs.loc[ok, c].to_numpy(dtype=float).reshape(-1, 1)
                    if np.isfinite(v).all():
                        ctl[c] = v
            for name, M in ctl.items():
                auc, nf = auroc_loso(M, y, grp, args.seed)
                rows.append((f"control: {name}", auc, nf))

            rng = np.random.default_rng(args.seed)
            perm = a.obsm[present[0]][ok]
            auc, nf = auroc_loso(perm, rng.permutation(y), grp, args.seed)
            rows.append(("control: shuffled labels", auc, nf))

            say("| representation | AUROC | folds |")
            say("|---|---|---|")
            for name, auc, nf in rows:
                say(f"| {name} | {'n/a' if np.isnan(auc) else f'{auc:.3f}'} | {nf} |")
            say()

    say("\n**Reading this.** A cross-modal row above the controls is the real result: "
        "the embedding carries maturity information that is not just the marker genes, "
        "not just size, and not the label modality talking to itself. A same-modality "
        "row beating everything is expected and proves little (D16). If `q95_CR2` alone "
        "matches the embedding, the embedding has added nothing over one gene.")

    if args.out:
        dest = Path(args.out)
        if not dest.is_absolute():
            dest = tc.out_root / dest
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text("\n".join(lines) + "\n")
        print(f"\n-> {dest}")


if __name__ == "__main__":
    main()
