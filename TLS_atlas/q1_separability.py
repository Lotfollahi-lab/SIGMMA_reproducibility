"""Q1: can the SIGMMA embedding separate lymphoid-aggregate tiles from the rest?

The experiment that can kill the project (docs/DECISIONS.md D14/D15). An aggregate of
100-500 um spans 1-4 tiles of 128 um, so it may sit at the resolution floor. Better to
know in week one.

Design, deliberately non-circular:
  - LABEL a tile by expert *cell-type composition* (from the donated annotation), not by
    expression — otherwise testing an expression-derived embedding is circular.
  - TEST whether embeddings separate labelled tiles, with a section-held-out classifier.
  - COMPARE against baselines (D14 V6): tile pseudobulk expression, and the cell-type
    composition vector itself. Without baselines this is a demonstration, not a validation.

  python q1_separability.py --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad \
      --section-col batch_renamed --label-col level_3_cell_type \
      --key st_emb_macro --out q1_report.md
"""
import argparse
import re

import h5py
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import StandardScaler

# Three deliberately different inductive biases. Logistic regression is LINEAR, and a
# linear probe is the standard evaluation for a contrastively-trained embedding — but it
# can only report linear separability. kNN makes no model assumption at all, and boosting
# finds non-linear interactions. If all three agree the answer does not depend on the model.
CLASSIFIERS = {
    "logreg": lambda: LogisticRegression(max_iter=2000, class_weight="balanced"),
    "knn15": lambda: KNeighborsClassifier(n_neighbors=15),
    "boost": lambda: HistGradientBoostingClassifier(max_iter=200, random_state=0),
}

import tls_common as tc

# MintFlow's validated TLS module (D11) - reported as a sanity check, never as the label
tls_module = ["CXCL13", "CCR7", "LTA", "CXCR5", "CD8A", "CD4",
              "CCL19", "CD79A", "MS4A1", "CD3E"]
lymphoid_pat = re.compile(r"(B lymph|T lymph|plasma|B cell|T cell|lymphocyte)", re.I)


def h5_obs(path, col):
    with h5py.File(path, "r") as h:
        o = h["obs"]
        if col not in o:
            return None
        n = o[col]
        if isinstance(n, h5py.Group):
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in n["categories"][:]]
            codes = n["codes"][:]
            return np.array([cats[c] if 0 <= c < len(cats) else "" for c in codes])
        v = n[:]
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


def fetch_joint(bank, section, tiles, keys, fuse="concat"):
    """Combine several bank representations, each L2-normalised. See D2.

    fuse="concat"  stack them side by side -> sum of dims. Works for ANY keys, including
                   different scales, because it makes no assumption that they share a space.
    fuse="mean"    average them and renormalise -> one 512-D vector. ONLY valid for
                   same-scale image+st pairs: SIGMMA aligns z_I and z_S with InfoNCE per
                   scale (paper S3), so only those live in a shared space. Averaging across
                   scales, or averaging unaligned keys, is meaningless.

    Note for interpreting a mean-vs-concat comparison: for a LINEAR model concat already
    contains mean (set w = [w0/2, w0/2]), so mean cannot win on expressiveness -- only by
    halving the parameter count and overfitting less.
    """
    blocks, found = [], None
    for k in keys:
        E, f = bank.fetch(section, tiles, key=k)
        if found is None:
            found = f
        elif not np.array_equal(found, f):
            raise RuntimeError(f"key {k} covers different tiles than {keys[0]}")
        if E.size:
            n = np.linalg.norm(E, axis=1, keepdims=True)
            E = E / np.where(n > 0, n, 1.0)
        blocks.append(E)
    if not blocks or blocks[0].size == 0:
        return np.zeros((0, 0), np.float32), found
    if fuse == "mean":
        d = {b.shape[1] for b in blocks}
        if len(d) != 1:
            raise SystemExit(f"--fuse mean needs equal-width blocks, got {sorted(d)}")
        M = np.mean(blocks, axis=0)
        n = np.linalg.norm(M, axis=1, keepdims=True)
        return (M / np.where(n > 0, n, 1.0)).astype(np.float32), found
    return np.hstack(blocks).astype(np.float32), found


def corpus_cell_ids(spatial_h5):
    with h5py.File(spatial_h5, "r") as h:
        idx = h["obs"].attrs.get("_index", "_index")
        idx = idx.decode() if isinstance(idx, bytes) else idx
        return np.array([x.decode() if isinstance(x, bytes) else str(x)
                         for x in h["obs"][idx][:]])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tissue", required=True)
    p.add_argument("--donated", required=True)
    p.add_argument("--section-col", required=True)
    p.add_argument("--label-col", required=True)
    p.add_argument("--cell-id-col", default="cell_id")
    p.add_argument("--key", default="image_emb_macro,st_emb_macro",
                   help="comma-separated bank datasets. D2: 'joint' means BOTH, concatenated "
                        "(no learned fusion). Each block is L2-normalised first so neither "
                        "modality dominates by magnitude. Pass one key alone for the V6 baselines.")
    p.add_argument("--scale", default="macro")
    p.add_argument("--fuse", default="concat", choices=["concat", "mean"],
                   help="concat = stack (any keys). mean = average + renormalise; valid ONLY "
                        "for same-scale image+st pairs, which are the ones InfoNCE aligns.")
    p.add_argument("--min-cells", type=int, default=20, help="min labelled cells per tile")
    p.add_argument("--lymphoid-frac", type=float, default=0.5,
                   help="tile is 'aggregate' at or above this lymphoid fraction")
    p.add_argument("--max-sections", type=int, default=8)
    p.add_argument("--out", default="q1_report.md")
    args = p.parse_args()

    L = []

    def say(s=""):
        print(s, flush=True)
        L.append(s)

    keys = [k.strip() for k in args.key.split(",") if k.strip()]
    join = ' + ' if args.fuse == "concat" else ' MEAN '
    say(f"# Q1 — aggregate-tile separability in `{join.join(keys)}`\n")
    say(f"tissue `{args.tissue}` · label `{args.label_col}` · "
        f"lymphoid fraction >= {args.lymphoid_frac} · >= {args.min_cells} labelled cells/tile\n")

    d_sec = h5_obs(args.donated, args.section_col)
    d_lab = h5_obs(args.donated, args.label_col)
    d_cid = h5_obs(args.donated, args.cell_id_col)
    if d_cid is None:
        raise SystemExit(f"no `{args.cell_id_col}` in obs")
    lymph_labels = sorted({l for l in set(d_lab) if lymphoid_pat.search(l)})
    say(f"labels counted as lymphoid: `{'`, `'.join(lymph_labels)}`\n")

    corpus = tc.load_corpus()
    bank = tc.Bank(args.tissue, args.scale)
    sections = [s for s in pd.unique(d_sec) if s]

    rows, embs = [], []
    for sec in sections[:args.max_sections]:
        crow = corpus[corpus["sample_name"] == sec]
        if crow.empty or pd.isna(crow.iloc[0].get("spatial_h5")):
            say(f"- `{sec}`: not in corpus_sections.csv — skipped")
            continue
        sp = crow.iloc[0]["spatial_h5"]
        xy, names, X = tc.read_spatial(sp)
        cids = corpus_cell_ids(sp)

        m = d_sec == sec
        lab = pd.Series(d_lab[m], index=d_cid[m])
        lab = lab[~lab.index.duplicated()]
        mapped = lab.reindex(cids)                     # NaN where donated dropped the cell

        gi = [names.index(g) for g in tls_module if g in names]
        score = np.asarray(X[:, gi].mean(axis=1)).ravel() if gi else np.zeros(len(cids))

        tx = (xy[:, 0] // tc.fov).astype(int) * tc.fov
        ty = (xy[:, 1] // tc.fov).astype(int) * tc.fov
        df = pd.DataFrame({"tx": tx, "ty": ty, "lab": mapped.values, "score": score})
        df["is_lymph"] = df["lab"].isin(lymph_labels)
        g = df.groupby(["tx", "ty"])
        t = pd.DataFrame({
            "n_cells": g.size(),
            "n_labelled": g["lab"].apply(lambda s: s.notna().sum()),
            "n_lymph": g["is_lymph"].sum(),
            "tls_score": g["score"].mean(),
        }).reset_index()
        t = t[t["n_labelled"] >= args.min_cells]
        if t.empty:
            continue
        t["lymph_frac"] = t["n_lymph"] / t["n_labelled"]
        t["is_agg"] = t["lymph_frac"] >= args.lymphoid_frac
        t["section"] = sec

        tiles = list(zip(t["tx"].astype(int), t["ty"].astype(int)))
        E, found = fetch_joint(bank, sec, tiles, keys, args.fuse)
        t = t[found].reset_index(drop=True)
        if len(t) == 0:
            say(f"- `{sec}`: no tiles found in the bank — check the grid origin")
            continue
        # composition + pseudobulk baselines
        comp = t[["lymph_frac"]].to_numpy()
        rows.append((t, comp))
        embs.append(E)
        say(f"- `{sec}`: {len(t)} tiles, {int(t['is_agg'].sum())} aggregate "
            f"({100*t['is_agg'].mean():.1f}%), {int((~found).sum())} tiles missing from bank")

    if not rows:
        raise SystemExit("no usable tiles — check section ids and the bank grid")

    T = pd.concat([r[0] for r in rows], ignore_index=True)
    E = np.vstack(embs)
    C = np.vstack([r[1] for r in rows])
    y = T["is_agg"].to_numpy().astype(int)
    grp = T["section"].to_numpy()
    say(f"\n**{len(T)} tiles, {y.sum()} aggregate, {len(set(grp))} sections**\n")
    if y.sum() < 20 or (1 - y).sum() < 20 or len(set(grp)) < 2:
        say("Too few tiles or sections for a held-out test — widen --max-sections "
            "or loosen --lymphoid-frac.")
        open(args.out, "w").write("\n".join(L) + "\n")
        return

    def auroc(M, name, which="logreg", per_fold=None):
        """Leave-one-section-out AUROC — never tests on a section it trained on.

        Returns POOLED out-of-fold AUROC as the headline, not the mean over folds.

        Why: an unweighted mean gives every fold equal weight regardless of how much
        evidence it holds. In this corpus that is not a detail. The held-out sections carry
        207, 98, 34 and *1* positive tiles, so the one-positive fold -- whose AUROC is a
        single draw with sd ~0.29 -- contributes a quarter of the answer and roughly 0.07 of
        pure noise, which is wider than the differences between arms we are trying to read.

        Pooled AUROC ranks every out-of-fold prediction together, so a tile counts once and
        sections contribute in proportion to their size. Its own caveat: per-fold models are
        calibrated slightly differently, so pooling mixes score scales. Reporting all three
        (pooled / mean / positives-weighted mean) makes any disagreement visible instead of
        hiding it behind one number.
        """
        aucs, wts, oy, op, rowsf = [], [], [], [], []
        for tr, te in LeaveOneGroupOut().split(M, y, grp):
            if len(set(y[tr])) < 2 or len(set(y[te])) < 2:
                continue
            sc_ = StandardScaler().fit(M[tr])
            clf = CLASSIFIERS[which]()
            clf.fit(sc_.transform(M[tr]), y[tr])
            pr = clf.predict_proba(sc_.transform(M[te]))[:, 1]
            a = roc_auc_score(y[te], pr)
            npos = int(y[te].sum())
            aucs.append(a); wts.append(npos)
            oy.append(y[te]); op.append(pr)
            rowsf.append((str(grp[te][0]), len(te), npos, a))
        if not aucs:
            return name, np.nan, 0, np.nan, np.nan, []
        pooled = float(roc_auc_score(np.concatenate(oy), np.concatenate(op)))
        m = float(np.mean(aucs))
        wm = float(np.average(aucs, weights=wts)) if sum(wts) else np.nan
        return name, pooled, len(aucs), m, wm, rowsf

    # does the answer depend on the classifier?
    say("## Does the answer depend on the classifier?\n")
    say("| classifier | assumption | **AUROC (pooled)** | mean over folds | pos-weighted mean |")
    say("|---|---|---|---|---|")
    detail = {}
    for w, note in (("logreg", "linear — the standard probe for a contrastive embedding"),
                    ("knn15", "none — purely local, non-parametric"),
                    ("boost", "non-linear, finds feature interactions")):
        try:
            _, a, k, m, wm, rf = auroc(E, "", w)
            detail[w] = rf
            say(f"| `{w}` | {note} | {a:.3f} | {m:.3f} | {wm:.3f} |")
        except Exception as e:
            say(f"| `{w}` | {note} | failed: {e} | | |")
    say("\nIf all three classifiers agree, the result is a property of the embedding, not the model.")
    say("**Quote the pooled column.** The unweighted mean gives the 1-positive fold the same "
        "weight as the 207-positive one; where pooled and mean disagree, the mean is the "
        "fragile one.\n")
    say("### Per-fold detail — where the evidence actually is\n")
    say("| held-out section | test tiles | positives | logreg | knn15 | boost |")
    say("|---|---|---|---|---|---|")
    for i, (secn, nte, npos, _) in enumerate(detail.get("logreg", [])):
        cells = " | ".join(f"{detail[w][i][3]:.3f}" if w in detail else "—"
                           for w in ("logreg", "knn15", "boost"))
        flag = "  ⚠ single positive" if npos < 5 else ""
        say(f"| `{secn}`{flag} | {nte:,} | {npos} | {cells} |")
    say("\nA fold with <5 positives is a near-coin-flip: its AUROC has sd of order 0.3, and "
        "under the unweighted mean it still carries 1/n of the total.\n")

    say("## Leave-one-section-out AUROC\n")
    say("| representation | AUROC (pooled) | mean over folds | folds |")
    say("|---|---|---|---|")
    res = [
        auroc(E, f"**SIGMMA `{join.join(keys)}`** ({E.shape[1]}-D)"),
        auroc(C, "baseline: lymphoid fraction (the label itself — sanity ceiling)"),
        auroc(T[["tls_score"]].to_numpy(), "baseline: MintFlow TLS module score"),
        auroc(T[["n_cells"]].to_numpy(), "baseline: cell density only"),
    ]
    for n, a, k, m, wm, _ in res:
        say(f"| {n} | {a:.3f} | {m:.3f} | {k} |")
    say("")
    sig = res[0][1]
    dens = res[3][1]
    say(f"**Read this as:** SIGMMA at {sig:.3f}. If it is not clearly above the "
        f"cell-density baseline ({dens:.3f}), the embedding is tracking how many cells are "
        "in a tile, not lymphoid organisation — and Q2/Q3 are not worth running yet.\n")
    if sig < 0.65:
        say("**Q1 looks weak.** Before concluding, try: `--scale meso`, a different `--key` "
            "(D2), pooling tiles per aggregate, or a stricter `--lymphoid-frac`.")
    open(args.out, "w").write("\n".join(L) + "\n")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
