"""Does subtracting local tissue context make aggregate tiles easier to identify?

Stage 5c showed that expressing an aggregate relative to its own collar removes about half
its apparent organ specificity. That was a CROSS-ORGAN geometry test on labels derived from
the detector's own footprints. This asks the complementary question on labels the detector
never saw:

    with EXPERT cell composition as the label, does the contrast representation classify
    aggregate tiles better or worse than the raw embedding?

Runs where annotation exists (ccRCC, skin). Non-circular by construction: a tile is called
an aggregate from the donated cell-type labels, never from expression or from a detection.

The contrast, per tile
----------------------
For an aggregate we subtract its ring. For a per-tile classifier that is not defined on
background tiles, so the same idea is applied per tile:

    contrast(tile) = tile  -  mean(tiles within radius R, excluding itself)

Same operation, defined everywhere. R=1 is the 8 surrounding tiles (128 um out), R=2 the 24
within two tiles. Neighbours come from the whole bank section, not just labelled tiles, so
the reference does not depend on which tiles happened to carry enough expert labels.

Reported per representation: pooled leave-one-section-out AUROC (D24 addendum 3 -- pooled,
not the unweighted fold mean), for a linear and a non-linear classifier, against the two
baselines that matter: cell density alone (if we do not beat it we are counting cells) and
the lymphoid fraction itself (the label, so a ceiling).

  python contrast_vs_raw.py --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad \
      --out results/contrast_vs_raw_rcc.md
"""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler

import tls_common as tc
from q1_separability import corpus_cell_ids, h5_obs, lymphoid_pat

CLF = {"logreg": lambda: LogisticRegression(max_iter=2000, class_weight="balanced"),
       "boost": lambda: HistGradientBoostingClassifier(max_iter=150, random_state=0)}


def l2(M):
    M = np.asarray(M, dtype=np.float32)
    n = np.linalg.norm(M, axis=1, keepdims=True)
    n[n == 0] = 1.0
    return M / n


def bank_section(tissue, section, keys):
    """Every tile of one section: (x, y, matrix) with each key L2-normalised then stacked."""
    with h5py.File(tc.bank_dir / f"{tissue}.h5", "r") as h:
        sid = np.array([v.decode() if isinstance(v, bytes) else str(v)
                        for v in h["section_id"][:]])
        idx = np.where(sid == section)[0]
        if idx.size == 0:
            return None, None, None
        xs = h["x_start"][idx].astype(int)
        ys = h["y_start"][idx].astype(int)
        missing = [k for k in keys if k not in h]
        if missing:
            return None, None, None
        E = np.hstack([l2(h[k][idx]) for k in keys])
    return xs, ys, E


def local_mean(xs, ys, E, radius):
    """Mean of each tile's neighbours within `radius` tiles, excluding the tile itself.

    Returns (matrix, has_neighbour). Tiles with no neighbour on the grid get their own
    value and has_neighbour=False, so they can be dropped rather than silently contrasted
    against nothing.
    """
    F = tc.fov
    pos = {(int(x), int(y)): i for i, (x, y) in enumerate(zip(xs, ys))}
    offs = [(dx, dy) for dx in range(-radius, radius + 1)
            for dy in range(-radius, radius + 1) if (dx, dy) != (0, 0)]
    out = np.empty_like(E)
    ok = np.zeros(len(xs), bool)
    for i, (x, y) in enumerate(zip(xs, ys)):
        rows = [pos[(int(x) + dx * F, int(y) + dy * F)] for dx, dy in offs
                if (int(x) + dx * F, int(y) + dy * F) in pos]
        if rows:
            out[i] = E[rows].mean(0)
            ok[i] = True
        else:
            out[i] = E[i]
    return out, ok


def pooled_auroc(X, y, grp, make, n_pca=50):
    """Pooled out-of-fold AUROC, leave one section out. Pooled, not the fold mean: the
    unweighted mean gives a 2-positive section the same weight as a 200-positive one."""
    oy, op = [], []
    for tr, te in LeaveOneGroupOut().split(X, y, grp):
        if len(set(y[tr])) < 2 or len(set(y[te])) < 2:
            continue
        p = PCA(n_components=min(n_pca, len(tr) - 1, X.shape[1]), random_state=0).fit(X[tr])
        s = StandardScaler().fit(p.transform(X[tr]))
        clf = make().fit(s.transform(p.transform(X[tr])), y[tr])
        op.append(clf.predict_proba(s.transform(p.transform(X[te])))[:, 1])
        oy.append(y[te])
    if not oy:
        return np.nan, 0
    return float(roc_auc_score(np.concatenate(oy), np.concatenate(op))), len(oy)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tissue", required=True)
    p.add_argument("--donated", required=True)
    p.add_argument("--section-col", default="batch_renamed")
    p.add_argument("--label-col", default="level_3_cell_type")
    p.add_argument("--cell-id-col", default="cell_id")
    p.add_argument("--keys", default="st_emb_macro,image_emb_macro",
                   help="comma-separated bank keys; each is evaluated on its own")
    p.add_argument("--radii", default="1,2")
    p.add_argument("--min-cells", type=int, default=20)
    p.add_argument("--lymphoid-frac", type=float, default=0.5)
    p.add_argument("--max-sections", type=int, default=12)
    p.add_argument("--out", default="results/contrast_vs_raw.md")
    args = p.parse_args()

    L = []

    def say(s=""):
        print(s, flush=True)
        L.append(s)

    keys = [k.strip() for k in args.keys.split(",") if k.strip()]
    radii = [int(r) for r in args.radii.split(",")]
    say(f"# Raw vs local-contrast, on EXPERT labels — {args.tissue}\n")
    say(f"label `{args.label_col}` · aggregate = lymphoid fraction >= {args.lymphoid_frac} "
        f"with >= {args.min_cells} labelled cells · pooled leave-one-section-out AUROC\n")

    d_sec = h5_obs(args.donated, args.section_col)
    d_lab = h5_obs(args.donated, args.label_col)
    d_cid = h5_obs(args.donated, args.cell_id_col)
    if d_cid is None:
        raise SystemExit(f"no `{args.cell_id_col}` in the donated obs")
    lymph_labels = sorted({l for l in set(d_lab) if lymphoid_pat.search(l)})
    say(f"counted as lymphoid: `{'`, `'.join(lymph_labels)}`\n")

    corpus = tc.load_corpus()
    per_key = {k: {"raw": [], **{f"r{r}": [] for r in radii}} for k in keys}
    meta_rows = []

    for sec in [s for s in pd.unique(d_sec) if s][:args.max_sections]:
        crow = corpus[corpus["sample_name"] == sec]
        if crow.empty or pd.isna(crow.iloc[0].get("spatial_h5")):
            say(f"- `{sec}`: not in corpus_sections.csv — skipped")
            continue
        sp = crow.iloc[0]["spatial_h5"]
        xy, names, X = tc.read_spatial(sp)
        cids = corpus_cell_ids(sp)

        m = d_sec == sec
        lab = pd.Series(d_lab[m], index=d_cid[m])
        lab = lab[~lab.index.duplicated()].reindex(cids)

        tx = (xy[:, 0] // tc.fov).astype(int) * tc.fov
        ty = (xy[:, 1] // tc.fov).astype(int) * tc.fov
        df = pd.DataFrame({"tx": tx, "ty": ty, "lab": lab.values})
        df["is_lymph"] = df["lab"].isin(lymph_labels)
        g = df.groupby(["tx", "ty"])
        t = pd.DataFrame({"n_cells": g.size(),
                          "n_labelled": g["lab"].apply(lambda s: s.notna().sum()),
                          "n_lymph": g["is_lymph"].sum()}).reset_index()
        t = t[t["n_labelled"] >= args.min_cells]
        if t.empty:
            say(f"- `{sec}`: no tile has {args.min_cells} labelled cells — skipped")
            continue
        t["lymph_frac"] = t["n_lymph"] / t["n_labelled"]
        t["is_agg"] = (t["lymph_frac"] >= args.lymphoid_frac).astype(int)

        for k in keys:
            xs, ys, E = bank_section(args.tissue, sec, [k])
            if xs is None:
                say(f"- `{sec}`: `{k}` not in the bank — skipped for this key")
                continue
            pos = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(xs, ys))}
            rows = [pos.get((int(a), int(b))) for a, b in zip(t.tx, t.ty)]
            found = np.array([r is not None for r in rows])
            sel = np.array([r for r in rows if r is not None])
            if sel.size == 0:
                continue
            per_key[k]["raw"].append(E[sel])
            for r in radii:
                LM, _ = local_mean(xs, ys, E, r)
                per_key[k][f"r{r}"].append(E[sel] - LM[sel])
            if k == keys[0]:
                sub = t[found].reset_index(drop=True)
                sub["section"] = sec
                meta_rows.append(sub)
                say(f"- `{sec}`: {len(sub)} tiles, {int(sub.is_agg.sum())} aggregate "
                    f"({100 * sub.is_agg.mean():.1f}%), {int((~found).sum())} missing from bank")

    if not meta_rows:
        raise SystemExit("no usable tiles — check the section ids and the bank grid")

    T = pd.concat(meta_rows, ignore_index=True)
    y = T["is_agg"].to_numpy()
    grp = T["section"].to_numpy()
    say(f"\n**{len(T)} tiles, {y.sum()} aggregate, {len(set(grp))} sections**\n")

    say("## Baselines (pooled, same folds)\n")
    say("| baseline | AUROC |")
    say("|---|---|")
    for nm, M in (("cell density alone", T[["n_cells"]].to_numpy()),
                  ("lymphoid fraction (the label — ceiling)", T[["lymph_frac"]].to_numpy())):
        a, _ = pooled_auroc(M.astype(np.float32), y, grp, CLF["logreg"], n_pca=1)
        say(f"| {nm} | {a:.3f} |")

    say("\n## Raw vs contrast\n")
    say("| representation | object | logreg | boost | best |")
    say("|---|---|---|---|---|")
    best = {}
    for k in keys:
        for obj in ["raw"] + [f"r{r}" for r in radii]:
            if not per_key[k][obj]:
                continue
            M = np.vstack(per_key[k][obj])
            if len(M) != len(y):
                say(f"| `{k}` | {obj} | — | — | row count mismatch, skipped |")
                continue
            got = {}
            for cn, mk in CLF.items():
                got[cn], nf = pooled_auroc(M, y, grp, mk)
            b = max(got.values())
            best[(k, obj)] = b
            label = {"raw": "raw embedding"}.get(obj, f"contrast, radius {obj[1:]}")
            say(f"| `{k}` | {label} | {got['logreg']:.3f} | {got['boost']:.3f} | **{b:.3f}** |")

    say("\n## Read")
    say("")
    for k in keys:
        raw = best.get((k, "raw"))
        cons = [(r, best.get((k, f"r{r}"))) for r in radii if (k, f"r{r}") in best]
        if raw is None or not cons:
            continue
        r_best, v_best = max(cons, key=lambda z: z[1])
        d = v_best - raw
        verdict = ("contrast HELPS" if d > 0.02 else
                   "contrast HURTS" if d < -0.02 else "no material difference")
        say(f"- `{k}`: raw {raw:.3f}, best contrast {v_best:.3f} (radius {r_best}) "
            f"→ **{verdict}** ({d:+.3f})")
    say("")
    say("If the contrast helps, removing local tissue context makes aggregates more "
        "identifiable, and the stage 5c cross-organ gain is not an artefact of the geometry "
        "of that particular test. If it hurts, the contrast is discarding signal that "
        "happens to be useful within a tissue while still helping across tissues — worth "
        "knowing, and not a contradiction.")
    say("")
    say("Beat the cell-density baseline or the embedding is counting cells, not reading "
        "organisation. The lymphoid-fraction row is the label itself and cannot be beaten.")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(L) + "\n")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
