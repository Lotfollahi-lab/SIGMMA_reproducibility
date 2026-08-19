"""Which scoring actually finds lymphocytes? All six combinations, measured.

signature {lymphoid, tls} x score {mean, score_genes, score_genes_prop} = 6 variants.
Each is scored per tile and compared against the EXPERT cell composition from the donated
annotation — the one thing in this pipeline that does not come from expression.

Settles three open decisions with one table:
  D4   is the 17-gene lymphoid list good enough, or do the 5 organisation genes help?
  D19  does the atlas's plain mean beat scanpy's background subtraction?
  D22  does the proportionally-weighted control matter at all?

Reported per variant:
  rho    Spearman correlation with the expert lymphoid fraction (rank agreement)
  AUROC  can the score alone separate aggregate tiles (>= --lymphoid-frac) from the rest?
  rho_B  correlation with the B-cell fraction specifically -- a TLS needs a B compartment,
         and a score that tracks total lymphocytes but not B cells cannot grade one

  python score_sweep.py --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad --max-sections 8
"""
import argparse
import itertools
import re

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

import tls_common as tc
from detect_tls_section import signature_score

LYMPH = re.compile(r"(B lymph|T lymph|plasma|B cell|T cell|lymphocyte|NK)", re.I)
BCELL = re.compile(r"(^|[^a-z])B[ _-]?(lymph|cell)", re.I)


def h5_obs(path, col):
    with h5py.File(path, "r") as h:
        if col not in h["obs"]:
            return None
        n = h["obs"][col]
        if isinstance(n, h5py.Group):
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in n["categories"][:]]
            return np.array([cats[c] if 0 <= c < len(cats) else "" for c in n["codes"][:]])
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in n[:]])


def cell_ids(sp):
    with h5py.File(sp, "r") as h:
        k = h["obs"].attrs.get("_index", "_index")
        k = k.decode() if isinstance(k, bytes) else k
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in h["obs"][k][:]])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tissue", required=True)
    p.add_argument("--donated", required=True)
    p.add_argument("--sections", help="comma-separated; default: the first --max-sections")
    p.add_argument("--section-col", default="batch_renamed")
    p.add_argument("--label-col", default="level_3_cell_type")
    p.add_argument("--cell-id-col", default="cell_id")
    p.add_argument("--max-sections", type=int, default=8)
    p.add_argument("--min-labelled", type=int, default=10)
    p.add_argument("--lymphoid-frac", type=float, default=0.5)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default="score_sweep.md")
    args = p.parse_args()

    L = []

    def say(t=""):
        print(t, flush=True)
        L.append(t)

    d_sec = h5_obs(args.donated, args.section_col)
    d_lab = h5_obs(args.donated, args.label_col)
    d_cid = h5_obs(args.donated, args.cell_id_col)
    corpus = tc.load_corpus()
    secs = ([s.strip().replace("_", "-") for s in args.sections.split(",")] if args.sections
            else [s for s in pd.unique(d_sec) if s][:args.max_sections])

    variants = list(itertools.product(["lymphoid", "tls"],
                                      ["mean", "score_genes", "score_genes_prop"]))
    say(f"# Scoring sweep — {args.tissue}\n")
    say(f"labels `{args.label_col}` · aggregate = lymphoid fraction >= {args.lymphoid_frac} · "
        f">= {args.min_labelled} labelled cells per tile\n")

    frames = []
    for sec in secs:
        row = corpus[corpus["sample_name"] == sec]
        if row.empty or pd.isna(row.iloc[0].get("spatial_h5")):
            say(f"- `{sec}`: not in corpus_sections.csv — skipped")
            continue
        sp = row.iloc[0]["spatial_h5"]
        xy, names, X = tc.read_spatial(sp)
        m = d_sec == sec
        if not m.sum():
            say(f"- `{sec}`: no cells in the donated object")
            continue
        lab = pd.Series(d_lab[m], index=d_cid[m])
        lab = lab[~lab.index.duplicated()].reindex(cell_ids(sp))

        tx = (xy[:, 0] // tc.fov).astype(int) * tc.fov
        ty = (xy[:, 1] // tc.fov).astype(int) * tc.fov
        d = pd.DataFrame({"tx": tx, "ty": ty, "lab": lab.values})
        d["is_l"] = d["lab"].fillna("").str.contains(LYMPH)
        d["is_b"] = d["lab"].fillna("").str.contains(BCELL)
        for sig, how in variants:
            genes = [g for g in tc.load_tls_signature(sig) if g in set(names)]
            d[f"{sig}|{how}"] = signature_score(X, names, genes, how, args.seed)

        g = d.groupby(["tx", "ty"])
        t = pd.DataFrame({"n_lab": g["lab"].apply(lambda s: s.notna().sum()),
                          "n_l": g["is_l"].sum(), "n_b": g["is_b"].sum(),
                          **{f"{s}|{h}": g[f"{s}|{h}"].mean() for s, h in variants}}).reset_index()
        t = t[t["n_lab"] >= args.min_labelled]
        if t.empty:
            continue
        t["lymph_frac"] = t["n_l"] / t["n_lab"]
        t["B_frac"] = t["n_b"] / t["n_lab"]
        t["section"] = sec
        frames.append(t)
        say(f"- `{sec}`: {len(t)} tiles, {int((t.lymph_frac >= args.lymphoid_frac).sum())} aggregate, "
            f"{len(tc.load_tls_signature('lymphoid'))} lymphoid genes requested / "
            f"{len([g for g in tc.load_tls_signature('lymphoid') if g in set(names)])} present")

    if not frames:
        raise SystemExit("no usable tiles")
    T = pd.concat(frames, ignore_index=True)
    y = (T["lymph_frac"] >= args.lymphoid_frac).to_numpy().astype(int)
    say(f"\n**{len(T):,} tiles · {y.sum():,} aggregate · {T.section.nunique()} sections**\n")
    if y.sum() < 10 or (1 - y).sum() < 10:
        say("too few tiles in one class for AUROC — loosen --lymphoid-frac")

    res = []
    for sig, how in variants:
        v = T[f"{sig}|{how}"].to_numpy()
        ok = np.isfinite(v)
        res.append({
            "signature": sig, "score": how,
            "rho": spearmanr(v[ok], T["lymph_frac"].to_numpy()[ok]).statistic,
            "AUROC": roc_auc_score(y[ok], v[ok]) if 10 <= y[ok].sum() <= len(y[ok]) - 10 else np.nan,
            "rho_B": spearmanr(v[ok], T["B_frac"].to_numpy()[ok]).statistic,
        })
    R = pd.DataFrame(res).sort_values("AUROC", ascending=False)
    say("## Agreement with the expert composition\n")
    say("| signature | score | rho (lymphoid) | AUROC | rho (B cells) |")
    say("|---|---|---|---|---|")
    for r in R.itertuples():
        say(f"| `{r.signature}` | `{r.score}` | {r.rho:.3f} | {r.AUROC:.3f} | {r.rho_B:.3f} |")

    best = R.iloc[0]
    say(f"\n**Best by AUROC: `{best.signature}` + `{best.score}` ({best.AUROC:.3f})**\n")
    for a, b, q in [("lymphoid", "tls", "do the 5 organisation genes help?  (D4)"),
                    ("mean", "score_genes", "does the background subtraction help?  (D19)"),
                    ("score_genes", "score_genes_prop", "does the proportional control matter?  (D22)")]:
        col = "signature" if a in ("lymphoid", "tls") else "score"
        x = R[R[col] == a]["AUROC"].mean()
        z = R[R[col] == b]["AUROC"].mean()
        say(f"- {q}   `{a}` {x:.3f}  vs  `{b}` {z:.3f}   →  "
            + ("no meaningful difference" if abs(x - z) < 0.01 else
               f"**{b if z > x else a} better by {abs(z-x):.3f}**"))
    open(args.out, "w").write("\n".join(L) + "\n")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
