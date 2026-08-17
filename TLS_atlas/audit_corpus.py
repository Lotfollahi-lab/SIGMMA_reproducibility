"""Audit what we already have, before any collaborator annotation arrives.

Answers four open questions from docs/DECISIONS.md using only files already on disk:

  D2  what the bank actually stores  -> lists every dataset key + shape per tissue bank
  D7  shared gene space across organs -> per-tissue panels, pairwise intersections, and
      which B/T marker genes are actually measurable in which tissue
  D8  are the hest_* sections resolvable -> counts rows with missing he_zarr / spatial_h5
  Fig1 corpus numbers -> sections, detected TLS, subtypes and pooled TLS per tissue

Read-only. Writes a markdown report; prints the same thing to stdout.
Run in sigmma2:  python audit_corpus.py --out audit_report.md
"""
import argparse
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

import tls_common as tc

# markers that WP1/WP2 need to be able to see; if a tissue's panel lacks these,
# B/T states cannot be defined there no matter how the clustering is done
markers = {
    "B core": ["MS4A1", "CD79A", "CD79B", "CD19"],
    "B GC": ["BCL6", "AICDA", "MKI67", "CD38"],
    "B mem/naive": ["CR2", "FCER2", "TNFRSF13B", "CD27"],
    "plasma": ["MZB1", "JCHAIN", "XBP1", "SDC1"],
    "T core": ["CD3D", "CD3E", "CD2", "TRAC"],
    "T subsets": ["CD4", "CD8A", "FOXP3", "CTLA4"],
    "Tfh/exhaustion": ["CXCL13", "PDCD1", "ICOS", "TOX"],
    # pre-specified WP6 positive control: the homeostatic chemokines that organise
    # SLO/TLS zones (Schumacher & Thommen Science 2022). CXCL13 -> B zone via CXCR5,
    # CCL19/CCL21 -> T zone via CCR7. If these are not on the panel, WP6 cannot
    # recover the known logic and any novel claim is unanchored.
    "TLS chemokine logic": ["CXCL13", "CCL19", "CCL21", "CXCL12"],
    # 12-chemokine TLS signature (Coppola et al., cited in Fridman Immunity 2023)
    "12chem signature": ["CCL2", "CCL3", "CCL4", "CCL5", "CCL8", "CCL18", "CCL19",
                         "CCL21", "CXCL9", "CXCL10", "CXCL11", "CXCL13"],
    # LTi -> LTo machinery driving lymphoid neogenesis
    "LTi/LTo machinery": ["LTA", "LTB", "LTBR", "TNFSF14", "RORC", "ID2", "IL7R",
                          "CXCR5", "CCR7", "PDPN"],
    # maturity grading (Fridman Immunity 2023): early -> primary follicle -> secondary/GC
    "TLS maturity": ["CR2", "FCER2", "LAMP3", "BCL6", "AICDA", "MKI67", "CD83"],
    "DC/APC": ["HLA-DRA", "CLEC9A", "CD1C"],
}


def section_panel(spatial_h5):
    with h5py.File(spatial_h5, "r") as h:
        return {g.decode() if isinstance(g, bytes) else str(g)
                for g in h["var/gene_name"][:]}


def bank_keys():
    rows = []
    for h5 in sorted(tc.bank_dir.glob("*.h5")):
        try:
            with h5py.File(h5, "r") as h:
                for k in h.keys():
                    o = h[k]
                    shape = getattr(o, "shape", None)
                    rows.append({"tissue": h5.stem, "key": k,
                                 "shape": str(shape) if shape is not None else "group",
                                 "dtype": str(getattr(o, "dtype", ""))})
        except Exception as e:
            rows.append({"tissue": h5.stem, "key": f"<unreadable: {e}>",
                         "shape": "", "dtype": ""})
    return pd.DataFrame(rows)


def parquet_summary(subdir, cols):
    files = sorted((tc.out_root / subdir).glob("*.parquet"))
    frames = []
    for f in files:
        try:
            d = pd.read_parquet(f)
        except Exception:
            continue
        if len(d):
            frames.append(d[[c for c in cols if c in d.columns]])
    if not frames:
        return pd.DataFrame(), len(files)
    return pd.concat(frames, ignore_index=True), len(files)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="audit_report.md")
    p.add_argument("--all-tissues", action="store_true",
                   help="audit every bank, not just tls_common.cancer_tissues (D1)")
    args = p.parse_args()
    L = []

    def say(s=""):
        print(s, flush=True)
        L.append(s)

    say("# Corpus audit\n")

    # ---- D2: what does the bank actually contain -------------------------------
    say("## D2 — datasets stored in each tissue bank\n")
    bk = bank_keys()
    if bk.empty:
        say("No bank files found under %s\n" % tc.bank_dir)
    else:
        keys_by_tissue = bk.groupby("tissue")["key"].apply(set)
        common = set.intersection(*keys_by_tissue) if len(keys_by_tissue) else set()
        say("Keys present in **every** bank: `%s`\n" % "`, `".join(sorted(common)))
        odd = {t: sorted(k - common) for t, k in keys_by_tissue.items() if k - common}
        if odd:
            say("Banks with extra keys (embedding spaces may not be comparable):\n")
            for t, k in odd.items():
                say(f"- `{t}`: {', '.join(k)}")
            say("")
        say("Shapes (one row per key per bank):\n")
        say(bk.to_markdown(index=False))
        say("")
        say("> If no key here looks like a fused/joint representation, D2 must be answered "
            "by dj16 — the joint embedding is not in the bank and needs recomputing.\n")

    # ---- corpus + D8 -----------------------------------------------------------
    say("## D8 / corpus — sections and unresolved asset paths\n")
    df = tc.load_corpus()
    tissues = sorted(df["tissue"].unique()) if args.all_tissues else \
        [t for t in sorted(df["tissue"].unique()) if t in tc.cancer_tissues]
    corpus = df.groupby("tissue").agg(
        sections=("sample_name", "nunique"),
        missing_he=("he_zarr", lambda s: int(s.isna().sum())),
        missing_st=("spatial_h5", lambda s: int(s.isna().sum())),
    )
    say(corpus.to_markdown())
    say("")
    say(f"corpus_sections.csv: {len(df)} rows, {df['tissue'].nunique()} tissues "
        f"({tc.corpus_csv})\n")
    banks_on_disk = {f.stem for f in tc.bank_dir.glob('*.h5')}
    not_in_corpus = sorted(banks_on_disk - set(df["tissue"]))
    if not_in_corpus:
        say("Banks on disk but absent from the corpus (D1 scope): `%s`\n"
            % "`, `".join(not_in_corpus))

    # ---- D7: gene panels -------------------------------------------------------
    say("## D7 — gene panels and the shared space\n")
    panels = {}
    for t in tissues:
        sub = df[(df["tissue"] == t) & df["spatial_h5"].notna()]
        per_section = []
        for sp in sub["spatial_h5"]:
            try:
                per_section.append(section_panel(sp))
            except Exception:
                continue
        if per_section:
            panels[t] = set.intersection(*per_section)
    if not panels:
        say("No readable spatial h5 files — cannot assess the panel.\n")
    else:
        say("Panel size per tissue (intersection over that tissue's sections):\n")
        say(pd.Series({t: len(g) for t, g in panels.items()},
                      name="genes").to_markdown())
        say("")
        ts = sorted(panels)
        M = pd.DataFrame(index=ts, columns=ts, dtype=int)
        for a in ts:
            for b in ts:
                M.loc[a, b] = len(panels[a] & panels[b])
        say("Pairwise shared genes:\n")
        say(M.to_markdown())
        say("")
        shared = set.intersection(*panels.values())
        say(f"**Genes shared by all {len(panels)} tissues: {len(shared)}**\n")
        say("> This number caps WP2. A joint cross-organ clustering of B/T states is only "
            "honest if these genes can separate the states you want to name.\n")

        say("### Marker availability per tissue\n")
        rows = []
        for group, genes in markers.items():
            for g in genes:
                r = {"group": group, "gene": g,
                     "n_tissues": sum(g in panels[t] for t in ts)}
                r["missing_in"] = ", ".join(t for t in ts if g not in panels[t]) or "-"
                rows.append(r)
        mk = pd.DataFrame(rows).sort_values(["group", "n_tissues"])
        say(mk.to_markdown(index=False))
        say("")
        absent = mk[mk["n_tissues"] == 0]["gene"].tolist()
        if absent:
            say(f"Measured in **no** tissue: `{'`, `'.join(absent)}` — any state defined "
                "by these cannot be called anywhere.\n")

    # ---- Figure 1 numbers ------------------------------------------------------
    say("## Figure 1 — what the existing pipeline produced\n")
    det, n_det = parquet_summary(
        "detections", ["tls_id", "tissue", "disease", "area_px", "n_cells", "tls_score"])
    sub, n_sub = parquet_summary("subtypes", ["tls_id", "tls_subtype"])
    say(f"detections/: {n_det} section files · subtypes/: {n_sub} section files\n")
    if not det.empty:
        g = det.groupby("tissue").agg(
            n_tls=("tls_id", "count"),
            median_cells=("n_cells", "median"),
            median_area_um2=("area_px", lambda s: float(np.median(s)) * 0.25),
        )
        say(g.to_markdown())
        say("")
    if not sub.empty and "tls_subtype" in sub.columns:
        say("Subtype calls:\n")
        say(sub["tls_subtype"].value_counts(dropna=False).to_markdown())
        say("")
    pooled = sorted((tc.out_root / "anndata").glob("*_pooled.h5ad"))
    say(f"anndata/: {len(pooled)} pooled files\n")

    Path(args.out).write_text("\n".join(L) + "\n")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
