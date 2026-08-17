"""Can we join a donated annotation object to the SIGMMA embedding bank?

This is the go/no-go for Phase A (see docs/DECISIONS.md D14). Validation needs
    donated cell + expert label  ->  256px tile  ->  bank row
and the cheapest route is to join on cell_id against the corpus's own spatial_h5,
whose obsm/spatial is ALREADY in bank pixel coordinates. That avoids registering
Xenium microns to H&E pixels entirely.

Reads obs columns straight through h5py (categorical codes + categories), so an
82 GB object costs a few hundred MB rather than 68.

  python check_join.py --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad
"""
import argparse
import re

import h5py
import numpy as np
import pandas as pd

import tls_common as tc


def obs_col(h5_path, col):
    """One obs column as a list of str, without loading the rest of obs."""
    with h5py.File(h5_path, "r") as h:
        o = h["obs"]
        if col not in o:
            return None
        node = o[col]
        if isinstance(node, h5py.Group):          # categorical
            cats = [c.decode() if isinstance(c, bytes) else str(c)
                    for c in node["categories"][:]]
            codes = node["codes"][:]
            return [cats[c] if 0 <= c < len(cats) else None for c in codes]
        v = node[:]
        return [x.decode() if isinstance(x, bytes) else str(x) for x in v]


def obs_names(h5_path):
    with h5py.File(h5_path, "r") as h:
        idx = h["obs"].attrs.get("_index", "_index")
        idx = idx.decode() if isinstance(idx, bytes) else idx
        return [x.decode() if isinstance(x, bytes) else str(x)
                for x in h["obs"][idx][:]]


def obs_columns(h5_path):
    with h5py.File(h5_path, "r") as h:
        return list(h["obs"].keys())


def tokens(s):
    """Section-id-ish tokens, e.g. BK24-SKI-27-FO-1-S3 out of a long Xenium folder name."""
    return {t for t in re.split(r"[^A-Za-z0-9]+", str(s)) if len(t) > 2}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tissue", required=True, help="bank stem, e.g. renal_cell_carcinoma")
    p.add_argument("--donated", required=True, help="path to the donated h5ad")
    p.add_argument("--section-col", default=None,
                   help="obs column holding the section (auto-detected if omitted)")
    args = p.parse_args()

    # ---- 1. bank side
    bank_h5 = tc.bank_dir / f"{args.tissue}.h5"
    with h5py.File(bank_h5, "r") as h:
        bank_secs = sorted({v.decode() if isinstance(v, bytes) else str(v)
                            for v in h["section_id"][:]})
        n_tiles = h["section_id"].shape[0]
    print(f"BANK {bank_h5.name}: {n_tiles:,} tiles across {len(bank_secs)} sections")
    for s in bank_secs[:6]:
        print(f"   {s}")
    print()

    # ---- 2. donated side
    cols = obs_columns(args.donated)
    cand = args.section_col and [args.section_col] or [
        c for c in cols
        if re.search(r"(section|sample|slide|batch|library|region|donor)", c, re.I)]
    print(f"DONATED {args.donated}")
    print(f"   candidate section columns: {cand}\n")

    best = None
    for c in cand:
        vals = obs_col(args.donated, c)
        if vals is None:
            continue
        uniq = sorted({v for v in vals if v})
        exact = set(uniq) & set(bank_secs)
        # substring / token overlap
        fuzzy = []
        for b in bank_secs:
            bt = tokens(b)
            for u in uniq:
                if b in u or u in b or (bt & tokens(u) and len(bt & tokens(u)) >= 2):
                    fuzzy.append((b, u))
                    break
        print(f"  `{c}`: {len(uniq)} unique | exact matches to bank: {len(exact)} | "
              f"fuzzy: {len(fuzzy)}")
        for u in uniq[:3]:
            print(f"       e.g. {u}")
        for b, u in fuzzy[:3]:
            print(f"       fuzzy: bank `{b}`  <->  donated `{u}`")
        print()
        score = (len(exact), len(fuzzy))
        if best is None or score > best[0]:
            best = (score, c, uniq, exact, fuzzy)

    if best is None:
        print("No usable section column found — pass --section-col explicitly.")
        return
    _, sec_col, uniq, exact, fuzzy = best

    # ---- 3. cell_id join against the corpus spatial_h5 (already in bank coords)
    print("=" * 60)
    pair = (sorted(exact)[0], sorted(exact)[0]) if exact else (fuzzy[0] if fuzzy else None)
    if pair is None:
        print("NO-GO on section ids: no exact or fuzzy match. A crosswalk is needed —\n"
              "ask the data owner how their section names map to the manifest.")
        return
    bank_sec, donated_sec = pair
    print(f"Testing the cell_id join on:  bank `{bank_sec}`  <->  donated `{donated_sec}`\n")

    corpus = tc.load_corpus()
    row = corpus[corpus["sample_name"] == bank_sec]
    if row.empty or pd.isna(row.iloc[0].get("spatial_h5")):
        print(f"`{bank_sec}` is not in corpus_sections.csv (or has no spatial_h5).")
        print("That is D1: rebuild the corpus over all tissues first.")
        return
    sp = row.iloc[0]["spatial_h5"]

    with h5py.File(sp, "r") as h:
        idx = h["obs"].attrs.get("_index", "_index")
        idx = idx.decode() if isinstance(idx, bytes) else idx
        corpus_ids = [x.decode() if isinstance(x, bytes) else str(x)
                      for x in h["obs"][idx][:]]
        xy = h["obsm/spatial"][:]
    print(f"corpus spatial_h5: {len(corpus_ids):,} cells | "
          f"x {xy[:,0].min():.0f}-{xy[:,0].max():.0f}  y {xy[:,1].min():.0f}-{xy[:,1].max():.0f} "
          f"(bank pixel coords)")

    secs = obs_col(args.donated, sec_col)
    names = obs_names(args.donated)
    dids = [n for n, s in zip(names, secs) if s == donated_sec]
    print(f"donated obs_names for that section: {len(dids):,}")
    for d in dids[:3]:
        print(f"   e.g. {d}")
    for cid_col in ("cell_id", "cell_ID", "barcode"):
        v = obs_col(args.donated, cid_col)
        if v is not None:
            dids = [n for n, s in zip(v, secs) if s == donated_sec]
            print(f"donated `{cid_col}` for that section: {len(dids):,}  e.g. {dids[:3]}")
            break

    ov = len(set(dids) & set(corpus_ids))
    print(f"\ncell id overlap: {ov:,} / {len(set(dids)):,} donated  "
          f"({100*ov/max(len(set(dids)),1):.1f}%)")
    if ov > 0.5 * len(set(dids)):
        print("\nGO. Join on cell_id, take coordinates from the corpus spatial_h5 "
              "(already in bank pixels), snap to the 256px grid with tc.snap_tiles, "
              "and fetch embeddings with tc.Bank. No registration needed.")
    else:
        print("\nNO-GO on cell ids. Options: (a) ask the owner for the id mapping, "
              "(b) register the donated x/y to bank pixels and join spatially, "
              "(c) check whether these are even the same sections.")


if __name__ == "__main__":
    main()
