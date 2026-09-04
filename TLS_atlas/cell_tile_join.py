"""Put every annotated cell in its tile, so niches can be described by cell composition.

The missing link in the archetype pipeline. We hold two things that never met:

  tiles   the SIGMMA grid -- an embedding per 128 um square, and after clustering, a niche
  cells   x/y and an expert cell-type label, from whoever annotated that tissue

`assemble_tls_anndata.py` pools embeddings at tile level and never touches a single cell, so
nothing in the repo can currently answer "which cells are in this niche". Without that,
`archetype_features.py` has no composition to compute.

Output: one row per annotated cell -- cell_id, tissue, section, tile_x, tile_y,
source_label -- plus `niche` if a tile->niche table is passed with --niches.

THE JOIN IS ON THE PAIR (section, cell_id), NEVER cell_id ALONE. In the CTCL object cell_id
repeats 1,856 times across sections, so a cell_id-only join silently mixes cells from
different slides. The pair costs nothing for the tissues where cell_id happens to be unique.

Section names are the recurring failure. The donated `section_col` rarely matches our
`sample_name` exactly -- skin's `xenium_id` matches 33 of 84, and some of its values are two
of our sections concatenated with `_`. Every run therefore prints the match rate and, with
--strict, refuses to continue below --min-match. Silence here is what produces a niche that
looks half empty when really its cells were dropped.

  # ccRCC
  python cell_tile_join.py --tissue renal_cell_carcinoma \
      --annot /nfs/team361/cl35/Mintflow/adata_st.h5ad:batch_renamed:level_3_cell_type:cell_id \
      --out archetype/cells_renal_cell_carcinoma.parquet

  # CTCL -- the object covers more than our sections, so filter first
  python cell_tile_join.py --tissue CTCL \
      --annot /lustre/scratch126/cellgen/lotfollahi/ss69/mf_xe_v2_20260825_3d675be33d.h5ad:sample_id:majority_reference:cell_id \
      --filter disease=MF --out archetype/cells_CTCL.parquet
"""
import argparse

import numpy as np
import pandas as pd

import re

import tls_common as tc
from detect_tls_section import mpp
from plot_section import cell_ids, h5_obs

# A trailing serial-section number, either separator: `_s4`, `-S6`, `-s16`.
SUFFIX = re.compile(r"[-_]s\d+$", re.I)

TILE_UM = tc.fov * mpp          # 256 px * 0.5 um/px = 128 um, the SIGMMA grid


def _in(path):
    """Read paths: absolute as given, relative resolved under out_root (then in_root).

    `cell_tile_join.py` writes through `tc.out_path`, so its outputs live under out_root on
    lustre while the code runs from the checkout on NFS. A bare `pd.read_parquet("archetype/
    cells_CTCL.parquet")` therefore looks in the wrong filesystem and fails.
    """
    return str(path) if str(path).startswith("/") else str(tc.resolve(str(path)))


def _read_cols(path, want):
    """The named columns as strings, from an h5ad's obs or from a csv/tsv.

    Two containers, because the annotations arrived in both: ccRCC, CTCL and skin as h5ad,
    lung and adrenocortical as csv. The csv path reads in chunks with `usecols` and converts
    to categoricals -- lung is 28M rows, and holding four object-dtype string columns over
    that is several times the memory of the categorical form.
    """
    if str(path).endswith((".csv", ".tsv", ".csv.gz", ".tsv.gz")):
        sep = "\t" if ".tsv" in str(path) else ","
        head = pd.read_csv(path, sep=sep, nrows=0)
        missing = [c for c in want if c not in head.columns]
        if missing:
            raise SystemExit(f"{path} has no column(s) {missing}; it has "
                             f"{list(head.columns)[:12]}")
        parts = [chunk.astype(str).astype("category") for chunk in
                 pd.read_csv(path, sep=sep, usecols=list(want), dtype=str,
                             chunksize=2_000_000)]
        d = pd.concat(parts, ignore_index=True)
        return {c: d[c].astype(str) for c in want}

    cols = {}
    for c in want:
        v = h5_obs(path, c)
        if v is None:
            raise SystemExit(f"{path} has no obs column `{c}`")
        cols[c] = pd.Series(np.asarray(v)).astype(str)
    return cols


def annot_table(path, section_col, label_col, cell_id_col, filters):
    """The donated annotation as annot_section / source_label / cell_id."""
    want = list(dict.fromkeys([section_col, label_col, cell_id_col]
                              + [f.split("=", 1)[0] for f in filters]))
    d = pd.DataFrame(_read_cols(path, want))

    for f in filters:
        k, v = f.split("=", 1)
        before = len(d)
        d = d[d[k] == v]
        print(f"  --filter {k}={v}: {before:,} -> {len(d):,} cells")
        if d.empty:
            raise SystemExit(f"no cells with {k}={v}; values are "
                             f"{sorted(pd.Series(cols[k]).unique())[:8]}")

    d = d.rename(columns={section_col: "annot_section", label_col: "source_label",
                          cell_id_col: "cell_id"})
    return d[["annot_section", "source_label", "cell_id"]]


def match_sections(ours, theirs):
    """Map our sample_name -> the donated section value.

    Three passes, each reported separately so a loose match is never mistaken for an exact
    one. Case is the big win and costs nothing: CTCL writes `S7` where we write `s7`, which
    on its own dropped 51 of 78 sections. A case fold is only applied when it is
    unambiguous -- if lowercasing would merge two donated names, that tissue keeps exact
    matching, because the alternative is joining cells to the wrong slide.
    """
    theirs = set(theirs)
    exact = {s: s for s in ours if s in theirs}

    folded, collisions = {}, {}
    for t in theirs:
        collisions.setdefault(t.lower(), []).append(t)
    ambiguous = {k: v for k, v in collisions.items() if len(v) > 1}
    if not ambiguous:
        for o in ours:
            if o not in exact and o.lower() in collisions:
                folded[o] = collisions[o.lower()][0]

    # A trailing serial-section number that only OUR side carries: lung's annotation says
    # `TB16-0266_LUL_I` where the bank says `TB16-0266_LUL_I_s4`. Separator varies (_s4,
    # -S6). Applied only when no two of our names trim to the same base -- ccRCC has 8 such
    # collisions and its variants are genuinely different sections (D35 addendum), so
    # trimming there would join one annotation to two sections.
    trimmed, trim_collisions = {}, {}
    bases = {}
    for o in ours:
        bases.setdefault(SUFFIX.sub("", o).lower(), []).append(o)
    trim_collisions = {k: v for k, v in bases.items() if len(v) > 1}
    if not trim_collisions:
        for o in ours:
            b = SUFFIX.sub("", o).lower()
            if o not in exact and o not in folded and b in collisions:
                trimmed[o] = collisions[b][0]

    merged = {}
    for t in theirs:                       # skin joins two of our sections with "_"
        if "_" in t:
            for part in t.split("_"):
                if part in ours and part not in exact and part not in folded \
                        and part not in trimmed:
                    merged[part] = t
    return exact, folded, trimmed, merged, ambiguous, trim_collisions


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tissue", required=True)
    ap.add_argument("--annot", required=True, help="path:section_col:label_col:cell_id_col")
    ap.add_argument("--filter", action="append", default=[],
                    help="obs column=value, applied first (CTCL needs disease=MF)")
    ap.add_argument("--niches", help="tsv/parquet with section, tile_x, tile_y, niche")
    ap.add_argument("--min-match", type=float, default=0.5,
                    help="fraction of our sections that must join")
    ap.add_argument("--strict", action="store_true",
                    help="abort below --min-match instead of warning")
    ap.add_argument("--min-labelled-frac", type=float, default=0.02,
                    help="drop a section whose matched cells are below this fraction of its "
                         "cells: that is a wrong section match, not a sparse annotation")
    ap.add_argument("--merged-ok", action="store_true",
                    help="also accept donated values that concatenate our section names")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    parts = a.annot.split(":")
    if len(parts) != 4:
        raise SystemExit(f"--annot needs path:section_col:label_col:cell_id_col, got {a.annot}")
    path, section_col, label_col, cell_id_col = parts

    corpus = tc.load_corpus()
    rows = corpus[corpus.tissue == a.tissue]
    if rows.empty:
        raise SystemExit(f"no sections for tissue={a.tissue}; corpus has "
                         f"{sorted(corpus.tissue.unique())}")
    print(f"  {len(rows)} sections of {a.tissue} in the corpus")

    ann = annot_table(path, section_col, label_col, cell_id_col, a.filter)
    print(f"  {len(ann):,} annotated cells, {ann.annot_section.nunique()} donated sections, "
          f"{ann.source_label.nunique()} labels")

    ours = set(rows.sample_name)
    (exact, folded, trimmed, merged,
     ambiguous, trim_collisions) = match_sections(ours, ann.annot_section.unique())
    lut = dict(exact)
    lut.update(folded)
    lut.update(trimmed)
    if a.merged_ok:
        lut.update(merged)
    frac = len(lut) / len(ours)
    print(f"  section join: {len(exact)} exact"
          + (f", {len(folded)} on case alone" if folded else "")
          + (f", {len(trimmed)} on a trailing -sNN we carry and they do not" if trimmed else "")
          + (f", {len(merged)} via concatenated donated names" if merged else "")
          + f" -> {len(lut)} of {len(ours)} ({frac:.0%})")
    if trimmed:
        print(f"     the -sNN matches are a GUESS about which section they annotated. Check "
              f"the per-section labelled % below: a wrong guess shows up as a low one.")
    if trim_collisions:
        print(f"  suffix trimming not attempted: {len(trim_collisions)} of our name groups "
              f"differ only by -sNN (e.g. {sorted(trim_collisions.values())[0]}), and those "
              f"are different sections, so trimming would double-count one annotation.")
    if ambiguous:
        print(f"  !! case folding disabled: {len(ambiguous)} donated names collide when "
              f"lowercased (e.g. {list(ambiguous.values())[0]}). Exact matching only, "
              f"because the alternative is joining cells to the wrong slide.")
    if merged and not a.merged_ok:
        print(f"     {len(merged)} of our sections appear only inside a concatenated donated "
              f"value (e.g. {sorted(merged.items())[0]}). Pass --merged-ok to include them, "
              f"knowing their cells cannot be split back apart by section.")
    if frac < a.min_match:
        msg = (f"only {frac:.0%} of {a.tissue} sections join, below --min-match "
               f"{a.min_match:.0%}. Cells from unjoined sections would be dropped, and a "
               f"niche made of them would look empty rather than absent.")
        if a.strict:
            raise SystemExit("REFUSING: " + msg)
        print("  !! " + msg)

    by_section = {s: g for s, g in ann.groupby("annot_section", sort=False)}
    out, no_cells, unmatched, spurious = [], [], [], []
    for r in rows.itertuples():
        key = lut.get(r.sample_name)
        if key is None:
            unmatched.append(r.sample_name)
            continue
        sub = by_section.get(key)
        if sub is None or sub.empty:
            no_cells.append(r.sample_name)
            continue

        xy = tc.read_spatial(r.spatial_h5)[0]
        ids = cell_ids(r.spatial_h5)
        if len(ids) != len(xy):
            raise SystemExit(f"{r.sample_name}: {len(ids)} cell ids vs {len(xy)} positions")

        # the whole geometric step: which 128 um square does this cell fall in
        tile = pd.DataFrame({
            "cell_id": ids,
            "tile_x": (xy[:, 0] // tc.fov).astype(np.int32) * tc.fov,
            "tile_y": (xy[:, 1] // tc.fov).astype(np.int32) * tc.fov,
        })
        m = tile.merge(sub[["cell_id", "source_label"]], on="cell_id", how="inner")
        # A name match that yields almost no cells is a WRONG match, not a sparse one. Lung's
        # -sNN trim matched `TB16_0266_RLL_Q-S6` to a different physical section and picked up
        # 170 coincidental cell-id collisions out of 695,769 cells; four skin sections came
        # back with exactly 1 cell. Real sections land at ~100%, spurious ones three orders of
        # magnitude below, so any floor in between separates them cleanly.
        frac = len(m) / max(len(ids), 1)
        if frac < a.min_labelled_frac:
            spurious.append((r.sample_name, len(m), len(ids)))
            continue
        if m.empty:
            no_cells.append(r.sample_name)
            continue
        m["tissue"], m["section"] = a.tissue, r.sample_name
        out.append(m)
        n_tiles = m.groupby(["tile_x", "tile_y"]).ngroups
        print(f"    {r.sample_name}: {len(m):,} of {len(ids):,} cells labelled "
              f"({len(m)/len(ids):.0%}), {n_tiles:,} tiles")

    if not out:
        raise SystemExit("no section produced a single joined cell -- check section_col and "
                         "cell_id_col against the object's obs")
    cells = pd.concat(out, ignore_index=True)
    print(f"\n  joined {len(cells):,} cells over {cells.section.nunique()} sections")
    if unmatched:
        print(f"  {len(unmatched)} sections had no donated match: {unmatched[:5]}")
    if no_cells:
        print(f"  {len(no_cells)} sections matched by name but shared no cell_id: "
              f"{no_cells[:5]} -- likely a cell-id namespace difference, not an empty section")
    if spurious:
        print(f"  {len(spurious)} sections DROPPED as wrong matches (below "
              f"{a.min_labelled_frac:.0%} of their cells labelled):")
        for name, got, tot in spurious[:8]:
            print(f"     {name}: {got:,} of {tot:,} ({got/max(tot,1):.2%})")

    if a.niches:
        np_ = _in(a.niches)
        nb = (pd.read_parquet(np_) if np_.endswith(".parquet")
              else pd.read_csv(np_, sep="\t"))
        need = ["section", "tile_x", "tile_y", "niche"]
        missing = [c for c in need if c not in nb.columns]
        if missing:
            raise SystemExit(f"--niches lacks {missing}; has {list(nb.columns)}")
        before = len(cells)
        cells = cells.merge(nb[need], on=["section", "tile_x", "tile_y"], how="left")
        if len(cells) != before:
            raise SystemExit(f"the niche table is not unique per (section, tile_x, tile_y): "
                             f"{before:,} cells became {len(cells):,} rows")
        lost = int(cells.niche.isna().sum())
        print(f"  niche join: {before - lost:,} cells in a niche, {lost:,} in tiles the "
              f"niche table does not cover")
    else:
        print("  no --niches given: `niche` is left off. archetype_features.py needs it, so "
              "cluster the tile embeddings and re-run with --niches.")

    p = tc.out_path(a.out)
    cells.to_parquet(p, index=False)
    print(f"  wrote {p}  {cells.shape}")


if __name__ == "__main__":
    main()
