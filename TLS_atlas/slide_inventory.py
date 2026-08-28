"""What slides do we actually have? One table, one PDF.

Answers, per Xenium section and per cohort: which disease, which patient, how many cells,
how many genes on the panel, whether an H&E and detections exist, and how many of its cells
carry an expert cell-type label.

Everything is read from metadata only -- obs/var shapes and single obs columns -- so a
1.8M-cell object costs a few hundred MB, not tens of GB. Safe to run in minutes.

Annotation counts need the donated objects, passed the same way as tls_cells_pca.py:
  --annot tissue=path:section_col:label_col:cell_id_col        (repeatable)
A tissue with no --annot is reported as "not annotated", which is a fact about our access,
not about the data.

  python slide_inventory.py \
      --annot renal_cell_carcinoma=/nfs/team361/cl35/Mintflow/adata_st.h5ad:batch_renamed:level_3_cell_type:cell_id \
      --out results/slide_inventory
"""
import argparse
import hashlib
import textwrap
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

import tls_common as tc
from q1_separability import corpus_cell_ids, h5_obs

INK, RULE, HEAD, BAND = "#241B2E", "#A26769", "#F2EEF1", "#FAF8F9"


def shape_of(spatial_h5):
    """(n_cells, n_genes, panel_id) without touching X.

    panel_id is a short hash of the sorted gene list, so sections that share an identical
    panel share an id. Two sections can both have 4,949 genes and still be different
    panels; the size alone does not tell you whether they are comparable.
    """
    try:
        with h5py.File(spatial_h5, "r") as h:
            k = h["obs"].attrs.get("_index", "_index")
            k = k.decode() if isinstance(k, bytes) else k
            genes = [g.decode() if isinstance(g, bytes) else str(g)
                     for g in h["var/gene_name"][:]]
            pid = hashlib.md5("\n".join(sorted(genes)).encode()).hexdigest()[:8]
            return int(h["obs"][k].shape[0]), len(genes), pid
    except Exception:
        return None, None, None


def labelled_in_file(path, label_col):
    """How many cells in one h5ad carry a non-null label. Reads that column only."""
    v = h5_obs(path, label_col)
    if v is None:
        return None
    return int(pd.notna(pd.Series(v)).sum() -
               pd.Series(v).isin(["", "nan", "NaN", "None"]).sum())


def match_sections(theirs, ours):
    """Map their section names onto ours, reporting which rule did it.

    Four ways a donated file names a section differently from our bank, all seen in this
    project:
      exact          identical
      run-suffix     ours + "__<date>__<time>"        (adrenocortical)
      theirs-prefix  theirs is the sample, ours the section beneath it  (lung)
      ours-prefix    the reverse
    Ambiguity is refused, not guessed: if one of their names could map to two of ours, it
    maps to neither, and the count is reported as unmatched.
    """
    ours = list(ours)
    exact = {o: o for o in ours if o in theirs}
    mapping, rule = dict(exact), {o: "exact" for o in exact}

    def claim(t, o, how):
        if o in mapping:
            return
        mapping[o] = t
        rule[o] = how

    for t in theirs:
        if t in exact:
            continue
        base = t.split("__")[0]
        hits = [o for o in ours if o == base]
        if len(hits) == 1:
            claim(t, hits[0], "run-suffix")
            continue
        hits = [o for o in ours if o.startswith(t + "_") or o.startswith(t + "-")]
        if len(hits) == 1:
            claim(t, hits[0], "theirs-prefix")
        elif len(hits) > 1:
            continue                      # ambiguous: one sample, several sections
        else:
            hits = [o for o in ours if t.startswith(o + "_") or t.startswith(o + "-")]
            if len(hits) == 1:
                claim(t, hits[0], "ours-prefix")
    return mapping, rule


def parse_annot(spec):
    tissue, rest = spec.split("=", 1)
    parts = rest.split(":")
    if len(parts) != 4:
        raise SystemExit(f"--annot needs path:section_col:label_col:cell_id_col, got {rest!r}")
    return tissue, dict(zip(["path", "section_col", "label_col", "cell_id_col"], parts))


def bg_page(pdf, chunk, title):
    """Background as text blocks. A matplotlib table cannot grow a cell to fit wrapped
    text, so multi-line context ran over its neighbours; this lays it out by hand."""
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(0.06, 0.955, title, fontsize=13, weight="bold", color=INK)
    fig.text(0.06, 0.925, "Hand-written context, not derived from the data. "
             "'TLS possible?' is the prior: a detector firing where the answer is no is a "
             "specificity failure, not a finding.",
             fontsize=7.4, color="#6E6478", style="italic")
    y = 0.875
    for _, r in chunk.iterrows():
        fig.text(0.06, y, str(r["tissue"]), fontsize=11.5, weight="bold", color=RULE)
        fig.text(0.30, y, str(r.get("disease_1line", "")), fontsize=8.6, color=INK,
                 va="baseline", wrap=True)
        y -= 0.030
        for lab, key in (("cohorts", "cohorts"), ("context", "context"),
                         ("TLS possible?", "tls_expectation"),
                         ("annotation", "annotation"), ("reference", "reference")):
            val = str(r.get(key, "-")).replace("\n", " ").strip()
            if not val or val == "-":
                continue
            wrapped = textwrap.wrap(val, 96) or ["-"]
            fig.text(0.075, y, lab, fontsize=7.2, color="#6E6478", weight="bold")
            for j, line in enumerate(wrapped):
                fig.text(0.20, y - j * 0.0185, line, fontsize=7.6, color=INK)
            y -= 0.0185 * len(wrapped) + 0.006
        y -= 0.022
        fig.add_artist(plt.Line2D([0.06, 0.94], [y + 0.010, y + 0.010],
                                  color="#E0D8DE", lw=0.8))
        y -= 0.012
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def page(pdf, df, title, note="", col_w=None, fontsize=6.6):
    fig, ax = plt.subplots(figsize=(11.69, 8.27))       # A4 landscape
    ax.axis("off")
    ax.text(0, 1.045, title, transform=ax.transAxes, fontsize=13, weight="bold", color=INK)
    if note:
        ax.text(0, 1.005, note, transform=ax.transAxes, fontsize=7.4, color="#6E6478",
                style="italic")
    t = ax.table(cellText=df.astype(str).values, colLabels=df.columns,
                 loc="upper center", cellLoc="left",
                 colWidths=col_w or [1 / len(df.columns)] * len(df.columns))
    t.auto_set_font_size(False)
    t.set_fontsize(fontsize)
    t.scale(1, 1.28)
    for (r, c), cell in t.get_celld().items():
        cell.set_edgecolor("#E0D8DE")
        cell.set_linewidth(0.4)
        if r == 0:
            cell.set_facecolor(HEAD)
            cell.set_text_props(weight="bold", color=INK)
            cell.set_height(cell.get_height() * 1.25)
        elif r % 2 == 0:
            cell.set_facecolor(BAND)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--annot", action="append", default=[])
    p.add_argument("--rows-per-page", type=int, default=26)
    p.add_argument("--background", default="docs/cohort_background.tsv",
                   help="curated per-tissue context: cohorts, disease, whether "
                        "TLS are even possible there, annotation source, paper. "
                        "Hand-written, not derived; keep it next to the data it "
                        "describes.")
    p.add_argument("--out", default="results/slide_inventory")
    args = p.parse_args()

    annots = dict(parse_annot(a) for a in args.annot)
    corpus = tc.load_corpus()
    print(f"corpus_sections.csv: {len(corpus)} sections, "
          f"{corpus.tissue.nunique()} tissues")

    # corpus_sections.csv is CANCER-ONLY (184 rows, 8 tissues), but detections exist for
    # far more sections from an earlier, wider corpus. Reporting only the manifest hides
    # liver, lung, skin, pancreas, pediatric_ovary and whole_embryo entirely. So take the
    # union: manifest rows plus any section with a detections file, reading tissue and
    # disease straight out of the parquet for the ones the manifest never had.
    known = set(corpus["sample_name"])
    extra = []
    for f in tc.resolve_glob("detections", "*.parquet"):
        sec = f.stem
        if sec in known:
            continue
        try:
            d = pd.read_parquet(f)
        except Exception:
            continue
        extra.append({"sample_name": sec,
                      "tissue": d.tissue.iloc[0] if len(d) and "tissue" in d else "unknown",
                      "disease": d.disease.iloc[0] if len(d) and "disease" in d else None,
                      "patient_id": (d.patient_id.iloc[0]
                                     if len(d) and "patient_id" in d else None),
                      "spatial_h5": None, "he_zarr": None})
    if extra:
        print(f"{len(extra)} sections have detections but NO row in corpus_sections.csv "
              f"-- included, with cells/genes unavailable")
        corpus = pd.concat([corpus, pd.DataFrame(extra)], ignore_index=True)
    print(f"reporting {len(corpus)} sections, {corpus.tissue.nunique()} tissues")
    no_path = corpus.spatial_h5.isna().sum()
    if no_path:
        print(f"{no_path} sections have NO spatial_h5 path, so their cell and gene counts "
              f"cannot be read at all -- reported as '-', never as 0. Affected tissues: "
              f"{', '.join(sorted(corpus.loc[corpus.spatial_h5.isna(), 'tissue'].unique()))}")
    # Section names encode the tissue in their second token (AU14-OVR-0-FO-1-s14-i).
    # A detections parquet written without a tissue column can be attributed from that
    # rather than dumped into "unknown". Only unambiguous tokens; SKI is deliberately
    # absent because both skin and CTCL sections carry it.
    TOKEN = {"OVR": "pediatric_ovary", "KID": "renal_cell_carcinoma",
             "BRA": "glioblastoma", "LIV": "liver", "PNC": "pancreas", "LUN": "lung"}
    m = corpus.tissue == "unknown"
    if m.any():
        tok = corpus.loc[m, "sample_name"].str.split("-").str[1].str.upper()
        got = tok.map(TOKEN)
        n_fixed = int(got.notna().sum())
        if n_fixed:
            print(f"attributed {n_fixed} 'unknown' sections from their name token: "
                  f"{got.dropna().value_counts().to_dict()}")
            corpus.loc[m & got.notna().reindex(corpus.index, fill_value=False),
                       "tissue"] = got.dropna()
        left = tok[got.isna()]
        if len(left):
            print(f"{len(left)} still unattributed; tokens seen: "
                  f"{sorted(set(left))[:8]}")

    unk = (corpus.tissue == "unknown").sum()
    if unk:
        print(f"!! {unk} sections have tissue='unknown': their detections parquet carried no "
              f"tissue column. Example: "
              f"{list(corpus.loc[corpus.tissue == 'unknown', 'sample_name'][:3])}")

    # ---- per-section facts
    rows = []
    for r in corpus.itertuples():
        sp = getattr(r, "spatial_h5", None)
        n_cells, n_genes, pid = (shape_of(sp) if isinstance(sp, str)
                                 else (None, None, None))
        pq = tc.resolve("detections", f"{r.sample_name}.parquet")
        n_reg = None
        if pq.exists():
            try:
                d = pd.read_parquet(pq)
                # An empty detections parquet has NO columns at all, because
                # detect_tls_section.py builds it from an empty row list. That is a
                # RESULT - the detector found no region above the 10,000 um^2 floor -
                # not a broken or missing file.
                n_reg = 0 if len(d) == 0 else len(d)
            except Exception:
                n_reg = 0
        rows.append({
            "in_manifest": "y" if isinstance(sp, str) else "-",
            "section": r.sample_name,
            "tissue": r.tissue,
            "disease": getattr(r, "disease", None),
            "patient": getattr(r, "patient_id", None),
            "cells": n_cells,
            "genes": n_genes,
            "panel": pid,
            "H&E": "y" if isinstance(getattr(r, "he_zarr", None), str) else "-",
            "regions": n_reg,
        })
        print(f"  {r.sample_name:32s} {str(n_cells):>9s} cells  {str(n_genes):>6s} genes",
              flush=True)
    S = pd.DataFrame(rows)

    # ---- annotated cell counts, per section, for the tissues we have access to
    S["annot_cells"] = 0
    S["annot_matched"] = "-"
    S["annot_source"] = "not annotated"
    for tissue, cfg in annots.items():
        # Some groups ship ONE FILE PER SECTION rather than one combined object (GBM does).
        # Then the section name is the file stem and section_col is irrelevant.
        ap = Path(cfg["path"])
        if ap.is_dir():
            files = [f for f in sorted(ap.glob("*.h5ad"))
                     if "_with_visium_niches" not in f.name]
            print(f"  {tissue}: directory with {len(files)} h5ad "
                  f"(excluding _with_visium_niches)")
            hit = 0
            for f in files:
                n = labelled_in_file(f, cfg["label_col"])
                if n is None:
                    print(f"     !! {f.name}: no `{cfg['label_col']}` in obs")
                    continue
                m = S.section == f.stem
                if not m.any():
                    print(f"     !! {f.stem} has no matching section in our corpus")
                    continue
                S.loc[m, "annot_cells"] = n
                S.loc[m, "annot_source"] = ap.name + "/*.h5ad"
                S.loc[m, "annot_matched"] = "y"
                hit += 1
            print(f"  {tissue}: {int(S.loc[S.tissue == tissue, 'annot_cells'].sum()):,} "
                  f"annotated cells over {hit} of {(S.tissue == tissue).sum()} sections")
            continue

        # Some annotations ship as a CSV rather than an h5ad (ACC, lung). Stream it: the
        # lung one is 4.4 GB.
        if ap.suffix.lower() in (".csv", ".tsv"):
            import csv as _csv
            _csv.field_size_limit(1 << 24)
            delim = "\t" if ap.suffix.lower() == ".tsv" else ","
            per_sec, n_lab = {}, 0
            with open(ap, newline="") as fh:
                rdr = _csv.reader(fh, delimiter=delim)
                hdr = next(rdr)
                low = [c.strip().lower() for c in hdr]
                try:
                    si = low.index(cfg["section_col"].strip().lower())
                    li = low.index(cfg["label_col"].strip().lower())
                except ValueError:
                    print(f"  !! {tissue}: {cfg['section_col']!r} or {cfg['label_col']!r} "
                          f"not among {hdr[:8]} -- skipped")
                    continue
                for row in rdr:
                    if si >= len(row) or li >= len(row):
                        continue
                    if row[li].strip() and row[li].strip().lower() not in ("nan", "none"):
                        per_sec[row[si]] = per_sec.get(row[si], 0) + 1
                        n_lab += 1
            ours = list(S.loc[S.tissue == tissue, "section"])
            mapping, rule = match_sections(list(per_sec), ours)
            if mapping:
                by = {}
                for o, t in mapping.items():
                    by[rule[o]] = by.get(rule[o], 0) + 1
                print(f"     matched by: {by}")
            hit = 0
            for i, r in S[S.tissue == tissue].iterrows():
                S.at[i, "annot_source"] = ap.name
                n = per_sec.get(mapping.get(r.section, r.section), 0)
                S.at[i, "annot_cells"] = n
                hit += n > 0
            print(f"  {tissue}: {n_lab:,} labelled cells in the csv over "
                  f"{len(per_sec)} of its own sections; matched {hit} of "
                  f"{(S.tissue == tissue).sum()} of ours  [{ap.name}]")
            if hit == 0 and per_sec:
                print(f"     !! NO section name matched. Ours look like "
                      f"{list(S.loc[S.tissue == tissue, 'section'][:2])}, theirs like "
                      f"{list(per_sec)[:2]}")
            continue

        d_sec = h5_obs(cfg["path"], cfg["section_col"])
        d_lab = h5_obs(cfg["path"], cfg["label_col"])
        d_cid = h5_obs(cfg["path"], cfg["cell_id_col"])
        if d_sec is None or d_lab is None or d_cid is None:
            print(f"  !! {tissue}: one of {cfg['section_col']}/{cfg['label_col']}/"
                  f"{cfg['cell_id_col']} is not in that object's obs -- skipped")
            continue
        src = Path(cfg["path"]).name
        # Count from the DONATED object directly. The earlier version mapped cell ids onto
        # our own section file, which needs spatial_h5 -- and skin, liver and the rest are
        # not in corpus_sections.csv at all, so they scored 0 however good the annotation.
        lab_ok = pd.notna(pd.Series(d_lab))
        per_sec = pd.Series(d_sec)[lab_ok.values].value_counts()
        # Some ids are two sections scanned together, joined by "_"
        # (BK22-...-A2_BK22-...-B2). Their cells cannot be split between the two, so they
        # are reported separately rather than credited to either.
        merged = {k: v for k, v in per_sec.items() if "_" in str(k)}
        if merged:
            print(f"  {tissue}: {len(merged)} merged ids hold "
                  f"{sum(merged.values()):,} labelled cells and are NOT attributed to a "
                  f"section - e.g. {list(merged)[0]}")
            per_sec = per_sec[[k for k in per_sec.index if "_" not in str(k)]]
        ours = list(S.loc[S.tissue == tissue, "section"])
        mapping, rule = match_sections(list(per_sec.index), ours)
        hit = 0
        for i, r in S[S.tissue == tissue].iterrows():
            S.at[i, "annot_source"] = src
            n = int(per_sec.get(mapping.get(r.section, r.section), 0))
            S.at[i, "annot_cells"] = n
            hit += n > 0
            if n and isinstance(corpus.loc[corpus.sample_name == r.section, "spatial_h5"]
                                .iloc[0] if (corpus.sample_name == r.section).any()
                                else None, str):
                S.at[i, "annot_matched"] = "y"
        print(f"  {tissue}: {int(S.loc[S.tissue == tissue, 'annot_cells'].sum()):,} annotated "
              f"cells over {hit} of {(S.tissue == tissue).sum()} sections  [{src}]")
        if hit == 0:
            print(f"     !! NO section name matched. Our names look like "
                  f"{list(S.loc[S.tissue == tissue, 'section'][:2])}, theirs like "
                  f"{list(per_sec.index[:2])} -- wrong --annot section column?")

    S["pct_annot"] = np.where(S.cells.fillna(0) > 0,
                              (100 * S.annot_cells / S.cells.replace(0, np.nan)).round(1), 0)

    bgp = Path(args.background)
    bg_raw = pd.read_csv(bgp, sep="\t") if bgp.exists() else None

    # ---- cohort summary
    def joined(x):
        v = sorted({str(i) for i in x.dropna().unique()})
        return ", ".join(v) if len(v) <= 3 else f"{len(v)} values"

    C = (S.groupby("tissue", observed=True)
         .agg(slides=("section", "nunique"),
              patients=("patient", lambda x: x.dropna().nunique()),
              disease_label=("disease", joined),
              cells=("cells", "sum"),
              panel_min=("genes", "min"), panel_max=("genes", "max"),
              with_HE=("H&E", lambda x: int((x == "y").sum())),
              with_regions=("regions", lambda x: int((x.fillna(-1) > 0).sum())),
              zero_regions=("regions", lambda x: int((x == 0).sum())),
              annot_cells=("annot_cells", "sum"))
         .reset_index())
    if bg_raw is not None:
        C = C.merge(bg_raw[["tissue", "disease_1line"]], on="tissue", how="left")
        C["disease"] = C.disease_1line.fillna(C.disease_label)
    else:
        C["disease"] = C.disease_label
    C["pct_annot"] = (100 * C.annot_cells / C.cells.replace(0, np.nan)).round(1).fillna(0)
    C["cells"] = C.cells.map(lambda v: f"{int(v):,}" if pd.notna(v) and v > 0 else "-")
    for c in ("panel_min", "panel_max"):
        C[c] = C[c].map(lambda v: "-" if pd.isna(v) or v == 0 else str(int(v)))
    C["patients"] = C.patients.map(lambda v: "-" if not v else str(int(v)))
    C = C.drop(columns=[c for c in ("disease_label", "disease_1line") if c in C])
    C["annot_cells"] = C.annot_cells.map(lambda v: f"{int(v):,}" if v else "-")
    C["pct_annot"] = C.pct_annot.map(lambda v: f"{v:.1f}" if v else "-")
    C = C.sort_values("tissue")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    S.to_csv(out.with_name(out.name + "_sections.tsv"), sep="\t", index=False)
    C.to_csv(out.with_name(out.name + "_cohorts.tsv"), sep="\t", index=False)

    # ---- PDF
    D = S.copy()
    D["cells"] = D.cells.map(lambda v: f"{int(v):,}" if pd.notna(v) else "-")
    D["annot_cells"] = D.annot_cells.map(lambda v: f"{int(v):,}")
    D["regions"] = D.regions.map(lambda v: "-" if pd.isna(v) else str(int(v)))
    D["patient"] = D.patient.fillna("-")
    D["disease"] = D.disease.fillna("-")
    D["panel"] = D.panel.fillna("-")
    D = D[["section", "tissue", "disease", "patient", "cells", "genes", "panel", "H&E",
           "regions", "annot_cells", "pct_annot"]].sort_values(["tissue", "section"])

    # ---- curated background, wrapped so it stays readable in a table cell
    bg = None
    if bg_raw is not None:
        bg = bg_raw.copy()
        seen = set(S.tissue)
        bg["in_corpus"] = np.where(bg.tissue.isin(seen), "yes", "not in corpus")
        for c in ("cohorts", "context", "tls_expectation", "annotation", "reference"):
            bg[c] = bg[c].fillna("-")
        missing = sorted(seen - set(bg.tissue))
        if missing:
            print(f"!! no background written for: {', '.join(missing)}")
    else:
        print(f"!! {args.background} not found -- background page skipped")

    with PdfPages(out.with_suffix(".pdf")) as pdf:
        page(pdf, C[["tissue", "slides", "patients", "disease", "cells", "panel_min",
                     "panel_max", "with_regions", "zero_regions", "annot_cells",
                     "pct_annot"]],
             "Xenium cohorts — what we have",
             note=(f"{len(S)} sections, {int(S.cells.sum()):,} cells. "
                   "'annot_cells' counts cells carrying an expert cell-type label from an "
                   "object we have access to; 'not annotated' is a fact about access, not "
                   "about the data. Panel size matters: sections below ~4,000 genes cannot "
                   "join a shared-gene analysis."),
             col_w=[.13, .05, .06, .32, .08, .06, .06, .05, .06, .07, .06], fontsize=6.8)
        if bg is not None:
            for i in range(0, len(bg), 3):
                bg_page(pdf, bg.iloc[i:i + 3],
                        f"Cohort background {i + 1}-{min(i + 3, len(bg))} of {len(bg)}")

        P = (S.dropna(subset=["panel"])
             .groupby("panel", observed=True)
             .agg(genes=("genes", "max"), sections=("section", "nunique"),
                  tissues=("tissue", lambda x: ", ".join(sorted(set(x)))),
                  cells=("cells", "sum"))
             .reset_index().sort_values("sections", ascending=False))
        P["cells"] = P.cells.map(lambda v: f"{int(v):,}" if pd.notna(v) else "-")
        P["usable"] = np.where(P.genes >= 4000, "yes", "NO - too small")
        page(pdf, P[["panel", "genes", "sections", "cells", "usable", "tissues"]],
             "Gene panels in the corpus",
             note=("Sections sharing an identical gene list share a panel id. Size alone is "
                   "not enough: two sections can both have ~4,900 genes and still be "
                   "different panels, so only sections with the SAME id are directly "
                   "comparable gene by gene. 'usable' marks panels large enough to join a "
                   "shared-gene analysis."),
             col_w=[.10, .07, .09, .12, .12, .50], fontsize=7.2)

        n = args.rows_per_page
        for i in range(0, len(D), n):
            chunk = D.iloc[i:i + n]
            page(pdf, chunk,
                 f"Sections {i + 1}–{min(i + n, len(D))} of {len(D)}",
                 note="cells = all cells on the section · regions = detected by "
                      "detect_tls_section.py · annot_cells = cells with an expert label",
                 col_w=[.21, .12, .12, .08, .08, .05, .07, .04, .06, .08, .06])
    print(f"\nwrote {out.with_suffix('.pdf')}")
    print(f"wrote {out.name}_sections.tsv and {out.name}_cohorts.tsv")
    print("\n" + C.to_string(index=False))


if __name__ == "__main__":
    main()
