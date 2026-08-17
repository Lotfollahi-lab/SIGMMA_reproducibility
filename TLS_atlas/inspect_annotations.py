"""First-look at a donated annotation object, without loading it into memory.

Answers, per file: which obs columns exist, which look like cell-type labels and what
their vocabulary is, how deep the B/T subsets go, whether counts were already filtered,
which sections it covers, and what genes are on the panel (feeds D7).

Opens h5ad in backed mode, so X stays on disk and a 5M-cell object costs almost nothing.

  python inspect_annotations.py PATH [PATH ...] --out inspect_report.md
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

label_hint = re.compile(
    r"(annot|celltype|cell_type|cluster|leiden|louvain|lvl|level|state|subset|lineage|type)",
    re.I)
count_hint = re.compile(r"(count|total|n_gene|n_feature|transcript|umi|nucleus|cell_area)", re.I)
section_hint = re.compile(r"(section|sample|slide|donor|patient|region|fov|library|batch)", re.I)

bt_hint = re.compile(r"\b(b[ -_]?cell|t[ -_]?cell|cd4|cd8|treg|tfh|plasma|germinal|gc|naive|"
                     r"memory|lymphocyte|lymphoid|nk)\b", re.I)


def levels(s):
    """(n_levels, categories or None) without materialising a string array."""
    if isinstance(s.dtype, pd.CategoricalDtype):
        cats = [str(x) for x in s.cat.categories]
        return len(cats), cats
    return int(s.nunique(dropna=True)), None


def describe(path, max_levels, out, fh):
    import anndata as ad

    def say(s=""):
        print(s, flush=True)
        out.append(s)
        fh.write(s + "\n")
        fh.flush()          # survive an OOM kill: everything so far is on disk

    say(f"\n---\n\n## `{path}`\n")
    p = Path(path)
    if not p.exists():
        alt = p.with_suffix(".h5ad")
        hint = f" (does `{alt.name}` exist? the given suffix may be a typo)" if p.suffix != ".h5ad" else ""
        say(f"**MISSING — not readable at this path.**{hint}\n")
        return
    gb = p.stat().st_size / 1e9
    say(f"size on disk: {gb:.2f} GB\n")
    if gb > 20:
        say(f"> Large object - if this job is killed, rerun this path alone with more memory.\n")

    try:
        a = ad.read_h5ad(path, backed="r")
    except Exception as e:
        say(f"**Could not open backed ({e}); skipping.** Try loading without backed mode.\n")
        return

    say(f"`{a.n_obs:,} cells x {a.n_vars:,} genes`\n")
    say(f"obs columns ({len(a.obs.columns)}): `{'`, `'.join(map(str, a.obs.columns))}`\n")
    if a.n_vars:
        say(f"first genes: `{'`, `'.join(map(str, a.var_names[:12]))}` …\n")

    # --- candidate label columns
    cands = [c for c in a.obs.columns if label_hint.search(str(c))]
    say(f"### Candidate label columns: {len(cands)}\n")
    for c in cands:
        col = a.obs[c]
        n, cats = levels(col)
        vc = col.value_counts(dropna=False)          # categorical-safe, no string array
        probe = cats if cats is not None else [str(x) for x in vc.index[:2000]]
        flag = "  **<- resolves B/T**" if bt_hint.search(" ".join(probe)) else ""
        say(f"**`{c}`** - {n} levels{flag}")
        if n <= max_levels:
            say("```")
            say(vc.to_string())
            say("```")
        else:
            top = ", ".join(str(x) for x in vc.index[:10])
            say(f"  (too many levels to list; top 10: {top})")
        say("")

    # --- was it filtered?
    cnts = [c for c in a.obs.columns if count_hint.search(str(c))
            and pd.api.types.is_numeric_dtype(a.obs[c])]
    if cnts:
        say("### Count / QC columns — a hard floor means they already filtered\n")
        d = a.obs[cnts].describe(percentiles=[.01, .05, .5, .95]).T
        say("```"); say(d.to_string()); say("```")
        say("")
        for c in cnts:
            v = a.obs[c].to_numpy()
            v = v[np.isfinite(v)]
            if v.size and v.min() > 0 and re.search(r"count|transcript|umi", str(c), re.I):
                say(f"- `{c}` minimum is **{v.min():g}** — consistent with a filter at that value.")
        say("")
    else:
        say("### No count/QC columns found — ask what filtering was applied.\n")

    # --- coverage
    secs = [c for c in a.obs.columns if section_hint.search(str(c))]
    if secs:
        say("### Section / donor columns\n")
        for c in secs:
            n, cats = levels(a.obs[c])
            head = cats[:5] if cats is not None else [str(x) for x in a.obs[c].head(5)]
            say(f"- `{c}` - {n} unique - e.g. {', '.join(head)}")
        say("")

    # --- provenance left in uns
    try:
        u = list(a.uns.keys())
        if u:
            say(f"`uns` keys (may record segmentation/processing): `{'`, `'.join(map(str, u))}`\n")
    except Exception:
        pass

    a.file.close()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("paths", nargs="+")
    p.add_argument("--max-levels", type=int, default=120,
                   help="list the full vocabulary for columns with at most this many levels")
    p.add_argument("--out", default="inspect_report.md")
    args = p.parse_args()

    out = []
    with open(args.out, "w") as fh:
        fh.write("# Annotation object inspection\n")
        for path in args.paths:
            try:
                describe(path, args.max_levels, out, fh)
            except Exception as e:
                msg = f"\n**{path}: failed - {e}**\n"
                fh.write(msg); fh.flush()
                print(msg)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
