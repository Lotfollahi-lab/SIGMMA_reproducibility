"""Which of our sections does a donated annotation actually cover, and what is unaccounted for?

`cell_tile_join.py` reports the match rate. This says WHY, in a form that can be pasted into
a message to the person who sent the annotation -- which is usually the only way to settle it,
because a name that looks like a suffix variant may be a different physical section.

Three lists per tissue, and the third is the one that matters:

  OURS, no counterpart      sections we hold that the annotation never mentions
  THEIRS, unused            annotation sections that match nothing of ours
  suffix groups             OUR OWN names that differ only by a trailing -sNN, with which
                            member (if any) the annotation matched

The third list is the question to ask. If `CV1-KID-0-FT-1` and `CV1-KID-0-FT-1-s5` are the
same physical section under two names, the annotation covers both and we are dropping one for
nothing. If they are different sections, the annotation covers one and the other has no labels
-- and trimming the suffix to force a match would join one annotation to two sections and
double-count it.

Nothing here guesses. Measured on ccRCC 2026-09-04: trimming scores 32 against 33 exact, i.e.
worse, and collides 8 groups. So no trim rule was added (D35).

  python section_join_audit.py \
      --annot renal_cell_carcinoma=/nfs/team361/cl35/Mintflow/adata_st.h5ad:batch_renamed \
      --annot CTCL=/lustre/.../mf_xe_v2_20260825_3d675be33d.h5ad:sample_id \
      --out results/section_join_audit.md
"""
import argparse
import re
from pathlib import Path

import pandas as pd

import tls_common as tc
from plot_section import h5_obs

SUFFIX = re.compile(r"-s\d+$", re.I)


def audit(tissue, path, col, corpus, say):
    ours = sorted(corpus[corpus.tissue == tissue].sample_name.unique())
    if not ours:
        say(f"**{tissue}: not in the corpus.**\n")
        return
    vals = h5_obs(path, col)
    if vals is None:
        say(f"**{tissue}: `{path}` has no obs column `{col}`.**\n")
        return
    theirs = sorted(pd.Series(vals).astype(str).unique())

    lo = {t.lower(): t for t in theirs}
    matched = [o for o in ours if o.lower() in lo]
    ours_only = [o for o in ours if o.lower() not in lo]
    theirs_only = sorted(set(theirs) - {lo[o.lower()] for o in matched})

    say(f"## {tissue}\n")
    say(f"`{col}` in `{Path(path).name}`\n")
    say(f"| | count |\n|---|---|")
    say(f"| our sections | {len(ours)} |")
    say(f"| annotation sections | {len(theirs)} |")
    say(f"| matched, case-insensitive | **{len(matched)}** |")
    say(f"| ours with no counterpart | {len(ours_only)} |")
    say(f"| theirs unused | {len(theirs_only)} |\n")

    if ours_only:
        say(f"**Ours, no counterpart ({len(ours_only)}):**\n")
        say("```\n" + "\n".join(ours_only) + "\n```\n")
    if theirs_only:
        say(f"**Theirs, unused ({len(theirs_only)}):**\n")
        say("```\n" + "\n".join(theirs_only) + "\n```\n")

    groups = {}
    for o in ours:
        groups.setdefault(SUFFIX.sub("", o).lower(), []).append(o)
    amb = {k: v for k, v in groups.items() if len(v) > 1}
    if amb:
        say(f"**The question to ask: our names differing only by a trailing `-sNN` "
            f"({len(amb)} groups).** For each, are these the same physical section under two "
            f"names, or different sections?\n")
        say("| our names | which the annotation has |\n|---|---|")
        for _, v in sorted(amb.items()):
            hit = [x for x in v if x.lower() in lo]
            say(f"| {', '.join(f'`{x}`' for x in v)} | "
                f"{', '.join(f'`{x}`' for x in hit) if hit else '— none —'} |")
        say("")

    trimmed = [o for o in ours if SUFFIX.sub("", o).lower() in lo]
    say(f"**Would trimming help?** exact {len(set(ours) & set(theirs))}, "
        f"case-insensitive {len(matched)}, suffix-trimmed {len(trimmed)}. "
        + ("Trimming is no better and collides, so it is not applied.\n"
           if len(trimmed) <= len(matched) else
           "Trimming would gain sections -- check the collisions above before using it.\n"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annot", action="append", required=True,
                    help="tissue=path:section_col")
    ap.add_argument("--out", default="results/section_join_audit.md")
    a = ap.parse_args()

    corpus = tc.load_corpus()
    lines = ["# Which sections does each donated annotation cover?\n"]
    say = lines.append
    for spec in a.annot:
        tissue, rest = spec.split("=", 1)
        path, col = rest.rsplit(":", 1)
        print(f"  {tissue}: reading {col}")
        audit(tissue, path, col, corpus, say)
        say("---\n")

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n")
    print(f"  wrote {out}")


if __name__ == "__main__":
    main()
