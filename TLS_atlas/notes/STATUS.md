# Status — updated 2026-09-08

## Where I am

The cross-organ result rests on **four cell fractions** (B, T, plasma, NK_ILC), not seven —
three of the old seven were algebraic duplicates. Every measure improved: silhouette 0.706,
PERMANOVA R² 0.811, cross-organ 4 of 6, held-out cosine 0.888. **Archetype 6 is the result**:
9 niches, 6 donors, lung/ccRCC/CTCL, median 11.8% B, leading both yardsticks, and carrying a
canonical follicle programme (MS4A1, CXCR5, CD19, TNFRSF13B/C, CR2, CXCL13, PAX5, SPIB) in all
three organs. Reports: `results/reports/2026-09-06_X10v2_report.html`.

**Monday's meeting with Carlo (2026-09-07) redirects the figure** — see
`notes/meetings/2026-09-07-carlo.md`. Two structural changes: **CTCL comes out of the
clustering** (its T cells are the malignancy, so it confounds rather than controls), and
**inflammatory skin becomes the negative control** (should form its own cluster). The second
half of the figure is to be a **tile UMAP in SIGMMA space**, cosine kNN, coloured by archetype
— his test that the method learned spatial domains. He also wants adrenocortical, glioblastoma,
liver and paediatric ovary added, which the ~250-gene panels may not support.

Two caveats have not moved, and one of them now bears directly on Carlo's plan: **the embedding
is organ-private** (0.998 same-organ neighbours), so the SIGMMA-space UMAP will probably split
by organ rather than by archetype; and **no K survives donor resampling** (effective n = 6.2),
which removing CTCL will make worse.

## Next step

Check whether the existing skin dataset already *is* the inflammatory-skin negative control
Carlo asked for (commit `c88e553`: atopic dermatitis and psoriasis, 80 real B cells). If it is,
re-run the archetype clustering with CTCL excluded and K re-selected.

## Open questions

- Does the SIGMMA-space UMAP separate by archetype or by organ? Carlo's premise vs the 0.998
  organ-privacy number. This is the test, and it may come back negative.
- Is K = 6 right? It wins by 0.007 over K = 7, and the dataset mix is about to change anyway.
- Archetype 1 is still 37 niches from a single donor. Drop it, or report it as a flag?
- Can the ~250-gene panels (adrenocortical, GBM, liver, paediatric ovary) carry B-vs-T
  separation at all? If not, Carlo's request 3 cannot be met as asked.
- Which encoder scale resolves an aggregate — macro was the default, never measured.
- Should the headline unit be a connected component of same-niche tiles rather than a niche?

## Blocked on

- **Tell Carlo the organ-privacy number** before he builds the second figure half on it. Not a
  blocker on him — a blocker I am creating by not having said it.
- **Lung's cells will not join the pooled per-cell table** — `TB16-0266_RML_O-S6` gives 9,800
  tiles and 0 labelled cells. Lung is 51% of the tile pool. Undiagnosed, ours to fix.
- **dp26** — does lung's `sample_id` name the lobe or the section? Worth 4 → 14 sections.
- **cs59 / Danyial / Lloyd Steele** — coverage requests drafted in `docs/DATA_REQUESTS.md`,
  none sent.
- **Zichen** — liver's 66-row `leiden_L3` map.
