# Status — updated 2026-09-06

## Where I am

The cross-organ result now rests on **four cell fractions** (B, T, plasma, NK_ILC) rather
than seven. Three of the old seven were exact algebraic functions of the other four, giving
the block an effective rank of 3.08 and silently triple-weighting plasma. Dropping them
improved every measure: silhouette 0.590 → 0.706, PERMANOVA R² 0.650 → 0.811, cross-organ
2 of 4 → **4 of 6**, held-out cosine 0.837 → 0.888, held-out recovery 91.6%.

**Archetype 6 is the result.** 9 niches, 6 donors, lung 22% / ccRCC 44% / CTCL 33%, median
niche 11.8% B. It holds 25% of lung's B cells on 1.1% of its tiles and 87% of CTCL's on
8.8%. It leads both independent yardsticks (detector overlap 0.269, B-cell reference areas
0.357) and carries a **canonical follicle gene programme in all three organs** — MS4A1,
CXCR5, CD19, TNFRSF13B/C, CR2, CXCL13, PAX5, SPIB. Archetype 2 independently returns the
plasma-cell set, which is the check that composition labels mean what they say.

Two caveats that have not moved. **The embedding is organ-private** — 0.998 same-organ
neighbours, median top-organ fraction 1.000 over 743k tiles — so this is a claim about
composition, not about SIGMMA. And **no K survives donor resampling**: prediction strength
never reaches 0.80, because one donor supplies 38% of the niches and the effective n is 6.2.

Reports: `results/reports/2026-09-06_X10v2_report.html` (current) and
`..._X10_report.html` (the 7-feature route and the K investigation).

## Next step

Take archetype 6 to external data — pseudobulk its programme and score it in an independent
scRNA-seq reference. That is TERRA's archetype-1 move and the step that turns a partition
into a finding. Lloyd Steele's skin reference is the nearest match to CTCL.

## Open questions

- Is K = 6 right? It wins by 0.007 over K = 7 and prediction strength peaks at K = 4. The
  catalogue is one defensible cut, not a discovered number.
- Archetype 1 is still 37 niches from a single donor. Drop it, or report it as a flag?
- Which encoder scale resolves an aggregate — macro was the default, never measured.
- Should the headline unit be a connected component of same-niche tiles rather than a niche
  (A10)? Changes what an archetype is, so Carlo's call.

## Blocked on

- **Lung's cells will not join the pooled per-cell table** — `TB16-0266_RML_O-S6` gives
  9,800 tiles and 0 labelled cells. Lung is 51% of the tile pool. Undiagnosed, ours to fix.
- **dp26** — does lung's `sample_id` name the lobe or the section? Worth 4 → 14 sections.
- **cs59 / Danyial / Lloyd Steele** — coverage requests, drafted in `docs/DATA_REQUESTS.md`,
  none sent.
- **Zichen** — liver's 66-row `leiden_L3` map.
