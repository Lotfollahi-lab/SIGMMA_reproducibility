# Status — updated 2026-09-04

## Where I am

The archetype pipeline runs end to end on CTCL and the result survives the fair test.
**Density archetypes reproduce across held-out patients — 94% matched at cosine >= 0.6,
median 0.82, stable K — while the state block does not (44%, 0.58).** No archetype comes from
a single donor; 18 of 21 span >= 3 donors. Figures are in TERRA's Fig. 6 layout at
`results/figures/archetypes_CTCL_r20.png`.

That makes the density departure from TERRA earned twice over, by silhouette and by
reproducibility, and it retires the labels-as-states shortcut (A6) by two independent routes.

**Corpus:** CTCL 58 sections / 2.52M cells · ccRCC 33 / 1.63M · lung 4 / 3.67M · skin 18 /
287k. Section-name gaps are coverage, not naming — see `docs/MATCH_SLICE_QUESTION.md`.

**The patch caller does not beat the old detector.** At the same standard (`--ref-frac 0.5`):
new caller 1.00/0.11 or 0.26/0.30 precision/recall, old detector 0.81/0.196. It trades.

## Next step

One archetype taken to external data: pseudobulk a gene programme per archetype and score it in
Lloyd Steele's skin scRNA reference — same tissue as CTCL, different modality. That is TERRA's
archetype-1 move and the thing that turns a partition into a finding.

## Open questions

- Does the state block deserve stage 2 (pooled Leiden sub-clustering), or should it be
  presented as the ablation showing TERRA's feature set does not transfer to aggregates? Two
  tests against it now.
- Is K = 21 too fine for 125 niches? Split-half chose ~13.
- Does the patch caller stay in scope, and is the untested middle (veto ~0.4, or leaning on the
  marker rather than the veto) worth exploring? Mo's design, so his call.
- Should the headline unit be a connected component of same-niche tiles rather than a niche
  (A10)? Changes what an archetype is, so Carlo's call.

## Blocked on

- **dp26** — does lung's `sample_id` name the lobe or the section? Worth 4 -> 14 sections.
  Highest-value message, drafted in `docs/DATA_REQUESTS.md`.
- **cs59 / Danyial / Lloyd Steele** — coverage requests, all drafted, none sent.
- **Zichen** — liver's 66-row `leiden_L3` map.
