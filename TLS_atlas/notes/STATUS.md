# Status — updated 2026-09-04

## Where I am

Both blockers on the TERRA-like archetype analysis are cleared. `docs/CELLTYPE_MAP.tsv` maps
263 labels from eight vocabularies onto 13 cross-organ categories, with every label in the
four core tissues assigned. `cell_tile_join.py` — cells to 128 um tiles — is written. The
standard behind the mapping is recorded as D31–D35 under "The TERRA-like archetype analysis"
in `docs/DECISIONS.md`.

The core subset is **lung + ccRCC + CTCL, with skin as the control**. CTCL joined the core on
2026-09-03: 116,241 B cells, and because MF is a T-cell lymphoma it is simultaneously the
specificity control — the only tissue that can ask whether B cells are *organised* or merely
*present*.

Detector validation is done and reframed: of judgeable regions, **105 of 130 in kidney are
genuinely lymphocyte-rich against 0 of 34 in skin**. Recall over reference areas (~36 of 184)
is not a fair number, because those areas are size-unweighted.

**Nothing in the archetype pipeline has executed yet.**

## Next step

Run `cell_tile_join.sh` for CTCL. Then cluster tile embeddings for the niche table, re-join
with `--niches`, and dry-run features + clustering on CTCL alone.

## Open questions

- Skin's 80 B cells in 910,640 against CTCL's 116,241 — same tissue, same reference
  vocabulary. Either MF recruits B cells that inflamed skin lacks, or skin's B call is broken.
  Decides whether skin is a fair control.
- Are CTCL's B cells organised into follicles, or scattered? The question the subset was
  chosen to answer.
- Does `both` beat `state` on silhouette? If not, the density block is not earned.
- Path A (cross-organ) or Path B (lung vs kidney)? And whose figure is the archetype heatmap
  (meeting decision H)?

## Blocked on

- **Nothing, for the CTCL-only dry run.** The cell tables exist.
- **cs59 / Danyial** — coverage requests drafted in `docs/DATA_REQUESTS.md`, not sent. Would
  take CTCL 58→78 and ccRCC 33→44 sections. Not on the critical path.
- **Zichen** — 66-row `leiden_L3` map for liver. Would make it a fourth tissue with a real
  disease axis (AIH / PBC / PSC).
- **cs59** — what the CTCL cohort actually is: stage, treatment. Analysable now, not writable
  in methods.
- **Cross-tissue integration** — not needed for the CTCL-only dry run; required before any
  two-tissue clustering (D-C, and the 0.755-null result).
