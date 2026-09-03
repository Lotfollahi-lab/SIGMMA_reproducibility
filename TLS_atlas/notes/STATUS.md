# Status — updated 2026-09-03

## Where I am

The detector is now validated against expert annotation in both directions, and the result
inverts the working assumption. In ccRCC it is **precise and blind**: 11 of 28 sections have
every called region genuinely lymphoid-rich, but it recovers only 36 of 184 expert lymphoid
areas (19.6%), and just 6 of 57 in the richest section. In skin — zero expert lymphoid areas
anywhere, as expected from 80 B cells in 910,640 — it still returned 1–8 regions in 25
sections, all false positives, 0 of 25 above null. One cause behind both: `--n-top 1` keeps a
single relative top-cluster per section regardless of what is there (D4).

Corpus reality is unchanged: **two tissues with a measured B compartment**, lung and ccRCC.
Liver is recoverable only via Zichen's 66-row `leiden_L3` map.

## Next step

Sweep `--n-top` and the 10,000 um^2 area floor against the same expert areas. Recall is the
fixable number, and re-detection is needed — mind the `--idx` renumbering trap.

## Open questions

- Does `--n-top` alone fix recall, or is the KMeans-top-cluster design the wrong shape?
- Does a minimum B-cell count per region kill skin's false positives without costing ccRCC
  recall? Untested — the two goals may trade off.
- Whether the archetype heatmap is my figure or Adam and Carlo's (meeting decision H).
- Path A (cross-organ, 3 tissues) or Path B (lung vs kidney, done properly).

## Blocked on

- **Zichen** — 66-row `leiden_L3` cluster-to-label map for liver. Highest-value request open.
- **Lung vocabulary** — 38 `cellassign_pred_max` classes not yet in `CELLTYPE_MAP.tsv`;
  `archetype_features.py` refuses to run until they are. Mine to do, ~20 min.
- **CellTypist per-cell join** — job 830524 probe of `shard_00004_annotated.h5ad` still unread.
