# Assumptions in the TERRA-like archetype pipeline

**Update rule: overwritten, always current.** One row per assumption the code makes about the
data that is *not* provable from the data alone. Decisions live in
[DECISIONS.md](DECISIONS.md) — a decision is settled, an assumption is load-bearing and could
still be wrong.

Every entry says how to check it and what breaks if it is false. An assumption with no check
written down is the one that quietly dies.

| status | meaning |
|---|---|
| **VERIFIED** | measured, or read off the code that produced the data |
| **PARTIAL** | consistent with what we have measured, but not directly tested |
| **UNVERIFIED** | asserted by the code and never tested. Read these first |

---

## A1 — Tile geometry: a cell belongs to the 256-px tile containing it · **VERIFIED**

`cell_tile_join.py` assigns `tile_x = (x // 256) * 256` from `obsm/spatial`.

**Why it holds.** `tls_common.snap_tiles` computes the bank's own tile corners as
`(int(x0) // size) * size` with `size = tc.fov = 256`, and `Bank.__init__` keys its rows on
`(section_id, x_start, y_start)`. `Bank.fetch` is called with coordinates derived from
`tc.read_spatial(...)[0]`, i.e. the same `obsm/spatial` frame, and finds rows. So the grid
origin, the step and the coordinate frame all match — this is read off the code that built
the bank, not assumed.

**Residual check, once the niche table exists:** the fraction of `(section, tile_x, tile_y)`
triples from the join that are present in the bank. Anything much below 100% means the frames
have drifted for some tissue.

**If false:** every cell is in the wrong niche and nothing downstream means anything.

## A2 — `mpp = 0.5` for all tissues · **PARTIAL**

`detect_tls_section.mpp = 0.5`, so a 256-px tile is called 128 µm.

**Consequence is smaller than it looks.** The tile grid is computed in *pixels*, so `mpp` does
not affect which tile a cell lands in. It affects only µm-denominated statements: the
"128 µm tile" in every caption, and `--min-area-um2` in the detector.

**Check:** each Xenium run's own pixel size, from the run metadata rather than from our code.

**If false for some tissue:** the tile is a different physical size there, so tile-level
density is not comparable across tissues — which matters because our density block is exactly
that.

## A3 — Section matching by case fold · **VERIFIED for CTCL**

CTCL's donated `sample_id` writes `S7` where the bank writes `s7`. `match_sections` folds case,
but only when no two donated names collide when lowercased (0 collisions for CTCL).

**Why it holds.** It recovered 31 sections, and those sections then matched cells on `cell_id`
— a wrong section mapping would have produced few or no cell-id matches.

**If false:** cells joined to the wrong slide. The per-section "N of M cells labelled (%)" line
is the detector for this.

## A4 — Section matching by trimming a trailing `-sNN` · **TESTED 2026-09-04: right 4 times, WRONG twice**

Lung's annotation says `TB16-0266_LUL_I`; the bank says `TB16-0266_LUL_I_s4`. `match_sections`
trims a trailing `[-_]s\d+` — **but only when no two of our names trim to the same base**.

**This is a guess about which physical section they annotated.** D35 established that `-sNN` is
a real serial-section number: `CV1-KID-0-FT-1` has 62,947 cells against `CV1-KID-0-FT-1-s5`'s
87,470. So for ccRCC, where 8 name groups collide, trimming is disabled and the code says so.
For lung the bases are distinct, so the trim is applied — on the assumption that the annotation
covers the one section we hold from that block, under a shortened name.

**Result (job 160622).** Of 6 lung sections matched by trim, 4 landed at **100%** labelled
and 2 at **0%**:

| section | matched / total cells |
|---|---|
| `TB16-0266_LUL_I_s4` | 1,093,810 / 1,093,810 |
| `TB16-0266_RUL_M_s2` | 1,405,602 / 1,405,602 |
| `TB16-0507_LUL_E_S5` | 649,127 / 649,127 |
| `TB16-0507_RUL_I_S5` | 516,823 / 516,823 |
| `TB16_0266_RLL_Q-S6` | **170 / 695,769** |
| `TB16_0507_LLL_G-S7` | **220 / 959,219** |

So the trim matched a *name* but the wrong *section* twice, and picked up coincidental cell-id
collisions rather than nothing — the exact failure this entry predicted. Note the pattern: the
four that worked are `TB16-0266` (hyphen), the two that failed `TB16_0266` (underscore), so the
donated names and ours disagree on the separator as well as the suffix. Four skin sections
failed the same way, at "1 of 10,511 cells".

**Now guarded.** `--min-labelled-frac` (default 0.02) drops any section whose matched cells fall
below that fraction and lists it. Real sections sit near 100% and spurious ones three orders of
magnitude below, so the floor separates them cleanly. The trim is therefore safe to keep, but
**only because the guard is there** — remove it and this assumption silently injects wrong
cells.

**Still worth asking dp26:** does `sample_id` identify the block or the section? That decides
whether the 10 unmatched lung sections are recoverable. Written up in full, with the other
three tissues, in [MATCH_SLICE_QUESTION.md](MATCH_SLICE_QUESTION.md).

## A5 — `disease=MF` keeps everything we want from the CTCL object · **PARTIAL**

The object holds 3,789,030 cells against 2,926,601 in our 78 sections, so it is filtered before
use.

**Check:** `disease` was measured single-valued MF on 2026-09-03, so the filter should be a
no-op on rows and only the section join should reduce the count. Confirm the
`--filter disease=MF: N -> M` line in the log shows no drop.

**If false:** either we are keeping non-MF cells, or dropping MF cells that are labelled
something else.

## A6 — Donated labels are usable as cell *states* · **TESTED 2026-09-04: NO. They are noise.**

When no sub-clustering has run, `archetype_features.py` sets `state = source_label`. So a
feature is named e.g. `state|macrophage|Mac2`, and `Mac2` from CTCL is treated as the same
state as `Mac2` from skin.

**Why it is shaky.** Four annotators, four label sets. CTCL and skin share Lloyd Steele's
vocabulary so their states really are comparable; lung's `cellassign` classes and ccRCC's
`level_3_cell_type` are independent, so a lung state and a ccRCC state never coincide by name
and the two tissues will differ on every state feature *by construction*.

**Check:** run the pipeline once with `state = source_label` and once after pooled Leiden
sub-clustering (stage 2 proper) and compare. If archetypes separate by tissue in the first and
not the second, the label-as-state shortcut was doing it.

**Result (job 194577, CTCL alone, 125 aggregate-enriched niches).** The state block does not
merely add nothing — it actively degrades the partition:

| feature set | features | K | silhouette | PERMANOVA R² |
|---|---|---|---|---|
| state (labels-as-states) | 50 | 33 (top of the scanned range) | 0.255 | 0.717 |
| density | 17 | 21 | **0.399** | **0.805** |
| both | 67 | 30 | 0.254 | 0.700 |

`both` scores *below* `state`, and `state` picks a K at the boundary of a 3-40 scan, which is
what an unstable partition looks like. The state block is 50 features at 24.3% NaN, median
filled; 17 clean density features beat all of it.

**So the shortcut is dead, and this was tested on ONE tissue where the vocabulary is
internally consistent** — across four annotators it can only be worse. Pooled Leiden
sub-clustering (stage 2 proper) is now required, not optional, before any state feature is
used or any cross-tissue claim is made.

**One confound to keep in view:** density-only winning is partly circular. Niches were
clustered on tile embeddings that encode expression, and the density features are the most
direct summary of composition, so they are closer to the clustering objective than the state
features are. "Density wins" may therefore be partly "the state block is badly built" rather
than "abundance is the right biology". Re-running after stage 2 is what separates the two.

## A7 — Category assignments where one label could go two ways · **decided, not measured**

Recorded as D31 and D32. Listed here because each is a judgement that a reviewer could dispute:

| label | assigned to | basis |
|---|---|---|
| `Classical monocyte`, `Monocyte` | macrophage (state) | absent from ccRCC, so cannot be a category |
| `LC` (Langerhans) | DC (state) | present only in the two skin tissues |
| `NKT cell` | T (state) | 787 cells, lung only |
| `Fibromyocyte` | SMC (state) | smooth-muscle-derived; lineage over function |
| `Pericyte2_VSMC` | pericyte (state) | VSMC-leaning end of the pericyte continuum |
| `Lymphatic endothelial cell`, `LE`, `Lymphatic vasculature` | **lymphatic** (own category) | recurs in 4 of 4 core tissues |

**Check:** `*_labelmap.tsv` beside every feature matrix records what fed what, so any of these
can be revisited without re-deriving the mapping.

## A8 — Skin's B compartment is real · **UNVERIFIED, and it undermines a control**

Skin's annotation gives **80 B cells in 910,640**; CTCL, the same tissue type under the same
reference vocabulary, gives **116,241**. Three orders of magnitude.

Skin is the negative control for the whole analysis, and that role rests on it having no B
compartment.

**Check:** join skin against Ciro's object (same vocabulary, `majority_reference`) and compare
the B call cell-for-cell with Steele's `lvl5_annotation_new13`.

**If false** — if skin's B cells are simply under-called — skin is not a valid negative
control, and the detector's clean 0-of-34 result in skin needs re-reading. Note the detector
result itself rests on *total lymphoid* fraction (2.6%, no tile reaching 50%), not on the B
count, so that number survives either way.

## A9 — The 128 µm tile is the right unit for a lymphoid aggregate · **UNVERIFIED**

TERRA tokenised a cell plus its spatial neighbours; we use a fixed 128 µm square, because that
is what SIGMMA embedded.

**Check:** aggregate diameters in the literature run 100–500 µm, so one tile is smaller than
one structure and an aggregate spans several tiles. Whether a niche should therefore be a
*group* of adjacent tiles rather than a single tile is an open design question — TERRA's
`>= 2,500 cells` floor implies their niches were much larger than one tile.

**If false:** niches are sub-structural, and archetypes describe parts of aggregates rather
than aggregates. Testable by comparing archetype assignments at micro / meso / macro scale.

## A10 — A niche is bigger than one aggregate, in TERRA too · **MEASURED 2026-09-04**

Raised by Shadi: why cluster tiles into niches at all, rather than using the detector's
aggregates as the unit?

**Measured.** Detector regions are the right size for an aggregate and far too small for a
composition fingerprint:

| tissue | regions | cells/region (median) | >= 2,500 cells |
|---|---|---|---|
| CTCL | 375 | 293 | 30 (8%) |
| renal_cell_carcinoma | 243 | 163 | 1 (0%) |
| skin | 133 | 226 | 1 (1%) |

A fingerprint needs ~10 cells in each of 13 categories. At 293 cells most categories are NaN.
TERRA's floor was >= 2,500 cells per niche, which 8% / 0% / 1% of regions meet, so region-as-unit
would leave 30 usable units in CTCL and 1 in ccRCC.

**The consequence for what we can claim.** 293 cells is ~6 tiles, ~300 um across — exactly the
100-500 um a TLS should be. So aggregate-sized is inherently below fingerprint size, which means
**TERRA's niches were not single structures either**: at >= 2,500 cells a niche is several times
one aggregate. An archetype therefore describes *a kind of tissue region*, not *a kind of
structure* — the environment an aggregate sits in. Do not write it up as "kinds of TLS".

**The design that follows: use both, each where it is valid.**

- niche -> archetype: the pooled, fingerprint-able unit. "What kinds of lymphoid environment
  recur."
- detector region: the contiguous physical structure. Size, shape, maturity, and **which
  archetype it sits in** — which turns the catalogue from tile-clusters into real structures and
  gives D33's detector-as-a-feature a concrete form: per archetype, how many detector regions
  fall inside it, i.e. which archetypes an H&E-only detector can see.

**Still open, and Carlo's call:** whether the headline unit should instead be a *connected
component* of same-niche tiles — contiguous, so one unit is one place, at the cost of falling
back under the cell floor. It changes what an archetype is, so it is a scope decision rather
than a coding one.
