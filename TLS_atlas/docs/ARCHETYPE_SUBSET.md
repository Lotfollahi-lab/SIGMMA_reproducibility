# The archetype subset — three tissues plus a control

> Revised 2026-09-03 15:40 after CTCL was measured. The earlier version of this file said
> two B compartments and put liver in the core; both were wrong.

Chosen 2026-09-02 for the TERRA-Fig.6-style cross-organ archetype analysis. The constraint
that decides everything: **a lymphoid aggregate requires a B compartment** (D30), and only
two of our annotated tissues are known to have one.

## Core

| tissue | conditions | B / plasma | annotation | role |
|---|---|---|---|---|
| **lung** | PA cohort (1) | 1,548,252 / 2,310,087 | 38 cellassign classes (dp26) | primary. The only tissue with a large B compartment, and the only one where every section carries detected regions (0 of 16 `zero_regions`) |
| **renal_cell_carcinoma** | ccRCC × NAXIVA / DIAMOND / ACED (3) | 24,542 / 27,419 | 24 manual levels (Danyial/Carlo) + 14 T states + 8 TAM states | reference. By-eye TLS confirmation, MintFlow characterisation, and a treatment axis inside one organ |
| **CTCL (mycosis fungoides)** | MF, stage unknown | **116,241 / 45,422** | `majority_reference`, 58 levels (Lloyd Steele skin vocabulary) | **cohort AND specificity control.** 32.45% lymphoid, the densest in the corpus, and the only annotation that joins cell-to-cell |
| **liver** | AIH / PBC / PSC (+RAIH / RPSC) | **B unresolved** | `L1_annot` only: Immune 462,046 vs Low quality 1,347,679, no B/T split | **pending, not in the core.** Needs Zichen's 66-row `leiden_L3` mapping |
| **skin** | atopic dermatitis + psoriasis (2) | 80 / 851 | 92 manual levels (Steele) | **negative control**. 80 B cells in 910,640 is a statement about the tissue, not the annotation — it looked across 92 labels and found none |

**The core is lung + ccRCC + CTCL, with skin as the control.** Three tissues with a measured
B compartment, across three organs — lung, kidney, skin — and skin appears twice in opposite
states: malignant (MF) and inflamed (AD/psoriasis). That within-organ contrast is a better
design than adding a fourth unrelated organ would have been.

CTCL earns its place on a specific argument, not on cell count. MF is a **T-cell lymphoma**, so
its lesions are lymphoid-dense but the infiltrate is malignant T cells. It is therefore the only
tissue that can separate the two things this analysis is built to tell apart: **are B cells
organised into follicles, or merely present?** If archetypes group MF niches with real
follicle-containing niches, the fingerprint is measuring density rather than organisation — and
that is precisely what the density block and the maturity axis exist to test. No other tissue
poses that question.

## Why not the others

- **CTCL** — now in the core, see above. The 2026-08-21 objection (a T-cell lymphoma is
  trivially lymphocyte-rich) was right about the risk and wrong about the conclusion: being
  lymphocyte-dense without organised follicles is exactly what makes it the discriminating
  test rather than a weak one.
- **glioblastoma** — labels are glioma cell states (`AC-progenitor-like`, `OPC-like`,
  `Hypoxic`, `NPC-neuronal-like`) with `Myeloid` and `Endothelial` the only non-tumour
  classes. 0.27% lymphoid, 0 B. Cannot contribute state features; usable only as a second
  control.
- **adrenocortical_carcinoma** — a single undifferentiated `Lymphoid` class. B cells are
  *unresolved*, not absent (D30 correction), so it cannot enter the state feature space at
  all.
- **pancreas** — fetal, so a negative control by construction (meeting decision F), and
  access is restricted.
- **hest_\***, **pediatric_ovary**, **whole_embryo** — no annotation, no owner.

## Four constraints on CTCL, all of them recorded, none of them blocking

1. **Panel split.** Only **60 of 78** sections carry >= 4,000 genes; the rest are ~253 genes and
   drop out of cell-level work entirely. Those 60 are still the largest single tissue in the
   usable corpus.
2. **Join on the PAIR `(sample_id, cell_id)`.** `cell_id` alone repeats 1,856 times across
   sections. This is the only annotation we hold that joins cell to cell rather than by section.
3. **Filter on `disease` first.** The object holds 3,789,030 cells against 2,926,601 in our 78
   sections, so it covers cells we do not have. Quoting any count before filtering repeats the
   over-100% error in DATA_SUMMARY.
4. **The cohort is undescribed.** Stage, treatment and cohort are still unknown — asked cs59,
   no reply. Usable for analysis, not yet writable in a methods section.

## The skin-versus-CTCL contradiction, settled 2026-09-06

**80 B cells in skin's 910,640, against 116,241 in CTCL**, same tissue type and same reference
vocabulary. The question was whether MF genuinely recruits B cells that other skin lacks, or
whether skin's B call is broken. **It is the first: both numbers are right, and they are not
the same disease.**

Skin's own `disease_overall` reads **atopic dermatitis 679,879 and psoriasis 230,761**, and
nothing else. Both are T-cell-mediated inflammatory diseases, Th2 and Th17 respectively, and
neither forms B-cell-rich tertiary lymphoid structures. The cohort is a treatment study
(Dupilumab 649,816, Methotrexate 30,063) sampled lesional, non-lesional and never-lesional.
CTCL is a **lymphoma**. Sharing an organ is the only thing these two cohorts share.

Verified directly in the object rather than inferred: `Annotation` (92 levels, 910,640 cells,
0 unassigned) gives `Bcell` 80 and `Plasma cell` 851, against `T` 35,067 in a slide that is
mostly keratinocyte (KC1 106,421, KC3 100,823). Skin is 3.9% T where CTCL is 28.1%.

**Consequence: D30's exclusion of skin stands, and skin is a fair negative control** — better
than fair, because it is inflamed lymphocyte-rich tissue *without* B follicles, which is
precisely the confound a lymphoid-density detector would fall for. It is not a healthy control
and should never be described as one.

The detector result is unaffected either way: skin's 0-of-34 rests on total lymphoid fraction
(2.6%, no tile anywhere reaching 50% lymphoid of any type), not on the B count.

**Caveat worth carrying:** the object holds 140+ obs columns including dozens of annotation
variants (`final_annotation` 1-10, `lvl5_annotation_new` 2-13, `combined_annotation` 1-9). The
80 is from `Annotation`. Two neighbouring columns disagree - `Annotation_tomap` has no `Bcell`
level at all and puts 230,761 cells in a literal `new` category. Any figure leaning on skin must
name which column it used.

## Liver



Closed 2026-09-02: liver's `L2_annot` and `L3_annot` hold a single 'Low quality' category over
all 1,809,727 cells — the labels were never written to the file, and the matching single-colour
`uns['L3_annot_colors']` is the proof nothing was lost on save. `L1_annot` has content but is
coarse: Immune vs Low quality, no B/T split. And `liver_scores_to_labels.py` is **superseded**:
Zichen was explicit that the score columns were rough `score_genes` guides, not calibrated
scores, so that fallback is closed off by the person who made it.

What survives is `leiden_L3` with 66 clusters and `leiden_sub` with 41. **A 66-row
cluster-to-label map from Zichen recovers the whole annotation**, and it is the
highest-value outstanding request in the project. Nothing on the compute side unblocks it.

Until it arrives, run the analysis on lung + ccRCC + skin and say plainly that the
cross-organ claim rests on two B compartments.

## CellTypist as a second annotation layer — unresolved

Requested alongside the manual labels. Current state: the `*_labels.csv` files are unusable
(49 models under repeated column names, cell ids in a foreign namespace — `1002_batch68_8593`
against our `hmanicld-1`), so a per-cell join is impossible, not merely empty.

The annotated shards' obs *do* carry `tissue`, `celltypist_label` and `celltypist_agreement`
(`celltypist_by_tissue.py`), which gives per-tissue label distributions but not a second label
on our cells.

Whether a per-cell CellTypist layer is possible turns on one question: **does the annotated
shard obs carry a cell id or section id that joins to our sections?** That check is already
running — job **830524**, the anndata probe of `shard_00004_annotated.h5ad`, testing `cell` /
`source_id` / `donor_id` / `dataset_batch`. Read `logs/probe.830524.out` before anything else;
it costs nothing and it decides this. If it joins,
CellTypist becomes the annotation-confidence arm (agreement vs the manual label per category)
and `annotation_confidence.py` gets a sixth line of evidence. If it does not, CellTypist stays
a vocabulary cross-reference and the analysis runs on manual labels alone.

## Two design decisions settled 2026-09-03

**Gate niches on composition, never on the detector.** `--min-lymphoid 30` and
`--min-niche-cells 2500`, the lymphoid analogue of TERRA's macrophage floors. Gating on the
detector would delete the skin control (0 lymphoid-rich regions there), drop ~148 of 184
lymphoid areas in ccRCC, and — because its misses are concentrated in sections with many small
patches — preferentially remove the *immature* end of the maturity axis, biasing that axis
toward the answer we are trying to test.

**Carry the detector score as a feature instead.** One column per niche: called or not, and its
score. That turns the recall problem into a finding — *which archetypes can an H&E-only
detector see?* — and joins the archetype catalogue to the H&E-only classifier of meeting
decision E rather than leaving them as two separate results.
