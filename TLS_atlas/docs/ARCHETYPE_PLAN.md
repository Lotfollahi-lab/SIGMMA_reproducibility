# The archetype plan, step by step against TERRA

For my own reference. Left column is exactly what TERRA did in their Fig. 6 (Birk et al.,
bioRxiv 2026, doi 10.64898/2026.07.29.741565); right column is what we do and why it differs.
Their parameters are recorded so ours are a choice rather than a guess.

The one-line version: **TERRA grouped 298 macrophage-rich neighbourhoods from 9 organs into 16
recurring "archetypes" by the mix of cell STATES each cell type adopts there. We do the same
for lymphoid aggregates, but keep density, which their normalisation deletes.**

---

## Stage 0 — the representation

| TERRA | Us |
|---|---|
| Tokenize each cell together with its spatial neighbours as one sequence of gene tokens; a JEPA objective predicts masked tokens in latent space. Aggregating all tokens over the neighbourhood gives a **neighbourhood embedding** per cell. | SIGMMA's 128 µm **tile** embedding: 512 image + 512 expression, concatenated (D2). No fused representation exists and none needs building. |
| Expression only. | Joint H&E + expression. **This is ours to exploit** — it is why an H&E-only classifier is reachable for us and not for them. |
| 112M cells / 636 sections / 20 tissues for pretraining; the Fig. 6 analysis used a 28M-cell, 276-section, 9-organ subset. | 450 sections, 14 tissues; the analysis subset is lung + ccRCC (+ liver if the mapping arrives), with skin and GBM as controls. |

Consequence: our unit of composition is a **tile**, not a cell-centred neighbourhood. Simpler,
and it means "niche" and "spatial domain" are the same object for us.

---

## Stage 1 — niches, by clustering the neighbourhood space

**What they did.** Not macrophage-only, which I had wrong at first: they clustered
*everything*, then filtered.

1. Importance-weighted **sketch** — up to 500,000 cells per tissue, sampled with probability
   proportional to squared distance from the tissue mean (random projection onto 100 Gaussian
   directions). This preserves rare neighbourhoods that uniform sampling loses.
2. kNN graph on the sketch (k = 15, Gaussian kernel, per-cell adaptive bandwidth = median
   neighbour distance), symmetrized, **Leiden** across resolutions 0.3–30.
3. Labels projected to all non-sketch cells by kNN majority vote (k = 15).
4. **Resolution chosen by "sibling divergence"** — for each parent niche that splits into ≥2
   children, the mean cosine distance between sibling centroids. It rises then plateaus;
   they took the onset of the plateau, resolution = 20. Beyond it, extra resolution
   fragments niches without adding compositional structure.
5. **Filter:** a niche is macrophage-enriched if ≥30 macrophages **and** ≥2,500 cells.
   345 qualified → 298 after removing developing pancreas.

**What we do.** Same machinery, one substitution: track **lymphocytes** (B + T + plasma), not
macrophages, in the sibling-divergence curve and in the filter. Our floor is ≥30 lymphoid
cells and ≥2,500 cells per niche — `archetype_features.py --min-lymphoid --min-niche-cells`.

Watch for: our tiles are already a coarse quantisation, so the resolution sweep may plateau
earlier than theirs. Report the curve, don't inherit their 20.

---

## Stage 2 — cell states, pooled across organs

**What they did.** Group cell types into super-categories (T, B, plasma, mast, DC, neutrophil,
macrophage, microglia, Kupffer, fibroblast, pericyte, SMC, endothelial; tumour and epithelial
kept separate). For each super-category, pool its cells **across all tissues** and Leiden on
the cell embedding, k = 15, resolution 0.3 by default, 0.25 for rare populations (plasma,
mast, B, DC, neutrophil), 0.4 for tumour/epithelial. Resident-macrophage categories were
force-included so they were not lost to a variance threshold.

**What we do.** Same, with B and T given the rare-population resolution and validated against
known biology before anything downstream — GC B, memory B, Tfh, Treg must be recognisable or
the states are noise. The `[[docs/CELLTYPE_MAP.tsv]]` table is what makes "pool across organs"
possible at all: eight donated vocabularies → one category set.

Our extra problem, which they did not have: their corpus was annotated once, consistently.
Ours arrived from eight people. Hence the `resolution` column — `fine` contributes a state,
`coarse` contributes only a count, `unresolved` must not be split.

---

## Stage 3 — the composition feature (the heart of it)

**What they did.** For every qualifying niche and every category present with ≥10 cells:

> the fraction of **that category's** cells in the niche that are in each of its states

Denominator is the category's own count in that niche, so features sum to 1 per category.
Concatenate across categories → a **niche × (cell type, cell state)** matrix. Restricted to
the 11 categories that recur across all organs, so archetypes cannot be driven by organ-
specific cell types.

**Why the normalisation.** Organs differ enormously in how many T cells or fibroblasts they
contain. Raw abundance would make archetypes cluster by organ. Normalising asks "what flavour
does each cell type take on here?", which is comparable across organs.

**Where we deviate, and it is the methodological contribution.** That normalisation
**throws density away**. For macrophages, fine. For lymphoid aggregates it is wrong:
aggregation *is* density. Two niches whose T and B cells sit in identical states are identical
under their features whether lymphocytes are 3% or 40% of the tile.

So the feature vector is two blocks:

- **state block** — theirs, unchanged.
- **density block** — ours: per-category fractions, total lymphoid fraction,
  `log1p(B) − log1p(T)` as the follicle-versus-T-zone axis, plasma share of lymphoid.

And one rule they had no need for: **a category below the cell floor is NaN, never 0.** Under
within-cell-type normalisation, a zero from a missing label is indistinguishable from a zero
from an absent cell type. That is exactly how "adrenocortical has 0 B cells" happened when the
truth was "adrenocortical never looked".

---

## Stage 4 — archetypes

**What they did.** L2-normalise each niche vector (so Euclidean distance = cosine similarity
of composition, i.e. compare profile shape not magnitude) → **Ward-linkage** hierarchical
clustering → scan **K = 3–20**, take the best **cosine silhouette** with no singleton cluster
→ K = 18 → drop two archetypes that were >90% developing pancreas → **16**. Each niche also
labelled **tissue-private (≥70% of cells from one organ)** or cross-tissue; 6 of 16 were
cross-tissue.

**What we do.** Identical, in `archetype_cluster.py`. Run three times — state-only,
density-only, both — and print the comparison. If `both` does not beat `state`, the deviation
is not earned and gets dropped. I would rather that be a printed table than an argument.

---

## Stage 5 — showing the partition is real

**What they did.**

- **PERMANOVA** on Bray–Curtis dissimilarity between niches, partitioned by archetype label,
  9,999 permutations, fixed seed → **R² = 0.762, p < 1×10⁻⁴**. Archetype identity explains 76%
  of inter-niche compositional variance.
- **Per-feature enrichment** — one-sided Mann–Whitney U of each (cell type, state) feature in
  each archetype versus all others, Benjamini–Hochberg within archetype, q < 0.05. Each
  archetype was characterised by **5–37** significantly enriched features.
- Representative sections coloured by archetype, to show they appear as coherent spatial
  domains in unrelated organs (their Fig. 6e).

**What we do.** Both tests are implemented. Plus one they could not run and we must: **stratify
by section and by patient** (meeting decision B, Carlo) — an archetype that exists in one
section is a section, not an archetype.

---

## Stage 6 — what makes it a paper rather than a clustering

TERRA took two of their sixteen further, and this is the part worth copying structurally:

- **Archetype 1, skin.** Its *abundance* did not change across healthy / psoriasis / eczema
  (Kruskal–Wallis p = 0.11) but its *molecular content* did — a CCL14-high macrophage subset
  took it over with disease activity (Jonckheere trend p = 0.016). Claim: **disease reprograms
  a niche without changing its architecture.**
- **Archetype 4, ccRCC.** Macrophages and fibroblasts jointly express a matrix-remodelling
  programme at the fibrotic tumour interface; the top-40 gene programme scored in TCGA-KIRC
  bulk stratifies survival (Cox HR 1.48, log-rank p = 3.2×10⁻²). Claim: **a niche programme
  found in spatial data is prognostic.**

Our two equivalents, and neither is available to them:

1. **A maturity axis.** Their archetype 2 is one undifferentiated bucket with five markers and
   no follow-up. Ours is graded in situ with LAMP3, CR2, FCER2, BCL6, AICDA (all on the Xenium
   5K panel, D4) against Fridman's scheme. *Ordered* archetypes are a different claim from a
   named one.
2. **External validation, H&E-only.** Map the independently TLS-annotated Science-cohort H&E
   into the embedding and score agreement against a null (meeting decision E). If it holds,
   the deliverable is an H&E-only TLS classifier — the thing Mo called the difference between
   robust and suggestive.

---

## What has to be true for any of this to run

| # | Blocker | State |
|---|---|---|
| 1 | A B compartment in ≥3 tissues | 2 confirmed. Liver needs Zichen's 66-row `leiden_L3` map |
| 2 | The lung vocabulary (38 `cellassign_pred_max` classes) mapped | not captured; ~20-min run |
| 3 | 8 `REVIEW` rows in `CELLTYPE_MAP.tsv` resolved | mine to decide |
| 4 | A per-cell table with a `niche` column | **does not exist** — the tile-to-cell join is unwritten. This is the real remaining code |
| 5 | Cross-tissue batch integration | deferred by meeting decision C, required here. BBKNN or per-section mean-centring |

Blocker 4 is the schedule. Blocker 1 is the paper's size.
