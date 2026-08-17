---
marp: true
theme: default
paginate: true
header: 'How lymphoid regions are detected — `detect_tls_section.py`'
---

<!-- _header: '' -->
<!-- _paginate: false -->

# How lymphoid-rich regions are detected

`detect_tls_section.py` — seven steps, expression only

**No H&E is used.** HookNet's H&E TLS head did not transfer to Sanger post-stain
H&E (validated 2026-07), so detection runs entirely on Xenium counts.

Input: one section's `spatial_h5` (cell positions + expression)
Output: `detections/{section}.parquet`, one row per detected region

Shadi Shafighi · SIGMMA cross-organ lymphoid aggregation · 2026-08

---

## The pipeline in one picture

```
  cells + expression
        │
   [1]  ├─ score each cell for lymphoid markers        → one number per cell
        │
   [2]  ├─ bin onto a 16 µm grid, average per bin      → a low-res image
        │
   [3]  ├─ mask-aware Gaussian blur (σ = 1 bin)        → smoothed image
        │
   [4]  ├─ KMeans(k=5) on the per-bin score            → five score bands
        │
   [5]  ├─ keep only the highest band                  → binary mask
        │
   [6]  ├─ 8-connectivity connected components         → discrete blobs
        │
   [7]  └─ drop blobs < 10,000 µm²                     → final regions
                                                          ↓
                                    tls_id, bbox, centroid, area, n_cells, score
```

Steps **1** and **4** are both *relative to this section*. That is the crux — see the last slide.

---

## Step 1 — Score every cell

```python
sc.tl.score_genes(a, genes, score_name="s")
```

- Gene list loaded from the atlas repo's `markers.tsv`, column `lymphoid`
  (`--signature` can switch to `tls`)
- Only genes present on this section's panel are used

**What `score_genes` actually computes:** mean expression of the marker set
**minus** the mean of a reference set of genes matched for expression level.

The subtraction matters — without it, cells that are simply brighter overall
(more RNA, better segmentation) would score high regardless of identity.

**Output:** one number per cell. Higher = more lymphocyte-like.

> ⚠ The score is normalised *against other cells in the same section*.
> It is already a relative measure before anything else happens.

---

## Step 2 — Bin onto a grid

```python
gx = (xy[:, 0] // grid_px)      # grid_px = 32 px = 16 µm
gy = (xy[:, 1] // grid_px)
img = sum_of_scores / count_per_bin
```

- Section is divided into **16 µm square bins** (0.5 µm per pixel)
- Each bin holds the **mean score of the cells inside it**
- Bins with no cells are masked out, not set to zero

**Why:** a single high-scoring cell is noise. A bin full of them is signal.
This converts scattered points into a continuous image of local lymphoid density.

**Trade-off:** bigger bins → smoother, fewer and larger blobs.
Smaller bins → more detail, more fragmentation.

---

## Step 3 — Blur, respecting the mask

```python
num = gaussian_filter(img * mask, smooth)   # smooth = 1.0 bin
den = gaussian_filter(mask, smooth)
img = num / den
```

Blur the **scores** and the **mask** separately, then divide.

**Why not a plain blur?** Empty bins would be treated as score-zero and would
drag down real signal at tissue edges, shrinking every aggregate that touches
a boundary. Dividing by the blurred mask normalises for how much real tissue
contributed to each smoothed value.

**Effect:** σ = 1 bin ≈ 16 µm of smoothing — enough to bridge gaps between
adjacent lymphocytes, small enough not to merge separate structures.

---

## Step 4 — KMeans into five score bands

```python
km = KMeans(n_clusters=5, random_state=0).fit(img[mask].reshape(-1, 1))
```

**This is 1-dimensional clustering.** It is *not* finding spatial clusters —
it is choosing a threshold adaptively.

Instead of a fixed rule (`score > 0.5`), it asks:

> "Split this section's score range into five bands. Which bins land in the top one?"

**Why it was done this way:** score scales differ between sections, panels and
tissues, so no single absolute cutoff works everywhere.

> ⚠ **The consequence:** every section has a top band, so every section
> yields candidate regions — whether or not anything lymphoid is there.

---

## Step 5 — Keep the highest band

```python
order = np.argsort(km.cluster_centers_.ravel())   # low → high
top   = set(order[-n_top:])                       # n_top = 1
lymph[mask] = np.isin(km.labels_, list(top))
```

Sort the five cluster centres, keep the **highest one only**.

Result: a binary mask — each bin is lymphoid or not.

**`n_top` is a real dial.** With `n_top=2` you keep the top two of five bands,
which typically expands the detected area several-fold and merges nearby
structures into single large regions.

Currently fixed at **1**, with no sweep run to justify it.

---

## Step 6 — Join touching bins into blobs

```python
lab, n = ndimage.label(lymph, structure=np.ones((3, 3), int))
```

`np.ones((3,3))` means **8-connectivity**: bins touching edge-to-edge *or*
diagonally become the same object.

```
   4-connectivity          8-connectivity
      □ ■ □                   □ ■ □
      ■ ● ■                   ■ ● ■        ← diagonals also connect
      □ ■ □                   □ ■ □
```

**Effect:** 8-connectivity merges more readily. Two aggregates that touch at a
single diagonal corner are reported as one region.

**Output:** each connected component gets an integer id; every cell inherits the
id of its bin (`cell_comp`), which is how per-region cell counts are computed.

---

## Step 7 — Drop the small ones

```python
min_cells = round(min_area_um2 / (grid_px * mpp) ** 2)
#         = round(10000 / 256) = 39 bins  ≈ 100 × 100 µm
```

Components smaller than **39 bins (~10,000 µm²)** are discarded.

Each survivor becomes one row:

| field | meaning |
|---|---|
| `tls_id` | `{section}:{component}` |
| `x0,y0,x1,y1` | bounding box in H&E pixels |
| `cx, cy` | centroid of member cells |
| `area_px` | bounding-box area |
| `n_cells` | cells assigned to the component |
| `tls_score` | mean lymphoid score of those cells |

**This is the only absolute criterion in the whole pipeline.**

---

<!-- _header: 'Decision 1 — the gene signature' -->

## The two signatures that ship with the pipeline

**`lymphoid` — 17 genes (THE DEFAULT, used for all 3,432 detections)**
CD19 · CD1D · CD22 · CD3D · CD3E · CD4 · CD52 · CD74 · CD79A · CD79B · CD8A · CD8B ·
IL7R · ITGAE · MS4A1 · PTGDS · TRBC2

**`tls` — 22 genes = the 17 above, plus five**
**CR2** · **CXCL13** · **CXCR5** · **FCER2** · **PDCD1**

| Gene | Alias | Marks |
|---|---|---|
| CR2 | CD21 | follicular dendritic cells — **primary follicle-like** (Fridman) |
| FCER2 | CD23 | FDCs — **mature / secondary follicle-like** (Fridman) |
| CXCL13 | — | B-zone organiser chemokine |
| CXCR5 | — | its receptor: B cells and Tfh |
| PDCD1 | PD-1 | Tfh / exhausted T |

> The five extra genes are the **entire organisation axis**.
> `lymphoid` has no chemokines and no FDC markers — it only asks *"are lymphocytes here?"*
> `detect_tls_array.sh` passes no `--signature`, so **the identity-only list was used throughout.**

---

<!-- _header: 'Decision 1 — the gene signature' -->

## Two problems with the current list

### 1. Contaminating genes — ~1/4 of `lymphoid` is not lymphocyte-specific

| Gene | Also expressed by | Risk |
|---|---|---|
| **CD74** | macrophages, DCs, inflamed endothelium, many tumours | large non-lymphoid contribution |
| **PTGDS** | fibroblasts, meninges, **brain** | likely inflates **glioblastoma** (96 detections in an immune-cold tumour) |
| **CD52** | broad leukocyte, incl. myeloid | generic immune signal |
| **CD1D** | myeloid, some epithelium | generic |

### 2. T cells dominate the score

5 B genes vs 7 T genes looks balanced — but T cells vastly outnumber B cells in tissue,
so a **pure T infiltrate scores nearly as high as an organised follicle**.
Exactly what is seen in skin (80 B cells) and CTCL.

### Against MintFlow's validated module
CXCL13 · CCR7 · **LTA** · CXCR5 · CD8A · CD4 · **CCL19** · CD79A · MS4A1 · CD3E
→ 7 of 10 are in `tls`; missing **CCL19, CCR7, LTA** — the T-zone organisers and lymphotoxin.
All three are on the Xenium 5K panel.

---

<!-- _header: 'Decision 1 — the gene signature' -->

## Proposal: two scores, not one

This maps directly onto the aggregate-vs-TLS distinction.

| Score | Genes | Asks |
|---|---|---|
| **Composition** | CD19, CD22, CD79A, CD79B, MS4A1 · CD3D, CD3E, CD4, CD8A, CD8B, TRBC2 <br>*(CD74, PTGDS, CD52, CD1D removed)* | is this a lymphocyte clump? |
| **Organisation** | CXCL13, CXCR5, CCL19, CCR7, LTA, CR2, FCER2, PDCD1 | is it organised? |

Then the graded call becomes:

```
  lymphoid aggregate  =  high composition
  TLS                 =  high composition  AND  high organisation
  mature TLS          =  + CR2 / FCER2 / BCL6 / AICDA
```

**Cheap to test:** no new data needed, and MintFlow's TLS+ ccRCC sections
give a positive set while skin (80 B cells in 910,640) gives a negative one.

---

<!-- _header: 'Decisions I need to make' -->

## The knobs — every one of these changes the result

| # | Decision | Currently | If changed |
|---|---|---|---|
| 1 | **Which gene signature** | `lymphoid` (17 genes, identity only) | `tls` (22) adds CR2, FCER2, CXCL13, CXCR5, PDCD1 — the whole organisation axis — and was **never used**. Also drop CD74/PTGDS/CD52/CD1D, add CCL19/CCR7/LTA. See the three signature slides |
| 2 | **Grid size** | 32 px (16 µm) | Larger → smoother, fewer/bigger regions. Smaller → fragmentation |
| 3 | **Smoothing σ** | 1.0 bin (~16 µm) | Over-smooth merges neighbouring aggregates; under-smooth splits one into many |
| 4 | **Clustering method** | KMeans, 1-D | Alternatives: fixed absolute cutoff · Otsu · GMM · quantile · or 2-D spatial clustering on cells (DBSCAN/Leiden) rather than on a grid |
| 5 | **k** | 5 | Arbitrary. k=3 vs k=10 moves the effective threshold with no biological meaning |
| 6 | **How many top bands** | `n_top=1` | 2 expands area several-fold and merges structures |
| 7 | **Connectivity** | 8 | 4-connectivity splits diagonal touches into separate regions |
| 8 | **Minimum area** | 10,000 µm² | What *is* the minimum size of a lymphoid aggregate? A small perivascular cluster is real biology but is dropped here |
| 9 | **One component = one region** | assumed | A confluent lymphoid sheet becomes one huge "aggregate"; a fragmented one becomes several |

---

<!-- _header: 'Decisions I need to make' -->

## The decision underneath all nine

**Steps 1 and 4 are both relative to the section.** `score_genes` normalises
against other cells in the same section; KMeans splits *whatever range exists*
and keeps the top fifth.

So the method answers **"where is this section most lymphoid?"** — never
**"does this section contain a lymphoid aggregate?"**

**Evidence it matters:** `whole_embryo` returned 14 regions across 10 sections.
An embryo cannot contain tertiary lymphoid structures. Detection rates span
58/section (lung) to 1.4/section (embryo) — a range that may be biology,
section size, cell density, or blob fragmentation. Currently indistinguishable.

### How to settle it, rather than guessing

1. **Sweep, don't pick.** Vary parameters 2–8 and report which regions are
   *stable* across settings. Unstable regions are parameter artefacts.
2. **Get ground truth.** MintFlow characterised TLS+ ccRCC sections; use those
   as the positive set and skin (80 B cells in 910,640) as the negative.
3. **Then choose absolute or relative** — and state which, because cross-organ
   counts are only comparable under an absolute criterion.

> Recorded as **D4** in `docs/DECISIONS.md`. Not yet decided.

---

<!-- _header: 'Decisions I need to make' -->

## What would fix it — three options

| | Option | Fixes | Does not fix |
|---|---|---|---|
| **A** | **Fit KMeans globally**, across all sections | **embryo** — its bins all fall in low bands, so it returns zero regions | `score_genes` is **still per-section**, so the pooled numbers are not on a common scale. New risk: sections differ in detection efficiency and fixation (D9), so "top band globally" can mean "best-preserved sections"; and the cluster centres get fit to whichever tissue contributes the most bins (lung) |
| **B** | **Absolute score cutoff**, calibrated on known-positive (MintFlow TLS+ ccRCC) and known-negative (skin, embryo) sections | the scope problem — one threshold for the whole corpus | still depends on score scaling, so still exposed to batch and efficiency differences |
| **C** | **Absolute composition rule** — a region must contain ≥ N B cells **and** ≥ N T cells, or ≥ X% lymphoid cells | **both of the above** — it is *scale-free*, depending on no score normalisation at all | ← **recommended.** Source: the expert cell annotations. This is WP4 |

### The design you would actually build: detect-then-verify

Keep the relative detector as a cheap, **high-recall candidate generator**. Apply the absolute
composition rule as the **filter**. The detector never needs rewriting — which means Q1 can
proceed on the existing 3,432 regions while WP4 is being built.

> Cross-organ counts are only comparable after re-calling — keep density comparisons out of
> every figure until then.
