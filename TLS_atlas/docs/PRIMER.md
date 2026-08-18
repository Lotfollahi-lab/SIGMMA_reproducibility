# Primer — what the data is, what the code does, and why we ask what we ask

Plain-language companion to [PROJECT_PLAN.md](PROJECT_PLAN.md). Written for reading before
emailing anyone.

---

## Part 1 — The objects, in plain words

### A section

One slice of tissue on a glass slide. Everything in this project is organised per section.
In the code a section is a string like `sample_name` in `corpus_sections.csv`.

Each section has been measured **twice**, in the same coordinate frame:

- **H&E image** — the classic pink-and-purple stained microscopy picture. Shows tissue
  structure, not genes.
- **Xenium spatial transcriptomics** — for every individual cell: its `(x, y)` position and
  how many copies of each panel gene it expresses.

Because both are in the same pixel coordinates (0.5 µm per pixel), a point in the image and
a cell in the transcriptomics refer to the same physical spot. That alignment is the whole
reason SIGMMA can combine them.

### The files that hold that

| File | What it is | Analogy |
|---|---|---|
| `sanger_MANIFEST.csv` | Master table: one row per section, with the paths to its image and its expression data | The library catalogue |
| H&E zarr | The image, as a huge chunked array (C, H, W), 0.5 µm/px | A giant TIFF you can read one tile of without loading the whole thing |
| spatial h5 | Per section: `obsm/spatial` = each cell's x,y · `var/gene_name` = the panel genes · `X` = cells × genes expression | A spreadsheet of cells × genes, plus a map of where each cell sits |
| `bank/{tissue}.h5` | The SIGMMA output — see below | The fingerprint database |
| `*.parquet` | A table file. Same idea as CSV, faster and typed | A CSV that remembers its column types |
| `*.h5ad` (AnnData) | Standard single-cell container: `X` (the matrix) + `obs` (one row of metadata per row of X) + `var` (per column) + `obsm` (extra matrices) | A spreadsheet with attached notes about every row and column |

**`obs` is the important one for this project.** It is a table with one row per cell (or
per tile) and as many columns as anyone cared to add: `cell_type`, `patient_id`,
`leiden`, `n_counts`… When we say "the annotation", we mean *one column of `obs`*.

### The embedding bank — the concept the project rests on

SIGMMA was run over every section. It chops the section into **256-pixel tiles**
(256 × 0.5 µm = **128 µm squares** — roughly a small cluster of cells) and, for each tile,
produces an **embedding**: a list of 512 numbers summarising what that tile is like.

Think of it as a *fingerprint of a small patch of tissue*. Two patches with similar
fingerprints are similar patches. Distance between fingerprints = dissimilarity.

This is what makes the project possible: a patch of liver and a patch of kidney live in the
same 512-number space, so you can ask **"which patches, anywhere in the corpus, are the
nearest neighbours of this lymphoid aggregate?"** — a question you cannot ask organ by organ.

The bank stores, for each tile:
- its identity: `(section_id, x_start, y_start)`
- `image_emb_{scale}` — fingerprint from the **H&E image**
- `st_emb_{scale}` — fingerprint from the **expression**
- at three zoom levels: `micro` / `meso` / `macro` (0 / 1 / 2)

> This is exactly why decision **D2** is open: "the joint embedding" should mean the two
> combined, but the bank stores them separately and our current code uses `st_emb_macro`
> alone. Until someone tells us which representation is the joint one, the central figure
> has no defined input.

### Where things live

- `/lustre/scratch126/...` — big fast scratch storage. The data and all pipeline outputs.
- `/nfs/team361/...` — team storage. The conda environments and code.
- `sanger_MANIFEST.csv` →
  `/lustre/scratch126/cellgen/lotfollahi/dj16/data/sanger_in_house_xenium/sanger_MANIFEST.csv`
  (dj16's directory — read-only to us, and it can change without notice). Same directory
  holds `sanger_MANIFEST_test.csv` and the per-tissue CTCL / ACC manifests.

---

## Part 1b — Which platform, and why Xenium QC is not Visium QC

### The corpus is Xenium (in-house), plus HEST (verify)

The Sanger in-house sections are **Xenium**: the manifest is
`sanger_in_house_xenium/`, the liver metadata keys on `Xenium_ID`, and
`detect_tls_section.py` states it runs on measured Xenium counts.

**Unverified and worth checking early:** the four `hest_*` tissues come from MahmoodLab's
HEST compendium, which is largely spot-based (Visium/legacy ST) rather than imaging-based.
If those sections are Visium, a "cell" there **is not a cell** — it's a 55 µm spot holding
1–10 cells — and cell-level B/T annotation is not possible for them in the same sense.
Check this before planning WP1 around them.

A second thing to check while you're there: `build_corpus_sections.py` merges section names
against `sanger_MANIFEST.csv` only, so `hest_*` rows may come out with empty
`he_zarr`/`spatial_h5`. The script prints an `unresolved_he` count — read it.

### Wait — it's imaging-based, so why are there transcript counts?

Because Xenium counts **individual RNA molecules as dots in an image**. There is no
sequencing anywhere in the platform.

1. Probes bind their target RNA in the tissue and are amplified in place, so each captured
   molecule becomes a bright spot.
2. The slide is imaged over many fluorescence cycles. Each gene has a unique colour code
   *across cycles* — a barcode written in light rather than in bases.
3. Decoding the colour sequence at each spot gives it a gene identity, an `(x, y, z)`
   position, and a quality value.

The raw output is a table of **individual transcript molecules**, one row per detected RNA.
So "number of transcripts" is literal: you are counting physical molecules you can see.
That is *more* direct than Visium, where molecule counts are inferred from sequencing reads
via UMI deduplication.

**The cell × gene matrix is then built by attribution:** segmentation draws a boundary per
cell, and each transcript is assigned to whichever boundary it falls inside. Counts per cell
= dots landing in that polygon.

> This is the crux. The **counting** is accurate at the molecule level; the **attribution of
> molecules to cells is a modelling choice**. Two people can process the same slide and get
> different cell × gene matrices from identical transcript data, purely from where the
> boundaries were drawn. In Visium the question never arises — the spot is the unit and
> nobody pretends it is a cell.

Counts are low because only panel genes are detected (~250–500, up to 5,000) and only
molecules physically present in a thin section. Tens to a few hundred per cell is normal; a
Visium spot's "thousands of UMIs" pools several cells across ~18,000 genes and is not a
comparable number.

**The QC vocabulary that follows:**

- `transcript_counts` / `total_counts` per cell — the count filter. Not "reads", not "UMIs".
- **Quality value per molecule** — each decoded spot has a confidence score; low-confidence
  decodings are discarded by default (Q20). Closest thing to a read-quality filter, and it
  happens upstream of anything you see.
- **Negative control probes / blank codewords** — probes targeting nothing, and colour codes
  assigned to no gene. Anything "detected" from them measures the false-decoding rate; a
  standard metric is the fraction of a cell's counts coming from controls.
- `cell_area`, `nucleus_area` — segmentation sanity checks, no Visium equivalent.
- **No sequencing depth, no saturation curve, no library batch** — those variables don't
  exist. The analogous batch variables are panel version, decoding quality, and segmentation.

### Is there "coverage"? Four different things people mean

| Sense of "coverage" | In Xenium |
|---|---|
| Per-base read depth | **Does not exist.** No reads at all — no pileup, no splice junctions, no variants. Anything needing sequence is off the table. |
| Panel breadth | ~250–500 of ~20,000 genes (~2%), chosen in advance. **This is the binding constraint** — see D7. |
| Probes per gene | Several probe pairs per gene, summed into one count. Redundancy exists but isn't exposed. |
| Detection efficiency | The true analogue of depth. Not directly measurable; proxy = **median transcripts per cell per section**. |

**Consequence for WP6 that must be stated in the paper:** we can only discover marker genes
that someone already put on a panel. A conserved programme driven by an off-panel gene is
invisible, and because panels differ across organs the searchable space is the
*intersection*, not the union.

**Consequence for QC:** detection efficiency varies with fixation, RNA degradation, section
thickness and storage age. A section with median 40 transcripts/cell and one with median 180
are not comparable at face value, and this will correlate with the FFPE vs fresh-frozen split
already tracked in `sample_type`. Because lymphocytes are the lowest-count cells, a
low-efficiency section loses them first — which reads as "this organ has fewer lymphoid
aggregates" when it actually means "this block was fixed badly".

**So: check median `transcript_counts` per cell per *section*, not per tissue.** Several-fold
variation within one tissue is a covariate before it is a finding.

One more consequence for our regions of interest: optically, dense tissue is the hardest
place to resolve individual spots, so crowded amplicons can be under-detected. Together with
the segmentation problem, the **interior of a lymphoid aggregate is the least reliable part
of the section on both counts** — a reason to check that cross-organ differences in
aggregate density aren't tracking segmentation method, not a reason to avoid it.

### How Xenium QC differs from Visium QC

| | Visium | Xenium |
|---|---|---|
| Unit | 55 µm spot (1–10 cells) | one segmented cell |
| Genes | whole transcriptome (~18k) | targeted panel (~250–5,000) |
| Counts per unit | thousands of UMIs | tens to low hundreds of transcripts |
| Typical count filter | ≥ 500–1,000 UMI/spot | ≥ 10–20 transcripts/cell |
| % mitochondrial filter | standard | **usually impossible** — mito genes aren't on the panel |
| Dominant QC problem | spots under tissue, count depth | **cell segmentation** |

So when you ask "what filtering did you apply", the Visium answer ("I filtered on reads")
maps onto a much smaller number in Xenium — and the *important* question is a different one:

**Segmentation is the real variable.** A Xenium cell exists only because software drew a
boundary. Different choices give systematically different cells:

- 10x default: DAPI nucleus + a fixed expansion (e.g. 15 µm)
- 10x multimodal segmentation (boundary stains)
- third-party: Cellpose, Baysor, proseg

These differ in how many cells you get, how big they are, and how many transcripts each
holds. Related QC knobs: cell area cutoffs, cells with no nucleus, nucleus:cell ratio, and
negative-control-probe counts per cell.

### Why this bites *this* project specifically

Two reasons, both about lymphocytes:

1. **B and T cells are small and RNA-poor.** They sit at the very bottom of the
   transcripts-per-cell distribution. A minimum-count filter therefore removes
   *proportionally more lymphocytes than anything else*. Raise the threshold and you delete
   the exact cells the paper is about — and if collaborators used different thresholds, you
   delete different fractions per organ.
2. **Lymphoid aggregates are the hardest place to segment.** They are the densest regions
   in the tissue: cells packed together with almost no cytoplasm. Transcript spillover
   between touching cells is worst precisely *inside your TLS*. A B cell's transcripts
   leaking into a neighbouring T cell produces a cell that looks like both — which will
   appear as a spurious "intermediate B/T state" in WP2 and as spurious co-occurrence in
   WP3.

**Therefore ask #4 becomes two questions, and the segmentation one matters more:**

> "Which segmentation did you use (10x default expansion, multimodal, Baysor/proseg…), and
> what minimum transcripts-per-cell did you apply?"

Segmentation method differing across collaborators is a larger cross-organ confounder than
the count threshold, and unlike the threshold it is usually **not recoverable** by looking
at the file.

---

## Part 2 — The five existing steps, as a story about one section

Take one section, say a glioblastoma slice. Here is what the pipeline does to it.

**Step 1 — `build_corpus_sections.py`: make the to-do list.**
Look in the bank, list every section it contains, and for each one look up in the manifest
where its H&E image and its expression file live, plus its disease and patient.
Output: `corpus_sections.csv`, one row per section. *Everything downstream is "row number N
of this file"* — which is why rebuilding it renumbers all the jobs.

**Step 2 — `extract_ctcl_acc_bank.py`: fill two gaps in the bank.**
Twelve tissues' fingerprints already existed (made by dj16). CTCL and adrenocortical
carcinoma didn't, so this runs the same model with the same checkpoint to produce them in
the *same* fingerprint space. (Same space = comparable. Different checkpoint = fingerprints
that aren't comparable, and every cross-organ claim silently breaks.)

**Step 3 — `detect_tls_section.py`: find the lymphoid patches.**
Using expression only:
1. Score every cell for a lymphoid gene signature — high score = this cell looks lymphoid.
2. Lay a 32-pixel (16 µm) grid over the section and average the score in each bin.
3. Smooth it, so single odd cells don't create fake spots.
4. Cluster the bins into 5 score levels (KMeans) and keep only the **highest** level.
5. Bins that are high *and touching each other* become one blob (connected components).
6. Throw away blobs smaller than ~100 × 100 µm.

Each surviving blob is one candidate TLS, saved with its bounding box, centre, area, cell
count and mean score → `detections/{section}.parquet`.

*This is a "lymphocyte-dense region" detector. It does not yet know whether the region is a
real, organised TLS — that's why WP4 exists.*

**Step 4 — `subtype_tls_section.py`: how mature is each one?**
Crop each blob's box out of the H&E image (+64 px margin) and run a pre-trained YOLO image
classifier: first "immature or not" → if immature, **E-TLS**; otherwise a second model says
**P-TLS** (primary) or **S-TLS** (secondary, i.e. has a germinal centre).
→ `subtypes/{section}.parquet`.

**Step 5 — `assemble_tls_anndata.py`: attach fingerprints.**
Each TLS blob has a bounding box in pixels. Snap it to the 256-px tile grid to find which
tiles it covers, look each tile up in the bank, and pull its fingerprint. Produces two
files: one row per **tile**, and one row per **TLS** (the average of its tiles).
→ `anndata/{section}_tiles.h5ad`, `anndata/{section}_pooled.h5ad`.

**Step 6 — the notebook.** Load every section's pooled file, stack them, reduce with PCA,
correct batch effects with harmony over `disease`, and draw a UMAP coloured by subtype /
disease / tissue / preservation method.

*(Small note for reproducibility: the notebook's comment says "PCA to 20 comps" but the
code uses `n_comps=10`. Worth fixing the comment before it ends up in a methods section.)*

**Where your project picks up:** everything above works on *patches*. Nothing above knows
what a single cell is. Steps 7+ add the cell layer (B/T annotation and states) and the
neighbourhood layer (kNN in the joint embedding).

---

## Part 3 — The six things to ask, and the exact disaster each one prevents

An "annotated object" is simply an `h5ad`/`rds` file where someone has already worked out,
cell by cell, what type each cell is. We want theirs rather than redoing it, because they
know their tissue.

Each ask below exists because of a specific way the analysis goes wrong without it. Ask
them together in one short message — six specific questions read as organised, not demanding.

### 1. The path on shared storage, not a copy

*Ask:* "Could you send me the path to the annotated object rather than a copy?"

*Why:* if they email you `liver_annotated.h5ad` and two months later fix a mislabelled
cluster, your copy is silently out of date. You then publish a figure that disagrees with
their figure — in the same paper. A path means you both read the same file. (Record the
path **and the date you read it**, so you can explain any later difference.)

### 2. Which column holds the label

*Ask:* "Which `obs` column is the final annotation, and is there a finer-grained one?"

*Why:* there is no standard name. A real `obs` often looks like:

| cell_id | leiden | cell_type | cell_type_v2 | annot_fine |
|---|---|---|---|---|
| c_001 | 7 | T cell | T cell | CD8 effector T |
| c_002 | 3 | B cell | B cell | germinal centre B |

`leiden` is raw cluster numbers, `cell_type` may be an abandoned first pass, `cell_type_v2`
is the real one, and `annot_fine` is the one you actually want. Pick wrong and **nothing
errors** — your code runs, your plots render, and your T cell states are built from a
superseded annotation. This is the single most common silent failure in this kind of work.

### 3. Are B and T subsets actually resolved?

*Ask:* "Are B and T cells broken into subsets, or grouped as 'lymphocyte' / 'immune'?"

*Why:* people annotate to the depth their own question needed. Yinshui's GBM might have
`Tfh`, `Treg`, `CD8 exhausted`, `GC-B`, `plasma`. Jonas's liver might have a single
`lymphocyte`. Your entire WP2 is about B/T **states** — a tissue with one lymphoid label
contributes nothing to it.

And it's worse than just missing data: if you integrate an organ with 9 lymphoid labels
against one with 2, your co-occurrence heatmap (WP3) will show structure that reflects **who
annotated more finely**, not biology. You must know this before you cluster, not after.

### 4. What QC/filtering was already applied

*Ask:* "Have you already filtered cells — low counts, doublets — and at what threshold?"

*Why:* QC means discarding untrustworthy cells: too few detected transcripts, "doublets"
(two touching cells segmented as one), cells outside the tissue. Two failure modes:

- **Comparing unequal filtering.** Liver filtered at ≥20 transcripts/cell, pancreas not
  filtered at all → pancreas appears to have more sparse, junk-looking cells. Your
  cross-organ aggregate-density comparison then measures *filtering policy*, not biology.
- **Double-filtering.** You re-apply your own threshold on an already-cleaned object and
  quietly delete real cells, more from some tissues than others.

Either way the number you report is about processing, not tissue.

### 5. Which sections, and do the IDs match?

*Ask:* "Which sections does the annotation cover, and do the IDs match the ones in
`sanger_MANIFEST.csv`?"

*Why:* two separate traps.

- **Coverage.** They may have annotated 8 sections; the bank may hold 30. The other 22 need
  transferred labels, and those must be flagged, never silently mixed with curated ones.
- **Naming.** The bank calls a section `0034521__region_1`; their lab calls it `LIV_A3`.
  Merging on mismatched IDs gives you an empty table — or, much worse, a partial match that
  looks fine and quietly drops half your cells. If names differ, ask for the crosswalk.

### 6. Credit, and any embargo

*Ask:* "How would you like to be credited, and is there anything unpublished I should hold
back until your own paper is out?"

*Why:* they generated the data; agreeing authorship or acknowledgement **now** avoids an
awkward conversation at submission. Embargo matters just as much: the data may belong to a
consortium that hasn't published yet and may not permit use before their paper appears.
Discovering that at submission is the worst possible moment — and it's entirely avoidable
with one sentence up front.

---

## The shortcut that answers #2 and #3 in one go

Ask them to paste the output of two lines:

```python
print(adata.obs.columns.tolist())
print(adata.obs['<their label column>'].value_counts())
```

The first tells you every available column; the second tells you the exact label
vocabulary and how many cells carry each. That single paste resolves "which column" and
"how deep are the B/T subsets" with no ambiguity, and it takes them 30 seconds.
