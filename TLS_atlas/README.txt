TLS retrieval and plasma-cell analysis

Run TLS_analysis.ipynb from top to bottom. It computes the
450-acquisition/449-reference retrieval, UNI comparison, RNA processing,
clustering, cell annotation, spatial compartments, all-gene DE and TLS source
panels for main panels b-f and Supplementary Fig. 7.

Inputs

Set SOURCE in the setup cell (or provide TLS_SOURCE_CONFIG) to the external files:
- source_expression: sigmma_inference_multi_section_ff_only.h5ad
- embedding_banks: the supplied SIGMMA and UNI banks (14 tissue H5 files each)
- crop_directory: the eight *_recovered_from_full_adata.h5ad files listed in setup
- annotation_retrieval_inputs: the original macro, meso and micro
  SIGMMA_retrieved_crop_slides_cell_subclusters[_{scale}].h5ad files
- path_map: locations of the acquisition coordinates listed in data/acquisitions.json

These large inputs are read in place and are not included. The three original
retrieved-cell files are inputs to the original annotation workflow. Existing
final state labels in those files are not read. scANVI annotations and the
embedding banks are upstream inputs; model training is outside this notebook.
data/ contains image/ROI assets and numerical check tables. No saved fine
cell-type label table is used to assign annotations.

Annotation

Run All rebuilds the original RNA selection, recovered counts, normalisation,
marker gating, PCA/Harmony/Leiden clustering and cluster markers. It checks the
original selection, lineage counts, all 13 numbered cluster counts, all 130
ordered top markers and recorded cluster summaries before applying the original
manual cluster-name dictionary, which is visible in the notebook. A mismatch
stops execution before names are applied. Biological names follow the original manual dictionary.

The resulting labels are joined by exact source IDs to the updated retrieval
selection in the same run. Cells without a match remain unlabelled. This keeps
the original annotation fixed while retrieval uses the expanded atlas. The
updated selection contains 1,849 of the original 1,850 plasma cells.

Parameters and versions

The original normalisation, gating, clustering, spatial and DE parameters are
unchanged. The previously approved top-three display cap remains removed; there
are no additional curated genes. The original DERL3/C4B plotting rule and
MZB1/XBP1 controls are retained. Figure styles are unchanged.

Use Python 3.12.14 and requirements.txt. The four single-thread settings are set
before numpy is imported. Clustering can depend on the numerical environment
and hardware; the cluster checks are deliberately strict.

H&E rendering uses its separate Python 3.11.6 environment:
  python3.11 -m venv .venv_HE
  .venv_HE/bin/python -m pip install matplotlib==3.9.2 numpy==1.26.4 Pillow==10.4.0 pandas==2.2.3
Set TLS_HE_PYTHON to that interpreter, or set SOURCE["he_python"].

Each execution writes a new reproduced/ folder. On Farm use allocated compute.
Figure outputs, workflow artwork, Illustrator assembly and the GBM/embryo
analysis are not bundled.

Execution check

All 43 code cells were executed from top to bottom in one fresh kernel. All 229 computed notebook checks passed. Independent validation confirmed that the annotations were rebuilt from the original RNA and original retrieved-cell inputs, that the original cluster checks passed before names were applied, and that the resulting annotations matched the standalone reconstruction. The updated retrieval, DE and source-panel exports also reproduced. The uploaded notebook has its outputs cleared; running it generates the outputs.
