#!/bin/bash
# Submit score_genesets_aucell_metacells.py to an LSF cluster for the whole-embryo (WEM)
# Xenium dataset: build ~20-cell metacells within each sample x broad niche x broad cell
# type, partitioned in the X_scvi embedding, and score them with AUCell on MSigDB
# Hallmark + C2 canonical pathways. Writes aucell_metacell_scores.h5ad (plus _counts.h5ad
# and _cell_map.parquet), the input of B_SIGMMA_GBM_AUCell_meso.ipynb.
#
# Usage (from the directory holding the script and adata_niches_broad.h5ad):
#   ./bsub_score_genesets_aucell_metacells_wem.sh [extra arguments]
# Extra arguments are passed on to the Python script, e.g. --k 30 or --restart.
# `python` must resolve to an environment with anndata, scanpy, decoupler and h5py.
# Logs go to ./newLogs/. Edit GROUP and QUE for your cluster.

GROUP=cellgeni
CPUS=4
RAM=128000
QUE="normal"
WDIR=$(pwd)

SCRIPT="score_genesets_aucell_metacells.py"

mkdir -p "$WDIR/newLogs"

bsub \
    -G $GROUP \
    -n $CPUS \
    -R "span[hosts=1] select[mem>$RAM] rusage[mem=$RAM]" \
    -M $RAM \
    -o "$WDIR/newLogs/aucell_metacells_wem.%J.out.log" \
    -e "$WDIR/newLogs/aucell_metacells_wem.%J.err.log" \
    -q $QUE \
    -J "aucell_mc_wem" \
    python "$WDIR/$SCRIPT" \
        --h5ad "$WDIR/adata_niches_broad.h5ad" \
        --group-keys sample final_niche_labels_broad Annotation_broad \
        --latent-key X_scvi \
        --out "$WDIR/aucell_metacell_scores.h5ad" \
        "$@"
