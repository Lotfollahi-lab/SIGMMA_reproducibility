#!/bin/bash
# Three-row tile UMAP (raw / centred / harmony) for all three D2 arms in one job.
#
# Reruns the metrics table with the LEAVE-ONE-SECTION-OUT AUROC fix (D24 addendum).
# Every AUROC printed by a run before that fix is inflated by spatial leakage and
# must not be quoted -- including the ST and joint 0.99s.
#
# Resource reasoning:
#   -n 2      umap + harmony use a couple of threads; the rest is single-threaded
#   -M 32000  MEASURE ME. Cost is reading up to 12 sections' cells x 5,001 genes,
#             one at a time, plus ~25k tiles x 1024 floats in memory. After this run:
#             job-query --id <jobid> --json, then shrink.
#   -q normal 12 h; three arms x 3 corrections is well inside that
#
#   cd ~/SIGMMA_reproducibility/TLS_atlas && mkdir -p logs && bsub < umap3.sh
#
#BSUB -J umap3
#BSUB -q normal
#BSUB -n 2
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o logs/umap3.%J.out
#BSUB -e logs/umap3.%J.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=${LSB_DJOB_NUMPROC:-2}

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd "${LS_SUBCWD:-$PWD}"

OUT=/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/plots/umap
mkdir -p "$OUT"
DONATED=/nfs/team361/cl35/Mintflow/adata_st.h5ad

# tag -> bank keys. "joint" is BOTH concatenated, per D2.
run () {
    echo; echo "================ $1 ================"
    python tile_umap.py \
        --tissue renal_cell_carcinoma \
        --donated "$DONATED" \
        --keys "$2" \
        --out "$OUT/rcc_$1_3row.png"
}

run JOINT image_emb_macro,st_emb_macro
run ST    st_emb_macro
run HE    image_emb_macro

echo
echo "================ SUMMARY ================"
echo "AUROC below is leave-one-section-out (D24 addendum). Purity/cross-section are"
echo "split-free descriptive stats and were never affected by the leak."
grep -A4 "agg purity" logs/umap3.$LSB_JOBID.out || true
