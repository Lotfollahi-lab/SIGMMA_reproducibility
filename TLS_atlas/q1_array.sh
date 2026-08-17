#!/bin/bash
# Q1 + the V6 baselines in one job: does the joint embedding beat either modality alone?
#
# Three arms (docs/DECISIONS.md D2, D14):
#   image_emb_macro                    H&E only  — the NON-CIRCULAR arm. Labels come from
#                                      expression, so morphology separating them is real evidence
#   st_emb_macro                       expression only
#   image_emb_macro,st_emb_macro       both, concatenated = "joint"
#
# Resource reasoning:
#   -n 1      single-threaded; the cost is reading spatial_h5 per section
#   -M 32000  MEASURE ME. Reads up to 8 sections' cells x 5,001 genes, one at a time.
#             After the first run: job-query --id <jobid> --json, then shrink this.
#   -q normal 12 h; three arms x 8 sections is well inside that
#
#   cd ~/SIGMMA_reproducibility/TLS_atlas && mkdir -p logs && bsub < q1_array.sh
#
#BSUB -J q1_sep
#BSUB -q normal
#BSUB -n 1
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o logs/q1_sep.%J.out
#BSUB -e logs/q1_sep.%J.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=1

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd "${LS_SUBCWD:-$PWD}"

# results go to lustre, never into the code checkout
OUT=/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/q1
mkdir -p "$OUT"

DONATED=/nfs/team361/cl35/Mintflow/adata_st.h5ad

for K in image_emb_macro st_emb_macro image_emb_macro,st_emb_macro; do
    tag=${K//,/_AND_}
    echo "================ $K ================"
    python q1_separability.py \
        --tissue renal_cell_carcinoma \
        --donated "$DONATED" \
        --section-col batch_renamed \
        --label-col level_3_cell_type \
        --key "$K" \
        --out "$OUT/q1_${tag}.md"
done

echo
echo "================ SUMMARY ================"
grep -H "AUROC\|^| " "$OUT"/q1_*.md | grep -E "SIGMMA|baseline" || true
echo
echo "reports in $OUT"
