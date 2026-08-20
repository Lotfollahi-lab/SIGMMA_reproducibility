#!/bin/bash
# Q1 fusion sweep -- a SMALL, PRE-SPECIFIED set. Read the caution before adding to it.
#
# CAUTION ON SELECTION BIAS. Nine configurations have already been scored on the same
# 4 folds (340 aggregate tiles, 90% of them in two sections). Every extra arm raises the
# chance that the best-looking one is winning by luck rather than merit. The five arms below
# were chosen BEFORE seeing their results and this file is committed as the record.
# Treat any gap under ~0.03 as a tie. Do NOT crown a winner by taking the maximum.
#
# The five arms, and what each one is actually asking:
#
#  1 st_emb_micro                       reference. Best single arm so far, 0.961 logreg.
#  2 image_emb_macro,st_emb_micro       CROSS-SCALE concat: each modality at the scale where it
#                                       measured best (H&E macro 0.760, ST micro 0.961). Every
#                                       joint run to date paired same-scale blocks, which was
#                                       never justified -- concat needs no shared space.
#  3 st_emb_micro,st_emb_meso,st_emb_macro
#                                       MULTI-SCALE, one modality. The paper's core claim is that
#                                       the three scales see different graph receptive fields
#                                       (b=1,2,4 blocks, S5.2). If true, stacking beats any one.
#  4 image_emb_micro,image_emb_meso,image_emb_macro
#                                       same question for the H&E arm alone -- and still
#                                       non-circular, so a good number here is real evidence.
#  5 image_emb_micro,st_emb_micro --fuse mean
#                                       MEAN fusion, 512-D. Valid only within a scale: InfoNCE
#                                       aligns z_I and z_S per scale (paper S3), so only same-scale
#                                       pairs share a space. NOTE for reading the result: for a
#                                       LINEAR model concat already contains the mean
#                                       (w = [w0/2, w0/2]), so mean cannot win on expressiveness --
#                                       only by halving the parameters and overfitting less.
#                                       Compare it against arm 5's concat twin, not against arm 1.
#
# Resource reasoning: identical shape to q1_scales.sh, which fitted in 32 GB. 5 runs not 9.
#   -M 32000  MEASURE ME -- job-query --id <jobid> --json, then shrink.
#
#   cd ~/SIGMMA_reproducibility/TLS_atlas && mkdir -p logs && bsub < q1_fusion.sh
#
#BSUB -J q1_fusion
#BSUB -q normal
#BSUB -n 1
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o logs/q1_fusion.%J.out
#BSUB -e logs/q1_fusion.%J.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=1

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd "${LS_SUBCWD:-$PWD}"

OUT=/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/q1
mkdir -p "$OUT"
DONATED=/nfs/team361/cl35/Mintflow/adata_st.h5ad

run () {   # run <tag> <keys> [--fuse mean]
    echo; echo "================ $1 ================"
    python q1_separability.py \
        --tissue renal_cell_carcinoma \
        --donated "$DONATED" \
        --section-col batch_renamed \
        --label-col level_3_cell_type \
        --key "$2" ${3:-} \
        --out "$OUT/q1_fuse_$1.md"
}

run ref_st_micro          "st_emb_micro"
run xscale_HEmacro_STmicro "image_emb_macro,st_emb_micro"
run multiscale_ST         "st_emb_micro,st_emb_meso,st_emb_macro"
run multiscale_HE         "image_emb_micro,image_emb_meso,image_emb_macro"
run mean_micro            "image_emb_micro,st_emb_micro" "--fuse mean"
run concat_micro          "image_emb_micro,st_emb_micro"

echo
echo "================ SUMMARY ================"
for f in "$OUT"/q1_fuse_*.md; do
    printf '%-30s ' "$(basename "$f" .md | sed 's/^q1_fuse_//')"
    grep -oE '\| [01]\.[0-9]{3} \|$' "$f" | head -3 | tr -d '| ' | paste -sd' ' -
done
echo
echo "columns: logreg knn15 boost"
echo "REMINDER: 4 folds. Gaps under ~0.03 are ties. Do not pick the max."
