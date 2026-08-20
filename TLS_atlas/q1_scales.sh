#!/bin/bash
# Q1 across all three SIGMMA scales x all three D2 arms = 9 runs.
#
# WHY THIS EXISTS: every Q1 number to date is `macro`, which was the DEFAULT and was never a
# measured choice. D24 showed the H&E arm carries signal non-linearly (0.760 with boosting),
# so the scale question is live again -- micro/meso were only ever checked for degeneracy
# (norm/variance/dead dims), never for AUROC.
#
# micro/meso/macro are NOT three tile sizes. The grid is always fov=256 px = 128 um
# (tls_common.py:71). They are three outputs of one multi-scale encoder over the SAME pixels,
# i.e. three levels of abstraction, not three fields of view.
#
# NOTE the trap: Bank.fetch does `key = key or f"st_emb_{self.scale}"`, so an explicit --key
# OVERRIDES --scale. Passing `--scale micro` with a macro key silently re-runs macro. The
# scale must be varied in the KEY name, which is what the loop below does.
#
# Resource reasoning:
#   -n 1      single-threaded; cost is reading spatial_h5 per section
#   -M 32000  same shape as q1_array.sh, which fitted. 9 runs, sequential, one section at a
#             time -- peak memory is per-run, not cumulative. MEASURE ME:
#             job-query --id <jobid> --json, then shrink.
#   -q normal 12 h. q1_array.sh did 3 arms comfortably; this is 3x that, still well inside.
#
#   cd ~/SIGMMA_reproducibility/TLS_atlas && mkdir -p logs && bsub < q1_scales.sh
#
#BSUB -J q1_scales
#BSUB -q normal
#BSUB -n 1
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o logs/q1_scales.%J.out
#BSUB -e logs/q1_scales.%J.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=1

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd "${LS_SUBCWD:-$PWD}"

OUT=/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/q1
mkdir -p "$OUT"
DONATED=/nfs/team361/cl35/Mintflow/adata_st.h5ad

for S in micro meso macro; do
    for K in "image_emb_$S" "st_emb_$S" "image_emb_$S,st_emb_$S"; do
        tag=${K//,/_AND_}
        echo
        echo "================ $K ================"
        python q1_separability.py \
            --tissue renal_cell_carcinoma \
            --donated "$DONATED" \
            --section-col batch_renamed \
            --label-col level_3_cell_type \
            --key "$K" \
            --scale "$S" \
            --out "$OUT/q1_clf_${tag}.md"
    done
done

echo
echo "================ SUMMARY ================"
for f in "$OUT"/q1_clf_*.md; do
    printf '%-34s ' "$(basename "$f" .md | sed 's/^q1_clf_//')"
    grep -oE '\| [01]\.[0-9]{3} \|$' "$f" | head -3 | tr -d '|' | tr -d ' ' | paste -sd' ' -
done
echo
echo "columns: logreg knn15 boost"
echo "reports in $OUT"
