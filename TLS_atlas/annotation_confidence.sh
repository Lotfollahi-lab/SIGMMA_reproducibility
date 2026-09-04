#!/bin/bash
# Is the donated liver annotation a confident call? — obs-mostly, CPU only.
#
# Two steps, because step 2's column guesses depend on step 1's answer:
#   1. inspect_annotations.py  -> what columns exist
#   2. annotation_confidence.py -> how far to trust them (this job)
#
# Resource reasoning (first run IS the measurement — read it back with job-query and
# tighten):
#   -n 1       single-threaded pandas/h5py; the kNN step is sklearn on a 50k subsample
#   -M 32000   MEASURE ME. Holds obs in memory (~5M cells x ~60 cols) plus, under
#              --markers, an n_obs x ~30 float32 hit matrix (~0.6 GB at 5M cells).
#              32 GB is generous for a first look; X is never loaded whole.
#   -q normal  12 h; obs-only is minutes, --markers adds one streaming pass over X
#   no -gpu    nothing here touches torch
#BSUB -J liver_conf
#BSUB -q normal
#BSUB -n 1
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o logs/liver_conf.%J.out
#BSUB -e logs/liver_conf.%J.err
# farm22 rejects the sXXXX GPU cost codes — team361 here, s10396 on cub22/tiger22.
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=1

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd "${LS_SUBCWD:-$PWD}"

LIVER=/lustre/scratch126/cellgen/lotfollahi/zh4/Liver_analysis/Data/Raw_data_split_QC_scVIfinal_broadscores_overcluster_fixed_L1L2labels_L3final_lowqual.h5ad
OUT=/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation
mkdir -p "$OUT"

# Step 1 — schema. Cheap; skip by setting SKIP_INSPECT=1 once it has run.
if [[ "${SKIP_INSPECT:-0}" != "1" ]]; then
    python inspect_annotations.py "$LIVER" --out "$OUT/inspect_liver.md"
fi

# Step 2 — confidence. Add --levels once step 1 names the real L1/L2/L3 columns;
# auto-detection is a guess until then.
python annotation_confidence.py "$LIVER" \
    --knn --markers \
    --out "$OUT/confidence_liver.md" \
    ${LEVELS:+--levels $LEVELS}
