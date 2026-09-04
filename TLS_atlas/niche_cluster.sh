#!/bin/bash
# Tile embeddings -> niches. Stage 3. CPU only; the kNN graph is the cost.
#
# Resource reasoning (FIRST RUN IS THE MEASUREMENT -- read back with job-query and tighten):
#   -n 4       sklearn NearestNeighbors threads over the sketch and the projection
#   -M 64000   MEASURE ME. Holds every tile's concatenated embedding in float32: CTCL alone
#              is ~O(100k) tiles x 1024d = under 1 GB, but the projection step also holds a
#              k=15 neighbour index over ALL tiles. 64 GB is deliberately loose for a first
#              look at one tissue; expect to cut it hard.
#   -q normal  12 h
#   no -gpu    sklearn and leidenalg are CPU
#BSUB -J niche
#BSUB -q normal
#BSUB -n 4
#BSUB -M 64000
#BSUB -R "select[mem>64000] rusage[mem=64000] span[hosts=1]"
#BSUB -o logs/niche.%J.out
#BSUB -e logs/niche.%J.err
#BSUB -G team361
set -euo pipefail

cd "${TLS_REPO:-$HOME/SIGMMA_reproducibility/TLS_atlas}"
source /nfs/team361/zh4/Environments/sigmma2/bin/activate
export TLS_CORPUS="${TLS_CORPUS:-/lustre/scratch126/cellgen/lotfollahi/$USER/TLS/corpus_sections_all.csv}"

TISSUE="${TISSUE:?set TISSUE, e.g. CTCL}"
CELLS="${CELLS:-archetype/cells_${TISSUE}.parquet}"

python niche_cluster.py --tissue "$TISSUE" --cells "$CELLS" \
    ${RESOLUTIONS:+--resolutions $RESOLUTIONS} ${CENTER:+--center-sections} \
    --out "archetype/niches_${TISSUE}"
