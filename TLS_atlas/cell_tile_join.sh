#!/bin/bash
# Cells -> tiles, per tissue. CPU only, obs-only reads plus one spatial h5 at a time.
#
# Order matters: run this WITHOUT --niches first to check the section join, then cluster the
# tile embeddings, then re-run WITH --niches to attach them.
#
# Resource reasoning (first run IS the measurement -- read back with job-query and tighten):
#   -n 1       pandas merges, one section at a time; nothing parallel
#   -M 32000   MEASURE ME. Holds the donated obs (CTCL is 3.79M rows x 3 cols as strings,
#              the largest) plus one section's xy and ids. 32 GB is a loose first guess;
#              lung's 28M-row annotation is the case that may need more.
#   -q normal  12 h; expect minutes per tissue
#   no -gpu    nothing here touches torch
#BSUB -J cell_tile
#BSUB -q normal
#BSUB -n 1
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o logs/cell_tile.%J.out
#BSUB -e logs/cell_tile.%J.err
#BSUB -G team361
set -euo pipefail

cd "${TLS_REPO:-$HOME/SIGMMA_reproducibility/TLS_atlas}"
source /nfs/team361/zh4/Environments/sigmma2/bin/activate
export TLS_CORPUS="${TLS_CORPUS:-/lustre/scratch126/cellgen/lotfollahi/$USER/TLS/corpus_sections_all.csv}"

TISSUE="${TISSUE:?set TISSUE, e.g. CTCL}"
ANNOT="${ANNOT:?set ANNOT to path:section_col:label_col:cell_id_col}"

python cell_tile_join.py --tissue "$TISSUE" --annot "$ANNOT" ${FILTER:+--filter $FILTER} \
    ${NICHES:+--niches $NICHES} --out "archetype/cells_${TISSUE}.parquet"
