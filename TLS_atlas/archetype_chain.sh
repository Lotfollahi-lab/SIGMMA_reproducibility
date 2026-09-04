#!/bin/bash
# Stages 4-6 for one tissue: attach niches -> fingerprint -> archetypes. CPU only.
#
# Runs after niche_cluster.sh. Set RES to the resolution picked from
# archetype/niches_<TISSUE>_resolution_scan.tsv -- the ONSET of the plateau, not the maximum.
#
# The niche is attached by an inner merge here rather than by re-running cell_tile_join.py
# --niches, which would re-read the whole donated annotation for a column it already has.
#
# Resource reasoning (first run IS the measurement -- read back with job-query):
#   -n 2       pandas groupby/pivot; Ward and PERMANOVA are seconds on a few hundred niches
#   -M 24000   MEASURE ME. Holds the per-cell table (CTCL: 2.5M rows x 7 cols) plus the
#              groupby intermediates in state_block. 24 GB is a first guess.
#   -q normal  12 h; expect minutes
#BSUB -J arch
#BSUB -q normal
#BSUB -n 2
#BSUB -M 24000
#BSUB -R "select[mem>24000] rusage[mem=24000] span[hosts=1]"
#BSUB -o logs/arch.%J.out
#BSUB -e logs/arch.%J.err
#BSUB -G team361
set -euo pipefail

cd "${TLS_REPO:-$HOME/SIGMMA_reproducibility/TLS_atlas}"
source /nfs/team361/zh4/Environments/sigmma2/bin/activate
export TLS_CORPUS="${TLS_CORPUS:-/lustre/scratch126/cellgen/lotfollahi/$USER/TLS/corpus_sections_all.csv}"

TISSUE="${TISSUE:?set TISSUE, e.g. CTCL}"
RES="${RES:?set RES, e.g. 20.0 -- must match a niches_*_r<RES>.parquet}"
TAG="${TISSUE}_r${RES%%.*}"

python - "$TISSUE" "$RES" "$TAG" <<'PY'
import sys
import pandas as pd
import tls_common as tc

tissue, res, tag = sys.argv[1:4]
cells = pd.read_parquet(tc.resolve(f"archetype/cells_{tissue}.parquet"))
niche = pd.read_parquet(tc.resolve(f"archetype/niches_{tissue}_r{res}.parquet"))
m = cells.merge(niche[["section", "tile_x", "tile_y", "niche"]],
                on=["section", "tile_x", "tile_y"], how="inner")
out = tc.out_path(f"archetype/cells_{tag}.parquet")
m.to_parquet(out, index=False)
print(f"  {len(m):,} of {len(cells):,} cells carry a niche "
      f"({len(m)/len(cells):.1%}), {m.niche.nunique():,} niches -> {out}")
PY

python archetype_features.py --cells "archetype/cells_${TAG}.parquet" \
    --out "archetype/feat_${TAG}"
python archetype_cluster.py --features "archetype/feat_${TAG}" \
    --out "archetype/arch_${TAG}"
