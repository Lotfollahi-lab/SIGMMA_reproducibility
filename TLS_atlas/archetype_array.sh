#!/bin/bash
# Cross-organ lymphoid-aggregate archetypes: features then clustering. CPU only.
#
# Subset: lung + renal_cell_carcinoma + skin(control) — see docs/ARCHETYPE_SUBSET.md.
# Liver is OUT until Zichen's 66-row leiden_L3 mapping arrives: its L2/L3 labels were never
# written to the file and L1_annot has no B/T split (2026-09-02). So the cross-organ claim
# here rests on two B compartments, lung and ccRCC.
#
# ONE GATE BEFORE THIS IS WORTH SUBMITTING:
#   python celltype_map.py --annot lung=... --annot renal_cell_carcinoma=... --annot skin=...
#   every donated label must be in docs/CELLTYPE_MAP.tsv. Unmapped labels are
#   silently-dropped cells, i.e. invisible holes in a niche's composition.
#
# Resource reasoning (first run IS the measurement — read back with job-query, then
# tighten; do not carry these numbers forward as if verified):
#   -n 1       pandas and scipy, single-threaded throughout. Ward on ~300 niches and
#              9,999 PERMANOVA permutations on a 300x300 distance matrix are seconds,
#              not the cost here.
#   -M 64000   MEASURE ME. The cost is the per-cell table: lung alone is 28M rows, and
#              the four-organ union is ~40M x 6 columns. Held as pandas categoricals
#              that should be ~5-8 GB, but the groupby/pivot in state_block materialises
#              intermediates. 64 GB is a deliberately loose first guess.
#   -q normal  12 h; expected runtime is minutes once the table is built
#   no -gpu    nothing here touches torch. The inherited jobscripts in this repo request
#              GPUs that the CPU stages never use — do not copy that pattern.
#BSUB -J tls_arch
#BSUB -q normal
#BSUB -n 1
#BSUB -M 64000
#BSUB -R "select[mem>64000] rusage[mem=64000] span[hosts=1]"
#BSUB -o logs/tls_arch.%J.out
#BSUB -e logs/tls_arch.%J.err
#BSUB -G team361
set -euo pipefail

cd "${TLS_REPO:-$HOME/work/projects/SIGMMA_reproducibility/TLS_atlas}"

CELLS="${CELLS:?set CELLS to the per-cell parquet: cell_id, tissue, section, niche, source_label[, state]}"

python archetype_features.py --cells "$CELLS" --out archetype/features
python archetype_cluster.py  --features archetype/features --out archetype/archetypes
