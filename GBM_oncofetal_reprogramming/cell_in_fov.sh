#!/bin/bash
# Map each SIGMMA embedding tile (field of view) of the whole-embryo bank to the Xenium
# cells whose centroids fall inside it.
#
# Usage: ./cell_in_fov.sh START END
#   Processes tiles START..END-1 (row positions in the bank's obs) as one LSF job, so the
#   bank can be split over several jobs. Each job writes
#   cells_in_fovs_<START>_<END>.pkl: {(section_id, x_start, y_start): Index of cell IDs}.
#   Merge the chunks into one dict (cells_in_fovs.pkl) for A_SIGMMA_GBM_retrieval_meso.ipynb.
#
# Inputs (paths below):
#   bank_concat_harmony_umap.h5ad  tile metadata: section_id, x_start, y_start (pixels)
#   annos.pkl                      {section_id: DataFrame of cells with x_centroid, y_centroid}
#
# Tiles are 256 x 256 pixels starting at (x_start, y_start). Pixel coordinates are halved
# to put them in the units of the Xenium centroids, and a cell is kept when its centroid
# lies strictly inside the tile box.

START=$1
END=$2

GROUP="cellgeni"
QUE="normal"
CPUS=1
RAM=32000

WDIR=$(pwd)

TAG="CellsInFOV"
mkdir -p "$WDIR/logs"
bsub \
    -G "$GROUP" \
    -n "$CPUS" \
    -R "span[hosts=1] select[mem>$RAM] rusage[mem=$RAM]" \
    -M "$RAM" \
    -o "$WDIR/logs/$TAG.%J.bsub.log" \
    -e "$WDIR/logs/$TAG.%J.bsub.err" \
    -q "$QUE" <<EOF
#!/bin/bash
set -euo pipefail

python - --start ${START} --end ${END} <<'PYTHON'

import pandas as pd
import shapely
import anndata as ad
import pickle
import argparse

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--start", type=int, required=True)
    p.add_argument("--end", type=int, required=True)
    args = p.parse_args()


    adata = ad.read_h5ad('/lustre/scratch127/cellgen/cellgeni/yc6/lotfollahi_projects/Sigmma/TLS_yc6/bank_concat_harmony_umap.h5ad')
    with open('/lustre/scratch127/cellgen/cellgeni/yc6/lotfollahi_projects/Sigmma/TLS_yc6/annos.pkl', 'rb') as f:
        annos = pickle.load(f)
    
    cells_in_fovs = {}
    for _,row in adata.obs[['section_id','x_start','y_start']].iloc[args.start:args.end].iterrows():
        box_tmp = shapely.box(row['x_start']/2, row['y_start']/2,  (row['x_start']+255)/2, (row['y_start']+255)/2)
        cells_in_fov = annos[row['section_id']].index[shapely.contains_xy(box_tmp, annos[row['section_id']][["x_centroid", "y_centroid"]].to_numpy())]
        cells_in_fovs[(row['section_id'], row['x_start'], row['y_start'])] = cells_in_fov

    with open(f'/lustre/scratch127/cellgen/cellgeni/yc6/lotfollahi_projects/Sigmma/TLS_yc6/cells_in_fovs_{args.start}_{args.end}.pkl', 'wb') as f:
        pickle.dump(cells_in_fovs,f)

if __name__ == "__main__":
    main()
PYTHON
EOF

