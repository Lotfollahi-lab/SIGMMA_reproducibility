#!/bin/bash
# Interactive Jupyter on a farm22 compute node. Connect with an SSH tunnel (see below).
#
# Resource reasoning:
#   -n 2      the notebook is light; sklearn/scanpy use a couple of threads
#   -M 16000  MEASURE ME. The pooled set is only ~3,432 rows x 512 floats, so the
#             real cost is loading 346 small h5ad files. 16 GB is generous.
#   -q normal 12 h limit — a working day. Use -q long if you need more.
#   no -gpu   nothing in this notebook touches torch.
#
#   cd ~/SIGMMA_reproducibility/TLS_atlas && mkdir -p logs && bsub < jupyter.sh
#   grep -h "=== NODE\|token=" logs/jupyter.*.out logs/jupyter.*.err   # node, port, token
#   # then FROM YOUR MAC:
#   ssh -N -L 8899:<node>:<PORT> ss69@farm22-head1
#   # and open http://localhost:8899/lab
#   bkill <jobid>    # WHEN YOU FINISH — closing the browser does not free it
#
#BSUB -J jupyter
#BSUB -q normal
#BSUB -n 2
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o logs/jupyter.%J.out
#BSUB -e logs/jupyter.%J.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=${LSB_DJOB_NUMPROC:-2}

source /nfs/team361/zh4/Environments/sigmma2/bin/activate

# stable per-user port, so two people on one node do not collide
PORT=$(( 8800 + (UID % 100) ))

echo "=============================================="
echo "=== NODE: $(hostname)  PORT: $PORT ==="
echo "tunnel from your Mac:"
echo "  ssh -N -L 8899:$(hostname):$PORT ss69@farm22-head1"
echo "then open  http://localhost:8899/lab  and paste the token below"
echo "=============================================="

# Run from wherever the job was submitted, so this works from any checkout.
# LSF sets LS_SUBCWD to the submission directory; $PWD is the fallback if run directly.
cd "${LS_SUBCWD:-$PWD}"
python -m jupyter lab --no-browser --ip=0.0.0.0 --port="$PORT" --ServerApp.allow_origin='*'
