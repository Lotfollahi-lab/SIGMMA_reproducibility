#!/bin/bash
# Interactive Jupyter on a farm22 compute node. Connect with an SSH tunnel (see below).
#
# Resource reasoning:
#   -n 4      harmony and UMAP use a few threads; the notebook is otherwise light
#   -M 16000  MEASURE ME. The pooled set is only ~3,432 rows x 512 floats, so the
#             real cost is loading 346 small h5ad files. 16 GB is generous.
#   -q normal 12 h limit — a working day. Use -q long if you need more.
#   no -gpu   nothing in this notebook touches torch.
#
#   bsub < jupyter.sh
#   grep -h "127.0.0.1\|token=" logs/jupyter.*.err | tail -2   # the URL + token
#   bjobs -l <jobid> | grep "Started on"                        # which node
#   # then FROM YOUR MAC:
#   ssh -N -L 8899:<node>:8899 ss69@farm22
#   # and open http://localhost:8899/?token=<token>
#
#BSUB -J jupyter
#BSUB -q normal
#BSUB -n 4
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o logs/jupyter.%J.out
#BSUB -e logs/jupyter.%J.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=4

source /nfs/team361/zh4/Environments/sigmma2/bin/activate

echo "=============================================="
echo "node:  $(hostname)"
echo "tunnel from your Mac:"
echo "  ssh -N -L 8899:$(hostname):8899 ss69@farm22"
echo "=============================================="

# Run from wherever the job was submitted, so this works from any checkout.
# LSF sets LS_SUBCWD to the submission directory; $PWD is the fallback if run directly.
cd "${LS_SUBCWD:-$PWD}"
python -m jupyter lab --no-browser --ip=0.0.0.0 --port=8899 --ServerApp.allow_origin='*'
