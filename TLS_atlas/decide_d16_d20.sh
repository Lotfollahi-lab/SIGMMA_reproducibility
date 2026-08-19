#!/bin/bash
# Two open decisions, one job. Both are cheap and both have been outstanding since 08-17.
#
# D16 — is image_emb_macro DEGENERATE (a bug: near-zero variance, near-identical vectors)
#       or merely UNINFORMATIVE (a finding)? Q1 put it at chance, 0.533. These need
#       different responses, and nothing has distinguished them yet. Also checks meso/micro,
#       since macro may simply be too coarse for lymphocyte morphology.
#
# D20 — step 2 of the maturity grade is invalid: BCL6 ran BACKWARDS (0.173 in P vs 0.149
#       in S) while MKI67 carried the whole split. Is that a q95 sparsity artefact — the
#       95th percentile is a harsh bar for a rare cell type — or is it real? --stat frac_pos
#       measures the fraction of member cells positive instead, which is sensitive to rare
#       cells. If BCL6 still inverts, the atlas's step 2 does not transfer and should be
#       replaced rather than tuned.
#
#BSUB -J decide
#BSUB -q normal
#BSUB -n 1
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o logs/decide.%J.out
#BSUB -e logs/decide.%J.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=1
source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd "${LS_SUBCWD:-$PWD}"
OUT=/lustre/scratch126/cellgen/lotfollahi/ss69/TLS
mkdir -p "$OUT"

echo "################ D16 — are the image embeddings degenerate? ################"
python - <<'PY'
import h5py, numpy as np, tls_common as tc
for tissue in ("renal_cell_carcinoma", "skin"):
    f = tc.bank_dir / f"{tissue}.h5"
    if not f.exists():
        print(f"{tissue}: no bank"); continue
    print(f"\n--- {tissue} ---")
    with h5py.File(f, "r") as h:
        keys = [k for k in sorted(h.keys()) if "emb" in k]
        for k in keys:
            E = h[k][:4000].astype("float32")
            n = np.linalg.norm(E, axis=1)
            var = E.var(0)
            # cosine similarity between random pairs: ~1.0 means every tile looks the same
            a = E / np.where(n[:, None] > 0, n[:, None], 1)
            idx = np.random.default_rng(0).permutation(len(a))
            cos = float((a[idx[:1000]] * a[idx[1000:2000]]).sum(1).mean())
            print(f"{k:22s} d={E.shape[1]:5d}  |v|={np.median(n):8.3f}  "
                  f"var(med)={np.median(var):.5f}  dead dims={(var == 0).sum():4d}  "
                  f"mean pairwise cos={cos:+.3f}")
print("\nread: dead dims near d, or mean pairwise cos near 1.0, means DEGENERATE (a bug).")
print("      healthy variance with chance AUROC means genuinely UNINFORMATIVE (a finding).")
PY

echo
echo "################ D20 — does BCL6 still invert under frac_pos? ################"
for STAT in q95 frac_pos mean; do
    echo "=================== --stat $STAT ==================="
    python grade_tls_corpus.py --stat "$STAT" --out "$OUT/grades_st_${STAT}.parquet" || echo "FAILED: $STAT"
    echo
done
