"""Build SIGMMA embedding-bank h5 files for the two tissues dj16's bank omits:
CTCL and adrenocortical_carcinoma.

Thin wrapper around dj16's scripts/cross_tissue_extract_patches.py. It registers
the two missing tissues in that module's manifest dicts (mutated in place, so the
TISSUE_BY_NAME alias still holds) and delegates to its main(). Same checkpoint,
config and forward pass as the existing 350-section bank, so the new CTCL.h5 /
adrenocortical_carcinoma.h5 live in the identical embedding space.

CLI is inherited verbatim from cross_tissue_extract_patches (--config, --tissue,
--split, --out_dir, --batch_size, --num_workers, --max_slides); pass --tissue all
to iterate exactly the two tissues below.
"""
import sys

repo = "/nfs/team361/dj16/projects/SIGMMA"
sys.path.insert(0, repo + "/scripts")
sys.path.insert(0, repo)

import cross_tissue_extract_patches as m

dr = m.DATA_ROOT
m.MANIFESTS["CTCL"] = dr / "sanger_CTCL_MANIFEST_test.csv"
m.MANIFESTS["adrenocortical_carcinoma"] = dr / "sanger_adrenocortical_carcinoma_MANIFEST_test.csv"
m.FULL_MANIFESTS["CTCL"] = dr / "sanger_CTCL_MANIFEST.csv"
m.FULL_MANIFESTS["adrenocortical_carcinoma"] = dr / "sanger_adrenocortical_carcinoma_MANIFEST.csv"
m.ALL_TISSUES = ["CTCL", "adrenocortical_carcinoma"]

if __name__ == "__main__":
    sys.exit(m.main() or 0)
