"""Per-cohort CellTypist configuration: which object, which models, which columns.

One entry per cohort we can actually read. `models` follows the roles in celltypist_config:
the first is the TISSUE reference, then immune broad, then immune fine, then the follicle
reference. A cohort may legitimately have no tissue reference (ccRCC: there is no kidney model
among the 49) or no follicle reference; the runner uses whatever is listed.

Every object is read through its COUNTS layer and normalised here, never through X. X is
log-normalised in CTCL and liver, plain counts in skin, and something else again in ccRCC
(max 821, non-integer). Normalising ourselves from counts is the only way all four are on the
same footing, which is what CellTypist requires.
"""

COHORTS = {
    "CTCL": dict(
        path="/lustre/scratch126/cellgen/lotfollahi/ss69/mf_xe_v2_20260825_3d675be33d.h5ad",
        counts_layer="counts",
        section_col="sample_id",
        manual_col="majority_reference",
        models=["Adult_Human_Skin", "Immune_All_High", "Immune_All_Low", "Cells_Human_Tonsil"],
        n_obs=3_789_030,
    ),
    "liver": dict(
        path=("/lustre/scratch126/cellgen/lotfollahi/zh4/Liver_analysis/Data/"
              "Raw_data_split_QC_scVIfinal_broadscores_overcluster_fixed_L1L2labels_L3final.h5ad"),
        counts_layer="raw_counts",
        section_col="section",
        manual_col="L3_annot",
        models=["Healthy_Human_Liver", "Immune_All_High", "Immune_All_Low", "Cells_Human_Tonsil"],
        n_obs=10_436_039,
    ),
    "renal_cell_carcinoma": dict(
        path="/nfs/team361/cl35/Mintflow/adata_st.h5ad",
        counts_layer="counts",
        section_col="section",
        manual_col="level_3_cell_type",
        # No kidney model exists among the 49 am74 loaded, so there is no tissue reference here.
        models=["Immune_All_High", "Immune_All_Low", "Cells_Human_Tonsil"],
        n_obs=3_092_679,
    ),
    # --- cohorts with no single annotated object. CellTypist needs EXPRESSION, not an
    # annotation, so these run perfectly well; only the manual half of the comparison is
    # missing (or arrives separately, as a csv for adrenocortical).
    "glioblastoma": dict(
        # gd11's per-section h5ads. The `_with_visium_niches` copies are excluded per
        # DATA_INVENTORY; obs carries `predictions`, which is the label-transfer annotation.
        files_glob="/lustre/scratch126/cellgen/lotfollahi/ms83/gbm/xenium/*.h5ad",
        files_exclude="_with_visium_niches",
        counts_layer=None,          # no layers; X is the only matrix
        section_from="filename",
        section_col=None,
        manual_col="predictions",
        models=["Developing_Human_Brain", "Immune_All_High", "Immune_All_Low"],
        n_obs=None,
    ),
    "adrenocortical_carcinoma": dict(
        from_corpus="adrenocortical_carcinoma",
        counts_layer=None,
        # dj16 stores X as log1p of RAW counts, NOT log1p(CP10K): expm1 row sums track
        # obs.total_counts (median 525 vs 537) and the smallest value is 0.693 = log1p(1).
        # Feeding that to CellTypist unchanged would scale cells by library size, not type,
        # so counts are recovered with expm1 and renormalised like every other cohort.
        x_transform="log1p_counts",
        var_key="gene_name",
        section_from="corpus",
        section_col=None,
        manual_col=None,            # broad labels live in a separate csv, joined downstream
        models=["Fetal_Human_AdrenalGlands", "Immune_All_High", "Immune_All_Low"],
        n_obs=2_020_107,
    ),
    "pediatric_ovary": dict(
        from_corpus="pediatric_ovary",
        counts_layer=None,
        # dj16 stores X as log1p of RAW counts, NOT log1p(CP10K): expm1 row sums track
        # obs.total_counts (median 525 vs 537) and the smallest value is 0.693 = log1p(1).
        # Feeding that to CellTypist unchanged would scale cells by library size, not type,
        # so counts are recovered with expm1 and renormalised like every other cohort.
        x_transform="log1p_counts",
        var_key="gene_name",
        section_from="corpus",
        section_col=None,
        manual_col=None,            # no manual annotation exists for this cohort at all
        models=["Developing_Human_Gonads", "Immune_All_High", "Immune_All_Low",
                "Cells_Human_Tonsil"],
        n_obs=6_378_731,
    ),
    "skin": dict(
        path=("/lustre/scratch126/cellgen/lotfollahi/mm58/gplearner_reproducibility/"
              "05_gpfinder/skin/data/adata_xenium.h5ad"),
        counts_layer="counts",
        section_col="sample_id",
        manual_col="lvl5_annotation_new13",
        models=["Adult_Human_Skin", "Immune_All_High", "Immune_All_Low", "Cells_Human_Tonsil"],
        n_obs=910_640,
    ),
}

import os

# celltypist's own default location. 61 models, and still no kidney model in it.
MODEL_DIR = os.path.expanduser("~/.celltypist/data/models")
OUT_DIR = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/celltypist_cohorts"
CORPUS_CSV = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/corpus_sections_all.csv"
CHUNK = 100_000
