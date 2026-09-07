"""Every knob for the CTCL CellTypist workflow, in one file, so nothing is hard-coded downstream.

WHY THE MODELS ARE NOT AN ENSEMBLE. am74 ran ~50 models and took the mode across all of them.
That is wrong twice over. Mechanically it is wrong because the aggregation votes over 147
columns that include 49 of `over_clustering` CLUSTER IDS, which is why `celltypist_label` is
numeric strings and `celltypist_agreement` is 0.3333 = 49/147 everywhere. Biologically it is
wrong because most of the 49 are tissue-, disease-, stage- or species-specific: 11 of them
(hippocampus, retina, pancreatic islet, prefrontal cortex) contain no B, T or plasma class at
all, yet still get a vote on a skin lymphoma.

So models carry ROLES, not equal weight. See MODEL_ROLES.

WHAT IS NOT AVAILABLE, stated up front rather than faked. am74 saved only `predicted_labels`,
`over_clustering` and `majority_voting` per model. **The per-cell probability matrix was never
written**, so a true CellTypist confidence does not exist in these results and cannot be
recovered without rerunning. `CONFIDENCE_SOURCE` below names the proxy actually used and what
it does and does not mean.
"""
from __future__ import annotations

import re

# ---------------------------------------------------------------- paths

CT_DIR = ("/lustre/scratch126/cellgen/lotfollahi/am74/"
          "merged_expression_from_corpus110m_commongenes")
CT_RESULTS = f"{CT_DIR}/celltypist_results"
CTCL_H5AD = ("/lustre/scratch126/cellgen/lotfollahi/ss69/"
             "mf_xe_v2_20260825_3d675be33d.h5ad")

# ---------------------------------------------------------------- models

# Roles, not weights. `primary_broad` decides the compartment, `primary_fine` refines immune
# cells only, `secondary` is recorded but never decides, everything else is kept on disk and
# excluded from the logic. Order inside primary_broad IS the priority order.
MODEL_ROLES = {
    "primary_broad": ["Adult_Human_Skin", "Immune_All_High"],
    "primary_fine":  ["Immune_All_Low"],
    "secondary":     ["Cells_Human_Tonsil"],
}

# Within a cell called immune by the skin model, the immune model outranks it: the skin atlas
# resolves skin structure, not immune states. Outside immune, the skin model wins. This is the
# whole of the broad-annotation priority rule and it lives here so it can be changed.
BROAD_PRIORITY = {
    "immune":     ["Immune_All_High", "Adult_Human_Skin"],
    "non_immune": ["Adult_Human_Skin", "Immune_All_High"],
}

MIN_MODEL_GENE_OVERLAP = 100      # am74's MIN_GENES; models below this were never run


def model_file(name: str) -> str:
    """The name celltypist.annotate wants, which is the filename WITH `.pkl`.

    MODEL_ROLES stores bare names because that is how they read; celltypist resolves models by
    filename and answers `No such file: Adult_Human_Skin` otherwise. Caught by the smoke run
    (job 494888), which is what a smoke run is for.
    """
    n = name.strip()
    return n if n.lower().endswith(".pkl") else f"{n}.pkl"


def resolve_model(wanted: str, available: list[str]) -> str | None:
    """Match a model name loosely, so a `.pkl` suffix or case change does not break the run.

    Tried in order: exact, exact-without-.pkl, case-insensitive, then unique substring. A
    substring that matches more than one model is refused rather than guessed - `Immune_All`
    would otherwise silently pick High or Low depending on dict order, and those two have
    completely different resolutions.
    """
    w = wanted.strip()
    stem = re.sub(r"\.pkl$", "", w, flags=re.I)
    for cand in (w, stem):
        if cand in available:
            return cand
    low = {a.lower(): a for a in available}
    for cand in (w.lower(), stem.lower(), f"{stem.lower()}.pkl"):
        if cand in low:
            return low[cand]
    hits = [a for a in available if stem.lower() in re.sub(r"\.pkl$", "", a, flags=re.I).lower()]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        raise ValueError(f"{wanted!r} matches {len(hits)} models ambiguously: {hits}. "
                         f"Name it exactly.")
    return None


# ---------------------------------------------------------------- broad categories

BROAD_CATEGORIES = [
    "T", "B", "plasma", "NK/ILC", "monocyte/macrophage", "DC", "mast",
    "endothelial", "fibroblast", "epithelial/keratinocyte", "other",
]

# ORDER MATTERS: first match wins. plasma before B (a plasmablast is plasma lineage, and
# `MBC derived IgG+ PC` must not land in B); DC before monocyte/macrophage (`moDC` is a DC);
# NK/ILC before T (`NK T cell` is scored NK here, and that choice is recorded in the output).
#
# Written against the vocabularies actually present: Adult_Human_Skin, Immune_All_High,
# Immune_All_Low, Cells_Human_Tonsil, and Lloyd Steele's 58-level manual CTCL vocabulary.
# Cells_Human_Tonsil is the reason the abbreviations are here - it spells B cells NBC, MBC,
# csMBC, ncsMBC, GCBC, DZ, LZ, PB and PC, none of which contain the token "B cell".
BROAD_RULES: list[tuple[str, str]] = [
    # Tfh/Tfr FIRST. They are T cells that live in a B follicle, so their names carry
    # follicle tokens (`Tfh-LZ-GC`, `GC-Tfh-OX40`, `Tfh T:B border`) and any B rule placed
    # above this would capture them. Caught in testing, not in review.
    ("T",      r"\bTfh\b|\bTfr\b|Tfh[\s_-]|[\s_-]Tfh|PreTfh|non-Tfh"),
    # Transitional states are resolved by HEAD NOUN, and this rule must sit above plasma.
    # `PC committed Light Zone GCBC` is a germinal-centre B cell committing to plasma fate, so
    # it is B; `MBC derived IgG+ PC` is a plasma cell that came from a memory B cell, so it is
    # plasma. Both mention both lineages; the last token says which one it IS. This is a real
    # biological ambiguity, decided here explicitly rather than by rule order by accident.
    ("B",      r"(?<![A-Za-z])(?:GCBC|NBC|n?cs?MBCs?)(?![A-Za-z])\s*$"),
    ("plasma", r"plasma\s*cell|plasmablast|(?<![A-Za-z])PBs?(?![A-Za-z])|"
               r"(?<![A-Za-z])PCs?(?![A-Za-z])|Ig[ADGME]\+?\s*PC|PC precursor"),
    ("B",      r"\bB[\s_-]?cells?\b|\bB[\s_-]?lineage\b|germinal[\s_-]cent|"
               r"follicular\s+B|memory\s+B|naive\s+B|transitional\s+B|"
               r"(?<![A-Za-z])GCBC(?![A-Za-z])|(?<![A-Za-z])n?cs?MBCs?(?![A-Za-z])|"
               r"(?<![A-Za-z])NBC(?![A-Za-z])|(?<![A-Za-z])preGC(?![A-Za-z])|"
               r"(?<![A-Za-z])[DL]Z(?![A-Za-z])|"
               r"\bpro-?B\b|\bpre-?B\b|(?<![A-Za-z])Bcells?(?![A-Za-z])"),
    ("NK/ILC", r"(?<![A-Za-z])NK(?![A-Za-z])|natural\s+killer|"
               r"(?<![A-Za-z])ILC[0-9]?(?![A-Za-z])|(?<![A-Za-z])NKT(?![A-Za-z])|NKp44"),
    ("T",      r"\bT[\s_-]?cells?\b|(?<![A-Za-z])CD[48](?![A-Za-z0-9])|"
               r"(?<![A-Za-z])Tregs?(?![A-Za-z])|(?<![A-Za-z])Th[0-9]+(?![A-Za-z])|"
               r"(?<![A-Za-z])T(?:em|cm|rm|scm)(?![A-Za-z])|(?<![A-Za-z])TRM(?![A-Za-z])|"
               r"(?<![A-Za-z])MAIT(?![A-Za-z])|gamma-?delta|(?<![A-Za-z])gd\s*T|"
               r"thymocyte|T-helper|(?<![A-Za-z])T-(?:Eff|Trans)|(?<![A-Za-z])preT(?![A-Za-z])|"
               r"(?<![A-Za-z])Tc[0-9](?![A-Za-z])|(?<![A-Za-z])Tnaive(?![A-Za-z])|"
               r"(?<![A-Za-z])Th(?![A-Za-z])|(?<![A-Za-z])T(?![A-Za-z])"),
    # `c`/`p`/`a`/`mo` prefixes and trailing digits, because `cDC2: MMP12hi` and `aDC1` are
    # dendritic cells and a plain \bDC\b sees neither. T is deliberately matched BEFORE this,
    # so tonsil's `DC recruiters CD8 T` scores T rather than DC.
    ("DC",     r"(?<![A-Za-z])(?:c|p|a|mo)?DCs?[0-9]*(?![A-Za-z])|dendritic|Langerhans|"
               r"(?<![A-Za-z])MigDC|(?<![A-Za-z])LC(?![A-Za-z])|(?<![A-Za-z])PDC(?![A-Za-z])"),
    ("mast",   r"(?<![A-Za-z])mast(?![A-Za-z])"),
    ("monocyte/macrophage",
               r"macrophage|monocyte|(?<![A-Za-z])Macs?[0-9]*(?![A-Za-z])|"
               r"(?<![A-Za-z])mono(?![A-Za-z])|Kupffer|microglia|(?<![A-Za-z])MNP(?![A-Za-z])|"
               r"myeloid|granulocyte|neutrophil|Slan-like|Hofbauer|myelocyte|promyelocyte"),
    ("endothelial",
               r"endothelial|(?<![A-Za-z])VE[0-9]*(?![A-Za-z])|(?<![A-Za-z])LE(?![A-Za-z])|"
               r"lymphatic|venul|(?<![A-Za-z])Art(?![A-Za-z])|capillar"),
    ("fibroblast",
               r"fibroblast|(?<![A-Za-z])F[0-9](?:/[0-9])?:|stromal|pericyte|"
               r"smooth\s+muscle|(?<![A-Za-z])FRC(?![A-Za-z])|(?<![A-Za-z])MRC(?![A-Za-z])|"
               r"(?<![A-Za-z])FDC(?![A-Za-z])|myofibroblast|(?<![A-Za-z])VSMC(?![A-Za-z])|"
               r"chondro|cartilage|adipocyte"),
    ("epithelial/keratinocyte",
               r"keratinocyte|(?<![A-Za-z])KCs?[0-9]*(?![A-Za-z])|epitheli|"
               r"(?<![A-Za-z])basal(?![A-Za-z])|sebocyte|sweat|hair\s+follicle|"
               r"(?<![A-Za-z])ORS[0-9]*(?![A-Za-z])|melanocyte|Merkel|secretory|ciliated|"
               r"(?<![A-Za-z])AT[12](?![A-Za-z])|club\s+cell|goblet|enterocyte|hepatocyte|"
               r"crypt|surface"),
]

_BROAD_RX = [(cat, re.compile(rx, re.I)) for cat, rx in BROAD_RULES]

# Labels that must NEVER be silently binned. These are quality or placeholder classes, and
# folding them into `other` would inflate agreement by pretending a non-call is a call.
NON_CALLS = re.compile(r"^\s*$|low\s*quality|unassigned|unknown|nonspecific|doublet|"
                       r"^nan$|^none$|^new$|artefact|artifact", re.I)


def to_broad(label: str) -> str:
    """Map any vocabulary's label onto BROAD_CATEGORIES. Returns 'unassigned' for non-calls.

    `other` means "mapped, and it is none of the named compartments". `unassigned` means "not
    a cell type call at all". Keeping them apart is what stops a confusion matrix scoring a
    'Low quality' label as an honest disagreement.
    """
    s = "" if label is None else str(label)
    if NON_CALLS.match(s):
        return "unassigned"
    for cat, rx in _BROAD_RX:
        if rx.search(s):
            return cat
    return "other"


IMMUNE_BROAD = {"T", "B", "plasma", "NK/ILC", "monocyte/macrophage", "DC", "mast"}

# ---------------------------------------------------------------- confidence

# There is no probability matrix in am74's output (see the module docstring). What can be
# derived per model is whether `predicted_labels` survived that model's own majority_voting
# over its over_clustering clusters. A cell whose label was overturned by its own cluster is
# less stable than one that was not. That is a STABILITY flag, not a probability, and it must
# never be compared across models as if it were calibrated.
CONFIDENCE_SOURCE = "predicted_vs_majority_voting_stability"
CONFIDENCE_IS_A_PROBABILITY = False
LOW_CONFIDENCE_THRESHOLD = 0.5      # fraction of primary models that must agree at broad level

# ---------------------------------------------------------------- column names

COLS = {
    "manual":            "manual_celltype",
    "manual_broad":      "manual_broad",
    "broad":             "celltypist_broad",
    "fine":              "celltypist_fine",
    "model_broad":       "celltypist_model_broad",
    "model_fine":        "celltypist_model_fine",
    "tonsil":            "celltypist_tonsil",
    "confidence":        "celltypist_confidence",
    "agree_broad":       "manual_celltypist_agree_broad",
    "final":             "final_celltype",
    "final_reason":      "final_celltype_reason",
    "marker_warning":    "annotation_marker_warning",
    "cluster":           None,        # auto-detected; see find_cluster_col()
}

# Source columns in the CTCL object. Set by inspection, not guessed: `majority_reference` is
# the only populated cell type column - ann_l0/l1/l4/l5_ref are all empty (0 categories).
CTCL_MANUAL_COL = "majority_reference"
CTCL_SAMPLE_COL = "sample_id"
CTCL_CELL_COL = "cell_id"
CTCL_CLUSTER_CANDIDATES = ("leiden_9.0_1", "leiden_L3", "leiden", "leiden_res1", "cluster")

# ---------------------------------------------------------------- final annotation

# Transparent, ordered rules. Each returns a (label, reason) and the FIRST that fires wins.
# Reasons are the vocabulary the user asked for, so every final call is traceable to a rule.
FINAL_REASONS = (
    "manual_celltypist_agreement",   # both agree at broad level: keep manual wording
    "manual_CTCL_override",          # malignant-T territory: manual wins by policy
    "skin_model",                    # no manual label; skin model supplied the compartment
    "immune_model",                  # no manual label; immune model supplied it
    "manual_review_required",        # disagreement with no rule to settle it
)

# CTCL's malignant compartment. CellTypist cannot call malignancy, and a malignant CTCL T cell
# is routinely labelled CD4 memory / Treg-like / TRM by it. So within these manual labels the
# manual annotation is preferred BY POLICY, and the disagreement is reported rather than
# resolved. Editing this set is how you change that policy.
CTCL_MALIGNANT_MANUAL = {
    "T", "Th", "Tc1", "Tc2", "Treg", "Tnaive", "Th/TRM prolif", "TRM_IL13+",
    "Th_PPARGhi", "Treg_LRRC32+", "Treg/Tnaive_prolif",
}
# Lineage and malignancy are separate axes and are never merged into one label.
MALIGNANCY_COL = "malignancy"          # preserved if present; never written by this workflow
MALIGNANCY_EVIDENCE_COLS = ("malignancy", "TCR", "tcr_clone", "cnv_status", "infercnv",
                            "clone", "malignant")

# ---------------------------------------------------------------- markers

# FLAGS ONLY. These never override an annotation and never build a classifier; they mark a
# cell whose broad call has no supporting marker expression, for a human to look at.
MARKERS = {
    "T":                      ["CD3D", "CD3E", "TRBC1", "TRBC2", "CD2"],
    "B":                      ["MS4A1", "CD79A", "CD37", "CD74", "CD19"],
    "plasma":                 ["JCHAIN", "MZB1", "DERL3", "TNFRSF17"],
    "NK/ILC":                 ["NKG7", "GNLY", "PRF1", "GZMB", "KLRD1"],
    "monocyte/macrophage":    ["LYZ", "TYROBP", "FCER1G", "CD68", "FCGR3A"],
    "DC":                     ["FCER1A", "CLEC10A", "CD1C", "CLEC9A", "LAMP3"],
    "mast":                   ["TPSAB1", "TPSB2", "CPA3", "KIT"],
    "fibroblast":             ["COL1A1", "COL1A2", "DCN", "COL3A1"],
    "endothelial":            ["PECAM1", "EMCN", "VWF", "KDR"],
    "epithelial/keratinocyte": ["KRT5", "KRT14", "KRT1", "KRT10", "EPCAM"],
}
MARKER_MIN_FRACTION = 0.10   # flag if under this fraction of a broad group expresses any marker
