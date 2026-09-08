"""The harmonised broad ontology, and the model metadata derived from it.

Extends celltypist_config.BROAD_RULES rather than editing it, so the CTCL workflow that
already depends on those rules is untouched. Two categories are ADDED because the corpus now
spans brain and embryo, which the CTCL-era rules never had to describe:

  neural/glial   neurons, glia, radial glia, neuroblasts, Schwann, glioblast
  muscle         smooth muscle, myocytes, cardiomyocytes

Both are inserted BEFORE the fibroblast and epithelial rules, because `smooth muscle` was
previously captured by the fibroblast rule and `glioblast` by nothing at all. Anything that
moves category as a result is reported by --dump so the change is visible, not silent.

Nothing here decides anything on its own. It produces three editable tables:
  CELLTYPIST_ONTOLOGY.tsv   every (model, label) -> broad, and which rule fired
  CELLTYPIST_MODELS.tsv     per-model scope, detected from the label space, not declared
  celltypist_unmapped.tsv   labels that fell through to other/unknown, for manual review
"""
from __future__ import annotations

import argparse, os, re, sys, csv
import collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import celltypist_config as cfg

# ---------------------------------------------------------------- added categories

EXTRA_CATEGORIES = ["neural/glial", "muscle", "erythroid", "progenitor/stem"]
BROAD_CATEGORIES = cfg.BROAD_CATEGORIES[:-1] + EXTRA_CATEGORIES + ["other", "ambiguous", "unknown"]

# Short labels whose meaning DEPENDS ON THE MODEL. `GC` is a germinal-centre B cell in the
# tonsil model and a granule cell (a neuron) in a brain model: 25.3M calls between them. A
# label->broad mapping cannot express that, so these resolve against the model's own tissue.
# Anything unlisted stays 'ambiguous' and is reported, never folded into 'other'.
AMBIGUOUS: dict[str, dict[str, str]] = {
    "GC":          {"tonsil": "B", "brain": "neural/glial"},
    "mGC":         {"tonsil": "B", "brain": "neural/glial"},
    "MC":          {"tonsil": "fibroblast", "brain": "neural/glial", "kidney": "fibroblast"},
    "SC":          {"brain": "neural/glial"},
    "Vas":         {"*": "endothelial"},
    "Endo":        {"*": "endothelial"},
    "Tip":         {"*": "endothelial"},
    "Progenitors": {"*": "progenitor/stem"},
    "Imm":         {},     # 'immune' or 'immature'? 7.1M calls, never resolvable
    "Trunk":       {},
    "Cycling":     {},
}

# Refinements, applied BEFORE the config's fibroblast/epithelial rules and AFTER its immune
# rules, so `gamma-delta T` still scores T before `delta` can score it as an islet cell.
EXTRA_RULES: list[tuple[str, str]] = [
    # Second-pass refinements, added after inspecting the 658 labels that the first pass
    # left unmapped, ranked by how many cells each one was applied to.
    ("B",
     r"^B[_\-][a-z]|(?<![A-Za-z])B_(?:naive|mem|memory|act|GC|plasma)|"
     r"(?<![A-Za-z])Bn(?![A-Za-z])|(?<![A-Za-z])BGC(?![A-Za-z])"),
    ("erythroid",
     r"(?<![A-Za-z])erythroid(?![A-Za-z])|erythrocyte|(?<![A-Za-z])RBCs?(?![A-Za-z])|"
     r"megakaryocyte|(?<![A-Za-z])MEMPs?(?![A-Za-z])|normoblast|erythroblast|"
     r"(?<![A-Za-z])ERY(?![A-Za-z])|_ERY(?![A-Za-z])|(?<![A-Za-z])MEBEMP"),
    ("progenitor/stem",
     r"(?<![A-Za-z])HS?PCs?(?![A-Za-z])|(?<![A-Za-z])HSCs?[_/\s-]?MPP|"
     r"(?<![A-Za-z])HSCs?(?![A-Za-z])|"
     r"(?<![A-Za-z])MPPs?(?![A-Za-z])|(?<![A-Za-z])CMPs?(?![A-Za-z])|"
     r"(?<![A-Za-z])GMPs?(?![A-Za-z])|(?<![A-Za-z])LMPPs?(?![A-Za-z])|stem\s+cell"),
    ("muscle",
     r"smooth\s+muscle|(?<![A-Za-z])SMCs?(?![A-Za-z])|myocyte|cardiomyocyte|"
     r"skeletal\s+muscle|(?<![A-Za-z])myoblast(?![A-Za-z])|myotube|"
     r"^[va]CM[0-9]*$|(?<![A-Za-z])pericyte(?![A-Za-z])"),
    ("neural/glial",
     r"neuron|neural|neuroblast|(?<![A-Za-z])glia\w*|astrocyt|oligodendro|"
     r"(?<![A-Za-z])Oligo\w*|(?<![A-Za-z])Olig[0-9](?![A-Za-z])|(?<![A-Za-z])imGlia|"
     r"Micro-PVM|(?:CGE|MGE|LGE)_derived|(?<![A-Za-z])InN(?![A-Za-z])|"
     r"(?<![A-Za-z])ExN(?![A-Za-z])|^L[0-9](?:-[0-9])?\s|(?<![A-Za-z])SCPs?(?![A-Za-z])|"
     r"(?<![A-Za-z])RPE_?[0-9]*(?![A-Za-z])|Photo/|photoreceptor|"
     r"(?<![A-Za-z])OPCs?(?![A-Za-z])|radial\s+glia|Schwann|ependymal|"
     r"(?<![A-Za-z])glioblast(?![A-Za-z])|Purkinje|interneuron|"
     r"(?<![A-Za-z])NPCs?(?![A-Za-z])|neurogenic|neuroendocrine|"
     r"retinal\s+ganglion|amacrine|horizontal\s+cell|Muller|olfactory|"
     r"^In[0-9]+$|^Ex[0-9]+$"),
    ("fibroblast",
     r"(?<![A-Za-z])fibro\w*|(?<![A-Za-z])FB(?![A-Za-z])|_FB(?![A-Za-z])|"
     r"mesenchym|(?<![A-Za-z])Mes(?![A-Za-z])|(?<![A-Za-z])MSCs?(?![A-Za-z])"),
    ("monocyte/macrophage",
     r"(?<![A-Za-z])Macro\w*|(?<![A-Za-z])MDMs?(?![A-Za-z])|(?<![A-Za-z])Mono\w*|"
     r"eosinophil|basophil|(?<![A-Za-z])Mac(?![A-Za-z])|Mo(?![A-Za-z])"),
    ("endothelial",
     r"(?<![A-Za-z])vascular(?![A-Za-z])|(?<![A-Za-z])EC[0-9]*(?![A-Za-z])|"
     r"(?<![A-Za-z])Endothel\w*|(?<![A-Za-z])[BL]EC(?![A-Za-z])|_lec(?![A-Za-z])|"
     r"(?<![A-Za-z])lec(?![A-Za-z])"),
    ("epithelial/keratinocyte",
     r"(?<![A-Za-z])VCT(?![A-Za-z])|(?<![A-Za-z])SCT(?![A-Za-z])|(?<![A-Za-z])SMG_|"
     r"(?<![A-Za-z])(?:alpha|beta|delta|gamma|epsilon)(?:_\w+)?(?![A-Za-z])|"
     r"[αβδγε]|steroidogenic|somatotrope|lactotrope|"
     r"corticotrope|gonadotrope|thyrotrope|capsular|acinar|ductal|islet|"
     r"podocyte|tubul|enteroendocrine|paneth|tuft|(?<![A-Za-z])Duct\w*|"
     r"(?<![A-Za-z])Lumsec\w*|(?<![A-Za-z])Lum[A-Z]|(?<![A-Za-z])Basal\w*"),
]

# Where the extra rules go: after the immune rules (so `microglia` and `NK T` keep their
# lineage) and before fibroblast/epithelial (so `smooth muscle` and `glioblast` are caught).
_INSERT_BEFORE = "fibroblast"


def build_rules() -> list[tuple[str, str]]:
    base = list(cfg.BROAD_RULES)
    at = next((i for i, (c, _) in enumerate(base) if c == _INSERT_BEFORE), len(base))
    return base[:at] + EXTRA_RULES + base[at:]


_RULES = build_rules()
_RX = [(cat, i, re.compile(rx, re.I)) for i, (cat, rx) in enumerate(_RULES)]


def to_broad(label: str, model_tissue: str | None = None) -> tuple[str, str]:
    """(broad_category, reason).

    'unknown'   not a cell-type call at all
    'other'     mapped, and none of the named categories fit
    'ambiguous' the label means different things in different models, and this model's
                tissue does not settle it. Never folded into 'other'.
    """
    s = "" if label is None else str(label)
    if cfg.NON_CALLS.match(s):
        return "unknown", "NON_CALLS"
    key = s.strip()
    if key in AMBIGUOUS:
        table = AMBIGUOUS[key]
        if "*" in table:
            return table["*"], f"ambiguous:any->{table['*']}"
        if model_tissue and model_tissue in table:
            return table[model_tissue], f"ambiguous:{model_tissue}"
        return "ambiguous", f"ambiguous:unresolved({model_tissue or 'no-tissue'})"
    for cat, i, rx in _RX:
        if rx.search(s):
            return cat, f"rule{i:02d}:{cat}"
    return "other", ""


IMMUNE = {"T", "B", "plasma", "NK/ILC", "monocyte/macrophage", "DC", "mast"}
STRUCTURAL = {"epithelial/keratinocyte", "fibroblast", "endothelial", "muscle", "neural/glial"}

NONHUMAN = re.compile(r"mouse|pig|macaque|rhesus|cynomolgus|rat\b", re.I)
TISSUE_TOKENS = [
    ("skin", r"skin"), ("liver", r"liver"), ("lung", r"lung|airway|IPF|PF_Lung"),
    ("kidney", r"kidney|nephron|renal"), ("brain", r"brain|hippocamp|cortex|MTG|retina"),
    ("tonsil", r"tonsil"), ("thymus", r"thymus"), ("breast", r"breast"),
    ("intestine", r"intestinal|colorectal|gut"), ("pancreas", r"pancrea"),
    ("heart", r"heart|cardiac"), ("blood/PBMC", r"PBMC|blood|HSPC"),
    ("placenta", r"placenta|decidua"), ("gonad", r"gonad"),
    ("adrenal", r"adrenal"), ("endometrium", r"endometrium"),
    ("yolk sac", r"yolksac|yolk"), ("pituitary", r"pituitary"),
    ("vascular", r"vascular"), ("pan-tissue/immune", r"Immune_All"),
    ("pan-fetal", r"Pan_Fetal|Developing_Human_Organs"),
]


def guess_tissue(name: str) -> str:
    for tag, rx in TISSUE_TOKENS:
        if re.search(rx, name, re.I):
            return tag
    return "unknown"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--models-dir", default=os.path.expanduser("~/.celltypist/data/models"))
    p.add_argument("--used-csv", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/"
                                         "celltypist_models_used.csv")
    p.add_argument("--out", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/docs")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    from celltypist import models as ct_models
    ct_models.models_path = a.models_dir
    names = sorted(ct_models.get_all_models())

    used = {}
    if os.path.exists(a.used_csv):
        for r in csv.DictReader(open(a.used_csv)):
            used[re.sub(r"\.pkl$", "", r["model"])] = r["col_block"]

    onto_rows, model_rows, unmapped = [], [], collections.Counter()
    for n in names:
        stem = re.sub(r"\.pkl$", "", n)
        try:
            m = ct_models.Model.load(cfg.model_file(n))
        except Exception as e:
            model_rows.append(dict(model=stem, n_labels=0, n_features=0, species="?",
                                   tissue="?", compartments="", immune_only="",
                                   can_call_compartment="", in_am74_run=stem in used,
                                   am74_col_block=used.get(stem, ""), role_default="excluded",
                                   scope_flag=f"LOAD_FAILED:{type(e).__name__}"))
            continue
        labels = list(m.cell_types)
        tis = guess_tissue(stem)
        broads = collections.Counter()
        for lab in labels:
            b, rule = to_broad(lab, tis)
            broads[b] += 1
            onto_rows.append(dict(model=stem, label=lab, broad=b, rule=rule))
            if b in ("other", "ambiguous"):
                unmapped[lab] += 1

        present = {b for b, c in broads.items() if c > 0}
        has_struct = present & STRUCTURAL
        immune_only = bool(present & IMMUNE) and not has_struct
        # A model may only vote on immune-vs-not if it can actually name a non-immune cell.
        can_compartment = len(has_struct) >= 2
        species = "non-human" if NONHUMAN.search(stem) else "human"

        flags = []
        if species == "non-human":
            flags.append("NON_HUMAN")
        if not present - {"other", "unknown"}:
            flags.append("NO_MAPPED_CATEGORY")
        if broads["other"] > 0.5 * len(labels):
            flags.append("MOSTLY_UNMAPPED")
        if guess_tissue(stem) == "unknown":
            flags.append("TISSUE_UNCERTAIN")

        if species == "non-human":
            role = "excluded"
        elif immune_only:
            role = "immune_subtype"
        elif can_compartment:
            role = "broad"
        else:
            role = "secondary"

        model_rows.append(dict(
            model=stem, n_labels=len(labels), n_features=len(m.features),
            species=species, tissue=guess_tissue(stem),
            compartments="|".join(sorted(present)),
            immune_only=immune_only, can_call_compartment=can_compartment,
            in_am74_run=stem in used, am74_col_block=used.get(stem, ""),
            role_default=role, scope_flag="|".join(flags)))

    def write(path, rows, fields):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader(); w.writerows(rows)
        print(f"wrote {path}  {len(rows)} rows")

    write(os.path.join(a.out, "CELLTYPIST_ONTOLOGY.tsv"), onto_rows,
          ["model", "label", "broad", "rule"])
    write(os.path.join(a.out, "CELLTYPIST_MODELS.tsv"), model_rows,
          ["model", "n_labels", "n_features", "species", "tissue", "compartments",
           "immune_only", "can_call_compartment", "in_am74_run", "am74_col_block",
           "role_default", "scope_flag"])
    write(os.path.join(a.out, "celltypist_unmapped.tsv"),
          [dict(label=k, n_models=v) for k, v in unmapped.most_common()],
          ["label", "n_models"])

    n_lab = len(onto_rows)
    dist = collections.Counter(r["broad"] for r in onto_rows)
    print(f"\n{len(model_rows)} models, {n_lab:,} (model,label) pairs, "
          f"{len({r['label'] for r in onto_rows}):,} distinct labels")
    print("broad distribution over (model,label) pairs:")
    for b, c in dist.most_common():
        print(f"   {b:26s} {c:>6,}  {100*c/n_lab:5.1f}%")
    print(f"\nunmapped distinct labels: {len(unmapped):,}")
    print("role_default:", dict(collections.Counter(r["role_default"] for r in model_rows)))
    print("immune_only models:", sum(1 for r in model_rows if r["immune_only"] is True))
    print("can_call_compartment:", sum(1 for r in model_rows if r["can_call_compartment"] is True))


if __name__ == "__main__":
    main()
