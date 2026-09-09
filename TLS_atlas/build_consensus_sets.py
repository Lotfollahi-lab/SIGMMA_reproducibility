"""Build the three named, reusable cell sets.

  CONSENSUS_CORE      3 annotations present, >= 2 of them agree on the broad class.
                      The high-confidence set. Manual, naive-49 and context-aware all present.

  CONSENSUS_EXTENDED  >= 2 annotations present, >= 2 of them agree.
                      Strict superset of CORE. Adds cohorts that can never have all three:
                      CTCL (absent from am74's run, proven by fingerprint) and lung (its
                      manual annotation is of different physical sections).

  CONSENSUS_USABLE    the WORKING annotation, not an agreement measure: every cell that has a
                      manual label, PLUS every cell with no manual label where the CellTypist
                      methods agree with each other. Manual is taken as given and never
                      overwritten, per the workflow spec; CellTypist only fills the gaps manual
                      leaves. A cell whose manual label DISAGREES with CellTypist is still
                      included on its manual label - disagreement is a reason to flag a cell,
                      which annotation_comparison_group already does, not to discard a human
                      annotation. This is the set to feed a pipeline.
                      Carries `usable_label` and `usable_source` (manual / celltypist_agreement).

CORE and EXTENDED carry `consensus_broad`, the agreed label, so they are usable directly.
A cell in neither set is one where nothing agreed; it is kept in the per-cohort output with
set_membership = 'none' rather than dropped, so the denominators stay honest.

Cohorts with only ONE annotation (adrenocortical, pediatric ovary) cannot enter either set:
agreement is undefined with a single opinion. They are reported, not silently omitted.
"""
from __future__ import annotations
import os, sys, collections
import numpy as np, pandas as pd

FINAL = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation_final"
NAIVE = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/naive"
CTXD  = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/celltypist_cohorts"
OUT   = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/consensus_sets"

MAN, ALL, CTX = "manual_broad", "celltypist_allmodels_broad", "celltypist_context_broad"
BAD = {"unknown", "other", "ambiguous", "no_consensus", "", "nan", "None"}

COHORTS = ["liver", "renal_cell_carcinoma", "glioblastoma", "skin",
           "CTCL", "lung", "adrenocortical_carcinoma", "pediatric_ovary"]

# Cohorts whose manual annotation exists but does NOT belong to our cells, so it must not be
# treated as an annotation of them. Lung: Duy's cellassign labels are of different physical
# sections (serial cuts from the same blocks; tested by dihedral spatial registration, best
# alignment leaves 1.3% of cells within 1 um, median 8.3 um). Its 390 cell_id "matches" out of
# 1.65M are chance collisions, and left in they put 114 fictitious cells into CONSENSUS_CORE.
MANUAL_NOT_OURS = {"lung"}


def clean(s):
    return s.where(~s.astype(str).isin(BAD)).where(s.notna())


def load(cohort):
    """Assemble whatever annotations exist for a cohort, keeping cell identity."""
    base = os.path.join(FINAL, f"{cohort}.parquet")
    if not os.path.exists(base):
        base = os.path.join(CTXD, f"{cohort}.parquet")
        if not os.path.exists(base):
            return None
    keep = [c for c in ("cell_id", "section", "manual_celltype", MAN, CTX,
                        "celltypist_context_vote_fraction", "celltypist_context_sole_source")
            if c in pd.read_parquet(base, columns=None).columns[:200]]
    d = pd.read_parquet(base, columns=keep)
    d["cohort"] = cohort
    if cohort in MANUAL_NOT_OURS:
        for c in ("manual_celltype", MAN):
            if c in d:
                d[c] = pd.Series(pd.NA, index=d.index, dtype="object")
        print(f"  {cohort}: manual annotation dropped, it is of different physical sections",
              flush=True)
    for c in (MAN, CTX):
        d[c] = clean(d[c]) if c in d else pd.Series(pd.NA, index=d.index, dtype="object")
    nv = os.path.join(NAIVE, f"{cohort}.parquet")
    d[ALL] = pd.Series(pd.NA, index=d.index, dtype="object")
    d["celltypist_allmodels_vote_fraction"] = np.nan
    if os.path.exists(nv):
        n = pd.read_parquet(nv)
        d.loc[n["row"].to_numpy(), ALL] = clean(n[ALL]).to_numpy()
        d.loc[n["row"].to_numpy(), "celltypist_allmodels_vote_fraction"] = \
            n["celltypist_allmodels_vote_fraction"].to_numpy()
    return d


def majority(df):
    """(consensus label, how many of the present annotations back it, how many present)."""
    A = df[[MAN, ALL, CTX]].to_numpy(dtype=object)
    lab = np.full(len(df), None, dtype=object)
    nag = np.zeros(len(df), dtype=np.int8)
    npr = np.zeros(len(df), dtype=np.int8)
    for i, row in enumerate(A):
        vals = [v for v in row if isinstance(v, str)]
        npr[i] = len(vals)
        if not vals:
            continue
        c = collections.Counter(vals)
        best, k = max(sorted(c.items()), key=lambda kv: kv[1])
        nag[i] = k
        if k >= 2:
            lab[i] = best
    return lab, nag, npr


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for cohort in COHORTS:
        d = load(cohort)
        if d is None:
            print(f"skip {cohort}: no table"); continue
        lab, nag, npr = majority(d)
        d["consensus_broad"] = lab
        d["n_agree"] = nag
        d["n_annotations"] = npr
        core = (npr == 3) & (nag >= 2)
        ext = (npr >= 2) & (nag >= 2)
        d["in_consensus_core"] = core
        d["in_consensus_extended"] = ext
        d["set_membership"] = np.where(core, "core", np.where(ext, "extended_only", "none"))

        has_manual = d[MAN].notna().to_numpy()
        ct_agree = (~has_manual) & (d[ALL].notna() & d[CTX].notna() &
                                    (d[ALL] == d[CTX])).to_numpy()
        usable = has_manual | ct_agree
        d["in_consensus_usable"] = usable
        d["usable_label"] = np.where(has_manual, d[MAN].astype(object),
                                     np.where(ct_agree, d[CTX].astype(object), None))
        d["usable_source"] = np.where(has_manual, "manual",
                                      np.where(ct_agree, "celltypist_agreement", "none"))
        d.to_parquet(os.path.join(OUT, f"{cohort}.parquet"), index=False)

        which = []
        if d[MAN].notna().any(): which.append("manual")
        if d[ALL].notna().any(): which.append("allmodels")
        if d[CTX].notna().any(): which.append("context")
        rows.append(dict(cohort=cohort, cells=len(d),
                         annotations_available=";".join(which),
                         n3=int((npr == 3).sum()), n2=int((npr == 2).sum()),
                         n1=int((npr == 1).sum()), n0=int((npr == 0).sum()),
                         core=int(core.sum()), extended=int(ext.sum()),
                         extended_only=int((ext & ~core).sum()),
                         neither=int((~ext).sum()),
                         core_pct=round(100 * core.mean(), 2),
                         extended_pct=round(100 * ext.mean(), 2),
                         usable=int(usable.sum()),
                         usable_manual=int(has_manual.sum()),
                         usable_celltypist=int(ct_agree.sum()),
                         usable_pct=round(100 * usable.mean(), 2)))
        print(f"== {cohort:26s} {len(d):>10,} cells | {';'.join(which)}")
        print(f"   CORE     {int(core.sum()):>10,}  {100*core.mean():5.1f}%")
        print(f"   EXTENDED {int(ext.sum()):>10,}  {100*ext.mean():5.1f}%")
        print(f"   USABLE   {int(usable.sum()):>10,}  {100*usable.mean():5.1f}%"
              f"   (manual {int(has_manual.sum()):,} + celltypist {int(ct_agree.sum()):,})",
              flush=True)

    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(OUT, "consensus_sets_summary.tsv"), sep="\t", index=False)
    tot_c, tot_e, tot = s["core"].sum(), s["extended"].sum(), s["cells"].sum()
    tot_u = s["usable"].sum()
    print(f"\nTOTAL cells {tot:,} | CONSENSUS_CORE {tot_c:,} ({100*tot_c/tot:.1f}%) "
          f"| CONSENSUS_EXTENDED {tot_e:,} ({100*tot_e/tot:.1f}%) "
          f"| CONSENSUS_USABLE {tot_u:,} ({100*tot_u/tot:.1f}%)")
    print(f"  USABLE = {s['usable_manual'].sum():,} manual "
          f"+ {s['usable_celltypist'].sum():,} filled by CellTypist agreement")
    print("\n", s.to_string(index=False))

    comp = []
    for cohort in COHORTS:
        p = os.path.join(OUT, f"{cohort}.parquet")
        if not os.path.exists(p): continue
        d = pd.read_parquet(p, columns=["cohort", "consensus_broad", "in_consensus_core",
                                        "in_consensus_extended"])
        d2 = pd.read_parquet(p, columns=["in_consensus_usable", "usable_label"])
        for setname, m, lab in (("core", d["in_consensus_core"], d["consensus_broad"]),
                                ("extended", d["in_consensus_extended"], d["consensus_broad"]),
                                ("usable", d2["in_consensus_usable"], d2["usable_label"])):
            vc = lab[m].value_counts()
            for k, v in vc.items():
                comp.append(dict(cohort=cohort, set=setname, broad=k, cells=int(v)))
    pd.DataFrame(comp).to_csv(os.path.join(OUT, "consensus_composition.tsv"), sep="\t", index=False)
    print("wrote composition table")


if __name__ == "__main__":
    main()
