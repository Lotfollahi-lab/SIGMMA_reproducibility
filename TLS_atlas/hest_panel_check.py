"""Can the HEST sections carry the archetype's seven lymphoid features?

The HEST-1k paper (Jaume et al., NeurIPS 2024 D&B) settles D8: the `hest_*` sections are
**Xenium**, not Visium. Only 10 of HEST's 1,229 samples are imaging-based (0.8%), and its
Appendix names them one by one - breast IDC, pancreas, skin, lung - which is exactly our
eleven `hest_*` rows. So they are one segmented cell per row, and cell-level composition is
possible in principle.

In principle is not in practice. D36 reduced the archetype to seven lymphoid composition
fractions (frac_B, frac_T, frac_plasma, frac_lymphoid, frac_NK_ILC, logit_B_over_T,
frac_plasma_of_lymphoid). Every one of them needs B separated from T. HEST's own cell labels
are CellViT's five classes - neoplastic, stromal, normal epithelial, inflammatory, necrotic -
and `inflammatory` does not split B from T, so the labels are useless here and the call has to
come from the panel.

Hence this: does each hest_* section's gene panel carry enough markers to call B, T and plasma
ourselves? Those panels hold 272-470 genes against 4,043-4,949 for the Sanger sections, so the
answer is not obvious.

If yes, breast IDC (4 sections) and pancreas (3 sections) are **two organs the archetype has
never seen**, already downloaded, with no permission to request and nobody to email. That
makes them the cheapest external test available.

  python hest_panel_check.py
"""
import argparse

import h5py
import pandas as pd

import tls_common as tc

# The minimum needed to call the three lineages the archetype is built from. Split by
# lineage, because a panel that resolves T but not B still cannot produce logit_B_over_T,
# and that is the feature carrying the archetype.
MARKERS = {
    "B":      ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "TNFRSF13C", "PAX5", "CR2"],
    "T":      ["CD3D", "CD3E", "CD3G", "CD2", "TRAC", "CD8A", "CD4", "IL7R", "FOXP3"],
    "plasma": ["MZB1", "DERL3", "JCHAIN", "XBP1", "TNFRSF17", "IGHG1", "SDC1"],
    "NK_ILC": ["NKG7", "GNLY", "KLRD1", "NCAM1", "KIT"],
    # Not features, but they decide whether a follicle can be called at all.
    "TLS":    ["CXCL13", "CCL19", "CCL21", "CR2", "LTB", "SELL"],
}


def genes_of(path):
    """Gene names from a preprocessed spatial h5, without loading the matrix."""
    with h5py.File(path, "r") as f:
        for key in ("var/_index", "var/gene_ids", "var/features", "var/gene_name"):
            if key in f:
                v = f[key][:]
                return {(x.decode() if isinstance(x, bytes) else str(x)).upper() for x in v}
        raise KeyError(f"no var index in {path}; keys were {list(f.get('var', {}).keys())}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tissue-prefix", default="hest_")
    a = p.parse_args()

    df = tc.load_corpus()
    sub = df[df["tissue"].str.startswith(a.tissue_prefix) & df["spatial_h5"].notna()]
    if sub.empty:
        raise SystemExit(f"no sections with tissue starting {a.tissue_prefix!r} and a spatial_h5")

    rows = []
    for _, r in sub.iterrows():
        try:
            g = genes_of(r["spatial_h5"])
        except Exception as e:
            print(f"!! {r['sample_name']}: {e}")
            continue
        row = {"sample_name": r["sample_name"], "tissue": r["tissue"], "n_genes": len(g)}
        for lin, ms in MARKERS.items():
            hit = [m for m in ms if m in g]
            row[lin] = len(hit)
            row[f"{lin}_genes"] = ",".join(hit)
        rows.append(row)

    out = pd.DataFrame(rows)
    show = ["sample_name", "tissue", "n_genes"] + list(MARKERS)
    print("\n" + out[show].to_string(index=False))

    print("\nper lineage, sections with at least one marker:")
    for lin in MARKERS:
        n = int((out[lin] > 0).sum())
        print(f"  {lin:<8} {n:>3} / {len(out)}   markers seen: "
              f"{sorted({g for s in out[f'{lin}_genes'] for g in s.split(',') if g})}")

    usable = out[(out["B"] > 0) & (out["T"] > 0)]
    print(f"\n{len(usable)} of {len(out)} sections can separate B from T, which is what "
          f"logit_B_over_T needs.")
    if len(usable):
        print(usable.groupby("tissue").size().to_string())
        print("\nThose tissues are new organs for the archetype (it has only seen lung, "
              "kidney and skin), already on disk.")
    else:
        print("None. The HEST panels cannot support the archetype features, and HEST's own "
              "CellViT labels stop at `inflammatory`. Look outside HEST.")

    out.to_csv(tc.out_path("hest_panel_check.csv"), index=False)
    print(f"\nwrote {tc.out_path('hest_panel_check.csv')}")


if __name__ == "__main__":
    main()
