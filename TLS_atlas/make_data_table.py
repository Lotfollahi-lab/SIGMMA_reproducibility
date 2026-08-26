"""One-page 'state of the data' table: what any cell-level plan has to survive.

Built for the group meeting. Every number is MEASURED, and the source of each is named in
the SOURCE column of the tables below so nothing here is a remembered figure. Values are
hard-coded on purpose: they come from six different runs and objects, and re-deriving them
would mean re-running all six. Re-check them against the sources when the corpus changes.

Same HTML-to-PDF route as make_auroc_table.py (headless Chrome), so the output prints.

  python make_data_table.py                       # -> docs/state_of_data.pdf
  python make_data_table.py --out /tmp/x.pdf
"""
import argparse
import os
import shutil
import subprocess
import tempfile

CHROME = ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
          "/Applications/Chromium.app/Contents/MacOS/Chromium",
          "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge")

# tissue, sections, aggregates, panel genes, annotation, B cells, patient id, verdict
CANCER = [
    ("CTCL", "—", "375", "253–470 in 16 sec.", "annotated by cs59, not received",
     "?", "0%", "blocked: object pending, small panel"),
    ("renal_cell_carcinoma", "12 annot.", "243", "4,949", "MintFlow <code>level_3_cell_type</code>",
     "yes", "0%", "USABLE — the only one"),
    ("hest_IDC", "—", "180", "?", "none, public HEST", "—", "0%",
     "platform unverified (D8)"),
    ("glioblastoma", "—", "96", "253–470 in 10 sec.",
     "exists, held by Omer's group", "?", "0%", "need the contact; small panel drops it anyway"),
    ("hest_LUAD", "—", "46", "?", "none, public HEST", "—", "0%", "platform unverified (D8)"),
    ("adrenocortical_carcinoma", "—", "28", "4,949", "none — Shadi to annotate", "—", "0%",
     "no annotation"),
    ("hest_PAAD", "—", "19", "?", "none, public HEST", "—", "0%", "platform unverified (D8)"),
    ("hest_SKCM", "—", "10", "?", "none, public HEST", "—", "0%", "platform unverified (D8)"),
]

OUT_OF_SCOPE = [
    ("liver", "41", "in the 2,435", "5,101",
     "<code>L2_annot</code>/<code>L3_annot</code> = &ldquo;Low quality&rdquo; for all 1.8M cells",
     "?", "<b>89%</b>", "the only patient IDs, right disease context"),
    ("skin", "45", "~2.2 / section", "5,000", "<code>lvl5_annotation_new13</code>, 92 levels",
     "<b>80</b> / 910,640", "0%", "T-cell disease — negative control, not a cohort"),
    ("pancreas — fetal (Sam)", "12 allowed", "—", "?",
     "cell type + niche, embargoed to 12 samples", "?", "0%", "FETAL — calibration control"),
    ("pancreas — T1D (Marta)", "—", "—", "?", "preliminary cell types",
     "&ldquo;extremely low&rdquo;", "0%", "UNUSABLE — unpublished, cannot be used for SIGMMA"),
    ("lung", "—", "58 / section", "?", "none, no owner", "—", "0%",
     "with liver, 1,748 of 3,432 regions"),
    ("whole_embryo", "10", "14 total", "?", "none, owner unknown", "—", "0%",
     "impossible by definition — free control"),
    ("pediatric_ovary", "—", "—", "?", "none, owner unknown", "—", "0%", "owner unknown"),
]

HEAD = ["tissue", "sections", "aggregates", "panel genes", "cell annotation",
        "B cells", "patient ID", "what it can do"]

FACTS = [
    ("12", "of 184 sections", "have cell annotation with a real B compartment"),
    ("80", "B cells in 910,640", "in skin, so it cannot carry the B side"),
    ("14", "shared genes", "across the cancer corpus, unless small-panel sections are dropped"),
    ("42%", "of a slide", "is marked &ldquo;aggregate&rdquo; by the current detector"),
]

SOURCES = [
    ("aggregate counts, sections", "<code>pipeline_A_all_stages.ipynb</code> cells 6–11, "
     "2026-08-24 — 998 regions / 134 sections / 8 tissues in cancer scope"),
    ("panel sizes, 14 shared genes", "<code>tls_cells_pca.py</code> job 225324 — 184 sections, "
     "min 253, max 4,949 genes"),
    ("small-panel section counts", "<code>notes/STATUS.md</code> — 37 sections at 253–470 genes: "
     "16 CTCL, 10 GBM, 11 HEST"),
    ("skin annotation and B cells", "<code>results/inspect_skin.md</code> — 910,640 cells, "
     "<code>lvl5_annotation_new13</code>: Bcell 80, Plasma cell 851"),
    ("liver annotation", "<code>results/inspect_liver.md</code> — 1,809,727 cells, "
     "<code>L1_annot</code>: Low quality 1,347,679 / Immune 462,046 / Lymphoid 2"),
    ("ccRCC annotated sections", "<code>results/contrast_vs_raw_rcc.md</code> — 12 sections, "
     "8,638 tiles, 1,385 aggregate"),
    ("42% of a slide", "D27 — section <code>NCBI783</code>: core 11.6%, rim 30.6%, ring 22.9%, "
     "background 34.8%"),
    ("patient ID coverage", "<code>pipeline_A_all_stages.ipynb</code> cell 6 — liver 89.1%, "
     "every other tissue 0.0%"),
]


def rows(data):
    out = []
    for r in data:
        cls = ""
        v = r[7]
        if v.startswith("USABLE"):
            cls = ' class="ok"'
        elif "blocked" in v or "no annotation" in v or "unverified" in v:
            cls = ' class="no"'
        elif "control" in v or "only patient" in v:
            cls = ' class="mid"'
        cells = "".join(f"<td>{c}</td>" for c in r[1:7])
        out.append(f"<tr{cls}><td class='t'>{r[0]}</td>{cells}<td class='v'>{v}</td></tr>")
    return "\n".join(out)


HTML = """<!doctype html><meta charset="utf-8"><title>State of the data</title>
<style>
@page {{ size: A4 landscape; margin: 6mm 8mm; }}
* {{ box-sizing: border-box; margin: 0; padding: 0 }}
body {{ font: 8.2pt/1.24 "Helvetica Neue", Helvetica, Arial, sans-serif; color: #241B2E;
       -webkit-print-color-adjust: exact; print-color-adjust: exact }}
h1 {{ font: bold 15.5pt Georgia, serif; color: #6D2E46; letter-spacing: -.2px }}
.sub {{ font-size: 8.4pt; color: #6E6478; margin-top: 3px }}
.rule {{ height: 1.4px; background: #6D2E46; margin: 4px 0 6px }}
.facts {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 6px; margin-bottom: 7px }}
.fact {{ border: .8px solid #E0D8DE; border-radius: 4px; padding: 5px 8px }}
.fact .n {{ font: 600 13.5pt "SF Mono", Menlo, monospace; color: #B5476A;
            font-variant-numeric: tabular-nums }}
.fact .u {{ font-size: 7.4pt; color: #6E6478; margin-left: 3px }}
.fact .d {{ font-size: 7.6pt; margin-top: 2px; line-height: 1.32 }}
h2 {{ font: 600 7.6pt Georgia, serif; text-transform: uppercase; letter-spacing: .09em;
      color: #6E6478; margin: 7px 0 2px }}
table {{ border-collapse: collapse; width: 100% }}
th {{ font-size: 7.1pt; text-transform: uppercase; letter-spacing: .05em; color: #6E6478;
      font-weight: 600; text-align: left; padding: 0 6px 3px; border-bottom: 1.1px solid #A26769 }}
td {{ padding: 2.3px 6px; border-bottom: .5px solid #EDE7EA; font-variant-numeric: tabular-nums }}
td.t {{ font-family: "SF Mono", Menlo, monospace; font-size: 7.8pt }}
td.v {{ font-size: 7.8pt }}
tr.ok td.v {{ color: #1E6B52; font-weight: 600 }}
tr.no td.v {{ color: #A82F2F }}
tr.mid td.v {{ color: #A8621B }}
code {{ font-family: "SF Mono", Menlo, monospace; font-size: 7.3pt; background: #F4F0F2;
        padding: 0 2px; border-radius: 2px }}
.cols {{ display: grid; grid-template-columns: 1.15fr 1fr; gap: 10px; margin-top: 7px }}
.box {{ border: .8px solid #E0D8DE; border-radius: 4px; padding: 7px 10px }}
.box.warn {{ border-color: #D9A7A7; background: #FDF6F6 }}
.box h3 {{ font: bold 8.3pt Georgia, serif; color: #6D2E46; margin-bottom: 3px }}
.box.warn h3 {{ color: #A82F2F }}
.box p {{ font-size: 7.4pt; margin-bottom: 2.2px; line-height: 1.32 }}
.box p:last-child {{ margin-bottom: 0 }}
.src {{ font-size: 6.4pt; color: #9B96A0; line-height: 1.34; margin-top: 7px;
        border-top: .8px solid #E0D8DE; padding-top: 4px }}
.src b {{ color: #6E6478 }}
</style>
<h1>State of the data</h1>
<div class="sub">What any cell-level plan has to survive &middot; SIGMMA TLS atlas &middot;
2026-08-25 &middot; every figure measured, sources at the foot</div>
<div class="rule"></div>

<div class="facts">{facts}</div>

<h2>In scope under D1 — the eight cancer tissues</h2>
<table><thead><tr>{head}</tr></thead><tbody>{cancer}</tbody></table>

<h2>Out of scope under D1</h2>
<table><thead><tr>{head}</tr></thead><tbody>{oos}</tbody></table>

<div class="cols">
  <div class="box warn">
    <h3>What this rules out</h3>
    <p><b>Composition-based calling cannot run corpus-wide.</b> The agreed caller needs
    cell-type percentages per tile. Those exist for ccRCC and nowhere else with a B
    compartment.</p>
    <p><b>Label transfer cannot rescue it as things stand.</b> Transfer needs a shared gene
    space; the corpus shares 14 genes until the 37 small-panel sections are dropped, and
    dropping them removes most of CTCL and glioblastoma.</p>
    <p><b>The non-cancer autoimmune tissues cannot carry the B side.</b> Skin (atopic
    dermatitis, psoriasis): ~40,000 T cells and 80 B cells. T1D pancreas, independently, from
    its owner: TLS very rare, B cell detection extremely low. Two tissues, same finding.</p>
  </div>
  <div class="box">
    <h3>What it leaves</h3>
    <p><b>Fit on ccRCC, apply by markers elsewhere.</b> Calibrate composition + organisation
    markers (<code>CR2</code>, <code>FCER2</code>, <code>CXCL13</code>, <code>CXCR5</code>,
    <code>PDCD1</code>) where both exist, run a marker-only version on the rest, and use
    ccRCC to measure what dropping the composition half costs.</p>
    <p><b>Two free controls.</b> <code>whole_embryo</code> and fetal <code>pancreas</code>:
    a caller that finds TLS there is too loose.</p>
    <p><b>One decision to make.</b> Liver is out of scope, yet it is the only tissue with
    patient IDs (89%) and the only chronic inflammatory context. Does the corpus open up?</p>
  </div>
</div>

<div class="src">{src}</div>
"""


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="docs/state_of_data.pdf")
    a = p.parse_args()

    html = HTML.format(
        facts="\n".join(f'<div class="fact"><span class="n">{n}</span>'
                        f'<span class="u">{u}</span><div class="d">{d}</div></div>'
                        for n, u, d in FACTS),
        head="".join(f"<th>{h}</th>" for h in HEAD),
        cancer=rows(CANCER), oos=rows(OUT_OF_SCOPE),
        src=" &nbsp;·&nbsp; ".join(f"<b>{k}:</b> {v}" for k, v in SOURCES))

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    hout = os.path.splitext(a.out)[0] + ".html"
    open(hout, "w").write(html)
    print(f"wrote {hout}")

    chrome = next((c for c in CHROME if os.path.exists(c)), shutil.which("chromium"))
    if not chrome:
        print(f"no Chrome found — open {hout} and print to PDF")
        return
    subprocess.run([chrome, "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={a.out}", f"file://{os.path.abspath(hout)}"],
                   check=True, capture_output=True)
    d = open(a.out, "rb").read()
    print(f"wrote {a.out} — {d.count(b'/Type /Page') - d.count(b'/Type /Pages')} page(s), "
          f"{len(d)//1024} KB")


if __name__ == "__main__":
    main()
