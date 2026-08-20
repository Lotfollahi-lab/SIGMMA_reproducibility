"""Build the one-page AUROC PDF from whatever q1_clf_*.md reports exist.

Reads the reports rather than hard-coding numbers, so re-running after a new sweep
picks the new values up automatically.

  python make_auroc_table.py                       # results/q1 -> docs/q1_auroc_table.pdf
  python make_auroc_table.py --in results/q1 --out docs/q1_auroc_table.pdf

Scales: micro/meso/macro are NOT three tile sizes. The grid is always fov=256 px = 128 um
(tls_common.py). They are three outputs of one multi-scale encoder over the SAME pixels.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

CHROME = ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
          "/Applications/Chromium.app/Contents/MacOS/Chromium",
          "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge")
ARM = {"image": ("H&amp;E only", 512), "st": ("Expression only", 512), "joint": ("Joint — concatenated", 1024)}
ARM_ORDER = ["image", "st", "joint"]
SCALE_ORDER = ["micro", "meso", "macro"]


def parse(path):
    """-> dict(arm, scale, key, logreg, knn15, boost, baselines, n_tiles, n_agg, n_sec, sections)"""
    t = open(path).read()
    key = re.search(r"separability in `([^`]+)`", t)
    if not key:
        return None
    key = key.group(1)
    parts = [k.strip() for k in key.split("+")]
    scale = parts[0].rsplit("_", 1)[-1]
    arm = "joint" if len(parts) > 1 else ("image" if parts[0].startswith("image") else "st")
    d = {"arm": arm, "scale": scale, "key": key}
    for clf in ("logreg", "knn15", "boost"):
        m = re.search(rf"\|\s*`{clf}`\s*\|[^|]*\|\s*([0-9.]+)\s*\|", t)
        d[clf] = float(m.group(1)) if m else None
    d["baselines"] = {}
    for name, pat in (("label", r"lymphoid fraction[^|]*\|\s*([0-9.]+)"),
                      ("mintflow", r"MintFlow TLS module score\s*\|\s*([0-9.]+)"),
                      ("density", r"cell density only\s*\|\s*([0-9.]+)")):
        m = re.search(pat, t)
        if m:
            d["baselines"][name] = float(m.group(1))
    m = re.search(r"\*\*([\d,]+) tiles, ([\d,]+) aggregate, (\d+) sections\*\*", t)
    if m:
        d["n_tiles"], d["n_agg"], d["n_sec"] = (int(x.replace(",", "")) for x in m.groups())
    m = re.search(r"\|\s*\*\*SIGMMA[^|]*\|\s*[0-9.]+\s*\|\s*(\d+)\s*\|", t)
    d["folds"] = int(m.group(1)) if m else None
    d["sections"] = [(s, int(a.replace(",", "")), int(b.replace(",", "")), float(c))
                     for s, a, b, c in re.findall(
                         r"- `([^`]+)`: ([\d,]+) tiles, ([\d,]+) aggregate \(([\d.]+)%\)", t)]
    return d


def fmt(v):
    return f"{v:.3f}" if isinstance(v, float) else '<span class="dim">—</span>'


def build_html(runs, css):
    scales = [s for s in SCALE_ORDER if any(r["scale"] == s for r in runs)]
    multi = len(scales) > 1
    by = {(r["arm"], r["scale"]): r for r in runs}
    any_run = runs[0]

    # column maxima across all SIGMMA rows, for highlighting
    best = {c: max((r[c] for r in runs if r[c] is not None), default=None)
            for c in ("logreg", "knn15", "boost")}

    rows = []
    for arm in ARM_ORDER:
        got = [(s, by[(arm, s)]) for s in scales if (arm, s) in by]
        if not got:
            continue
        label, dims = ARM[arm]
        rows.append(f'<tr class="grp"><td colspan="{8 if multi else 7}">{label} '
                    f'&nbsp;<span style="text-transform:none;font-weight:400">'
                    f'{"across the three encoder scales" if multi else ""}</span></td></tr>')
        for s, r in got:
            vals = [r["logreg"], r["knn15"], r["boost"]]
            top = max([v for v in vals if v is not None], default=None)
            cells = ""
            for c in ("logreg", "knn15", "boost"):
                v = r[c]
                cls = "n"
                if v is not None and best[c] is not None and abs(v - best[c]) < 1e-9:
                    cls += " best"
                cells += f'<td class="{cls}">{fmt(v)}</td>'
            delta = (r["boost"] - r["logreg"]) if (r["boost"] and r["logreg"]) else None
            dtxt = f'{delta:+.3f}' if delta is not None else "—"
            dcls = "best" if (delta is not None and delta > 0.15) else ""
            scell = f'<td class="sc">{s}</td>' if multi else ""
            rows.append(
                f'<tr><td class="l"><span class="rep">{r["key"].replace("+", "+<wbr>")}</span></td>'
                f'{scell}<td>{dims}</td>{cells}'
                f'<td class="n">{fmt(top)}</td><td class="{dcls}">{dtxt}</td></tr>')

    b = any_run["baselines"]
    span = 2 if multi else 1
    base = ""
    for nm, note in (("label", "Sanity ceiling — confirms the tile-joining and fold wiring are correct, nothing more."),
                     ("mintflow", "A curated marker panel: CXCL13, CCR7, LTA, CXCR5, CD8A, CD4, CCL19, CD79A, MS4A1, CD3E."),
                     ("density", "At chance. So none of the above is the trivial result “aggregates simply contain more cells”.")):
        if nm not in b:
            continue
        nice = {"label": "lymphoid fraction <span class=\"dim\">(the label itself)</span>",
                "mintflow": "MintFlow 10-gene TLS module score",
                "density": "cell density alone <span class=\"dim\">(n cells in tile)</span>"}[nm]
        base += (f'<tr><td class="l" colspan="{span}">{nice}</td><td>1</td>'
                 f'<td class="n">{b[nm]:.3f}</td><td class="dim">—</td><td class="dim">—</td>'
                 f'<td class="dim">—</td><td class="dim">—</td></tr>')

    secs = sorted(any_run["sections"], key=lambda t: -t[2])
    seclist = ""
    for name, nt, na, pc in secs:
        d = ' class="dim"' if na == 0 else ""
        strong = f"<b>{na} agg</b>" if na > 2 else f"{na} agg"
        seclist += (f'<span{d}><code>{name}</code> &nbsp;{nt:,} tiles, {strong}'
                    f'{f" ({pc}%)" if na else ""}</span><br>')
    # compact one-line form, for the dense (three-scale) layout
    used = [x for x in secs if x[2] > 0]
    secinline = ("<p class=\"note\"><b>Sections:</b> "
                 + " · ".join(f"<code>{n}</code> {a}" for n, _, a, _ in used)
                 + f" · and {len(secs)-len(used)} with none, which cannot form a fold.</p>")

    nsec_used = sum(1 for s in secs if s[2] > 0)
    top2 = sum(s[2] for s in secs[:2])
    scale_note = ("<p><b>micro / meso / macro are not three tile sizes.</b> The tile is always "
                  "256 px = 128 µm. The scale sets the <b>graph receptive field inside that "
                  "tile</b>: cells are gridded into b×b blocks with graph edges allowed only "
                  "<i>within</i> a block — <b>b = 1 macro, 2 meso, 4 micro</b> (SIGMMA §5.2). "
                  "So micro confines message passing to each sixteenth of a tile (fine local "
                  "cell–cell structure); macro lets it span the whole tile.</p>"
                  if multi else "")
    hdr_scale = '<th style="width:6%">scale</th>' if multi else ""
    sub = (f"Leave-one-section-out AUROC · ccRCC · "
           f"{'three encoder scales × ' if multi else ''}three representations × three classifiers · "
           f"identical tiles, labels and folds throughout, so every difference below is the model, "
           f"the representation{' or the scale' if multi else ''} — nothing else. "
           f"AUROC is POOLED out-of-fold where the report provides it.")

    c_label = f"""<div class="card"><h2>How a tile gets its label — and why it is not circular</h2>
<p><span class="k">tile</span>256 px = <b>128 µm</b> square</p>
<p><span class="k">lymphoid</span>B lymphocyte, CD4+ T, CD8+ T, DN T, Plasma cell — from <code>level_3_cell_type</code></p>
<p><span class="k">aggregate</span>lymphoid ÷ labelled cells <b>≥ 0.50</b>, with ≥ 20 labelled cells</p>
<p><b>Labels come from expert cell annotation, never from expression or images.</b> Labelling tiles by
expression and then testing an expression-derived embedding would score high and prove nothing.</p>
{scale_note}</div>"""

    c_test = """<div class="card"><h2>How it is tested</h2>
<p><span class="k">input</span>the tile's embedding vector, nothing else; each 512-block L2-normalised first</p>
<p><span class="k">scaling</span><code>StandardScaler</code>, fitted on the training fold only</p>
<p><span class="k">validation</span><code>LeaveOneGroupOut</code> <b>grouped by section</b> — the model never
tests on a slide it trained on</p>
<p><span class="k">AUROC</span>take one true aggregate tile and one true background tile at random: how often
is the aggregate ranked higher? 0.5 = coin flip, 1.0 = perfect</p></div>"""

    c_caveat = f"""<div class="card warn"><h2>Read with these caveats</h2>
<p><b>Class imbalance is severe and clustered.</b> {any_run['n_agg']} aggregate tiles of
{any_run['n_tiles']:,} ({100*any_run['n_agg']/any_run['n_tiles']:.1f}%), and <b>{top2} of them
({100*top2/any_run['n_agg']:.0f}%) lie in just two sections</b>. {any_run['n_sec']-nsec_used} of the
{any_run['n_sec']} sections contain none at all.</p>
<p><b>Only {any_run['folds']} folds ran</b> — a fold needs both classes present. Every figure is a
{any_run['folds']}-point mean, not a tight estimate.</p>
<p><b>Do not quote AUROCs printed by <code>tile_umap.py</code> before 2026-08-20</b> (H&amp;E 0.976,
ST/joint 0.99): random 5-fold put spatially adjacent tiles of one aggregate in both train and test.
Fixed to leave-one-section-out.</p>{secinline if multi else ""}</div>"""

    c_says = """<div class="card good"><h2>What the table actually says</h2>
<p><b>Both modalities carry the aggregate signal — they encode it with different geometry.</b> Expression
places aggregates along a global linear direction. H&amp;E encodes them as local structure: thresholds and
interactions, invisible to any straight-line rule.</p>
<p><b>Consequence: a linear probe under-reads SIGMMA's image arm.</b> It is the conventional evaluation for a
contrastive embedding, and it is a lower bound, not a measurement. Any downstream analysis should use a
non-linear readout or report both.</p>
<p>This overturned D16, which concluded from the linear probe alone that the H&amp;E embedding did not encode
lymphoid organisation. A separate check confirms the structure is biology, not slide identity: under harmony,
65% of a tile's neighbours come from a different section and aggregate purity still sits at <b>66× chance</b>.</p></div>"""

    c_secs = f"""<div class="card"><h2>Sections used</h2><p class="secs">{seclist}</p>
<p class="note">Sections with no aggregates cannot form a fold.</p></div>"""

    if multi:      # 9 rows of table -> one row of four cards, sections folded into caveats
        cards = f'<div class="cols c4">{c_label}{c_test}{c_caveat}{c_says}</div>'
    else:
        cards = (f'<div class="cols">{c_label}{c_test}{c_caveat}</div>'
                 f'<div class="cols" style="grid-template-columns:1.55fr 1fr">{c_says}{c_secs}</div>')

    return f"""<!doctype html><html><head><meta charset="utf-8"><title>Q1 AUROC</title>
<style>{css}</style></head><body class="{"dense" if multi else ""}">
<h1>Can SIGMMA separate a lymphoid aggregate? — one table</h1>
<div class="sub">{sub}</div><div class="rule"></div>
<table>
<tr><th class="l">Representation</th>{hdr_scale}<th style="width:5%">dims</th>
<th style="width:9%">logreg<br><span class="th2">linear</span></th>
<th style="width:9%">knn15<br><span class="th2">local, no assumption</span></th>
<th style="width:9%">boost<br><span class="th2">non-linear</span></th>
<th style="width:7%">best</th>
<th style="width:8%">boost<br><span class="th2">− logreg</span></th></tr>
{''.join(rows)}
<tr class="grp"><td colspan="{8 if multi else 7}">Baselines — logistic regression only, identical folds</td></tr>
{base}
</table>

{cards}

<div class="foot"><span>Source: <code>q1_separability.py</code> → <code>{len(runs)}</code> reports in
<code>results/q1/</code> · tissue <code>renal_cell_carcinoma</code> · labels <code>level_3_cell_type</code>
from MintFlow <code>adata_st.h5ad</code></span>
<span>Decision D24 (supersedes D16) · TLS_atlas</span></div>
</body></html>"""


CSS = """
@page { size: A4 landscape; margin: 7mm 8mm; }
*{box-sizing:border-box;margin:0;padding:0}
body{font:8.5pt/1.28 "Helvetica Neue",Helvetica,Arial,sans-serif;color:#2B1B2E;
 -webkit-print-color-adjust:exact;print-color-adjust:exact}
h1{font:bold 17pt Georgia,serif;color:#6D2E46;letter-spacing:-.2px}
.sub{font-size:8.3pt;color:#6E6A72;margin-top:2px}
.rule{height:1.6px;background:#6D2E46;margin:4px 0 7px}
table{border-collapse:collapse;width:100%}
th{font-size:7.6pt;text-transform:uppercase;letter-spacing:.5px;color:#6E6A72;font-weight:600;
 text-align:center;padding:0 5px 3px;border-bottom:1.2px solid #A26769}
.th2{font-weight:400;text-transform:none;letter-spacing:0}
th.l,td.l{text-align:left}
td{padding:2.6px 5px;border-bottom:.5px solid #E6DFE2;text-align:center;font-variant-numeric:tabular-nums}
td.n{font-size:10pt;font-weight:600}
td.sc{font-family:"SF Mono",Menlo,monospace;font-size:8pt;color:#6D2E46}
.rep{font-family:"SF Mono",Menlo,monospace;font-size:8pt}
.best{color:#A82F2F;font-weight:700}
.dim{color:#9B96A0}
.grp td{padding:4.5px 5px 1.5px;font-size:7.6pt;text-transform:uppercase;letter-spacing:.5px;
 color:#6E6A72;font-weight:600;border-bottom:none;text-align:left}
.note{font-size:7.6pt;color:#6E6A72;text-align:left}
.cols{display:grid;grid-template-columns:1fr 1fr 1fr;gap:7px;margin-top:7px}
.card{border:.8px solid #E6DFE2;border-radius:4px;padding:5.5px 8px}
.card.warn{border-color:#D9A7A7;background:#FDF6F6}
.card.good{border-color:#A9CDBC;background:#F0F7F4}
.card h2{font:bold 8.5pt Georgia,serif;color:#6D2E46;margin-bottom:4px}
.card.warn h2{color:#A82F2F}.card.good h2{color:#1E6B52}
.card p{font-size:7.6pt;margin-bottom:2.6px}
.card p:last-child{margin-bottom:0}
b{color:#2B1B2E}
.k{display:inline-block;min-width:52px;color:#6E6A72}
.secs{font-size:7.3pt;line-height:1.42}
.foot{margin-top:5px;padding-top:4px;border-top:.8px solid #E6DFE2;font-size:7.4pt;color:#9B96A0;
 display:flex;justify-content:space-between}
code{font-family:"SF Mono",Menlo,monospace;font-size:7.6pt;background:#F4F0F2;padding:0 2px;border-radius:2px}
/* 9-row (three-scale) layout needs to stay on one page */
.dense h1{font-size:15.5pt}
.dense .sub{font-size:7.8pt}
.dense td{padding:1.7px 5px}
.dense td.n{font-size:9.2pt}
.dense .grp td{padding:3.4px 5px 1px}
.dense .cols{gap:6px;margin-top:6px}
.dense .card{padding:4.5px 7px}
.dense .card p{font-size:7.2pt;margin-bottom:2.1px}
.dense .card h2{font-size:8.1pt;margin-bottom:3px}
.dense .secs{font-size:6.9pt;line-height:1.34}
.c4{grid-template-columns:repeat(4,1fr)}
.dense .foot{margin-top:4px;padding-top:3px}
"""


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--in", dest="src", default="results/q1")
    p.add_argument("--out", default="docs/q1_auroc_table.pdf")
    a = p.parse_args()

    files = sorted(glob.glob(os.path.join(a.src, "q1_clf_*.md")))
    runs = [r for r in (parse(f) for f in files) if r and r["logreg"] is not None]
    if not runs:
        sys.exit(f"no parsable q1_clf_*.md in {a.src}")

    print(f"{len(runs)} runs parsed from {a.src}\n")
    print(f"{'key':<40} {'logreg':>8}{'knn15':>8}{'boost':>8}")
    for r in sorted(runs, key=lambda r: (ARM_ORDER.index(r["arm"]), SCALE_ORDER.index(r["scale"]))):
        print(f"{r['key']:<40} {r['logreg']:>8.3f}{r['knn15']:>8.3f}{r['boost']:>8.3f}")

    html = build_html(runs, CSS)
    tmp = os.path.splitext(a.out)[0] + ".html"
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    open(tmp, "w").write(html)

    chrome = next((c for c in CHROME if os.path.exists(c)), shutil.which("chromium"))
    if not chrome:
        print(f"\nno Chrome found — wrote {tmp}, open it and print to PDF")
        return
    subprocess.run([chrome, "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={a.out}", f"file://{os.path.abspath(tmp)}"],
                   check=True, capture_output=True)
    d = open(a.out, "rb").read()
    print(f"\nwrote {a.out} — {d.count(b'/Type /Page') - d.count(b'/Type /Pages')} page(s), "
          f"{len(d)//1024} KB")


if __name__ == "__main__":
    main()
