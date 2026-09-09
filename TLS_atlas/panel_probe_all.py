"""Gene panel size for every section of every tissue in the corpus."""
import h5py, csv, collections, os, json

CORPUS = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/corpus_sections_all.csv"
rows, seen = [], set()
for r in csv.DictReader(open(CORPUS)):
    k = (r["tissue"], r["sample_name"])
    if k in seen or not r.get("spatial_h5"):
        continue
    seen.add(k); rows.append(r)

out = collections.defaultdict(list)
for r in rows:
    p = r["spatial_h5"]
    if not os.path.exists(p):
        continue
    try:
        with h5py.File(p, "r") as f:
            n = len(f["var"]["gene_name"])
            c = f["obs"]["cell_id"].shape[0]
    except Exception as e:
        print("FAIL", r["tissue"], r["sample_name"], type(e).__name__); continue
    out[r["tissue"]].append({"section": r["sample_name"], "genes": int(n), "cells": int(c)})

with open("/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/panel_sizes.json", "w") as fh:
    json.dump(out, fh)

print("%-26s %8s %10s  %s" % ("tissue", "sections", "cells", "panel sizes"))
for t in sorted(out, key=lambda x: -sum(s["cells"] for s in out[x])):
    v = out[t]
    pc = collections.Counter(s["genes"] for s in v)
    big = sum(s["cells"] for s in v if s["genes"] >= 4000)
    tot = sum(s["cells"] for s in v)
    print("%-26s %8d %10s  %-38s  >=4000genes: %s (%.0f%%)" %
          (t, len(v), format(tot, ","),
           ", ".join(f"{g}x{n}" for g, n in sorted(pc.items(), reverse=True)[:5]),
           format(big, ","), 100 * big / max(tot, 1)))
