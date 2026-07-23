"""Classify TLS maturation for one section with the shipped YOLO classifiers.

For each detected TLS, crops its whole union bbox from the H&E zarr, saves a PNG,
and runs the two-step classifier: step1 top-1 == Immature -> E-TLS, otherwise
step2 decides Primary (P-TLS) vs Secondary (S-TLS). Runs in the tls_yolo env.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

import tls_common as tc


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--idx", type=int, required=True)
    p.add_argument("--margin", type=int, default=64, help="px margin around bbox")
    p.add_argument("--overwrite", action="store_true")
    args = p.parse_args()
    from ultralytics import YOLO

    df = tc.load_corpus()
    row = df.iloc[args.idx - 1]
    section = row["sample_name"]
    det_pq = tc.out_root / "detections" / f"{section}.parquet"
    out_pq = tc.out_root / "subtypes" / f"{section}.parquet"
    out_pq.parent.mkdir(parents=True, exist_ok=True)
    crop_dir = tc.out_root / "crops" / row["tissue"] / section
    crop_dir.mkdir(parents=True, exist_ok=True)

    if out_pq.exists() and not args.overwrite:
        print(f"[{args.idx}] {section}: subtypes exist, skipping")
        return
    det = pd.read_parquet(det_pq)
    if len(det) == 0:
        pd.DataFrame(columns=["tls_id", "tls_subtype"]).to_parquet(out_pq, index=False)
        print(f"[{args.idx}] {section}: no TLS to subtype")
        return

    he = tc.open_he(row["he_zarr"])
    paths = []
    for r in det.itertuples():
        w = r.x1 - r.x0 + 2 * args.margin
        h = r.y1 - r.y0 + 2 * args.margin
        crop, _, _ = tc.he_crop(he, r.x0 - args.margin, r.y0 - args.margin, w, h)
        png = crop_dir / f"{r.tls_id.replace(':', '_')}.png"
        Image.fromarray(crop).save(png)
        paths.append(str(png))

    m1 = YOLO(str(tc.yolo_step1))
    m2 = YOLO(str(tc.yolo_step2))
    r1 = m1(source=paths, imgsz=640, verbose=False)
    n1 = m1.names

    subtype, c1, lab1 = [], [], []
    mature_idx, mature_paths = [], []
    for i, res in enumerate(r1):
        top = int(res.probs.top1)
        name = n1[top]
        c1.append(float(res.probs.top1conf))
        lab1.append(name)
        if name == "Immature":
            subtype.append("E-TLS")
        else:
            subtype.append(None)  # decided by step2
            mature_idx.append(i)
            mature_paths.append(paths[i])

    c2 = [np.nan] * len(det)
    if mature_paths:
        r2 = m2(source=mature_paths, imgsz=640, verbose=False)
        n2 = m2.names
        for j, res in zip(mature_idx, r2):
            name = n2[int(res.probs.top1)]
            subtype[j] = "P-TLS" if name == "Primary" else "S-TLS"
            c2[j] = float(res.probs.top1conf)

    det = det.copy()
    det["tls_subtype"] = subtype
    det["step1_label"] = lab1
    det["step1_conf"] = c1
    det["step2_conf"] = c2
    det["crop_png"] = paths
    det.to_parquet(out_pq, index=False)
    print(f"[{args.idx}] {section}: {det['tls_subtype'].value_counts().to_dict()} -> {out_pq}",
          flush=True)


if __name__ == "__main__":
    main()
