"""Run inside the built container to test actual ASAP reads of prepared TIFFs."""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import zarr

with tempfile.TemporaryDirectory(prefix="ht_smoke_", dir="/tmp") as folder:
    root = Path(folder)
    image = zarr.open(str(root / "synthetic.zarr"), mode="w", shape=(3, 2048, 2176), dtype="u1")
    rgb = np.full(image.shape, 255, dtype="u1")
    rgb[:, 128:-128, 128:-128] = np.array([120, 45, 95], dtype="u1")[:, None, None]
    image[:] = rgb
    image.attrs["parameters"] = {"resolution_um_per_px": 0.5}
    subprocess.run([sys.executable, "/runner/preprocess.py", str(root / "synthetic.zarr"), str(root / "prepared")], check=True)
    # Exercise the standard WSI route using the newly written image as its input.
    subprocess.run([sys.executable, "/runner/preprocess.py", str(root / "prepared/image.tif"), str(root / "prepared_wsi"), "--format", "wsi"], check=True)
    small = zarr.open(str(root / "small.zarr"), mode="w", shape=(3, 1024, 1088), dtype="u1")
    small[:] = rgb[:, :1024, :1088]
    small.attrs["parameters"] = {"resolution_um_per_px": 0.5}
    subprocess.run([sys.executable, "/runner/preprocess.py", str(root / "small.zarr"), str(root / "small_prepared")], check=True)
    rejected = subprocess.run([sys.executable, "/runner/preprocess.py", str(root / "small_prepared/image.tif"),
                               str(root / "small_wsi"), "--format", "wsi"], capture_output=True, text=True)
    if rejected.returncode == 0 or "context pyramid" not in rejected.stderr:
        raise RuntimeError("A WSI too small for the context pyramid was not rejected as expected: " + rejected.stderr)
    print("ASAP_ZARR_AND_WSI_PREPROCESSING_PASS")
