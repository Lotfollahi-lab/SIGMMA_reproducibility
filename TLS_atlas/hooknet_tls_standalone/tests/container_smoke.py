"""Run inside the built container to test actual ASAP reads of prepared TIFFs."""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import zarr

with tempfile.TemporaryDirectory(prefix="ht_smoke_", dir="/tmp") as folder:
    root = Path(folder)
    image = zarr.open(str(root / "synthetic.zarr"), mode="w", shape=(3, 1024, 1088), dtype="u1")
    rgb = np.full(image.shape, 255, dtype="u1")
    rgb[:, 96:928, 96:992] = np.array([120, 45, 95], dtype="u1")[:, None, None]
    image[:] = rgb
    image.attrs["parameters"] = {"resolution_um_per_px": 0.5}
    subprocess.run([sys.executable, "/runner/preprocess.py", str(root / "synthetic.zarr"), str(root / "prepared")], check=True)
    # Exercise the standard WSI route using the newly written image as its input.
    subprocess.run([sys.executable, "/runner/preprocess.py", str(root / "prepared/image.tif"), str(root / "prepared_wsi"), "--format", "wsi"], check=True)
    print("ASAP_ZARR_AND_WSI_PREPROCESSING_PASS")
