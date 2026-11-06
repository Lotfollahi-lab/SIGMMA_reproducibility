"""Existing native H&E preprocessing, with paths supplied by the caller.
Scientific writer bodies are unchanged; their hashes are recorded separately.
"""
from pathlib import Path
import argparse
import cv2
import numpy as np
import tifffile
import zarr
from skimage import color
from skimage.filters import threshold_otsu
from skimage.morphology import remove_small_holes, remove_small_objects
base_mpp=.5
n_levels=6
tile=256


def write_image_pyramid(path, img_hwc, mpp):
    # classic multi-page pyramidal tiled TIFF (each level a full IFD): the layout
    # ASAP / openslide read. OME + SubIFDs are NOT recognised by ASAP.
    px_per_cm = 1e4 / mpp
    opts = dict(tile=(tile, tile), photometric="rgb", compression="jpeg")
    with tifffile.TiffWriter(path, bigtiff=True) as tif:
        lvl = img_hwc
        for i in range(n_levels):
            tif.write(lvl, subfiletype=0 if i == 0 else 1,
                      resolution=(px_per_cm / 2 ** i, px_per_cm / 2 ** i),
                      resolutionunit="CENTIMETER", **opts)
            lvl = cv2.resize(lvl, (max(lvl.shape[1] // 2, 1), max(lvl.shape[0] // 2, 1)),
                             interpolation=cv2.INTER_AREA)

def write_mask(path, img_hwc, mask_mpp=2.0, proc_mpp=8.0, min_size=64):
    ds = max(int(round(proc_mpp / base_mpp)), 1)
    small = img_hwc[::ds, ::ds]
    grey = color.rgb2gray(small)
    m = grey < threshold_otsu(grey)
    m = remove_small_objects(m, min_size=min_size)
    m = remove_small_holes(m, area_threshold=min_size)
    up = max(int(round(proc_mpp / mask_mpp)), 1)
    mask = cv2.resize(m.astype(np.uint8), (m.shape[1] * up, m.shape[0] * up),
                      interpolation=cv2.INTER_NEAREST)
    px_per_cm = 1e4 / mask_mpp
    # classic multi-page pyramid (minisblack), the ASAP-readable layout
    with tifffile.TiffWriter(path, bigtiff=True) as tif:
        lvl = mask
        for i in range(3):
            tif.write(lvl, tile=(tile, tile), compression="lzw", photometric="minisblack",
                      subfiletype=0 if i == 0 else 1,
                      resolution=(px_per_cm / 2 ** i, px_per_cm / 2 ** i),
                      resolutionunit="CENTIMETER")
            if min(lvl.shape) < 2 * tile:
                break
            lvl = cv2.resize(lvl, (lvl.shape[1] // 2, lvl.shape[0] // 2),
                             interpolation=cv2.INTER_NEAREST)
    return int(mask.sum())
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--image-zarr',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    cv2.setNumThreads(1)
    image=zarr.open(str(a.image_zarr),mode='r')
    assert len(image.shape)==3 and image.shape[0]==3 and str(image.dtype)=='uint8'
    assert image.attrs['parameters']['resolution_um_per_px']==.5
    a.out.mkdir(parents=True,exist_ok=False)
    rgb=np.moveaxis(np.asarray(image[:]),0,-1)
    write_image_pyramid(str(a.out/'image.tif'),rgb,.5)
    write_mask(str(a.out/'mask.tif'),rgb)
