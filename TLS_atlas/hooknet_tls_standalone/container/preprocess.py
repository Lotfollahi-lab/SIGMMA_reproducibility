"""Prepare Zarr with the original writer, or WSI using pinned upstream ASAP code."""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

from common import checksum, inspect_inputs, write_json


def load_upstream(name):
    path = Path("/opt/pathology-hooknet-tls/preprocessing") / (name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def prepare_zarr(source, output):
    import cv2
    import numpy as np
    import zarr
    from prepare_he_input import write_image_pyramid, write_mask

    cv2.setNumThreads(1)
    image = zarr.open(str(source), mode="r")
    if len(image.shape) != 3 or image.shape[0] != 3 or str(image.dtype) != "uint8":
        raise ValueError("Zarr must be one uint8 RGB array with shape (3, height, width), not an OME-Zarr group.")
    mpp = image.attrs.get("parameters", {}).get("resolution_um_per_px")
    if mpp != 0.5:
        raise ValueError(f"Zarr requires verified parameters.resolution_um_per_px = 0.5; received {mpp}.")
    if min(image.shape[1:]) < 512:
        raise ValueError("Image is smaller than 512 pixels along one axis; provide a full tissue section.")
    rgb = np.moveaxis(np.asarray(image[:]), 0, -1)
    write_image_pyramid(str(output / "image.tif"), rgb, 0.5)
    foreground = write_mask(str(output / "mask.tif"), rgb)
    if foreground == 0:
        raise ValueError("Otsu tissue mask is empty; inspect the input image before inference.")
    return dict(format="zarr", source_shape=list(image.shape), tissue_mask_foreground_pixels=foreground,
                writers="Original lab Zarr writer functions; unchanged", coordinate_mapping="Native pixels; no resampling")


def prepare_wsi(source, output):
    import multiresolutionimageinterface as mir

    image = mir.MultiResolutionImageReader().open(str(source))
    if image is None:
        raise ValueError("ASAP cannot read this WSI. Supported formats depend on ASAP's image backends.")
    spacing = list(image.getSpacing())
    if len(spacing) != 2 or any(v <= 0 for v in spacing) or abs(spacing[0] - spacing[1]) > 0.005:
        raise ValueError("WSI requires valid isotropic pixel spacing metadata; do not guess its scale.")
    converter = load_upstream("saveatlevel")
    level, actual_spacing, acceptable = converter.find_best_level(image, 0.5, spacing[0], tolerance=0.02)
    if not acceptable:
        raise ValueError(f"No WSI level near 0.5 um/px (closest {actual_spacing:.4f}). Resample to a calibrated 0.5 um/px image first.")
    if min(image.getLevelDimensions(level)) < 512:
        raise ValueError("Selected image level is too small; provide a full tissue section.")
    dimensions = list(image.getDimensions())
    downsample = image.getLevelDownsample(level)
    converter.save_level(str(source), str(output / "image.tif"), level=level)
    prepared = mir.MultiResolutionImageReader().open(str(output / "image.tif"))
    context_spacings = [prepared.getSpacing()[0] * prepared.getLevelDownsample(i)
                       for i in range(prepared.getNumberOfLevels())]
    if min(abs(value - 2.0) for value in context_spacings) > 0.10:
        raise ValueError("Converted WSI is too small for ASAP's automatic context pyramid: no approximately 2 um/px level. Provide a larger full tissue image.")
    load_upstream("createmask").create_mask(str(output / "image.tif"), str(output / "mask.tif"))
    return dict(format="wsi", source_dimensions=dimensions, source_spacing_um=spacing,
                selected_source_level=level, selected_source_downsample=downsample,
                writers="Pinned upstream saveatlevel.py and createmask.py",
                coordinate_mapping="Prepared image pixels; multiply coordinates by selected_source_downsample for level-0 source pixels")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--format", choices=["zarr", "wsi"])
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        raise ValueError("Preparation requires an empty output directory.")
    format_name = args.format or ("zarr" if args.input.is_dir() else "wsi")
    details = (prepare_zarr if format_name == "zarr" else prepare_wsi)(args.input, args.output)
    geometry = inspect_inputs(args.output / "image.tif", args.output / "mask.tif")
    write_json(args.output / "input.json", dict(status="PASS", source_name=args.input.name,
               stain_normalisation=False, **details, **geometry,
               image_sha256=checksum(args.output / "image.tif"), mask_sha256=checksum(args.output / "mask.tif")))
    print("PREPARATION_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
