"""Input checks shared by preprocessing and inference; ASAP is loaded lazily."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

WEIGHTS_SHA256 = "1c1344bb8bd74e948bf1996f38467bed93db371f88c5190fc5466da4457fd042"


def checksum(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + "\n")


def validate_geometry(image_dimensions, image_spacing, mask_dimensions, mask_spacing, level_spacings):
    if len(image_spacing) != 2 or len(mask_spacing) != 2:
        raise ValueError("Image and mask require two-axis pixel spacing metadata.")
    if any(not math.isfinite(v) or abs(v - 0.5) > 0.02 for v in image_spacing):
        raise ValueError(f"Expected image spacing approximately 0.5 um/px; received {image_spacing}.")
    if any(not math.isfinite(v) or abs(v - 2.0) > 0.10 for v in mask_spacing):
        raise ValueError(f"Expected mask spacing approximately 2 um/px; received {mask_spacing}.")
    if abs(image_spacing[0] - image_spacing[1]) > 0.005:
        raise ValueError("Anisotropic image pixels need resampling before running this workflow.")
    if not level_spacings or min(abs(v - 2.0) for v in level_spacings) > 0.10:
        raise ValueError("Image pyramid is missing the approximately 2 um/px context level.")
    if any(v <= 0 for v in list(image_dimensions) + list(mask_dimensions)):
        raise ValueError("Image and mask dimensions must be positive.")
    for pixels, spacing, mask_pixels, mask_mpp in zip(image_dimensions, image_spacing, mask_dimensions, mask_spacing):
        # Original masks were rounded on the 8 um processing grid.
        if abs(pixels * spacing - mask_pixels * mask_mpp) > 8.01:
            raise ValueError("Image and mask physical extents differ by more than one 8 um processing pixel.")


def inspect_inputs(image_path, mask_path):
    import multiresolutionimageinterface as mir

    reader = mir.MultiResolutionImageReader()
    image, mask = reader.open(str(image_path)), reader.open(str(mask_path))
    if image is None or mask is None:
        raise ValueError("ASAP could not read the image or mask. Use classic tiled pyramid TIFFs.")
    dimensions, spacing = list(image.getDimensions()), list(image.getSpacing())
    mask_dimensions, mask_spacing = list(mask.getDimensions()), list(mask.getSpacing())
    levels = [spacing[0] * image.getLevelDownsample(i) for i in range(image.getNumberOfLevels())] if spacing else []
    validate_geometry(dimensions, spacing, mask_dimensions, mask_spacing, levels)
    return dict(image_dimensions=dimensions, image_spacing_um=spacing,
                mask_dimensions=mask_dimensions, mask_spacing_um=mask_spacing,
                image_level_spacings_um=levels)
