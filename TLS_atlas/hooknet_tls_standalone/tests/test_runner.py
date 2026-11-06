"""Checks that do not require Docker, ASAP or a GPU on the host."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "container"))
import hooknet
from common import validate_geometry
import inference


class GeometryTests(unittest.TestCase):
    def test_original_rounded_mask_extent_is_accepted(self):
        validate_geometry([529, 513], [0.5, 0.5], [136, 132], [2.0, 2.0], [0.5, 1.0, 2.0])

    def test_wrong_scale_and_misaligned_masks_fail(self):
        for dimensions, spacing in [([400, 400], [2.0, 2.0]), ([256, 256], [4.0, 4.0])]:
            with self.subTest(dimensions=dimensions, spacing=spacing), self.assertRaises(ValueError):
                validate_geometry([1024, 1024], [0.5, 0.5], dimensions, spacing, [0.5, 1, 2])
        with self.assertRaises(ValueError):
            validate_geometry([1024, 1024], [0.25, 0.25], [256, 256], [2, 2], [0.25, 0.5, 1, 2])
        with self.assertRaises(ValueError):
            validate_geometry([1024, 1024], [0.5, 0.5], [256, 256], [2, 2], [0.5, 1])


class LauncherTests(unittest.TestCase):
    @patch("hooknet.require_executable")
    def test_docker_mounts_keep_paths_with_spaces_and_gpu_allocation(self, _):
        args = hooknet.parser().parse_args(["infer", "/unused", "/unused2", "--gpus", "device=1"])
        mounts = [(Path("/slides/with spaces"), "/input", True), (Path("/results/new run"), "/output", False)]
        with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "1"}):
            command = hooknet.container_command(args, mounts, ["python3", "/runner/inference.py"], gpu=True)
        self.assertIn("type=bind,src=/slides/with spaces,dst=/input,readonly", command)
        self.assertIn("type=bind,src=/results/new run,dst=/output", command)
        self.assertIn("CUDA_VISIBLE_DEVICES=1", command)
        self.assertEqual(command[command.index("--gpus") + 1], "device=1")

    def test_preparation_never_overwrites_previous_results(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "existing"
            output.mkdir()
            marker = output / "keep.txt"
            marker.write_text("previous result")
            args = hooknet.parser().parse_args(["prepare", "/missing", str(output)])
            with self.assertRaises(ValueError):
                hooknet.run(args)
            self.assertEqual(marker.read_text(), "previous result")

    def test_checkpoint_download_does_not_replace_wrong_existing_weights(self):
        with tempfile.TemporaryDirectory() as folder:
            weights = Path(folder) / "weights.h5"
            weights.write_bytes(b"incorrect")
            with self.assertRaises(ValueError):
                hooknet.download_weights(weights)
            self.assertEqual(weights.read_bytes(), b"incorrect")

    def test_interrupted_download_can_be_retried_without_a_stale_partial(self):
        with tempfile.TemporaryDirectory() as folder:
            weights = Path(folder) / "weights.h5"
            with patch("hooknet.urllib.request.urlopen", side_effect=OSError("connection interrupted")):
                with self.assertRaises(OSError):
                    hooknet.download_weights(weights)
            self.assertFalse(weights.exists())
            self.assertFalse(weights.with_name("weights.h5.download").exists())


class FailureRecordTests(unittest.TestCase):
    def test_upstream_failure_is_recorded_as_failed(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "result"
            doctor = types.ModuleType("doctor")
            doctor.inspect_runtime = lambda **kwargs: {"status": "PASS", "GPUs": ["fake-for-unit-test"]}
            argv = ["inference.py", "/nonexistent/image.tif", "/nonexistent/mask.tif", "/weights.h5", str(output)]
            with patch.object(sys, "argv", argv), patch.dict(sys.modules, {"doctor": doctor}), \
                 patch.dict(os.environ), patch("inference.checksum", return_value=inference.WEIGHTS_SHA256), \
                 patch("inference.inspect_inputs", return_value={}), \
                 patch("inference.subprocess.run", return_value=subprocess.CompletedProcess([], 2)):
                with self.assertRaises(RuntimeError):
                    inference.main()
            result = json.loads((output / "run.json").read_text())
            self.assertEqual(result["status"], "FAILED")
            self.assertEqual(result["exit_code"], 2)
            self.assertTrue((output / "inference.log").exists())


@unittest.skipUnless(importlib.util.find_spec("zarr"), "Install preprocessing dependencies to run TIFF integration checks")
class PreprocessingTests(unittest.TestCase):
    def test_real_zarr_writes_calibrated_classic_pyramid_and_binary_mask(self):
        import numpy as np
        import tifffile
        import zarr
        from preprocess import prepare_zarr

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            source = zarr.open(str(root / "native.zarr"), mode="w", shape=(3, 513, 529), dtype="u1")
            rgb = np.full((3, 513, 529), 255, dtype="uint8")
            rgb[:, 64:464, 64:464] = np.array([120, 45, 95], dtype="uint8")[:, None, None]
            source[:] = rgb
            source.attrs["parameters"] = {"resolution_um_per_px": 0.5}
            output = root / "prepared"
            output.mkdir()
            details = prepare_zarr(root / "native.zarr", output)
            self.assertGreater(details["tissue_mask_foreground_pixels"], 0)
            with tifffile.TiffFile(output / "image.tif") as image:
                self.assertEqual(len(image.pages), 6)
                self.assertEqual(image.pages[0].shape, (513, 529, 3))
                self.assertTrue(all(page.is_tiled for page in image.pages))
                self.assertIsNone(image.pages[0].subifds)
                resolution = image.pages[0].tags["XResolution"].value
                self.assertAlmostEqual(1e4 / (resolution[0] / resolution[1]), 0.5)
            with tifffile.TiffFile(output / "mask.tif") as mask:
                self.assertTrue(set(np.unique(mask.pages[0].asarray())).issubset({0, 1}))
                resolution = mask.pages[0].tags["XResolution"].value
                self.assertAlmostEqual(1e4 / (resolution[0] / resolution[1]), 2.0)
            np.testing.assert_array_equal(source[:], rgb)

    def test_uncalibrated_zarr_is_rejected(self):
        import zarr
        from preprocess import prepare_zarr

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            zarr.open(str(root / "native.zarr"), mode="w", shape=(3, 512, 512), dtype="u1")
            output = root / "prepared"
            output.mkdir()
            with self.assertRaisesRegex(ValueError, "verified"):
                prepare_zarr(root / "native.zarr", output)
            self.assertFalse((output / "image.tif").exists())


if __name__ == "__main__":
    unittest.main()
