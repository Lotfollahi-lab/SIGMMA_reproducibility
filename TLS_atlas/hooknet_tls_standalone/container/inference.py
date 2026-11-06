"""Run the original HookNet-TLS entry point with checked inputs and short TMPDIR."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from common import WEIGHTS_SHA256, checksum, inspect_inputs, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["image", "mask", "weights", "output"]:
        parser.add_argument(name, type=Path)
    parser.add_argument("--cpus", type=int, default=2)
    args = parser.parse_args()
    if args.cpus < 1:
        raise ValueError("--cpus must be positive")
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        raise ValueError("Inference requires an empty output directory.")
    for key in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
                "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS"]:
        os.environ[key] = str(args.cpus)
    os.environ.update(TF_FORCE_GPU_ALLOW_GROWTH="true", PYTHONDONTWRITEBYTECODE="1",
                      XDG_CACHE_HOME=str(args.output / "cache"), MPLCONFIGDIR=str(args.output / "cache/matplotlib"))
    if checksum(args.weights) != WEIGHTS_SHA256:
        raise ValueError("Unexpected model checkpoint checksum.")
    geometry = inspect_inputs(args.image, args.mask)
    from doctor import inspect_runtime
    runtime = inspect_runtime(require_gpu=True)
    manifest_path = args.image.parent / "input.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        if checksum(args.image) != manifest["image_sha256"] or checksum(args.mask) != manifest["mask_sha256"]:
            raise ValueError("Prepared image or mask changed since preparation.")
        write_json(args.output / "input.json", manifest)
    with tempfile.TemporaryDirectory(prefix="ht_", dir="/tmp") as temporary:
        os.environ["TMPDIR"] = temporary
        command = [sys.executable, "-m", "hooknettls",
                   "hooknettls.default.image_path=" + str(args.image),
                   "hooknettls.default.mask_path=" + str(args.mask),
                   "hooknettls.default.model_weights=" + str(args.weights),
                   "hooknettls.default.output_folder=" + str(args.output),
                   "hooknettls.default.execute_inference.tmp_folder=" + temporary,
                   "hooknettls.default.iterator.cpus=" + str(args.cpus)]
        start = time.monotonic()
        record = dict(status="STARTED", command=command, runtime=runtime, **geometry,
                      weights_sha256=WEIGHTS_SHA256, model_and_thresholds_unchanged=True,
                      stain_normalisation=False)
        write_json(args.output / "run.json", record)
        with (args.output / "inference.log").open("x") as log:
            completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        record.update(elapsed_seconds=time.monotonic() - start, exit_code=completed.returncode)
        if completed.returncode:
            record["status"] = "FAILED"
            write_json(args.output / "run.json", record)
            raise RuntimeError(f"HookNet-TLS failed; inspect {args.output / 'inference.log'}")
        stem = args.image.stem + "_hooknettls"
        expected = [stem + suffix + ".tif" for suffix in ["", "_heat1", "_heat2"]]
        expected += ["filtered/" + stem + suffix + ".json" for suffix in ["_tls_filtered", "_gc_filtered"]]
        expected += ["post-processed/" + stem + "_post_processed.xml"]
        missing = [name for name in expected if not (args.output / name).is_file()]
        if missing:
            record.update(status="FAILED", missing_outputs=missing)
            write_json(args.output / "run.json", record)
            raise RuntimeError("Inference returned without all expected outputs: " + ", ".join(missing))
        record.update(status="PASS", output_files=expected)
        write_json(args.output / "run.json", record)
    print("INFERENCE_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
