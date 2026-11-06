#!/usr/bin/env python3
"""Portable host launcher. Only Python's standard library is needed on the host."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request

ROOT = Path(__file__).resolve().parent
IMAGE = "hooknet-tls-standalone:tf2.9.3"
WEIGHTS_SHA256 = "1c1344bb8bd74e948bf1996f38467bed93db371f88c5190fc5466da4457fd042"
WEIGHTS_URL = "https://zenodo.org/records/10614942/files/weights.h5?download=1"


def checksum(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def require_executable(name):
    if not shutil.which(name):
        raise ValueError(f"{name} is required. See README.md for installation and hardware requirements.")


def download_weights(destination):
    destination = destination.resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if checksum(destination) != WEIGHTS_SHA256:
            raise ValueError(f"Unexpected weights checksum: {destination}. Move this file aside and retry.")
        print(f"Verified existing weights: {destination}", flush=True)
        return
    # Exclusive creation prevents accidentally replacing someone else's download.
    temporary = destination.with_name(destination.name + ".download")
    target = temporary.open("xb")
    try:
        with target, urllib.request.urlopen(WEIGHTS_URL, timeout=120) as source:
            shutil.copyfileobj(source, target, length=1024 * 1024)
    except BaseException:
        target.close()
        temporary.unlink(missing_ok=True)
        raise
    if checksum(temporary) != WEIGHTS_SHA256:
        raise ValueError(f"Weights checksum failed; retained download for inspection: {temporary}")
    temporary.rename(destination)
    print(f"Downloaded and verified weights: {destination}", flush=True)


def checked_path(value, kind="any"):
    path = Path(value).expanduser().resolve()
    if any(char in str(path) for char in [",", ":", "\n"]):
        raise ValueError("Container bind paths cannot contain commas, colons or newlines.")
    if kind == "file" and not path.is_file():
        raise ValueError(f"File not found: {path}")
    if kind == "dir" and not path.is_dir():
        raise ValueError(f"Directory not found: {path}")
    if kind == "any" and not path.exists():
        raise ValueError(f"Input not found: {path}")
    return path


def container_command(args, mounts, command, gpu=False):
    """Build argv without a shell; spaces in host paths remain intact."""
    require_executable(args.engine)
    if args.engine == "docker":
        result = ["docker", "run", "--rm", "--init", "--shm-size", "2g"]
        if hasattr(os, "getuid"):
            result += ["--user", f"{os.getuid()}:{os.getgid()}"]
        result += ["--env", "HOME=/tmp"]
        if gpu:
            result += ["--gpus", args.gpus]
        if gpu and "CUDA_VISIBLE_DEVICES" in os.environ:
            result += ["--env", "CUDA_VISIBLE_DEVICES=" + os.environ["CUDA_VISIBLE_DEVICES"]]
        for source, target, readonly in mounts:
            spec = f"type=bind,src={source},dst={target}"
            result += ["--mount", spec + (",readonly" if readonly else "")]
        return result + [args.image] + command
    sif = checked_path(args.image, "file")
    result = ["apptainer", "exec", "--cleanenv"]
    if gpu:
        result += ["--nv"]
    if gpu and "CUDA_VISIBLE_DEVICES" in os.environ:
        result += ["--env", "CUDA_VISIBLE_DEVICES=" + os.environ["CUDA_VISIBLE_DEVICES"]]
    for source, target, readonly in mounts:
        result += ["--bind", f"{source}:{target}:" + ("ro" if readonly else "rw")]
    return result + [str(sif)] + command


def run(args):
    if args.action == "setup":
        download_weights(Path(args.weights))
        if not args.weights_only:
            require_executable("docker")
            subprocess.run(["docker", "build", "--platform", "linux/amd64", "--tag", args.image, str(ROOT)], check=True)
        return
    if args.action == "doctor":
        command = ["python3", "/runner/doctor.py"]
        if args.allow_cpu:
            command += ["--allow-cpu"]
        subprocess.run(container_command(args, [], command, gpu=not args.allow_cpu), check=True)
        return
    output = Path(args.output).expanduser().resolve()
    if any(char in str(output) for char in [",", ":", "\n"]):
        raise ValueError("Output bind paths cannot contain commas, colons or newlines.")
    if output.exists():
        raise ValueError(f"Output already exists; choose a new directory: {output}")
    # Check all inputs and the container executable before creating an output folder.
    if args.action == "prepare":
        source = checked_path(args.input)
        mounts = [(source.parent, "/input", True), (output, "/output", False)]
        command = ["python3", "/runner/preprocess.py", "/input/" + source.name, "/output"]
        if args.format:
            command += ["--format", args.format]
    else:
        source = checked_path(args.prepared, "dir")
        checked_path(source / "image.tif", "file")
        checked_path(source / "mask.tif", "file")
        weights = checked_path(args.weights, "file")
        if checksum(weights) != WEIGHTS_SHA256:
            raise ValueError("Weights checksum failed; use 'python3 hooknet.py setup --weights-only'.")
        mounts = [(source, "/input", True), (weights, "/weights/weights.h5", True), (output, "/output", False)]
        command = ["python3", "/runner/inference.py", "/input/image.tif", "/input/mask.tif",
                   "/weights/weights.h5", "/output", "--cpus", str(args.cpus)]
    invocation = container_command(args, mounts, command, gpu=args.action == "infer")
    output.mkdir(parents=True, exist_ok=False)
    print(f"Output: {output}", flush=True)
    subprocess.run(invocation, check=True)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    setup = sub.add_parser("setup", help="Download verified weights and build the Docker runtime")
    setup.add_argument("--image", default=IMAGE)
    setup.add_argument("--weights", default=str(ROOT / "weights/weights.h5"))
    setup.add_argument("--weights-only", action="store_true")
    for name, help_text in [("doctor", "Check runtime dependencies and GPU visibility"),
                            ("prepare", "Convert a WSI or native 0.5 um/px Zarr to image + mask TIFFs"),
                            ("infer", "Run the unchanged pretrained HookNet-TLS model")]:
        s = sub.add_parser(name, help=help_text)
        s.add_argument("--engine", choices=["docker", "apptainer"], default="docker")
        s.add_argument("--image", default=IMAGE, help="Docker image tag, or .sif path with --engine apptainer")
        s.add_argument("--gpus", default="all", help="Docker GPU selection, e.g. all or device=0")
        if name == "doctor":
            s.add_argument("--allow-cpu", action="store_true", help="Check imports only; does not verify GPU inference")
        elif name == "prepare":
            s.add_argument("input")
            s.add_argument("output")
            s.add_argument("--format", choices=["zarr", "wsi"], help="Default: directory = Zarr, file = WSI")
        else:
            s.add_argument("prepared")
            s.add_argument("output")
            s.add_argument("--weights", default=str(ROOT / "weights/weights.h5"))
            s.add_argument("--cpus", type=int, default=2)
    return p


if __name__ == "__main__":
    arguments = parser().parse_args()
    try:
        if getattr(arguments, "cpus", 1) < 1:
            raise ValueError("--cpus must be positive")
        run(arguments)
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
