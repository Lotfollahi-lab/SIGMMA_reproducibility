"""Check the runtime; a CPU-only check does not certify GPU inference."""
import argparse
import importlib
import importlib.metadata
import json


def inspect_runtime(require_gpu=True):
    import tensorflow as tf

    for name in ["multiresolutionimageinterface", "wholeslidedata", "hooknet", "hooknettls", "pyvips"]:
        importlib.import_module(name)
    devices = tf.config.list_physical_devices("GPU")
    if require_gpu and not devices:
        raise RuntimeError("No GPU visible to TensorFlow. Check NVIDIA drivers, container runtime and job GPU allocation.")
    versions = {name: importlib.metadata.version(name) for name in
                ["tensorflow", "numpy", "scipy", "shapely", "wholeslidedata", "hooknet", "dicfg"]}
    return dict(status="PASS", gpu_required=require_gpu, GPUs=[str(v) for v in devices], packages=versions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allow-cpu", action="store_true")
    args = parser.parse_args()
    print(json.dumps(inspect_runtime(require_gpu=not args.allow_cpu), indent=2))
