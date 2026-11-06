# Validation

The historical lab GPU runs used the original HookNet-TLS model and checkpoint
with TensorFlow 2.9.3, ASAP and a rootless extracted-library environment. The
portable container in this folder is a new build recipe for the same workflow.

The release checks cover:

- Running the original TIFF writers on a synthetic calibrated Zarr, including
  odd image dimensions, image pyramid tags, compression and binary tissue masks.
- Rejecting missing image scale, mismatched mask geometry and missing context levels.
- Preserving existing outputs and rejecting a wrong checkpoint.
- Container bind paths containing spaces, GPU selection and CUDA visibility.
- Recording an upstream subprocess failure as `FAILED` rather than completion.

Run host checks with the preprocessing packages installed:

```bash
python3 -m unittest discover -s tests -v
```

The GitHub workflow additionally builds the actual Linux image, checks its imports
and runs both preparation routes through ASAP using synthetic data. It is a CPU
smoke test. No patient data or published model weights are required for CI.

**A real GPU inference run in the newly built portable container is still required
on the recipient's GPU machine.** Run `python3 hooknet.py doctor`, prepare a slide,
then run inference and inspect both `run.json` and the predictions. The portable
container has not been benchmarked for sensitivity, specificity or tissue transfer.
