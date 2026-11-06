# Standalone HookNet-TLS runner

Run the public pretrained **HookNet-TLS** model on your own H&E whole-slide images.
This folder includes a container build, preprocessing, input checks, a GPU inference
launcher and model download with checksum verification. It has no dependency on
the lab's storage, private images, embeddings, checkpoints or existing container.

The original short scripts required the lab environment. **Use this folder for
sharing.** It can be copied out of this repository and used on its own.

## Requirements

- **Linux x86-64 with an NVIDIA GPU** for inference; a CUDA-compatible driver and
  [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html).
- Docker and host Python 3.8 or newer. The host needs no scientific Python packages.
- Internet access for the first image build and the approximately 50 MB model download.
- Enough RAM and disk for your slide. Native Zarr conversion loads the complete
  RGB array into RAM; allow several times its uncompressed size. Standard WSI
  conversion streams the image in tiles. The legacy GPU container also occupies
  several GB of disk. Model runtime and memory depend on slide dimensions.

Run inference on a Linux GPU workstation or allocated cluster GPU. Apple Silicon
Macs can hold this code and view results; this TensorFlow/CUDA runtime does not use
the Mac GPU. On an HPC system, use the Apptainer instructions below and your
scheduler's GPU allocation.

## Quick start: Docker

The feature branch below is usable before its pull request is merged. After merge,
the same folder is available on the repository's default branch.

```bash
git clone --branch codex/hooknet-tls-standalone https://github.com/Lotfollahi-lab/SIGMMA_reproducibility.git
cd SIGMMA_reproducibility/TLS_atlas/hooknet_tls_standalone

# Once per machine: build the runtime and download the published model.
python3 hooknet.py setup

# Must report a visible GPU and PASS before inference.
python3 hooknet.py doctor

# Example A: a standard WSI readable by ASAP, with a level near 0.5 um/px.
python3 hooknet.py prepare /absolute/path/slide.svs /absolute/path/prepared_slide

# Run full-image inference; use a NEW output directory for each run.
python3 hooknet.py infer /absolute/path/prepared_slide /absolute/path/predictions_slide
```

The GitHub repository is private: the recipient needs repository read access to
clone it, or can use a ZIP/copy of this folder instead. In a standalone copy, start
with `python3 hooknet.py setup` from the folder containing `hooknet.py`.

Select a workstation GPU explicitly with `--gpus device=0`. The default is `all`.
The launcher forwards an existing `CUDA_VISIBLE_DEVICES` for inference.

### Native Zarr input used in our analysis

```bash
python3 hooknet.py prepare /absolute/path/hematoxylin_eosin.zarr /absolute/path/prepared_slide --format zarr
python3 hooknet.py infer /absolute/path/prepared_slide /absolute/path/predictions_slide
```

Supported Zarr input is a **single uint8 array `(3, height, width)`** with
`attrs['parameters']['resolution_um_per_px'] == 0.5`. OME-Zarr groups, arbitrary
channel orders and uncalibrated images need conversion first. The original Zarr
TIFF writer functions are retained unchanged in `container/prepare_he_input.py`.
They create a classic six-level tiled JPEG pyramid and an Otsu tissue mask at
2 um/px, computed on an 8 um/px grid. No stain normalisation is applied.

### Standard WSI input

Files such as `.svs` or a suitable pyramidal `.tif` are read by ASAP. The pinned
upstream conversion code extracts a level with spacing within 0.02 um/px of
0.5 um/px and creates its tissue mask. Missing scale, anisotropic pixels and slides
without a suitable level fail with a clear error. This workflow does not silently
assign a scale or resample arbitrary images to 0.5 um/px.

The converted WSI must also be large enough for ASAP to generate the 2 um/px
context level (typically at least 2048 pixels along each prepared image axis).
Small crops may fail this check; use the full tissue image.

For WSI input, output coordinates refer to the **prepared image**, rather than
necessarily the source level-0 image. `input.json` records the selected level and
downsample for mapping coordinates back to source pixels. The two preparation
routes are recorded separately because their masks/compression can differ.

## Outputs and checks

Preparation creates:

- `image.tif`: RGB image pyramid.
- `mask.tif`: binary tissue mask pyramid.
- `input.json`: verified geometry, preparation route, coordinate mapping and hashes.

Inference creates:

- `image_hooknettls.tif`: predicted class map.
- `image_hooknettls_heat1.tif` and `image_hooknettls_heat2.tif`: TLS and GC heatmaps.
- `raw/`, `filtered/`, `post-processed/`: original annotation outputs, including
  `filtered/image_hooknettls_tls_filtered.json` and the GC equivalent.
- `inference.log`: full upstream run log.
- `run.json`: runtime versions, visible GPUs, command, elapsed time and final status.

Completion requires `run.json` to contain `"status": "PASS"` and all expected
outputs to exist. Zero retained polygons is a valid model result, not proof that
the input contains no TLS. A failed run keeps its output directory and logs;
choose a fresh output path when retrying.

ASAP checks the image/mask spacing, shared physical extent and context pyramid
before inference. The launcher verifies the published checkpoint SHA256 and checks
that prepared TIFFs still match their recorded hashes. Temporary iterator files
use a short `/tmp/ht_*` directory to avoid the AF_UNIX socket-path error seen in
the original lab setup. CPU threads default to two and TensorFlow GPU memory
growth is enabled.

## Apptainer on an allocated cluster GPU

Build the same Docker image on a Linux machine with Docker, then export it:

```bash
python3 hooknet.py setup
docker save hooknet-tls-standalone:tf2.9.3 --output hooknet-runtime.tar
```

Transfer the archive and this folder to the cluster. Apptainer can convert the
archive into a SIF without rebuilding the software stack:

```bash
apptainer build hooknet-runtime.sif docker-archive://hooknet-runtime.tar
python3 hooknet.py setup --weights-only

# In your scheduler's GPU allocation; CUDA_VISIBLE_DEVICES is forwarded if set.
python3 hooknet.py doctor --engine apptainer --image /absolute/path/hooknet-runtime.sif
python3 hooknet.py prepare /absolute/path/slide.svs /absolute/path/prepared_slide \
  --engine apptainer --image /absolute/path/hooknet-runtime.sif
python3 hooknet.py infer /absolute/path/prepared_slide /absolute/path/predictions_slide \
  --engine apptainer --image /absolute/path/hooknet-runtime.sif --cpus 2
```

Request the CPU threads, RAM and GPU required by your institution's scheduler.
The launcher uses `apptainer exec --nv --cleanenv` for inference and forwards the
allocated CUDA visibility. It does not submit jobs or choose GPUs for the scheduler.

## Reproducibility and interpretation

HookNet-TLS model code, original filtering settings and pretrained weights are
unchanged. There is no training or threshold fitting here. Source revisions and
checksums are recorded in `UPSTREAM.json`; package versions are in
`requirements.txt`. The Docker recipe mirrors the upstream TensorFlow 2.9.3/ASAP
runtime and replaces the lab-specific extracted-library setup. The TensorFlow
base image uses a version tag, rather than an immutable registry digest; this is
not a complete transitive package or system-library lock.

Our historical lab runs completed on skin/liver images and a kidney example.
We observed edge artefacts and discordant detection. Successful execution does
not establish accuracy on another tissue/stain. Inspect predictions on your data;
heatmaps and retained polygons are model outputs, not histological confirmation
of TLS or mature TLS.

For the standalone release validation and its limits, see `VALIDATION.md`.

## Troubleshooting

- **No GPU visible:** confirm the scheduler allocation, NVIDIA driver and Container
  Toolkit. `python3 hooknet.py doctor --allow-cpu` checks imports only.
- **ASAP cannot read the TIFF:** use `prepare`; it writes a compatible classic
  pyramid. OME/SubIFD TIFFs used by other tools may be unreadable by ASAP.
- **Pixel spacing/extent error:** inspect the source calibration. Do not change
  metadata alone to make the check pass.
- **Output already exists:** use a fresh directory; the launcher preserves past runs.
- **Build/download failure:** rerun setup after resolving the network issue. A
  checksum failure requires inspection; do not bypass checksum checks.
- **GPU out of memory:** stop other GPU work or request more GPU memory. The two
  1244 x 1244 model inputs and original model settings are retained.

## Sources and attribution

- [Official HookNet-TLS code](https://github.com/DIAGNijmegen/pathology-hooknet-tls),
  Diagnostic Image Analysis Group / Mart van Rijthoven, MIT; license included in
  `UPSTREAM_LICENSE.txt`.
- [Published pretrained weights](https://zenodo.org/records/10614942). Weights are
  downloaded from their source and retain their original terms.
- [ASAP](https://github.com/computationalpathologygroup/ASAP),
  [WholeSlideData](https://github.com/DIAGNijmegen/pathology-whole-slide-data), and
  [HookNet](https://github.com/DIAGNijmegen/pathology-hooknet).

This wrapper accompanies the Lotfollahi lab analysis; it is not an official
HookNet-TLS release. Patient images, study outputs, credentials, private lab paths
and the model binary are not included.
