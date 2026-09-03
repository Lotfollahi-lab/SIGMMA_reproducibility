"""Shared helpers for the SIGMMA TLS pipeline.

Light imports at module level (numpy/h5py/zarr/scipy/pandas). Torch + the sigmma
package are imported lazily inside load_model/encode_crop so the detection,
subtyping and assembly steps can import this without the model stack.
"""
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr

# Third-party assets from the published atlas (Cho et al., Science 2026): the TLS gene
# signature and the two shipped YOLO weights. Downloaded, not authored here, and not in
# git -- kept next to the scripts so they follow the checkout instead of pointing into
# anyone's home directory. Override with TLS_ASSETS if they live elsewhere.
tls_repo = Path(os.environ.get(
    "TLS_ASSETS", Path(__file__).resolve().parent / "Pan-Cancer_Spatial_Atlas_TLS-main"))
signature_dir = tls_repo / "data/TLS_signature"
yolo_step1 = tls_repo / "data/TLS_classification_HE_YOLO_step1.pt"
yolo_step2 = tls_repo / "data/TLS_classification_HE_YOLO_step2.pt"

# Everything this project writes goes under ss69. Nothing is ever written to zh4.
# Defaults to the RUNNING USER's area, not to ss69's. Hardcoding one person's path means a
# collaborator who clones this repo writes into their directory instead of their own, which
# is the same mistake as writing to zh4, pointed the other way.
out_root = Path(os.environ.get(
    "TLS_OUT_ROOT",
    f"/lustre/scratch126/cellgen/lotfollahi/{os.environ.get('USER', 'ss69')}/TLS"))

# Read-only fallback for artefacts produced before 2026-08-18, which landed in Zichen's
# area because out_root used to point there. resolve() prefers out_root and falls back
# here, so those runs stay usable until they are copied across; set TLS_IN_ROOT empty
# once they have been, and the fallback disappears.
in_root = Path(os.environ.get(
    "TLS_IN_ROOT", "/lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS"))

# merged local bank: symlinks to dj16's 12 tissue banks + locally built CTCL.h5
# and adrenocortical_carcinoma.h5 (same checkpoint/forward, one embedding space)
bank_dir = in_root / "bank"
# Which section index to use. The default is the cancer-only file (184 sections, 8
# tissues) that everything has always read. `corpus_sections_all.csv` covers all 14 banks
# (450 sections) and is built by build_corpus_sections.py --all-tissues.
#
# Override per run without touching any script:
#     TLS_CORPUS=/lustre/.../ss69/TLS/corpus_sections_all.csv python whatever.py
_corpus_env = os.environ.get("TLS_CORPUS", "").strip()
# NOT `Path(env) or default` -- Path("") is PosixPath("."), which is truthy, so the
# default never fired and every load_corpus() read the working directory instead.
corpus_csv = Path(_corpus_env) if _corpus_env else (in_root / "corpus_sections.csv")


# Other people's areas are READ-ONLY to this project. in_root points at zh4 and several
# hardcoded paths read from dj16, cl35, mm58, ms83, am74 and dp26 - none of them may ever be
# written to. out_path() makes that a check instead of a convention: pass any destination
# through it and a path outside out_root raises rather than silently landing in someone
# else's directory. build_corpus_sections.py originally wrote to zh4, which is what this
# prevents recurring.
FOREIGN = ("zh4", "dj16", "cl35", "mm58", "ms83", "am74", "dp26", "cs59", "team298",
           "team348", "t348_imaging", "pam_01")


def out_path(*parts, mkdir=True):
    """A destination under out_root. Refuses anything that is not.

        f = tc.out_path("plots", "pipeline", "fig.png")
        tc.out_path("/lustre/.../zh4/SIGMMA/TLS/x.csv")     # raises

    Accepts either path fragments to join onto out_root, or a full path to validate.
    """
    if len(parts) == 1 and str(parts[0]).startswith("/"):
        cand = Path(str(parts[0]))
    else:
        cand = out_root.joinpath(*[str(x) for x in parts])
    cand = cand.expanduser()
    resolved = str(cand)

    if not str(out_root) in resolved:
        bad = [f for f in FOREIGN if f"/{f}/" in resolved or resolved.endswith(f"/{f}")]
        raise ValueError(
            f"refusing to write to {cand}: it is outside out_root ({out_root})"
            + (f" and is under {bad[0]}'s area" if bad else "")
            + ". This project writes only under ss69; other areas are read-only. "
              "Use tc.out_path(...) to build the destination, or tc.resolve(...) to READ "
              "an inherited artefact.")
    if mkdir:
        cand.parent.mkdir(parents=True, exist_ok=True)
    return cand


def resolve(*parts):
    """Path to an existing artefact: ours if present, else the inherited read-only copy.

    Use for READS of pipeline outputs (detections/, subtypes/, ...). Writes must always
    address out_root directly -- never write through this.
    """
    ours = out_root.joinpath(*parts)
    if ours.exists() or not str(in_root):
        return ours
    theirs = in_root.joinpath(*parts)
    return theirs if theirs.exists() else ours  # non-existent: report ours in the error


def resolve_glob(subdir, pattern="*.parquet"):
    """Every matching file from both roots, ours winning on a name clash."""
    found = {}
    roots = (in_root, out_root) if str(in_root) else (out_root,)
    for root in roots:
        d = root / subdir
        if d.is_dir():
            for f in sorted(d.glob(pattern)):
                found[f.name] = f
    return [found[k] for k in sorted(found)]

ckpt_path = ("/lustre/scratch126/cellgen/lotfollahi/dj16/projects/sigmma_outputs/"
             "checkpoints/sigmma_dense_attnpool_gex_svg_a01/36852/checkpoint-step2000.pth")
uni_backbone = "/nfs/team361/dj16/projects/SIGMMA/assets/ckpts/uni_h/"

fov = 256
scale_idx = {"micro": 0, "meso": 1, "macro": 2}

# the TLS atlas is restricted to malignant tissues; the non-cancer banks
# (liver [AIH/PBC/PSC/RAIH/RPSC], lung, pancreas, pediatric_ovary, skin/beacon,
# whole_embryo) are excluded. CTCL is a lymphoma, so it stays.
cancer_tissues = [
    "CTCL", "adrenocortical_carcinoma", "glioblastoma", "renal_cell_carcinoma",
    "hest_IDC", "hest_LUAD", "hest_PAAD", "hest_SKCM",
]


def load_corpus(verbose=True):
    """The section index. Set TLS_CORPUS to point at a different one for a single run.

    Warns on duplicated sample_name: the manifest merge can emit two rows for one section
    (one pancreas section does), and a duplicate silently double-counts everything
    downstream.
    """
    df = pd.read_csv(corpus_csv)
    dups = df["sample_name"].duplicated(keep=False)
    if verbose and dups.any():
        print(f"!! {int(dups.sum())} duplicated rows in {corpus_csv.name}: "
              f"{sorted(df.loc[dups, 'sample_name'].unique())[:4]} - "
              f"a duplicate double-counts that section in everything downstream")
    return df


# H&E zarr access (C, H, W) uint8 at 0.5 um/px

def open_he(he_zarr):
    return zarr.open(str(he_zarr), mode="r")


def he_crop(he, x, y, w, h=None):
    # (h, w, C) uint8 crop, top-left (x, y) in zarr pixels, clamped to bounds
    h = w if h is None else h
    _, H, W = he.shape
    x0 = min(max(int(x), 0), max(W - 1, 0))
    y0 = min(max(int(y), 0), max(H - 1, 0))
    x1 = min(x0 + int(w), W)
    y1 = min(y0 + int(h), H)
    return np.transpose(np.asarray(he[:, y0:y1, x0:x1]), (1, 2, 0)), x0, y0


# per-section spatial transcriptomics (X is log1p; obsm/spatial in 0.5 um pixels)

def read_spatial(spatial_h5):
    with h5py.File(spatial_h5, "r") as h:
        xy = h["obsm/spatial"][:].astype(np.float32)
        names = [g.decode() if isinstance(g, bytes) else str(g)
                 for g in h["var/gene_name"][:]]
        X = sp.csr_matrix((h["X/data"][:], h["X/indices"][:], h["X/indptr"][:]),
                          shape=(h["X/indptr"].shape[0] - 1, len(names)))
    return xy, names, X


def tile_mask(xy, x, y, size=fov):
    return ((x <= xy[:, 0]) & (xy[:, 0] < x + size) &
            (y <= xy[:, 1]) & (xy[:, 1] < y + size))


def snap_tiles(x0, y0, x1, y1, size=fov):
    # 256-grid tile top-left corners whose fov overlaps bbox [x0,x1) x [y0,y1)
    xs = np.arange((int(x0) // size) * size, x1, size)
    ys = np.arange((int(y0) // size) * size, y1, size)
    return [(int(x), int(y)) for y in ys for x in xs]


# embedding bank: per-tissue h5, row i of image_emb_/st_emb_ is one 256px tile

class Bank:
    def __init__(self, tissue, scale="macro"):
        self.h5 = bank_dir / f"{tissue}.h5"
        self.scale = scale
        with h5py.File(self.h5, "r") as h:
            sid = [v.decode() if isinstance(v, bytes) else str(v)
                   for v in h["section_id"][:]]
            xs = h["x_start"][:].astype(int)
            ys = h["y_start"][:].astype(int)
        self.row = {(s, int(x), int(y)): i for i, (s, x, y) in enumerate(zip(sid, xs, ys))}

    def keys(self):
        """Embedding datasets this bank actually holds, e.g. st_emb_macro, image_emb_meso."""
        with h5py.File(self.h5, "r") as h:
            return {k for k in h.keys() if k.endswith(("_micro", "_meso", "_macro"))}

    def fetch(self, section_id, tiles, key=None):
        # tiles: list of (x_start, y_start); returns (emb[n_found, d], found_mask)
        key = key or f"st_emb_{self.scale}"
        rows, found = [], np.zeros(len(tiles), bool)
        for i, (x, y) in enumerate(tiles):
            r = self.row.get((section_id, int(x), int(y)))
            if r is not None:
                rows.append((i, r))
                found[i] = True
        if not rows:
            return np.zeros((0, 0), np.float32), found
        idx = np.array([r for _, r in rows])
        order = np.argsort(idx)
        with h5py.File(self.h5, "r") as h:
            emb = h[key][idx[order]].astype(np.float32)
        out = np.empty_like(emb)
        out[order] = emb
        return out, found


# TLS gene signature from the atlas repo (structures: tls, lymphoid)

def load_tls_signature(structure="tls"):
    markers = pd.read_csv(signature_dir / "markers.tsv", sep="\t")
    return markers.loc[markers[structure] == 1, "gene"].tolist()


# lazy model loader for on-the-fly encoding / verification only

def load_sigmma_model(device=None):
    import torch
    from ml_collections.config_dict import ConfigDict
    from sigmma.utils import load_model

    config = ConfigDict({
        "model": {
            "name": "sigmma", "checkpoint_path": ckpt_path,
            "pretrained_image_encoder": "UNI",
            "pretrained_image_encoder_ckpt_path": uni_backbone,
            "image_encoder_input_dim": 1536, "image_encoder_output_dim": 512,
            "spatial_encoder_input_dim": 384, "spatial_encoder_output_dim": 512,
            "num_resolutions": 3, "contrastive_temperature": 0.07,
            "gumbel_temperature": 0.5, "edge_threshold": 0.5,
            "candidate_top_k": 8, "candidate_sim_threshold": 0.5,
            "dropout": 0.1, "activation": "leaky_relu", "aggregate": "attn_pool",
            "num_graph_layers": 2, "image_mlp_hidden_dim": 2048,
            "image_attn_pool_heads": 8,
            "lora": {"enabled": True, "r": 16, "alpha": 32, "dropout": 0.05,
                     "target_modules": ["qkv", "proj"], "bias": "none",
                     "per_scale": False},
        },
        "test": {"batch_size": 1},
    })
    device = device or ("cuda" if __import__("torch").cuda.is_available() else "cpu")
    model = load_model(config, pretrained_image_encoder="UNI",
                       pretrained_ckpt_path=ckpt_path, train=False)
    return model.to(device).eval(), device


def encode_he_crop(model, device, crop_hwc, scale="macro"):
    import torch
    img = torch.tensor(np.ascontiguousarray(crop_hwc.transpose(2, 0, 1)),
                       dtype=torch.float32)[None] / 255.0
    with torch.no_grad():
        embs = model._encode_image_multiscale(img.to(device))
    return torch.nn.functional.normalize(embs[scale_idx[scale]], dim=-1)[0].cpu().numpy()
