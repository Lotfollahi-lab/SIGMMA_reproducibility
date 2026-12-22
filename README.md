# SIGMMA reproducibility

Analysis code for *Multiscale histopathology informed by spatial transcriptomics enables virtual patient and tissue phenotyping*.

| Folder | Analysis | Figures |
|---|---|---|
| [`benchmark`](benchmark) | Benchmark against existing methods | 2 |
| [`TLS_atlas`](TLS_atlas) | Tertiary lymphoid structure retrieval | 3b–f |
| [`GBM_oncofetal_reprogramming`](GBM_oncofetal_reprogramming) | Glioblastoma-to-embryo retrieval | 3h–l |
| [`kidney_virtual_phenotyping`](kidney_virtual_phenotyping) | Virtual phenotyping of ccRCC from H&E | 4 |
| [`kidney_multiscale`](kidney_multiscale) | Prognostic islands in ccRCC | 5 |
| [`liver_multi_scale`](liver_multi_scale) | Niche architecture in PSC liver | 6 |

## Usage

1. Install SIGMMA: `pip install sigmma`
2. Install the analysis dependencies. Environments differ by folder; see [`TLS_atlas/README.md`](TLS_atlas/README.md) and [`GBM_oncofetal_reprogramming/env.txt`](GBM_oncofetal_reprogramming/env.txt).
3. Set the input paths in each notebook to your local copies. Large inputs are not included.

## Links

- Model code: [SIGMMA](https://github.com/Lotfollahi-lab/SIGMMA)
- Data preparation: [SIGMMA_preprocessing](https://github.com/Lotfollahi-lab/SIGMMA_preprocessing)
- Checkpoint: [SIGMMA-76M](https://huggingface.co/lotfollahi-lab/SIGMMA-76M)
