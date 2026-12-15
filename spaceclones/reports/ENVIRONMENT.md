# Environment

- Python 3.13.18 on Linux-6.18.44-fc-v1782-x86_64-with-glibc2.39
- Cores: 2; memory: 7.8 GB; free disk: 39.8 GB
- GPU: none; R: not installed

The protocol assumes about 32 cores and 128-256 GB of memory. This run had 2 cores and 7.8 GB, so the budgets in `config.yaml` were set to what the machine could deliver (8 core hours, 4 wall hours) and the E3 scale ladder chose the level; see DEVIATIONS.md.

| Package | Version |
|---|---|
| numpy | 2.5.3 |
| scipy | 1.18.1 |
| pandas | 3.0.5 |
| sklearn | 1.9.1 |
| matplotlib | 3.11.2 |
| anndata | 0.14.0 |
| h5py | 3.16.0 |
| pyarrow | 26.0.1 |
| yaml | 6.0.3 |
| pytest | 9.1.1 |
| scanpy | not installed |
| squidpy | not installed |
| spatialdata | not installed |
| statsmodels | not installed |
| numba | not installed |
| scvi | not installed |
| liana | not installed |

Arms disabled by missing software: resolVI (scvi-tools, no GPU), cellAdmix, smiDE, SPLIT, C-SIDE (R not installed), ligand-receptor test T7 (liana not installed), scanpy/squidpy/spatialdata loaders (replaced by the minimal readers in `io.py`).
