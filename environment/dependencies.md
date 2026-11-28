# Dependency inventory

The original environment is not yet reconstructed. These are source-derived package names, not a locked or validated environment.

- Python: pandas, numpy, PyYAML; optional candidate integration branches use matplotlib, anndata and scipy.
- R: CellChat, Matrix, digest, Seurat, SeuratObject, nichenetr, dplyr, tibble, readr, purrr, stringr.
- Optional R branches: future, BiocParallel, BiocManager, zellkonverter, SeuratDisk. The historical CellChat driver can attempt automatic package installation; review before execution.
- The downstream standardization, activity and PAR summary scripts use base R. Load compatible CellChat definitions for serialized CellChat objects.

Record Python and R versions, package versions, data releases and model-prior hashes for any new run. No package installations are automatically triggered by this repository's smoke test.
