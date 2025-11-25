# Pancancer single-cell analysis helpers

This repository contains a collection of R notebooks and scripts for single-cell RNA-seq analysis across multiple studies. The code focuses on loading diverse input formats, performing quality control, harmonizing batches, and inspecting marker panels used in downstream annotations.

## Repository layout
- `01.ipynb`, `02.ipynb`, `03.ipynb`: analysis notebooks that orchestrate end-to-end workflows (loading, QC, integration, plotting).
- `lib.R`: shared library imports used throughout the scripts. Run the environment setup before sourcing this file.
- `mutiple_sample.R`: examples for loading multiple samples from 10X, `.h5`, `.rds`, `.txt.gz`, and `.csv.gz` count matrices into a combined `Seurat` object.
- `qc.R`: helper function `basic_qc()` to calculate mitochondrial/ribosomal/hemoglobin content, visualize quality metrics, and filter cells.
- `check-all-markers.R`: curated marker lists for immune, stromal, and epithelial cell types referenced by the notebooks.
- `mycolors.R`: predefined colour palettes for plots.
- `harmony.R`, `Bottom_left_axis.R`: additional utilities for batch correction and plotting axes.

## Environment setup
Use the provided script to install the required R packages (CRAN, Bioconductor, and GitHub sources).

```bash
Rscript setup_environment.R
```

This installs the following key dependencies:
- **CRAN**: `harmony`, `ggsci`, `dplyr`, `future`, `Seurat`, `clustree`, `cowplot`, `data.table`, `ggplot2`, `patchwork`, `stringr`, `tibble`, `hdf5r`, `Matrix`
- **Bioconductor**: `SingleR`
- **GitHub**: `COSG` (via `genecell/COSGR`)

After installation, source `lib.R` at the top of your scripts to make the shared dependencies available.

## Running the scripts
1. Place your input count matrices in the directories referenced inside the scripts (e.g., `GSE212975_10x/`, `GSE215120_h5/`).
2. Run the relevant loader sections in `mutiple_sample.R` (or adapt them) to create a combined `Seurat` object.
3. Apply `basic_qc()` from `qc.R` to assess and filter low-quality cells.
4. Refer to marker panels in `check-all-markers.R` when annotating clusters and building visualizations.

## Reproducibility notes
- Set a global `future::plan()` suitable for your machine before running parallelized steps in the notebooks.
- The scripts assume gene symbols follow human conventions for mitochondrial (`MT-`) and ribosomal (`RPS`/`RPL`) prefixes; adjust regex patterns if working with other organisms.
