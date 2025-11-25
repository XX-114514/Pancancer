# Pancancer single-cell analysis helpers

This repository contains a collection of R notebooks and scripts for single-cell RNA-seq analysis across multiple studies. The code focuses on loading diverse input formats, performing quality control, harmonizing batches, and inspecting marker panels used in downstream annotations.

## Repository layout
- `01.ipynb`, `02.ipynb`, `03.ipynb`: analysis notebooks that orchestrate end-to-end workflows (loading, QC, integration, plotting).
- `lib.R`: shared library imports used throughout the scripts. Run the environment setup before sourcing this file.
- `mutiple_sample.R`: helper functions to build merged `Seurat` objects from 10X folders, H5 files, `.rds` matrices, tab-delimited `.txt` matrices, or `.csv` matrices.
- `qc.R`: reusable QC pipeline that adds percentage metrics, saves plots, and filters cells with configurable thresholds.
- `check-all-markers.R`: curated marker lists for immune, stromal, and epithelial cell types referenced by the notebooks.
- `mycolors.R`: predefined colour palettes for plots.
- `harmony.R`, `Bottom_left_axis.R`: additional utilities for batch correction and plotting axes.

## Environment setup
Use the provided script to install the required R packages (CRAN, Bioconductor, and GitHub sources). The script now:
- sets a default CRAN mirror and uses parallel compilation when available,
- validates that all requested packages are available after installation, and
- accepts `--upgrade` to force reinstall/upgrade or `--skip-validate` to skip the final check.

```bash
Rscript setup_environment.R              # install missing packages
Rscript setup_environment.R --upgrade   # reinstall/upgrade everything
Rscript setup_environment.R --skip-validate # skip post-install checks
```

This installs the following key dependencies:
- **CRAN**: `harmony`, `ggsci`, `dplyr`, `future`, `Seurat`, `clustree`, `cowplot`, `data.table`, `ggplot2`, `patchwork`, `stringr`, `tibble`, `hdf5r`, `Matrix`
- **Bioconductor**: `SingleR`
- **GitHub**: `COSG` (via `genecell/COSGR`)

After installation, source `lib.R` at the top of your scripts to make the shared dependencies available.

## Loading data
Use `mutiple_sample.R` to load datasets without duplicating boilerplate:
- `load_10x_dir("GSE212975_10x")` merges standard 10X folder structures.
- `load_10x_h5("GSE215120_h5")` reads 10X H5 matrices and merges them.
- `load_rds_counts("outputs")` loads and merges `.rds` matrices (recursive search).
- `load_txt_counts("GSE167297_txt")` merges tab-delimited matrices with gene IDs in the first column.
- `load_csv_counts("GSE129516_csv")` merges CSV/CSV.GZ matrices with gene IDs in the first column.

Each loader returns a merged `Seurat` object with `JoinLayers()` already applied and sample IDs encoded in cell names.

## Running QC
`qc.R` provides an end-to-end `basic_qc()` helper that:
1. Computes mitochondrial, ribosomal, and hemoglobin percentages.
2. Saves violin/scatter plots for raw and filtered cells.
3. Generates a top-expressed-genes boxplot with downsampling for speed.
4. Filters cells based on configurable thresholds (default: mito < 25%, ribo > 3%, hb < 1%).

You can customize thresholds via `basic_qc(sce, thresholds = list(mito = 20, ribo = 5, hb = 2))` and choose the output directory for plots with `plot_dir`.

## Running the scripts
1. Place your input count matrices in the directories referenced inside the scripts (e.g., `GSE212975_10x/`, `GSE215120_h5/`).
2. Call the relevant loader from `mutiple_sample.R` (or adapt it) to create a combined `Seurat` object.
3. Apply `basic_qc()` from `qc.R` to assess and filter low-quality cells.
4. Refer to marker panels in `check-all-markers.R` when annotating clusters and building visualizations.

## Reproducibility notes
- Set a global `future::plan()` suitable for your machine before running parallelized steps in the notebooks.
- The scripts assume gene symbols follow human conventions for mitochondrial (`MT-`) and ribosomal (`RPS`/`RPL`) prefixes; adjust regex patterns if working with other organisms.
