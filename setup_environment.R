#!/usr/bin/env Rscript
# Install required packages for the pancancer single-cell workflows.

cran_packages <- c(
  "harmony", "ggsci", "dplyr", "future", "Seurat", "clustree",
  "cowplot", "data.table", "ggplot2", "patchwork", "stringr",
  "tibble", "hdf5r", "Matrix"
)

bioc_packages <- c("SingleR")
github_packages <- c(COSG = "genecell/COSGR")

install_if_missing <- function(pkgs, installer) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs)) {
    installer(missing_pkgs)
  }
}

message("Installing CRAN packages (if needed)...")
install_if_missing(cran_packages, install.packages)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
message("Installing Bioconductor packages (if needed)...")
install_if_missing(bioc_packages, function(pkgs) {
  BiocManager::install(pkgs, ask = FALSE, update = FALSE)
})

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
message("Installing GitHub packages (if needed)...")
for (pkg_name in names(github_packages)) {
  repo <- github_packages[[pkg_name]]
  if (!requireNamespace(pkg_name, quietly = TRUE)) {
    remotes::install_github(repo)
  }
}

message("Environment setup complete.")
