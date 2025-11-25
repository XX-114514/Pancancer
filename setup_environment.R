#!/usr/bin/env Rscript
# Install required packages for the pancancer single-cell workflows.
# Usage:
#   Rscript setup_environment.R          # Install missing packages
#   Rscript setup_environment.R --upgrade # Force reinstall/upgrade all packages
#   Rscript setup_environment.R --skip-validate # Skip final availability check

args <- commandArgs(trailingOnly = TRUE)
upgrade <- "--upgrade" %in% args
skip_validate <- "--skip-validate" %in% args

options(
  repos = c(CRAN = "https://cloud.r-project.org"),
  Ncpus = max(1L, parallel::detectCores() - 1L)
)

cran_packages <- c(
  "harmony", "ggsci", "dplyr", "future", "Seurat", "clustree",
  "cowplot", "data.table", "ggplot2", "patchwork", "stringr",
  "tibble", "hdf5r", "Matrix"
)

bioc_packages <- c("SingleR")
github_packages <- c(COSG = "genecell/COSGR")

install_if_needed <- function(pkgs, installer, upgrade = FALSE) {
  targets <- if (upgrade) pkgs else pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(targets)) {
    message("Installing ", length(targets), " package(s): ", paste(targets, collapse = ", "))
    installer(targets)
  } else {
    message("All packages already available.")
  }
}

validate_installed <- function(pkgs, label) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing ", label, " package(s) after installation: ", paste(missing, collapse = ", "))
  }
}

message("Installing CRAN packages...")
install_if_needed(cran_packages, function(pkgs) {
  install.packages(pkgs, dependencies = TRUE)
}, upgrade = upgrade)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
message("Installing Bioconductor packages...")
install_if_needed(bioc_packages, function(pkgs) {
  BiocManager::install(pkgs, ask = FALSE, update = FALSE)
}, upgrade = upgrade)

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
message("Installing GitHub packages...")
install_if_needed(names(github_packages), function(pkgs) {
  for (pkg_name in pkgs) {
    remotes::install_github(github_packages[[pkg_name]])
  }
}, upgrade = upgrade)

if (!skip_validate) {
  message("Validating installed packages...")
  validate_installed(cran_packages, "CRAN")
  validate_installed(bioc_packages, "Bioconductor")
  validate_installed(names(github_packages), "GitHub")
  message("All requested packages are available.")
}

message("Environment setup complete.")
