# Shared library imports for Seurat-based workflows
# Run setup_environment.R to install these packages before sourcing this file.

quiet_library <- function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

packages <- c(
  "COSG", "harmony", "ggsci", "dplyr", "future", "Seurat",
  "clustree", "cowplot", "data.table", "ggplot2", "patchwork",
  "stringr", "tibble", "SingleR"
)

invisible(lapply(packages, quiet_library))
