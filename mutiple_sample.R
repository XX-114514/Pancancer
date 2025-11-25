# Utility helpers for loading multi-sample single-cell datasets in common formats.
# All loaders return a merged Seurat object with per-sample cell IDs.

suppressPackageStartupMessages(source('./lib.R'))

#' Merge a list of Seurat objects and ensure counts reside in the default layer.
#' @param samples list of Seurat objects
#' @return merged Seurat object
merge_samples <- function(samples) {
  stopifnot(length(samples) > 0)
  merged <- Reduce(function(x, y) merge(x = x, y = y), samples)
  merged <- JoinLayers(merged)
  merged
}

#' Construct a Seurat object from a count matrix with consistent defaults.
#' @param counts matrix of raw counts
#' @param sample_id identifier for the sample
#' @param min_cells minimum cells per feature
#' @param min_features minimum features per cell
create_object <- function(counts, sample_id, min_cells = 5, min_features = 300) {
  CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = min_cells,
    min.features = min_features
  )
}

#' Load 10X-formatted directories (matrix.mtx + features/genes + barcodes files).
#' @param dir path containing one or more sample folders
#' @return merged Seurat object
load_10x_dir <- function(dir) {
  samples <- list.files(dir, full.names = TRUE)
  objects <- lapply(samples, function(path) {
    sample_id <- basename(path)
    counts <- Read10X(path)
    if (is.list(counts)) counts <- counts[[1]]
    create_object(counts, sample_id)
  })
  merge_samples(objects)
}

#' Load 10X H5 files from a directory.
#' @param dir path containing .h5 files
#' @return merged Seurat object
load_10x_h5 <- function(dir) {
  samples <- list.files(dir, pattern = '\\.(h5|hdf5)$', full.names = TRUE)
  objects <- lapply(samples, function(path) {
    sample_id <- tools::file_path_sans_ext(basename(path))
    counts <- Read10X_h5(path)
    if (is.list(counts)) counts <- counts[[1]]
    create_object(counts, sample_id)
  })
  merge_samples(objects)
}

#' Load RDS files containing count matrices.
#' @param dir directory containing RDS count matrices
#' @param pattern optional pattern to match files
load_rds_counts <- function(dir, pattern = '\\.(rds|RDS)$') {
  samples <- list.files(dir, pattern = pattern, full.names = TRUE, recursive = TRUE)
  objects <- lapply(samples, function(path) {
    counts <- readRDS(path)
    sample_id <- tools::file_path_sans_ext(basename(path))
    create_object(counts, sample_id)
  })
  merge_samples(objects)
}

#' Load tab-delimited count matrices stored as gzipped text.
#' Assumes gene IDs in first column and cells in remaining columns.
load_txt_counts <- function(dir, pattern = 'txt') {
  samples <- list.files(dir, pattern = pattern, full.names = TRUE)
  objects <- lapply(samples, function(path) {
    df <- data.table::fread(path, data.table = FALSE)
    rownames(df) <- df[[1]]
    df[[1]] <- NULL
    sample_id <- tools::file_path_sans_ext(basename(path))
    colnames(df) <- paste0(sample_id, '_', colnames(df))
    create_object(as.matrix(df), sample_id)
  })
  merge_samples(objects)
}

#' Load CSV count matrices stored as gzipped files.
#' Assumes gene IDs in first column and cells in remaining columns.
load_csv_counts <- function(dir, pattern = '\\.(csv|csv\\.gz)$') {
  samples <- list.files(dir, pattern = pattern, full.names = TRUE)
  objects <- lapply(samples, function(path) {
    df <- data.table::fread(path, data.table = FALSE)
    rownames(df) <- df[[1]]
    df[[1]] <- NULL
    sample_id <- tools::file_path_sans_ext(basename(path))
    colnames(df) <- paste0(sample_id, '_', colnames(df))
    create_object(as.matrix(df), sample_id)
  })
  merge_samples(objects)
}

# Example usage (uncomment and adjust paths to your data):
# sce_10x <- load_10x_dir('GSE212975_10x')
# sce_h5  <- load_10x_h5('GSE215120_h5')
# sce_rds <- load_rds_counts('outputs')
# sce_txt <- load_txt_counts('GSE167297_txt')
# sce_csv <- load_csv_counts('GSE129516_csv')
#
# Each loader returns a merged Seurat object with JoinLayers already applied.
