# Quality control utilities for Seurat objects.
# Calculates mitochondrial/ribosomal/hemoglobin percentages, generates QC plots,
# and filters cells using configurable thresholds.

suppressPackageStartupMessages(source('./lib.R'))

#' Compute gene sets used for QC metrics.
#' @param sce Seurat object
#' @return list with mito, ribo, hb gene vectors
qc_gene_sets <- function(sce) {
  genes <- rownames(sce)
  list(
    mito = genes[grep('^MT-', genes, ignore.case = TRUE)],
    ribo = genes[grep('^RP[SL]', genes, ignore.case = TRUE)],
    hb   = genes[grep('^HB(?!P)', genes, ignore.case = TRUE, perl = TRUE)]
  )
}

#' Add QC percentages to metadata.
#' @param sce Seurat object
#' @param gene_sets optional precomputed gene set list
add_qc_metrics <- function(sce, gene_sets = qc_gene_sets(sce)) {
  sce <- PercentageFeatureSet(sce, features = gene_sets$mito, col.name = 'percent_mito')
  sce <- PercentageFeatureSet(sce, features = gene_sets$ribo, col.name = 'percent_ribo')
  sce <- PercentageFeatureSet(sce, features = gene_sets$hb, col.name = 'percent_hb')
  sce
}

#' Save QC violin and scatter plots.
#' @param sce Seurat object with QC metadata columns
#' @param out_dir directory to write PDF files
save_qc_plots <- function(sce, out_dir = '.') {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  width1 <- length(unique(sce$orig.ident)) / 3 + 5
  width2 <- length(unique(sce$orig.ident)) / 2 + 5

  p1 <- VlnPlot(
    sce,
    group.by = 'orig.ident',
    features = c('nFeature_RNA', 'nCount_RNA'),
    pt.size = 0,
    ncol = 2
  ) + NoLegend()
  ggsave(file.path(out_dir, 'Vlnplot_counts.pdf'), plot = p1, width = width1, height = 5)

  p2 <- VlnPlot(
    sce,
    group.by = 'orig.ident',
    features = c('percent_mito', 'percent_ribo', 'percent_hb'),
    pt.size = 0,
    ncol = 3,
    same.y.lims = TRUE
  ) + scale_y_continuous(breaks = seq(0, 100, 5)) + NoLegend()
  ggsave(file.path(out_dir, 'Vlnplot_percentages.pdf'), plot = p2, width = width2, height = 5)

  p3 <- FeatureScatter(sce, 'nCount_RNA', 'nFeature_RNA', group.by = 'orig.ident', pt.size = 0.5)
  ggsave(file.path(out_dir, 'Scatterplot_counts_vs_features.pdf'), plot = p3)
}

#' Filter cells using QC thresholds and return both filtered object and metrics.
#' @param sce Seurat object with QC metadata columns
#' @param max_mito maximum allowed percent mitochondrial content
#' @param min_ribo minimum required percent ribosomal content
#' @param max_hb maximum allowed percent hemoglobin content
#' @return list(filtered = Seurat, selected = list of cell names)
filter_by_qc <- function(sce, max_mito = 25, min_ribo = 3, max_hb = 1) {
  selected <- list(
    mito = WhichCells(sce, expression = percent_mito < max_mito),
    ribo = WhichCells(sce, expression = percent_ribo > min_ribo),
    hb   = WhichCells(sce, expression = percent_hb < max_hb)
  )
  filtered <- subset(sce, cells = Reduce(intersect, selected))
  list(filtered = filtered, selected = selected)
}

#' Generate a boxplot for the top N expressed genes using downsampled counts.
#' @param sce Seurat object
#' @param top_n number of genes to include
#' @param downsample number of cells for downsampling prior to plotting
#' @param out_file output PDF path
plot_top_genes <- function(sce, top_n = 50, downsample = 100, out_file = 'TOP_most_expressed_gene.pdf') {
  counts <- subset(sce, downsample = downsample)@assays$RNA$counts
  counts <- Matrix::t(Matrix::t(counts) / Matrix::colSums(counts)) * 100
  most_expressed <- order(apply(counts, 1, median), decreasing = TRUE)[seq_len(min(top_n, nrow(counts)))]

  pdf(out_file, width = 14)
  boxplot(
    as.matrix(Matrix::t(counts[most_expressed, ])),
    cex = 0.1,
    las = 1,
    xlab = '% total count per cell',
    col = rev(scales::hue_pal()(length(most_expressed))),
    horizontal = TRUE
  )
  dev.off()
}

#' Perform QC end-to-end: add metrics, plot, filter, and return filtered object.
#' @param sce input Seurat object
#' @param plot_dir directory for QC plots
#' @param thresholds named list with mito, ribo, hb cutoffs
#' @return list(original, filtered, selected_cells)
basic_qc <- function(sce, plot_dir = '.', thresholds = list(mito = 25, ribo = 3, hb = 1)) {
  gene_sets <- qc_gene_sets(sce)
  sce_with_metrics <- add_qc_metrics(sce, gene_sets)

  save_qc_plots(sce_with_metrics, out_dir = plot_dir)
  plot_top_genes(sce_with_metrics, out_file = file.path(plot_dir, 'TOP50_most_expressed_gene.pdf'))

  filtered <- filter_by_qc(
    sce_with_metrics,
    max_mito = thresholds$mito,
    min_ribo = thresholds$ribo,
    max_hb = thresholds$hb
  )

  save_qc_plots(filtered$filtered, out_dir = file.path(plot_dir, 'filtered'))
  list(original = sce_with_metrics, filtered = filtered$filtered, selected_cells = filtered$selected)
}
