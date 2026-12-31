#!/usr/bin/env Rscript
# Atlas31 L4 v1.4 (13 CMs) — Fig. 4 Panels A-E Replication
# ComplexHeatmap + circlize implementation matching user's exact specification

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L) {
  stop("Usage: Rscript code/plot_fig4_panels.R DATA_INPUT_DIR NEW_OUTPUT_DIR [A,B,C,D,E]")
}
BASE <- normalizePath(args[[1]], mustWork = TRUE)
RUN <- file.path(BASE, "activity")
OUT <- args[[2]]
if (file.exists(OUT)) stop("Choose a new output directory: ", OUT)
panels <- if (length(args) == 3L) strsplit(args[[3]], ",", fixed = TRUE)[[1]] else LETTERS[1:5]
if (!length(panels) || any(!panels %in% LETTERS[1:5])) stop("Panel choices are A, B, C, D and E.")
FIG <- file.path(OUT, "figures")
TAB <- file.path(OUT, "tables")
DISPLAY <- file.path(OUT, "plot_values")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(DISPLAY, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------
# 1. Load Atlas31 L4 v1.4 13-CM data
# ------------------------------------------------------------------
cat("Loading Atlas31 L4 v1.4 13-CM matrices...\n")

freq_raw <- read.delim(
  file.path(BASE, "cluster/frequency.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
# Col 1 = node, Col 2 = majorCluster, Col 3..end = sample units (G-14a verified)
stopifnot(colnames(freq_raw)[1] == "node", colnames(freq_raw)[2] == "majorCluster")
node_names   <- as.character(freq_raw$node)
node_lineage <- setNames(as.character(freq_raw$majorCluster), node_names)

# prop_mat: rows = samples (units), cols = 133 cell subsets
prop_mat <- t(as.matrix(freq_raw[, -(1:2), drop = FALSE]))
colnames(prop_mat) <- node_names
storage.mode(prop_mat) <- "numeric"

# Metadata (G-05: read unit IDs as character)
meta_df <- read.delim(
  file.path(BASE, "cluster/unit_meta.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character"
)
rownames(meta_df) <- meta_df$unit
meta_df$CancerType <- meta_df$oncotree
meta_df$Study      <- meta_df$source

# CoVarNet NMF dominant CM per sample
cmt_df <- read.delim(
  file.path(BASE, "cluster/assemble/sample_CMT.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character"
)
cm_levels <- sprintf("CM%02d", 1:13)
meta_df$Dominant_CM <- factor(
  cmt_df$CMT[match(rownames(meta_df), cmt_df$unit)],
  levels = cm_levels
)

# Align samples between prop_mat and meta_df
common_samples <- intersect(rownames(prop_mat), rownames(meta_df))
common_samples <- common_samples[!is.na(meta_df[common_samples, "Dominant_CM"])]
prop_mat <- prop_mat[common_samples, , drop = FALSE]
meta_df  <- meta_df[common_samples, , drop = FALSE]
cat(sprintf("Aligned samples: %d, cell subsets: %d, cancer types: %d, studies: %d\n",
            nrow(prop_mat), ncol(prop_mat),
            length(unique(meta_df$CancerType)), length(unique(meta_df$Study))))

# CoVarNet NMF basis W (133 nodes x 13 CMs) -> primary CM per cell subset
W_df <- read.delim(
  file.path(BASE, "cluster/assemble/W.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE, row.names = 1
)
W_mat <- as.matrix(W_df[colnames(prop_mat), cm_levels, drop = FALSE])
node_cm <- factor(
  cm_levels[max.col(W_mat, ties.method = "first")],
  levels = cm_levels
)
names(node_cm) <- colnames(prop_mat)

# Gate status (for annotation / transparency)
gate_df <- read.delim(
  file.path(BASE, "cluster/gate.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
rownames(gate_df) <- gate_df$cm

# Consistent 13-CM color palette (distinct, publication-grade)
cm_palette <- c(
  CM01 = "#E41A1C", CM02 = "#377EB8", CM03 = "#4DAF4A", CM04 = "#984EA3",
  CM05 = "#FF7F00", CM06 = "#A65628", CM07 = "#F781BF", CM08 = "#1B9E77",
  CM09 = "#D95F02", CM10 = "#7570B3", CM11 = "#E7298A", CM12 = "#66A61E",
  CM13 = "#E6AB02"
)

lineage_levels <- sort(unique(node_lineage))
lineage_colors <- setNames(
  colorRampPalette(brewer.pal(10, "Paired"))(length(lineage_levels)),
  lineage_levels
)

# ------------------------------------------------------------------
# 2. Panel A: Correlation Matrix & CM Block-Diagonal Heatmap
# ------------------------------------------------------------------
cat("Generating Panel A (Correlation matrix)...\n")

prop_scaled <- scale(prop_mat)
cor_mat <- cor(prop_scaled, method = "pearson", use = "pairwise.complete.obs")
cor_mat[is.na(cor_mat)] <- 0

# Order subsets by their CoVarNet CM (CM01..CM13), and Ward.D clustering within each CM block
ordered_nodes <- unlist(lapply(cm_levels, function(cm) {
  sub_nodes <- names(node_cm)[node_cm == cm]
  if (length(sub_nodes) <= 2) {
    # Order by descending W weight
    sub_nodes[order(W_mat[sub_nodes, cm], decreasing = TRUE)]
  } else {
    hc_sub <- hclust(dist(cor_mat[sub_nodes, sub_nodes, drop = FALSE]), method = "ward.D")
    sub_nodes[hc_sub$order]
  }
}))

cor_ord     <- cor_mat[ordered_nodes, ordered_nodes, drop = FALSE]
node_cm_ord <- node_cm[ordered_nodes]
node_lin_ord <- factor(node_lineage[ordered_nodes], levels = lineage_levels)

col_cor <- colorRamp2(c(-0.4, 0, 0.4), c("#2166AC", "#F7F7F7", "#B2182B"))

left_ha_A <- rowAnnotation(
  CM = node_cm_ord,
  Lineage = node_lin_ord,
  col = list(CM = cm_palette, Lineage = lineage_colors),
  annotation_name_gp = gpar(fontsize = 7),
  simple_anno_size = unit(3, "mm"),
  show_legend = c(CM = TRUE, Lineage = TRUE)
)

top_ha_A <- HeatmapAnnotation(
  CM = node_cm_ord,
  col = list(CM = cm_palette),
  show_annotation_name = FALSE,
  simple_anno_size = unit(3, "mm"),
  show_legend = FALSE
)

ht_A <- Heatmap(
  cor_ord,
  name = "Pearson's r",
  col = col_cor,
  top_annotation = top_ha_A,
  left_annotation = left_ha_A,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = node_cm_ord,
  column_split = node_cm_ord,
  row_title_gp = gpar(fontsize = 8, fontface = "bold"),
  row_title_rot = 0,
  column_title_gp = gpar(fontsize = 8, fontface = "bold"),
  column_title_rot = 90,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 5.5),
  border = TRUE,
  row_gap = unit(0.8, "mm"),
  column_gap = unit(0.8, "mm"),
  use_raster = TRUE,
  raster_quality = 4
)

save_ht <- function(ht, filename_base, width, height, extra_legends = NULL) {
  if (!substr(filename_base, 7L, 7L) %in% panels) return(invisible(NULL))
  pdf(file.path(FIG, paste0(filename_base, ".pdf")), width = width, height = height, useDingbats = FALSE)
  if (is.null(extra_legends)) {
    drawn <- draw(ht, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
  } else {
    drawn <- draw(ht, merge_legend = TRUE, annotation_legend_list = extra_legends,
                  heatmap_legend_side = "right", annotation_legend_side = "right")
  }
  dev.off()

  png(file.path(FIG, paste0(filename_base, ".png")), width = width, height = height, units = "in", res = 300)
  if (is.null(extra_legends)) {
    draw(ht, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
  } else {
    draw(ht, merge_legend = TRUE, annotation_legend_list = extra_legends,
         heatmap_legend_side = "right", annotation_legend_side = "right")
  }
  dev.off()
  invisible(drawn)
}

save_ht(ht_A, "Panel_A_CM_correlation", width = 14, height = 13.5)

if ("A" %in% panels) {
  # Save correlation matrix & node-CM mapping
  write.table(cor_ord, file = file.path(DISPLAY, "Panel_A_Pearson_r.tsv"),
              sep = "\t", quote = FALSE, col.names = NA)
  write.table(
    data.frame(node = ordered_nodes, CM = as.character(node_cm_ord), Lineage = as.character(node_lin_ord),
               primary_W = sapply(ordered_nodes, function(nd) W_mat[nd, as.character(node_cm[nd])])),
    file = file.path(TAB, "Panel_A_node_CM_order.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

# ------------------------------------------------------------------
# 3. Panel B: Patient Dominant CM Subtype & Abundance Heatmap
# ------------------------------------------------------------------
cat("Generating Panel B (Patient dominant CM subtype heatmap)...\n")

# Order patients by Dominant_CM and CancerType (most frequent cancer types first within each CM)
cancer_freq <- names(sort(table(meta_df$CancerType), decreasing = TRUE))
meta_df$CancerType_f <- factor(meta_df$CancerType, levels = cancer_freq)
patient_order <- order(meta_df$Dominant_CM, meta_df$CancerType_f)
meta_ordered  <- meta_df[patient_order, , drop = FALSE]

# Transpose: rows = 133 cell subsets (same order as Panel A), cols = 1,084 ordered samples
mat_B <- t(prop_scaled[patient_order, ordered_nodes, drop = FALSE])

cancer_colors <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(cancer_freq)),
  cancer_freq
)

top_ha_B <- HeatmapAnnotation(
  Cancer = meta_ordered$CancerType_f,
  CM_subtype = meta_ordered$Dominant_CM,
  col = list(Cancer = cancer_colors, CM_subtype = cm_palette),
  annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
  simple_anno_size = unit(3.5, "mm"),
  annotation_legend_param = list(
    Cancer = list(ncol = 2, title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 6.5)),
    CM_subtype = list(ncol = 1, title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 7))
  )
)

left_ha_B <- rowAnnotation(
  CM = node_cm_ord,
  col = list(CM = cm_palette),
  show_annotation_name = FALSE,
  simple_anno_size = unit(3, "mm"),
  show_legend = FALSE
)

col_z <- colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B"))

ht_B <- Heatmap(
  mat_B,
  name = "Scaled fraction",
  col = col_z,
  top_annotation = top_ha_B,
  left_annotation = left_ha_B,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_split = meta_ordered$Dominant_CM,
  row_split = node_cm_ord,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 5.5),
  column_title_gp = gpar(fontsize = 8, fontface = "bold"),
  column_title_rot = 45,
  row_title_gp = gpar(fontsize = 8, fontface = "bold"),
  row_title_rot = 0,
  column_gap = unit(0.8, "mm"),
  row_gap = unit(0.8, "mm"),
  border = TRUE,
  use_raster = TRUE,
  raster_quality = 4
)

save_ht(ht_B, "Panel_B_Patient_CM_subtype", width = 16, height = 14)
if ("B" %in% panels) {
  write.table(mat_B, file = file.path(DISPLAY, "Panel_B_standardized_fractions.tsv"),
              sep = "\t", quote = FALSE, col.names = NA)
  write.table(data.frame(unit = rownames(meta_ordered), CancerType = meta_ordered$CancerType,
                         Dominant_CM = meta_ordered$Dominant_CM),
              file = file.path(DISPLAY, "Panel_B_column_annotations.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# ------------------------------------------------------------------
# 4. Panel C / D / E: Differential Pathway / Cytokine / TF Activity
#    One-vs-Rest linear regression adjusting for CancerType + Study
# ------------------------------------------------------------------
run_diff_activity <- function(act_path, meta_df, title, out_prefix,
                              max_features = NULL, width = 10, height = 5.5) {
  cat(sprintf("Running differential activity for %s...\n", title))
  act_df <- read.delim(act_path, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(act_df) <- as.character(act_df[[1]])
  act_mat <- as.matrix(act_df[, -1, drop = FALSE])
  storage.mode(act_mat) <- "numeric"

  common_pts <- intersect(rownames(act_mat), rownames(meta_df))
  act_mat  <- act_mat[common_pts, , drop = FALSE]
  meta_sub <- meta_df[common_pts, , drop = FALSE]

  cms      <- levels(meta_sub$Dominant_CM)
  features <- colnames(act_mat)

  coef_mat <- matrix(NA_real_, nrow = length(cms), ncol = length(features), dimnames = list(cms, features))
  pval_mat <- matrix(NA_real_, nrow = length(cms), ncol = length(features), dimnames = list(cms, features))

  # Covariates: CancerType + Study (per Methods & user note)
  cancer_fac <- factor(meta_sub$CancerType)
  study_fac  <- factor(meta_sub$Study)

  for (cm in cms) {
    is_cm <- as.numeric(meta_sub$Dominant_CM == cm)
    # Build design matrix once per CM for fast, exact OLS identical to lm(y ~ group + cancer + study)
    df_cov <- data.frame(group = is_cm, cancer = cancer_fac, study = study_fac)
    # Fit feature-by-feature using lm() to stay 100% faithful to user's code & handle any NAs safely
    for (feat in features) {
      df_lm <- data.frame(y = act_mat[, feat], group = is_cm, cancer = cancer_fac, study = study_fac)
      fit <- lm(y ~ group + cancer + study, data = df_lm)
      s <- summary(fit)$coefficients
      if ("group" %in% rownames(s)) {
        coef_mat[cm, feat] <- s["group", "Estimate"]
        pval_mat[cm, feat] <- s["group", "Pr(>|t|)"]
      }
    }
  }

  # BH multiple testing correction across the full CM x feature matrix
  padj_mat <- matrix(
    p.adjust(as.vector(pval_mat), method = "BH"),
    nrow = nrow(pval_mat), ncol = ncol(pval_mat),
    dimnames = dimnames(pval_mat)
  )

  # Save full statistical tables
  long_res <- do.call(rbind, lapply(cms, function(cm) {
    data.frame(
      CM = cm,
      feature = features,
      coef = coef_mat[cm, ],
      pval = pval_mat[cm, ],
      padj = padj_mat[cm, ],
      stringsAsFactors = FALSE
    )
  }))
  write.table(
    long_res,
    file = file.path(TAB, paste0(out_prefix, "_stats_full.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  # Feature selection for plotting if too many features (e.g., DoRothEA TFs)
  plot_features <- features
  if (!is.null(max_features) && length(features) > max_features) {
    # Pick top 3-4 strongest positive significant features per CM, then fill by min padj
    picked <- character(0)
    per_cm <- max(2, ceiling(max_features / length(cms)))
    for (cm in cms) {
      sig_idx <- which(!is.na(padj_mat[cm, ]) & padj_mat[cm, ] < 0.05 & coef_mat[cm, ] > 0)
      if (length(sig_idx) > 0) {
        ord <- sig_idx[order(coef_mat[cm, sig_idx], decreasing = TRUE)]
        picked <- unique(c(picked, features[head(ord, per_cm)]))
      }
    }
    # If more than max_features, prioritize lowest padj across CMs; if fewer, top up by lowest min padj
    min_p <- apply(padj_mat, 2, min, na.rm = TRUE)
    max_abs <- apply(abs(coef_mat), 2, max, na.rm = TRUE)
    if (length(picked) < max_features) {
      rem <- setdiff(features[order(min_p, -max_abs)], picked)
      picked <- c(picked, head(rem, max_features - length(picked)))
    } else if (length(picked) > max_features) {
      picked <- picked[order(min_p[picked], -max_abs[picked])][1:max_features]
    }
    plot_features <- picked
    cat(sprintf("  Selected top %d / %d features for plotting (%s)\n", length(plot_features), length(features), title))
  }

  c_plot <- coef_mat[, plot_features, drop = FALSE]
  p_plot <- padj_mat[, plot_features, drop = FALSE]

  # Symmetric color ramp at 98th percentile of |coef|
  lim <- as.numeric(quantile(abs(c_plot), 0.98, na.rm = TRUE))
  if (is.na(lim) || lim <= 0) lim <- max(abs(c_plot), na.rm = TRUE)
  if (is.na(lim) || lim <= 0) lim <- 1
  col_coef <- colorRamp2(c(-lim, 0, lim), c("#2166AC", "#F7F7F7", "#B2182B"))

  left_ha <- rowAnnotation(
    CM = factor(rownames(c_plot), levels = cm_levels),
    col = list(CM = cm_palette),
    show_annotation_name = FALSE,
    simple_anno_size = unit(2.5, "mm"),
    show_legend = FALSE
  )

  ht <- Heatmap(
    c_plot,
    name = "coef",
    col = col_coef,
    left_annotation = left_ha,
    column_title = title,
    column_title_gp = gpar(fontsize = 11, fontface = "bold"),
    cluster_rows = FALSE,
    cluster_columns = TRUE,
    show_column_dend = FALSE,
    row_names_side = "left",
    column_names_rot = 90,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 8),
    border = TRUE,
    cell_fun = function(j, i, x, y, width, height, fill) {
      p <- p_plot[i, j]
      if (!is.na(p)) {
        if (p < 0.001) {
          grid.points(x, y, pch = 16, size = unit(2.8, "mm"), gp = gpar(col = "white"))
        } else if (p < 0.01) {
          grid.points(x, y, pch = 16, size = unit(1.9, "mm"), gp = gpar(col = "white"))
        } else if (p < 0.1) {
          grid.points(x, y, pch = 16, size = unit(1.1, "mm"), gp = gpar(col = "white"))
        }
      }
    }
  )

  lgd_sig <- Legend(
    labels = c("< 0.001", "< 0.01", "< 0.1"),
    title = "Adjust.p",
    type = "points",
    pch = 16,
    legend_gp = gpar(col = "black"),
    size = unit(c(2.8, 1.9, 1.1), "mm"),
    background = "white"
  )

  drawn <- save_ht(ht, out_prefix, width = width, height = height, extra_legends = list(lgd_sig))
  plot_order <- unlist(column_order(drawn), use.names = FALSE)
  display <- data.frame(
    CM = rep(rownames(c_plot), times = length(plot_order)),
    feature = rep(colnames(c_plot)[plot_order], each = nrow(c_plot)),
    coef = as.vector(c_plot[, plot_order, drop = FALSE]),
    padj = as.vector(p_plot[, plot_order, drop = FALSE]),
    color_limit = lim
  )
  write.table(display, file = file.path(DISPLAY, paste0(out_prefix, "_display_values.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  n_sig001 <- sum(padj_mat < 0.001, na.rm = TRUE)
  n_sig01  <- sum(padj_mat < 0.01, na.rm = TRUE)
  n_sig10  <- sum(padj_mat < 0.1, na.rm = TRUE)
  cat(sprintf("  %s summary: features=%d, sig(p<0.001)=%d, sig(p<0.01)=%d, sig(p<0.1)=%d\n",
              title, length(features), n_sig001, n_sig01, n_sig10))
  invisible(list(ht = ht, lgd = lgd_sig, coef = coef_mat, padj = padj_mat))
}

if ("C" %in% panels) {
  res_C <- run_diff_activity(
    file.path(RUN, "progeny_activity.tsv"), meta_df,
    title = "Differential cancer pathways (PROGENy)",
    out_prefix = "Panel_C_PROGENy_pathways",
    max_features = NULL, width = 7.5, height = 5.8
  )
}

if ("D" %in% panels) {
  res_D <- run_diff_activity(
    file.path(RUN, "cytosig_activity.tsv"), meta_df,
    title = "Differential cytokine activities (CytoSig)",
    out_prefix = "Panel_D_CytoSig_cytokines",
    max_features = NULL, width = 12.5, height = 5.8
  )
}

if ("E" %in% panels) {
  res_E <- run_diff_activity(
    file.path(RUN, "dorothea_activity.tsv"), meta_df,
    title = "Differential TFs (DoRothEA A-C, top 45)",
    out_prefix = "Panel_E_DoRothEA_TFs",
    max_features = 45, width = 13.0, height = 5.8
  )
}

if (all(c("C", "D", "E") %in% panels)) {
  # Combined C + D + E vertical stack (single-page overview)
  cat("Generating combined Panels C-E overview...\n")
  pdf(file.path(FIG, "Panels_CDE_combined.pdf"), width = 13.5, height = 15.5, useDingbats = FALSE)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(1, 1, 1), "null"))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  draw(res_C$ht, newpage = FALSE, annotation_legend_list = list(res_C$lgd))
  popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  draw(res_D$ht, newpage = FALSE, annotation_legend_list = list(res_D$lgd))
  popViewport()
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1))
  draw(res_E$ht, newpage = FALSE, annotation_legend_list = list(res_E$lgd))
  popViewport()
  popViewport()
  dev.off()

  png(file.path(FIG, "Panels_CDE_combined.png"), width = 13.5, height = 15.5, units = "in", res = 300)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(1, 1, 1), "null"))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  draw(res_C$ht, newpage = FALSE, annotation_legend_list = list(res_C$lgd))
  popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  draw(res_D$ht, newpage = FALSE, annotation_legend_list = list(res_D$lgd))
  popViewport()
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1))
  draw(res_E$ht, newpage = FALSE, annotation_legend_list = list(res_E$lgd))
  popViewport()
  popViewport()
  dev.off()
}

cat("Requested panels complete: ", paste(panels, collapse = ", "), "\n", sep = "")
