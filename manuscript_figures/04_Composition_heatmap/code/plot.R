# usage: Rscript plot.R atlas|ici OUT     (reads OUT/<cohort>/*.tsv written by compute.py)
suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize); library(grid)})
a <- commandArgs(TRUE); co <- a[1]; D <- file.path(a[2], co); ht_opt$message <- FALSE
rd <- function(f) read.delim(file.path(D, f), check.names=FALSE, row.names=1, na.strings="NA", quote="")
at <- co == "atlas"
G <- if (at) c(CD4T="CD4 T", CD8T="CD8 T", NKILC="NK/ILC", B="B", Plasma="Plasma", MonoMac="Mono/Mac", DC="DC", Gran="Granulocyte/mast", FibMural="Fibroblast/mural", EC="Endothelial") else
  c(TNK="T/NK", BPlasma="B/plasma", Myeloid="Myeloid", Mast="Mast", Stromal="Stromal", Endothelial="Endothelial")
COL <- c(CD4T="#4C78A8", CD8T="#9DBAD9", NKILC="#72B7D2", B="#9270B3", Plasma="#C39BD3", MonoMac="#E99A43", DC="#F3C691", Gran="#D4AE42", FibMural="#59A14F", EC="#D95F5F",
         TNK="#4C78A8", BPlasma="#9270B3", Myeloid="#E99A43", Mast="#D4AE42", Stromal="#59A14F", Endothelial="#D95F5F")[names(G)]
lab <- function(s) {
  s <- sub("^(CD4T|MonoMac|DC|EC|B|Gran|NKILC|TNK|Myeloid|Stromal|BPlasma|Endothelial)_", "", sub("^CD8T_", "CD8 ", s))
  fix <- c(TnTcm="CD4 Tn/Tcm", Th17="CD4 Th17", Treg="CD4 Treg", TregLike="CD4 Treg-like", "CD8 TnTcm"="CD8 Tn/Tcm", CD16NK="CD16 NK", CD56brightLike="CD56bright NK-like",
    Naive="Naive B", MemoryLike="Memory B-like", Memory="Memory B", Atypical="Atypical B", GC="GC B", GCLike="GC B-like", MacLike="Macrophage-like", SPP1MacLike="SPP1 Mac-like", LAMLike="LAM-like",
    ClassicalMono="Classical mono", NonclassicalMono="Nonclassical mono", ResidentMacLike="Resident Mac-like", AlveolarMacLike="Alveolar Mac-like", LCLike="LC-like",
    Mural_SMC="SMC", Fib_MatrixCAF="Matrix CAF", Fib_MatrixCAFLike="Matrix CAF-like", Fib_iCAFLike="iCAF-like", Fib_AdventitialLike="Adventitial Fib-like", Fib_WNT4Like="WNT4 Fib-like",
    Mural_Pericyte="Pericyte", Mural_PericyteLike="Pericyte-like", Mast="Mast cell", LSECLike="LSEC-like",
    CD4_Treg="CD4 Treg", CD4_conv="CD4 Tconv", CD8_ab="CD8 T", NK_CD56bright="CD56bright NK", NK_CD56dim="CD56dim NK", B_GC="GC B", B_atypical="Atypical B", B_mem="Memory B", B_naive="Naive B",
    Plasma_IgG="IgG plasma", Plasma_other="Other plasma", EC_arterial="Arterial", EC_capven_COL15A1="COL15A1 cap/venous", EC_tip="Tip", EC_venous="Venous", mregDC_LAMP3="LAMP3 mregDC",
    Mac_C1Q_FOLR2="C1Q/FOLR2 Mac", Mac_CXCL9_IFN="CXCL9/IFN Mac", Mac_IL1B_inflam="IL1B inflammatory Mac", Mac_MARCO="MARCO Mac", Mac_SPP1_TREM2="SPP1/TREM2 Mac", Mono_CD14="CD14 mono", Mono_CD16="CD16 mono",
    CAF_inflam="Inflammatory CAF", CAF_matrix="Matrix CAF", Fib_APOD="APOD Fib", Fib_CCL19="CCL19 Fib", Fib_PI16="PI16 Fib")
  ifelse(s %in% names(fix), fix[s], gsub("_", " ", sub("Like$", "-like", s)))
}
ref <- rd("identity_reference.tsv"); fine <- rownames(ref)[ref$drawn == "True" | ref$drawn == TRUE]
E1 <- rd("identity_enrichment.tsv"); P1 <- rd("identity_proportion.tsv"); E0 <- rd("major_enrichment.tsv"); P0 <- rd("major_proportion.tsv")
CC <- rd("cancer_counts.tsv"); ca <- rownames(CC); stopifnot(setequal(ca, colnames(E1)[-1]), all(names(G) %in% rownames(E0)))
M <- as.matrix(E1[fine, ca]); lin <- E1[fine, "lineage"]
dc <- dist(t(M)); stopifnot(!anyNA(dc)); hc <- as.dendrogram(hclust(dc, "average"))
hc <- reorder(hc, colMeans(M, na.rm=TRUE), mean); co_ <- order.dendrogram(hc)
ro <- unlist(lapply(names(G), function(g) { i <- which(lin == g); if (length(i) < 3) return(i); d <- dist(M[i, ]); stopifnot(!anyNA(d)); i[hclust(d, "average")$order] }))
rows <- c(names(G), fine[ro]); blk <- c(rep("Major lineage", length(G)), G[lin[ro]]); blk <- factor(blk, c("Major lineage", unique(blk[-seq_along(G)])))
rl <- c(names(G), lin[ro]); rn <- unname(c(G, lab(fine[ro]))); stopifnot(!anyDuplicated(paste(blk, rn)))
E <- as.matrix(rbind(E0[names(G), ca], E1[fine[ro], ca])); P <- as.matrix(rbind(P0[names(G), ca], P1[fine[ro], ca]))
stopifnot(identical(is.na(E), is.na(P)))
write.table(data.frame(order=seq_along(rows), state=rows, label=rn, block=blk, lineage=rl, denominator=ifelse(blk == "Major lineage", "TME", "parent lineage")), file.path(D, "row_order.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(order=seq_along(ca), cancer=ca[co_]), file.path(D, "column_order.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
w <- if (at) 3.5 else 7; h <- 2.75; fs <- 6; FF <- "Liberation Sans"
gp <- function(...) gpar(fontfamily=FF, ...)
CAP <- 0.6
draw1 <- function(X, kind, out) {
  cf <- if (kind == "enr") colorRamp2(c(-2, 0, 2), c("#3B6FA5", "#F7F7F7", "#B94050")) else colorRamp2(c(0, .15, .3, .45, .6), c("#FFFFFF", "#B9DDD8", "#66AFA9", "#1F7A78", "#0B4347"))
  top <- HeatmapAnnotation(Patients=anno_text(as.character(CC[ca, "patients"]), rot=0, just="center", location=.5, gp=gp(fontsize=5.2), height=unit(2.6, "mm")),
    Datasets=anno_text(as.character(CC[ca, "datasets"]), rot=0, just="center", location=.5, gp=gp(fontsize=5.2, col="#666666"), height=unit(2.6, "mm")), gap=unit(0, "mm"), show_annotation_name=FALSE)
  left <- rowAnnotation(lin=rl, col=list(lin=COL), show_legend=FALSE, show_annotation_name=FALSE, simple_anno_size=unit(1.8, "mm"), gp=gpar(col=NA))
  ng <- nlevels(blk); gaps <- unit(c(2.6, rep(1.1, ng-2)), "mm")
  H <- Heatmap(X, name="h", col=cf, na_col="#D9D9D9", rect_gp=gpar(col="white", lwd=.6), cluster_rows=FALSE, cluster_columns=hc, column_dend_height=unit(6, "mm"), column_dend_gp=gpar(lwd=.5, col="#555555"),
    row_split=blk, row_gap=gaps, cluster_row_slices=FALSE, row_title_rot=0, row_title_gp=gp(fontsize=6.3, fontface="bold"), row_title_side="left", row_labels=rn, row_names_side="right", row_names_gp=gp(fontsize=fs), row_names_max_width=unit(40, "mm"),
    column_labels=ca, column_names_rot=if (at) 90 else 45, column_names_gp=gp(fontsize=6.3), top_annotation=top, left_annotation=left, width=unit(w*ncol(X), "mm"), height=unit(h*nrow(X), "mm") + sum(gaps), show_heatmap_legend=FALSE)
  L <- if (kind == "enr") Legend(col_fun=cf, at=-2:2, labels=c("\u2264\u22122", "\u22121", "0", "1", "\u22652"), title="log2 enrichment", title_gp=gp(fontsize=6.3), labels_gp=gp(fontsize=5.8), legend_height=unit(20, "mm"), grid_width=unit(2.4, "mm")) else
    Legend(col_fun=cf, at=c(0, .2, .4, .6), labels=c("0", "0.2", "0.4", "\u22650.6"), title="Proportion", title_gp=gp(fontsize=6.3), labels_gp=gp(fontsize=5.8), legend_height=unit(20, "mm"), grid_width=unit(2.4, "mm"), border="#BBBBBB")
  lg <- if (anyNA(X)) packLegend(L, Legend(labels="Missing", legend_gp=gpar(fill="#D9D9D9"), labels_gp=gp(fontsize=5.8), grid_width=unit(2.4, "mm"), grid_height=unit(2.4, "mm")), row_gap=unit(2, "mm")) else packLegend(L)
  W <- w*ncol(X) + 24 + 26 + 20; HH <- h*nrow(X) + 2.6 + 1.1*(ng-2) + 6 + 5.2 + 20
  f <- file.path(a[2], out); go <- function() {
    draw(H, heatmap_legend_list=list(lg), heatmap_legend_side="right", padding=unit(c(2, 2, 2, 2), "mm"), align_heatmap_legend="heatmap_top")
    for (k in c("Patients", "Datasets")) decorate_annotation(k, grid.text(k, x=unit(1, "npc")+unit(1, "mm"), just="left", gp=gp(fontsize=5.2, col=if (k == "Patients") "black" else "#666666")))
  }
  cairo_pdf(paste0(f, ".pdf"), W/25.4, HH/25.4, family=FF); go(); dev.off()
  svglite::svglite(paste0(f, ".svg"), W/25.4, HH/25.4); go(); dev.off()
  png(paste0(f, ".png"), W/25.4, HH/25.4, units="in", res=600, type="cairo", family=FF); go(); dev.off()
  cat(out, W, "x", HH, "mm; clipped:", sum(if (kind == "enr") abs(X) > 2 else X > CAP, na.rm=TRUE), "missing:", sum(is.na(X)), "of", length(X), "\n")
}
n <- if (at) c("04A_Atlas_cell_state_enrichment", "04C_Atlas_cell_state_proportion") else c("04B_ICI_cell_state_enrichment", "04D_ICI_cell_state_proportion")
draw1(E, "enr", n[1]); draw1(P, "prop", n[2])
