suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize); library(grid)}); D <- commandArgs(TRUE)[1]; ht_opt$message <- FALSE; FF <- "Liberation Sans"; gp <- function(...) gpar(fontfamily=FF, ...)
rd <- function(f) read.delim(file.path(D,f), row.names=1, check.names=FALSE, na.strings="NA"); E <- rd("enrichment.tsv"); P <- rd("proportion.tsv"); CC <- rd("cancer_counts.tsv")
src <- readLines("plot.R"); i <- grep("^lab <- function", src); j <- i-1+which(src[i:length(src)] == "}")[1]; eval(parse(text=src[i:j]))   # same row labels as the main figures
G <- c(T="T",NK="NK",BPlasma="B/plasma",Myeloid="Myeloid",Stromal="Stromal",Endothelial="Endothelial"); COL <- c(T="#4C78A8",NK="#72B7D2",BPlasma="#9270B3",Myeloid="#E99A43",Stromal="#59A14F",Endothelial="#D95F5F")
lin <- E$lineage; M <- as.matrix(E[,-1]); ca <- colnames(M); tonly <- colSums(!is.na(M[lin != "T",,drop=FALSE])) == 0
ro <- unlist(lapply(names(G), function(g) {i <- which(lin==g); if (length(i)<3) return(i); d <- dist(M[i,]); stopifnot(!anyNA(d)); i[hclust(d,"average")$order]}))
M <- M[ro,]; P <- as.matrix(P[rownames(M),ca]); lin <- lin[ro]; stopifnot(identical(is.na(M),is.na(P)))
sl <- factor(ifelse(tonly,"b","a")); hf <- function(x) {k <- if (all(rownames(x) %in% ca)) rownames(x) else colnames(x); d <- dist(t(M[,k])); stopifnot(!anyNA(d)); hclust(d,"average")}
draw1 <- function(X, enr, out) {
  cf <- if (enr) colorRamp2(c(-2,0,2),c("#3B6FA5","#F7F7F7","#B94050")) else colorRamp2(c(0,.15,.3,.45,.6),c("#FFFFFF","#B9DDD8","#66AFA9","#1F7A78","#0B4347"))
  an <- function(k,col) anno_text(as.character(CC[ca,k]),rot=0,just="center",location=.5,gp=gp(fontsize=5.2,col=col),height=unit(2.6,"mm"))
  top <- HeatmapAnnotation(Patients=an("patients","black"),Enriched=an("enriched_patients","#666666"),Datasets=an("datasets","#666666"),gap=unit(0,"mm"),show_annotation_name=FALSE)
  left <- rowAnnotation(lin=lin,col=list(lin=COL),show_legend=FALSE,show_annotation_name=FALSE,simple_anno_size=unit(1.8,"mm"),gp=gpar(col=NA))
  H <- Heatmap(X,name="h",col=cf,na_col="#D9D9D9",rect_gp=gpar(col="white",lwd=.6),cluster_rows=FALSE,cluster_columns=hf,column_dend_reorder=FALSE,cluster_column_slices=FALSE,column_split=sl,column_gap=unit(1.6,"mm"),column_title=NULL,
    column_dend_height=unit(6,"mm"),column_dend_gp=gpar(lwd=.5,col="#555555"),row_split=factor(G[lin],unname(G)),row_gap=unit(1.1,"mm"),cluster_row_slices=FALSE,row_title_rot=0,row_title_gp=gp(fontsize=6.3,fontface="bold"),
    row_labels=unname(lab(rownames(X))),row_names_gp=gp(fontsize=6),row_names_max_width=unit(40,"mm"),column_names_rot=45,column_names_gp=gp(fontsize=6.3),top_annotation=top,left_annotation=left,
    width=unit(6*ncol(X)+1.6,"mm"),height=unit(2.75*nrow(X)+5.5,"mm"),show_heatmap_legend=FALSE)
  L <- Legend(col_fun=cf,at=if(enr) -2:2 else c(0,.2,.4,.6),labels=if(enr) c("\u2264\u22122","\u22121","0","1","\u22652") else c("0","0.2","0.4","\u22650.6"),title=if(enr) "log2 enrichment" else "Proportion",title_gp=gp(fontsize=6.3),labels_gp=gp(fontsize=5.8),legend_height=unit(20,"mm"),grid_width=unit(2.4,"mm"))
  lg <- packLegend(L,Legend(labels="Missing",legend_gp=gpar(fill="#D9D9D9"),labels_gp=gp(fontsize=5.8),grid_width=unit(2.4,"mm"),grid_height=unit(2.4,"mm")),row_gap=unit(2,"mm"))
  W <- (6*ncol(X)+74)/25.4; HH <- (2.75*nrow(X)+38)/25.4; f <- file.path(D,out)
  go <- function() {draw(H,heatmap_legend_list=list(lg),padding=unit(rep(2,4),"mm"),align_heatmap_legend="heatmap_top"); z <- c(Patients="Patients",Enriched="From enriched cohorts",Datasets="Datasets")
    for (k in names(z)) decorate_annotation(k,grid.text(z[[k]],x=unit(1,"npc")+unit(1,"mm"),just="left",gp=gp(fontsize=5.2,col=if(k=="Patients") "black" else "#666666")),slice=2)}
  cairo_pdf(paste0(f,".pdf"),W,HH,family=FF); go(); dev.off(); svglite::svglite(paste0(f,".svg"),W,HH); go(); dev.off(); png(paste0(f,".png"),W,HH,units="in",res=600,type="cairo",family=FF); go(); dev.off()
  cat(out,"missing",sum(is.na(X)),"of",length(X),"clipped",sum(if(enr) abs(X)>2 else X>.6,na.rm=TRUE),"\n") }
draw1(M,TRUE,"04B_ICI_cell_state_enrichment_wide"); draw1(P,FALSE,"04D_ICI_cell_state_proportion_wide")
