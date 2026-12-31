# Restore the exact R consensus tree and the archived permutation boxplot summaries.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
folder <- file.path(args[[1]], "cluster", "assemble")
rank_folder <- file.path(args[[1]], "cluster", "rank")
config <- jsonlite::read_json(file.path(folder, "complete.json"))
suppressPackageStartupMessages(library(NMF))
rank_file <- sprintf("K%02d", config$selected_rank)
model <- readRDS(file.path(rank_folder, paste0(rank_file, ".rds")))
consensus_dist <- as.dist(1 - consensus(model))
hc <- hclust(consensus_dist, method = "average")
survey <- read.delim(file.path(rank_folder, paste0(rank_file, ".tsv")))
stopifnot(isTRUE(all.equal(cor(consensus_dist, cophenetic(hc)), survey$cophenetic,
                           tolerance = 1e-12)))
n_leaf <- length(hc$order)
to_scipy <- function(index) ifelse(index < 0, -index - 1L, n_leaf + index - 1L)
tree <- data.frame(left = to_scipy(hc$merge[, 1]), right = to_scipy(hc$merge[, 2]),
                   height = hc$height)
member_count <- rep(1L, 2L * n_leaf - 1L)
for (i in seq_len(nrow(tree))) {
    member_count[n_leaf + i] <- member_count[tree$left[i] + 1L] +
                                member_count[tree$right[i] + 1L]
}
tree$members <- tail(member_count, -n_leaf)
groups <- cutree(hc, k = config$selected_rank)
silhouette <- cluster::silhouette(groups, consensus_dist)
tracks <- data.frame(consensus_cluster = unname(groups), silhouette = silhouette[, "sil_width"])

w <- read.delim(file.path(folder, "W.tsv"), row.names = 1, check.names = FALSE)
node <- read.delim(file.path(folder, "each_node.tsv"))
edge <- read.delim(file.path(folder, "global_edge.tsv"))
expected <- read.delim(file.path(folder, "CM_network_topology_and_permutation.tsv"))
adj <- matrix(0, nrow(w), nrow(w))
i <- match(edge$subCluster1, rownames(w))
j <- match(edge$subCluster2, rownames(w))
stopifnot(!anyNA(i), !anyNA(j), all(expected$cm == colnames(w)))
adj[cbind(i, j)] <- 1
adj[cbind(j, i)] <- 1

set.seed(config$permutation_seed)
rows <- lapply(seq_len(nrow(expected)), function(k) {
    cm <- expected$cm[k]
    n <- sum(node$cm == cm)
    stopifnot(n == expected$n_network_nodes[k], n >= 2L)
    possible <- choose(n, 2)
    null <- replicate(config$permutations, {
        ids <- sample.int(nrow(w), n)
        sum(adj[ids, ids, drop = FALSE]) / (2 * possible)
    })
    observed <- expected$n_network_edges[k] / possible
    p <- (1 + sum(null >= observed)) / (config$permutations + 1)
    stopifnot(isTRUE(all.equal(p, expected$permutation_P[k], tolerance = 1e-12)),
              isTRUE(all.equal(mean(null), expected$null_mean[k], tolerance = 1e-12)),
              isTRUE(all.equal(observed, expected$connectivity[k], tolerance = 1e-12)))
    b <- boxplot.stats(null)$stats
    data.frame(cm, low = b[1], q1 = b[2], median = b[3], q3 = b[4], high = b[5],
               mean = mean(null), nperm = length(null))
})
tables <- list(consensus_tree = tree, consensus_tracks = tracks,
               connectivity_null_boxplot = do.call(rbind, rows))
for (name in names(tables)) {
    cat("# ", name, "\n", sep = "")
    write.table(tables[[name]], stdout(), sep = "\t", row.names = FALSE, quote = FALSE)
}
