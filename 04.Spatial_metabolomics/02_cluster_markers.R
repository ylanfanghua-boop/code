#!/usr/bin/env Rscript
# 02_cluster_markers.R
# Cluster-versus-rest differential metabolites, pseudobulk heatmap and
# cluster-cluster correlations.
#
# Inputs
#   <objdir>/<section>_pixels.rds           from 01_clustering_qc.R
#   02_annotation/curated_annotation.tsv    optional compound labels
# Outputs (<out>/02_cluster_markers)
#   tables/markers_<section>.tsv, diff_<section>.tsv, union_features.tsv
#   tables/cluster_mean_z.tsv, cluster_region_like.tsv
#   tables/cluster_corr_<section>.tsv, cluster_corr_all.tsv
#   figures/heatmap_cluster_markers.png/.pdf, cluster_corr_<section>.png,
#   figures/cluster_corr_all.png/.pdf
#
# Rscript 02_cluster_markers.R --objdir results/01_clustering/objects --out results

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(presto)
  library(pheatmap)
  library(RColorBrewer)
})

## arguments
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  i <- match(key, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("missing value for ", key, call. = FALSE)
  args[i + 1]
}

obj_dir  <- get_arg("--objdir", file.path("results", "01_clustering", "objects"))
ann_file <- get_arg("--ann", file.path("00_data", "00_data", "02_annotation",
                                       "curated_annotation.tsv"))
out_dir  <- file.path(get_arg("--out", "results"), "02_cluster_markers")
cl_col   <- get_arg("--cluster_col", "cluster_res0.4")
padj_cut <- as.numeric(get_arg("--padj", "0.05"))
logfc_cut <- as.numeric(get_arg("--logfc", "1.0"))
pct_cut  <- as.numeric(get_arg("--pct_in", "0.1"))
clip     <- as.numeric(get_arg("--clip", "2.5"))
seed     <- as.integer(get_arg("--seed", "20261026"))

set.seed(seed)
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
for (d in c(tab_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

sections <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")
section_col <- c(V6_node = "#4E79A7", V6_internode = "#F28E2B",
                 V8_internode_down = "#E15759", V8_internode_up = "#76B7B2")
region_like_col <- c(GT_like = "#4D4D4D", Phl_like = "#377EB8", Xyl_like = "#E41A1C",
                     Epi_like = "#4DAF4A", TB_EP_like = "#FF7F00")

## compound annotation
ann <- NULL
if (file.exists(ann_file)) {
  ann <- read.delim(ann_file, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  ann <- ann[!duplicated(ann$mzname), c("mzname", "Name", "Formula", "KEGG", "Super_Class")]
}
add_ann <- function(d) {
  if (is.null(ann)) return(d)
  merge(d, ann, by.x = "feature", by.y = "mzname", all.x = TRUE, sort = FALSE)
}

## differential metabolites, one cluster against the rest
markers <- list(); union_feat <- character(0); means_full <- list()

for (s in sections) {
  f <- file.path(obj_dir, paste0(s, "_pixels.rds"))
  if (!file.exists(f)) { warning("missing ", f); next }

  obj <- readRDS(f)
  cl  <- factor(obj@meta.data[[cl_col]])
  X   <- LayerData(obj, assay = "META", layer = "data")
  cat(sprintf("\n== %s: %d pixels, %d m/z, %d clusters\n", s, ncol(X), nrow(X), nlevels(cl)))

  res <- wilcoxauc(X, cl)
  # pct_in is the percentage of pixels with non-zero intensity (0-100)
  res$significant <- !is.na(res$padj) & res$padj < padj_cut &
    abs(res$logFC) >= logfc_cut & res$pct_in >= pct_cut
  res$section <- s
  res <- add_ann(res[order(res$group, res$pval), ])
  markers[[s]] <- res

  sig <- res[res$significant, , drop = FALSE]
  union_feat <- union(union_feat, unique(sig$feature))
  cat(sprintf("   significant rows %d | differential m/z %d\n", nrow(sig), length(unique(sig$feature))))

  # pseudobulk means on all features (used for correlations)
  means_full[[s]] <- sapply(levels(cl), function(k)
    Matrix::rowMeans(X[, cl == k, drop = FALSE]))
  colnames(means_full[[s]]) <- paste0("C", levels(cl))

  rm(obj, X); gc(verbose = FALSE)
}

if (!length(union_feat)) stop("no differential features", call. = FALSE)
union_feat <- sort(union_feat)
cat(sprintf("\nunion of differential m/z: %d\n", length(union_feat)))

for (s in names(markers)) {
  write.table(markers[[s]], file.path(tab_dir, paste0("markers_", s, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(markers[[s]][markers[[s]]$significant, , drop = FALSE],
              file.path(tab_dir, paste0("diff_", s, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
write.table(data.frame(feature = union_feat), file.path(tab_dir, "union_features.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## heatmap: z-score across the clusters of each section
blocks <- list(); ann_col <- list()

for (s in names(markers)) {
  obj <- readRDS(file.path(obj_dir, paste0(s, "_pixels.rds")))
  cl  <- factor(obj@meta.data[[cl_col]])
  X   <- LayerData(obj, assay = "META", layer = "data")

  M <- sapply(levels(cl), function(k)
    Matrix::rowMeans(X[union_feat, cl == k, drop = FALSE]))
  M <- matrix(M, nrow = length(union_feat),
              dimnames = list(union_feat, paste0("C", levels(cl))))
  z <- t(scale(t(M)))
  z[!is.finite(z)] <- 0
  colnames(z) <- paste0(s, "_C", levels(cl))
  blocks[[s]] <- z

  # region most over-represented in each cluster (not the largest count)
  tb   <- table(cl, obj$region)
  frac <- sweep(tb, 1, rowSums(tb), "/")
  frac[!is.finite(frac)] <- 0
  empty <- rowSums(frac) == 0
  if (any(empty)) frac[empty, 1] <- 1
  bg   <- table(obj$region) / ncol(obj)
  enr  <- sweep(frac, 2, bg[colnames(frac)], "/")
  dom  <- colnames(enr)[apply(enr, 1, which.max)]
  ann_col[[s]] <- data.frame(sample = s, region_like = paste0(dom, "_like"),
                             row.names = colnames(z))
  rm(obj, X); gc(verbose = FALSE)
}

Z <- do.call(cbind, blocks)[union_feat, , drop = FALSE]
ann_col <- do.call(rbind, ann_col)
write.table(data.frame(feature = rownames(Z), round(Z, 4), check.names = FALSE),
            file.path(tab_dir, "cluster_mean_z.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

region_map <- data.frame(section = sub("_C.*$", "", rownames(ann_col)),
                         cluster = as.integer(sub(".*_C", "", rownames(ann_col))),
                         region_like = ann_col$region_like, row.names = NULL)
write.table(region_map, file.path(tab_dir, "cluster_region_like.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

Zc <- pmin(pmax(Z, -clip), clip)
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
brk <- seq(-clip, clip, length.out = 101)
ann_colors <- list(sample = section_col, region_like = region_like_col)
show_rn <- nrow(Zc) <= 150
H <- if (nrow(Zc) <= 200) 9 else if (nrow(Zc) <= 600) 13 else 17
main <- sprintf("Cluster differential metabolites (union n = %d)", nrow(Zc))

pheatmap(Zc, cluster_rows = TRUE, cluster_cols = TRUE, clustering_method = "complete",
         annotation_col = ann_col, annotation_colors = ann_colors,
         color = pal, breaks = brk, border_color = NA,
         show_rownames = show_rn, fontsize_row = if (show_rn) 4 else 1,
         fontsize_col = 5.5, angle_col = 90, main = main,
         filename = file.path(fig_dir, "heatmap_cluster_markers.png"),
         width = 11, height = H, dpi = 200)

pdf(file.path(fig_dir, "heatmap_cluster_markers.pdf"), width = 11, height = H)
pheatmap(Zc, cluster_rows = TRUE, cluster_cols = TRUE, clustering_method = "complete",
         annotation_col = ann_col, annotation_colors = ann_colors,
         color = pal, breaks = brk, border_color = NA,
         show_rownames = show_rn, fontsize_row = if (show_rn) 4 else 1,
         fontsize_col = 5.5, angle_col = 90, main = main)
dev.off()

## cluster-cluster Pearson correlation on the full pseudobulk profiles
cor_pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

for (s in names(means_full)) {
  C <- cor(means_full[[s]])
  write.table(data.frame(cluster = rownames(C), round(C, 4), check.names = FALSE),
              file.path(tab_dir, paste0("cluster_corr_", s, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  lo <- floor(min(C) * 20) / 20
  if (lo >= 0.999) lo <- 0.99
  pheatmap(C, cluster_rows = TRUE, cluster_cols = TRUE, display_numbers = TRUE,
           number_format = "%.2f", fontsize = 8, fontsize_number = 6.5,
           color = cor_pal, breaks = seq(lo, 1, length.out = 101), border_color = NA,
           main = sprintf("%s: cluster correlation (Pearson)", s),
           filename = file.path(fig_dir, paste0("cluster_corr_", s, ".png")),
           width = 6.4, height = 5.8, dpi = 200)
}

feat <- Reduce(intersect, lapply(means_full, rownames))
Mall <- do.call(cbind, lapply(sections, function(s) means_full[[s]][feat, , drop = FALSE]))
colnames(Mall) <- unlist(lapply(sections, function(s) paste0(s, "_C", sub("^C", "", colnames(means_full[[s]])))))
C_all <- cor(Mall)
write.table(data.frame(cluster = rownames(C_all), round(C_all, 4), check.names = FALSE),
            file.path(tab_dir, "cluster_corr_all.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

lay <- data.frame(row.names = colnames(Mall),
                  section = sub("_C.*$", "", colnames(Mall)))
lay$section <- factor(lay$section, levels = sections)
lo <- floor(min(C_all) * 20) / 20
if (lo >= 0.999) lo <- 0.99

pheatmap(C_all, cluster_rows = TRUE, cluster_cols = TRUE,
         annotation_col = data.frame(section = lay$section, row.names = rownames(lay)),
         annotation_colors = list(section = section_col),
         color = cor_pal, breaks = seq(lo, 1, length.out = 101), border_color = NA,
         fontsize = 6.5, fontsize_col = 5.5, angle_col = 90,
         main = sprintf("Cluster correlation, %d clusters from 4 sections", ncol(Mall)),
         filename = file.path(fig_dir, "cluster_corr_all.png"),
         width = 8.6, height = 7.4, dpi = 200)

pdf(file.path(fig_dir, "cluster_corr_all.pdf"), width = 8.6, height = 7.4)
pheatmap(C_all, cluster_rows = TRUE, cluster_cols = TRUE,
         annotation_col = data.frame(section = lay$section, row.names = rownames(lay)),
         annotation_colors = list(section = section_col),
         color = cor_pal, breaks = seq(lo, 1, length.out = 101), border_color = NA,
         fontsize = 6.5, fontsize_col = 5.5, angle_col = 90,
         main = sprintf("Cluster correlation, %d clusters from 4 sections", ncol(Mall)))
dev.off()

cat("\nDONE ->", out_dir, "\n")
