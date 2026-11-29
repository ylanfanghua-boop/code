#!/usr/bin/env Rscript
# Cluster-level differential metabolites and pseudobulk structure.
#
# For every section the clusters obtained in 01_clustering_qc.R are compared
# one-versus-rest with a Wilcoxon rank-sum test (presto). Significant features
# are pooled across sections, averaged per cluster, z-scored within each
# section and shown as a heatmap. Cluster-cluster Pearson correlations are
# computed on the same pseudobulk profiles.
#
# Inputs:
#   <objdir>/*_pixels.rds                  from 01_clustering_qc.R
#   02_annotation/curated_annotation.tsv   optional but recommended
#
# Outputs (<out>/02_cluster_markers):
#   tables/markers_<sample>.tsv      all tests, with a significant flag
#   tables/diff_<sample>.tsv         significant features only
#   tables/top_markers.tsv           top 10 per cluster
#   tables/union_features.tsv
#   tables/cluster_region_like.tsv
#   tables/cluster_mean_z.tsv
#   tables/cluster_corr_<sample>.tsv
#   tables/cluster_corr_all.tsv
#   figures/heatmap_cluster_markers.png/.pdf
#   figures/cluster_corr_all.png/.pdf
#   figures/cluster_corr_<sample>.png
#
# Example:
#   Rscript 02_cluster_markers.R --objdir results/01_clustering/objects \
#       --ann 00_data/00_data/02_annotation/curated_annotation.tsv \
#       --out results

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(presto)
  library(pheatmap)
  library(RColorBrewer)
})

## ---------------------------------------------------------------------------
## Arguments
## ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(key, default = NULL) {
  i <- match(key, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("missing value for ", key, call. = FALSE)
  args[i + 1]
}

obj_dir   <- get_arg("--objdir", "results/01_clustering/objects")
ann_file  <- get_arg("--ann", file.path("00_data", "00_data", "02_annotation",
                                        "curated_annotation.tsv"))
out_dir   <- file.path(get_arg("--out", "results"), "02_cluster_markers")
cl_col    <- get_arg("--cluster_col", "cluster_main")
padj_cut  <- as.numeric(get_arg("--padj", "0.05"))
logfc_cut <- as.numeric(get_arg("--logfc", "1.0"))
pct_cut   <- as.numeric(get_arg("--pct_in", "10")  # percentage (0–100))
top_n     <- as.integer(get_arg("--top_n", "10"))
seed      <- as.integer(get_arg("--seed", "20261026"))

set.seed(seed)
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
for (d in c(tab_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

sample_levels <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")
sample_cols <- c(V6_node = "#4E79A7", V6_internode = "#F28E2B",
                 V8_internode_down = "#E15759", V8_internode_up = "#76B7B2")
region_like_cols <- c(GT_like = "#4D4D4D", Phl_like = "#377EB8", Xyl_like = "#E41A1C",
                      Epi_like = "#4DAF4A", TB_EP_like = "#FF7F00")

## ---------------------------------------------------------------------------
## Annotation table
## ---------------------------------------------------------------------------
ann <- NULL
if (file.exists(ann_file)) {
  ann <- read.delim(ann_file, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  ann <- ann[!duplicated(ann$mzname), c("mzname", "Name", "Formula", "KEGG", "Super_Class")]
}

annotate <- function(res) {
  if (is.null(ann)) return(res)
  merge(res, ann, by.x = "feature", by.y = "mzname", all.x = TRUE, sort = FALSE)
}

## ---------------------------------------------------------------------------
## Differential metabolites, one cluster against the rest
## ---------------------------------------------------------------------------
marker_list <- list()
diff_list   <- list()
union_feat  <- character(0)
top_list    <- list()
region_map  <- list()
blocks      <- list()
means_all   <- list()

for (s in sample_levels) {
  f <- file.path(obj_dir, paste0(s, "_pixels.rds"))
  if (!file.exists(f)) {
    warning("missing ", f, "; skipped")
    next
  }
  obj <- readRDS(f)
  if (!cl_col %in% colnames(obj@meta.data)) {
    stop("column ", cl_col, " not found in ", s, call. = FALSE)
  }

  cl <- factor(obj@meta.data[[cl_col]])
  X  <- LayerData(obj, assay = "META", layer = "data")
  cat(sprintf("\n== %s == %d pixels, %d features, %d clusters\n",
              s, ncol(X), nrow(X), nlevels(cl)))

  ## one-vs-rest Wilcoxon; logFC is on the natural-log scale
  res <- wilcoxauc(X, cl)
  res$significant <- !is.na(res$padj) & res$padj < padj_cut &
    abs(res$logFC) >= logfc_cut & res$pct_in >= pct_cut
  res$sample <- s
  res <- annotate(res)
  res <- res[order(res$group, res$pval), ]

  marker_list[[s]] <- res
  sig <- res[res$significant, , drop = FALSE]
  diff_list[[s]] <- sig
  union_feat <- union(union_feat, unique(sig$feature))

  cat(sprintf("   significant rows: %d; unique m/z: %d\n", nrow(sig), length(unique(sig$feature))))

  ## top features per cluster, ranked by adjusted p then effect size
  if (nrow(sig)) {
    top_list[[s]] <- do.call(rbind, lapply(split(sig, sig$group), function(d) {
      d <- d[order(d$padj, -abs(d$logFC)), , drop = FALSE]
      head(d, top_n)
    }))
  }

  ## Cluster mean profiles used for the heatmap and the correlations
  lv <- levels(cl)
  M  <- sapply(lv, function(k) Matrix::rowMeans(X[, cl == k, drop = FALSE]))
  colnames(M) <- lv
  means_all[[s]] <- M

  ## Dominant ST region per cluster, by over-representation against the
  ## section background. Absolute counts always favour GT (68-88% of pixels).
  reg <- as.character(obj$region)
  tb <- table(cl, reg)
  frac <- tb / rowSums(tb)
  frac[!is.finite(frac)] <- 0
  empty_row <- rowSums(frac) == 0
  if (any(empty_row)) frac[empty_row, 1] <- 1
  bg <- table(reg) / sum(table(reg))
  enrich <- sweep(frac, 2, bg[colnames(frac)], "/")
  dom_idx <- apply(enrich, 1, which.max)
  dom <- colnames(enrich)[dom_idx]
  names(dom) <- rownames(enrich)
  region_map[[s]] <- data.frame(
    sample = s,
    cluster = as.integer(lv),
    region_like = paste0(dom[lv], "_like"),
    frac_dom = round(frac[cbind(seq_along(lv), dom_idx)], 3),
    enrich_dom = round(enrich[cbind(seq_along(lv), dom_idx)], 2),
    stringsAsFactors = FALSE
  )

  rm(obj, X); gc(verbose = FALSE)
}

if (!length(union_feat)) stop("no significant differential features", call. = FALSE)
union_feat <- sort(union_feat)
cat(sprintf("\nunion of differential m/z: %d\n", length(union_feat)))

for (s in names(marker_list)) {
  write.table(marker_list[[s]], file.path(tab_dir, paste0("markers_", s, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(diff_list[[s]], file.path(tab_dir, paste0("diff_", s, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
if (length(top_list)) {
  write.table(do.call(rbind, top_list), file.path(tab_dir, "top_markers.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
write.table(data.frame(feature = union_feat), file.path(tab_dir, "union_features.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
region_map <- do.call(rbind, region_map)
write.table(region_map, file.path(tab_dir, "cluster_region_like.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------------------------------------------------------------------------
## Pseudobulk z-score matrix (within-section centring)
## ---------------------------------------------------------------------------
for (s in names(means_all)) {
  lv <- colnames(means_all[[s]])
  M  <- means_all[[s]][union_feat, , drop = FALSE]
  z  <- t(scale(t(M)))
  z[!is.finite(z)] <- 0
  colnames(z) <- paste0(s, "_C", lv)
  blocks[[s]] <- z
}

Z <- do.call(cbind, lapply(blocks, function(m) m[union_feat, , drop = FALSE]))
write.table(data.frame(feature = rownames(Z), round(Z, 4), check.names = FALSE),
            file.path(tab_dir, "cluster_mean_z.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

ann_col <- do.call(rbind, lapply(names(blocks), function(s) {
  rl <- region_map$region_like[match(colnames(blocks[[s]]),
                                    paste0(region_map$sample, "_C", region_map$cluster))]
  data.frame(sample = s, region_like = rl, row.names = colnames(blocks[[s]]))
}))

Zc <- pmin(pmax(Z, -2.5), 2.5)
pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
breaks <- seq(-2.5, 2.5, length.out = 101)
show_rn <- nrow(Zc) <= 120
hm_h <- if (nrow(Zc) <= 200) 9 else if (nrow(Zc) <= 600) 13 else 17

pheatmap(Zc,
         cluster_rows = TRUE, cluster_cols = TRUE,
         clustering_method = "complete",
         annotation_col = ann_col,
         annotation_colors = list(sample = sample_cols, region_like = region_like_cols),
         color = pal, breaks = breaks, border_color = NA,
         show_rownames = show_rn, show_colnames = TRUE,
         fontsize_row = if (show_rn) 4 else 1, fontsize_col = 5.5,
         angle_col = 90,
         main = sprintf("Cluster differential metabolites (union n=%d)", nrow(Zc)),
         filename = file.path(fig_dir, "heatmap_cluster_markers.png"),
         width = 11, height = hm_h, dpi = 220)

pheatmap(Zc,
         cluster_rows = TRUE, cluster_cols = TRUE,
         clustering_method = "complete",
         annotation_col = ann_col,
         annotation_colors = list(sample = sample_cols, region_like = region_like_cols),
         color = pal, breaks = breaks, border_color = NA,
         show_rownames = show_rn, show_colnames = TRUE,
         fontsize_row = if (show_rn) 4 else 1, fontsize_col = 5.5,
         angle_col = 90,
         main = sprintf("Cluster differential metabolites (union n=%d)", nrow(Zc)),
         filename = file.path(fig_dir, "heatmap_cluster_markers.pdf"),
         width = 11, height = hm_h)

## ---------------------------------------------------------------------------
## Cluster-cluster Pearson correlation on pseudobulk profiles
## ---------------------------------------------------------------------------
cor_pal <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

for (s in names(means_all)) {
  C <- cor(means_all[[s]])
  write.table(data.frame(cluster = rownames(C), round(C, 4), check.names = FALSE),
              file.path(tab_dir, paste0("cluster_corr_", s, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  lo <- floor(min(C) * 20) / 20
  if (lo >= 0.999) lo <- 0.99
  pheatmap(C, cluster_rows = TRUE, cluster_cols = TRUE,
           color = cor_pal, breaks = seq(lo, 1, length.out = 101),
           border_color = NA, display_numbers = TRUE, number_format = "%.2f",
           fontsize = 8, fontsize_number = 6.5,
           main = sprintf("%s: cluster correlation (Pearson, pseudobulk)", s),
           filename = file.path(fig_dir, paste0("cluster_corr_", s, ".png")),
           width = 6.8, height = 6.2, dpi = 220)
}

feat <- Reduce(intersect, lapply(means_all, rownames))
Mall <- do.call(cbind, lapply(names(means_all), function(s) {
  M <- means_all[[s]][feat, , drop = FALSE]
  colnames(M) <- paste0(s, "_C", colnames(M))
  M
}))
C_all <- cor(Mall)
write.table(data.frame(cluster = rownames(C_all), round(C_all, 4), check.names = FALSE),
            file.path(tab_dir, "cluster_corr_all.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sample_of <- sub("_C[0-9]+$", "", colnames(Mall))
cluster_of <- as.integer(sub("^.*_C", "", colnames(Mall)))
rl <- region_map$region_like[match(paste(sample_of, cluster_of),
                                  paste(region_map$sample, region_map$cluster))]
ann_cor <- data.frame(sample = factor(sample_of, levels = sample_levels),
                      region_like = rl, row.names = colnames(Mall))

lo <- floor(min(C_all) * 20) / 20
if (lo >= 0.999) lo <- 0.99
pheatmap(C_all, cluster_rows = TRUE, cluster_cols = TRUE,
         annotation_col = ann_cor, annotation_row = ann_cor,
         annotation_colors = list(sample = sample_cols, region_like = region_like_cols),
         color = cor_pal, breaks = seq(lo, 1, length.out = 101),
         border_color = NA, show_rownames = TRUE, show_colnames = TRUE,
         fontsize_row = 6.5, fontsize_col = 6.5, angle_col = 90,
         main = "Cluster correlation across all sections (Pearson, pseudobulk)",
         filename = file.path(fig_dir, "cluster_corr_all.png"),
         width = 12.5, height = 11.5, dpi = 220)

pheatmap(C_all, cluster_rows = TRUE, cluster_cols = TRUE,
         annotation_col = ann_cor, annotation_row = ann_cor,
         annotation_colors = list(sample = sample_cols, region_like = region_like_cols),
         color = cor_pal, breaks = seq(lo, 1, length.out = 101),
         border_color = NA, show_rownames = TRUE, show_colnames = TRUE,
         fontsize_row = 6.5, fontsize_col = 6.5, angle_col = 90,
         main = "Cluster correlation across all sections (Pearson, pseudobulk)",
         filename = file.path(fig_dir, "cluster_corr_all.pdf"),
         width = 12.5, height = 11.5)

## ---------------------------------------------------------------------------
## Session information
## ---------------------------------------------------------------------------
writeLines(commandArgs(trailingOnly = FALSE), file.path(out_dir, "command.txt"))
sink(file.path(out_dir, "session_info.txt"))
cat("R version:", R.version.string, "\n")
for (p in c("Seurat", "SeuratObject", "Matrix", "presto", "pheatmap", "RColorBrewer")) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")
  cat(sprintf("%s %s\n", p, v))
}
cat("\n")
print(sessionInfo())
sink()

cat("\nDONE ->", out_dir, "\n")
