#!/usr/bin/env Rscript
# 01_clustering_qc.R
# Per-section QC, clustering and cluster maps of 50 um MSI pixels.
#
# Inputs
#   01_counts_mtx/{counts.mtx,features.tsv,barcodes.tsv,meta.tsv}
#   07_register/pixel_coords_st_frame.tsv   registered pixel coordinates
# Outputs (<out>/01_clustering)
#   objects/00_pixels_all.rds, objects/<section>_pixels.rds
#   tables/qc_per_section.tsv, cluster_resolution_scan.tsv, pixel_clusters.tsv
#   figures/<section>_spatial_res0.4.png, <section>_umap.png, resolution_scan.png
#
# Rscript 01_clustering_qc.R --data 00_data/00_data --out results

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

## arguments
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  i <- match(key, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("missing value for ", key, call. = FALSE)
  args[i + 1]
}

data_dir <- get_arg("--data", file.path("00_data", "00_data"))
out_dir  <- file.path(get_arg("--out", "results"), "01_clustering")
res_grid <- as.numeric(strsplit(get_arg("--res", "0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9"), ",")[[1]])
main_res <- as.numeric(get_arg("--main_res", "0.4"))
n_hvg    <- as.integer(get_arg("--n_hvg", "2000"))
n_pcs    <- as.integer(get_arg("--n_pcs", "30"))
n_dims   <- as.integer(get_arg("--dims", "15"))
seed     <- as.integer(get_arg("--seed", "20261026"))

if (!main_res %in% res_grid) stop("--main_res must be one of --res", call. = FALSE)
set.seed(seed)

obj_dir <- file.path(out_dir, "objects")
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
for (d in c(obj_dir, tab_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

sections    <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")
region_lv   <- c("GT", "Phl", "Xyl", "Epi", "TB_EP")
section_col <- c(V6_node = "#4E79A7", V6_internode = "#F28E2B",
                 V8_internode_down = "#E15759", V8_internode_up = "#76B7B2")

# HCL palette, keeps adjacent clusters apart when a section reaches 15-18 clusters
cluster_pal <- function(n) {
  hcl(h = seq(15, 375, length.out = n + 1)[seq_len(n)],
      c = 68, l = rep(c(54, 70), length.out = n))
}

ari <- function(x, y) {
  tb <- table(x, y)
  n  <- sum(tb)
  s  <- sum(choose(tb, 2))
  sa <- sum(choose(rowSums(tb), 2))
  sb <- sum(choose(colSums(tb), 2))
  ei <- sa * sb / choose(n, 2)
  mi <- (sa + sb) / 2
  if (mi == ei) NA_real_ else (s - ei) / (mi - ei)
}

## matrix, pixel metadata and registered coordinates
mtx_dir <- file.path(data_dir, "01_counts_mtx")
counts  <- as(readMM(file.path(mtx_dir, "counts.mtx")), "CsparseMatrix")
rownames(counts) <- readLines(file.path(mtx_dir, "features.tsv"))
colnames(counts) <- readLines(file.path(mtx_dir, "barcodes.tsv"))

meta <- read.delim(file.path(mtx_dir, "meta.tsv"), check.names = FALSE, quote = "")
meta <- meta[match(colnames(counts), meta$spot), , drop = FALSE]

xy <- read.delim(file.path(data_dir, "07_register", "pixel_coords_st_frame.tsv"),
                 check.names = FALSE, quote = "")
xy <- xy[match(colnames(counts), xy$spot), , drop = FALSE]
if (anyNA(xy$spot)) stop("pixels without registered coordinates", call. = FALSE)

cat(sprintf("matrix: %d m/z x %d pixels\n", nrow(counts), ncol(counts)))

# nFeature / nCount are pixel-level QC; section and region come from registration
pix <- data.frame(
  spot     = colnames(counts),
  section  = factor(xy$st_sample, levels = sections),
  x_um     = as.numeric(xy$x_st_um),
  y_um     = as.numeric(xy$y_st_um),
  region   = factor(xy$st_region, levels = region_lv),
  nFeature = as.integer(diff(counts@p)),
  nCount   = as.numeric(Matrix::colSums(counts)),
  row.names = colnames(counts), check.names = FALSE)

obj <- CreateSeuratObject(counts = counts, assay = "META", meta.data = pix,
                          project = "spatial_metabolomics")
cat(sprintf("object: %d m/z x %d pixels\n", nrow(obj), ncol(obj)))
saveRDS(DietSeurat(obj, assays = "META", layers = "counts"),
        file.path(obj_dir, "00_pixels_all.rds"))

## per-section clustering
qc <- list(); scan <- list(); cells <- list()

for (s in sections) {
  cat("\n==", s, "\n")
  sub <- subset(obj, cells = colnames(obj)[obj$section == s])

  sub <- NormalizeData(sub, normalization.method = "LogNormalize",
                       scale.factor = 1e4, verbose = FALSE)
  sub <- FindVariableFeatures(sub, selection.method = "vst", nfeatures = n_hvg,
                              verbose = FALSE)
  sub <- ScaleData(sub, features = VariableFeatures(sub), verbose = FALSE)
  sub <- RunPCA(sub, npcs = n_pcs, verbose = FALSE)
  sub <- FindNeighbors(sub, dims = 1:n_dims, verbose = FALSE)
  sub <- FindClusters(sub, resolution = res_grid, verbose = FALSE)
  sub <- RunUMAP(sub, dims = 1:n_dims, verbose = FALSE)

  for (r in res_grid) {
    k <- as.integer(as.character(sub@meta.data[[paste0("META_snn_res.", r)]]))
    sub@meta.data[[paste0("cluster_res", r)]] <- k
    scan[[paste(s, r)]] <- data.frame(section = s, resolution = r,
                                      n_clusters = length(unique(k)),
                                      ARI_vs_region = round(ari(k, sub$region), 3))
  }

  main_col <- paste0("cluster_res", main_res)
  sub$cluster_main <- factor(sub@meta.data[[main_col]],
                             levels = sort(unique(sub@meta.data[[main_col]])))
  k <- as.integer(as.character(sub$cluster_main))
  cat(sprintf("pixels %d | m/z %d | median nFeature %d | clusters %d\n",
              ncol(sub), nrow(sub), as.integer(median(sub$nFeature)),
              length(unique(k))))

  qc[[s]] <- data.frame(section = s, n_pixels = ncol(sub), n_mz = nrow(sub),
                        median_nFeature = median(sub$nFeature),
                        median_nCount = median(sub$nCount),
                        n_clusters = length(unique(k)), resolution = main_res)
  cells[[s]] <- data.frame(spot = colnames(sub), section = s, cluster = k,
                           region = as.character(sub$region),
                           x_um = round(sub$x_um, 1), y_um = round(sub$y_um, 1),
                           row.names = NULL)

  # cluster map
  d <- data.frame(x = sub$x_um, y = sub$y_um, cl = factor(k))
  p <- ggplot(d, aes(x, y, colour = cl)) +
    geom_point(size = 1.4, stroke = 0) +
    scale_colour_manual(values = cluster_pal(nlevels(d$cl))) +
    coord_fixed() + theme_void(base_size = 10) +
    labs(title = sprintf("%s  (res = %.1f, n = %d)",
                         gsub("_", " ", s), main_res, nlevels(d$cl)),
         colour = "cluster")
  ggsave(file.path(fig_dir, sprintf("%s_spatial_res%s.png", s, main_res)), p,
         width = 6.2, height = 5.4, dpi = 200)

  # UMAP
  p <- DimPlot(sub, group.by = "cluster_main", label = TRUE, label.size = 3,
               pt.size = 0.35, cols = cluster_pal(nlevels(sub$cluster_main))) +
    ggtitle(s) + theme(legend.position = "none")
  ggsave(file.path(fig_dir, paste0(s, "_umap.png")), p,
         width = 5.2, height = 4.6, dpi = 200)

  sub <- DietSeurat(sub, assays = "META", layers = c("counts", "data"),
                    dimreducs = c("pca", "umap"))
  saveRDS(sub, file.path(obj_dir, paste0(s, "_pixels.rds")))
  rm(sub); gc(verbose = FALSE)
}

write.table(do.call(rbind, qc), file.path(tab_dir, "qc_per_section.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
scan <- do.call(rbind, scan)
write.table(scan, file.path(tab_dir, "cluster_resolution_scan.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, cells), file.path(tab_dir, "pixel_clusters.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## resolution scan summary
scan$section <- factor(scan$section, levels = sections)
p1 <- ggplot(scan, aes(resolution, n_clusters, colour = section)) +
  geom_line() + geom_point(size = 1.8) +
  scale_colour_manual(values = section_col) +
  labs(x = "resolution", y = "clusters") + theme_bw(base_size = 10)
p2 <- ggplot(scan, aes(resolution, ARI_vs_region, colour = section)) +
  geom_line() + geom_point(size = 1.8) +
  geom_vline(xintercept = main_res, linetype = 2, colour = "grey40") +
  scale_colour_manual(values = section_col) +
  labs(x = "resolution", y = "ARI vs tissue region") + theme_bw(base_size = 10)
ggsave(file.path(fig_dir, "resolution_scan.png"),
       p1 + p2 + plot_layout(guides = "collect"), width = 10, height = 3.8, dpi = 200)

cat("\nDONE ->", out_dir, "\n")
