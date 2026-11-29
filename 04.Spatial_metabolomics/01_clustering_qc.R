#!/usr/bin/env Rscript
# Pixel-level spatial metabolomics: QC, clustering and cluster maps.
#
# Inputs (default paths point to the released 00_data folder):
#   01_counts_mtx/counts.mtx, features.tsv, barcodes.tsv, meta.tsv
#   07_register/pixel_coords_st_frame.tsv   (pixel coordinates in the ST frame)
#
# Outputs (<out>/01_clustering):
#   objects/00_pixels_all.rds        combined Seurat object (counts only)
#   objects/<sample>_pixels.rds      per-section object with PCA / UMAP / clusters
#   tables/qc_per_sample.tsv
#   tables/cluster_resolution_scan.tsv
#   tables/cluster_sizes.tsv
#   tables/spot_clusters.tsv
#   figures/umap_<sample>.png
#   figures/spatial_cluster_<sample>.png
#   figures/resolution_scan.png
#
# Example:
#   Rscript 01_clustering_qc.R --data 00_data/00_data --out results

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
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

data_dir <- get_arg("--data", "00_data/00_data")
out_dir  <- get_arg("--out", "results")
res_grid <- as.numeric(strsplit(get_arg("--res", "0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9"), ",")[[1]])
main_res <- as.numeric(get_arg("--main_res", "0.4"))
n_hvg    <- as.integer(get_arg("--n_hvg", "2000"))
n_pcs    <- as.integer(get_arg("--n_pcs", "30"))
dims     <- seq_len(as.integer(get_arg("--dims", "15")))
min_feat <- as.integer(get_arg("--min_features", "0"))
seed     <- as.integer(get_arg("--seed", "20261026"))

if (!main_res %in% res_grid) stop("--main_res must be one of --res", call. = FALSE)

set.seed(seed)

out_dir <- file.path(out_dir, "01_clustering")
obj_dir <- file.path(out_dir, "objects")
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
for (d in c(obj_dir, tab_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Fixed settings
## ---------------------------------------------------------------------------
sample_levels <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")
sample_map <- c(V6node            = "V6_node",
                V6internode       = "V6_internode",
                V8internode_down  = "V8_internode_down",
                V8internode_up    = "V8_internode_up")

region_levels <- c("GT", "Xyl", "Phl", "Epi", "TB_EP")
region_cols <- c(GT = "#4D4D4D", Phl = "#377EB8", Xyl = "#E41A1C",
                 Epi = "#4DAF4A", TB_EP = "#FF7F00")
sample_cols <- c(V6_node = "#4E79A7", V6_internode = "#F28E2B",
                 V8_internode_down = "#E15759", V8_internode_up = "#76B7B2")

# Discrete palette used for cluster maps. HCL keeps adjacent hues separated even
# when a section reaches 15-18 clusters, which the fixed 15-colour sets do not.
cluster_pal <- function(n) {
  hcl(h = seq(15, 375, length.out = n + 1)[seq_len(n)],
      c = 68, l = rep(c(54, 70), length.out = n))
}

ari <- function(x, y) {
  tab <- table(x, y)
  n <- sum(tab)
  s  <- sum(choose(tab, 2))
  sa <- sum(choose(rowSums(tab), 2))
  sb <- sum(choose(colSums(tab), 2))
  ei <- sa * sb / choose(n, 2)
  mi <- (sa + sb) / 2
  if (mi == ei) return(NA_real_)
  (s - ei) / (mi - ei)
}

# Median nearest-neighbour distance between pixels, used to size points so that
# neighbouring 50 um pixels almost touch in the spatial maps.
nn_step <- function(xy, n = 2500) {
  if (nrow(xy) > n) xy <- xy[sample(nrow(xy), n), , drop = FALSE]
  d <- as.matrix(dist(xy))
  diag(d) <- Inf
  median(apply(d, 1, min), na.rm = TRUE)
}

# Actual panel size in inches, measured by laying out the plot on a throw-away
# device. Needed to convert between data units (um) and printed size (mm).
panel_size_in <- function(p, w, h) {
  tmp <- tempfile(fileext = ".png")
  png(tmp, width = w, height = h, units = "in", res = 72)
  on.exit({dev.off(); unlink(tmp)}, add = TRUE)
  gt <- ggplotGrob(p)
  c(w = w - sum(grid::convertWidth(gt$widths, "in", valueOnly = TRUE)),
    h = h - sum(grid::convertHeight(gt$heights, "in", valueOnly = TRUE)))
}

theme_spatial <- function() {
  theme_void() +
    theme(plot.title = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 7.5, colour = "grey35"),
          legend.title = element_text(size = 8),
          legend.text = element_text(size = 7),
          legend.key.size = unit(3.2, "mm"),
          plot.margin = margin(3, 3, 3, 3))
}

## ---------------------------------------------------------------------------
## Load counts and metadata
## ---------------------------------------------------------------------------
mtx_dir <- file.path(data_dir, "01_counts_mtx")
counts <- readMM(file.path(mtx_dir, "counts.mtx"))
counts <- as(counts, "CsparseMatrix")
features <- readLines(file.path(mtx_dir, "features.tsv"))
barcodes <- readLines(file.path(mtx_dir, "barcodes.tsv"))

stopifnot(nrow(counts) == length(features), ncol(counts) == length(barcodes))
rownames(counts) <- features
colnames(counts) <- barcodes

meta <- read.delim(file.path(mtx_dir, "meta.tsv"), check.names = FALSE,
                   quote = "", stringsAsFactors = FALSE)
coords <- read.delim(file.path(data_dir, "07_register", "pixel_coords_st_frame.tsv"),
                     check.names = FALSE, quote = "", stringsAsFactors = FALSE)

i <- match(barcodes, meta$spot)
if (anyNA(i)) stop("pixels in counts.mtx are missing from meta.tsv", call. = FALSE)
meta <- meta[i, , drop = FALSE]

j <- match(barcodes, coords$spot)
if (anyNA(j)) {
  warning(sum(is.na(j)), " pixels have no registered coordinate and were dropped")
  keep <- !is.na(j)
  counts <- counts[, keep, drop = FALSE]
  barcodes <- barcodes[keep]
  meta <- meta[keep, , drop = FALSE]
  j <- j[keep]
}
coords <- coords[j, , drop = FALSE]
cat(sprintf("matrix: %d m/z x %d pixels\n", nrow(counts), ncol(counts)))

## ---------------------------------------------------------------------------
## Pixel metadata
## ---------------------------------------------------------------------------
sample_raw <- as.character(meta$Sample)
sample <- unname(sample_map[sample_raw])
if (anyNA(sample)) {
  stop("unmapped sample names: ", paste(unique(sample_raw[is.na(sample)]), collapse = ", "),
       call. = FALSE)
}

n_feature <- diff(counts@p)                    # nonzero features per pixel
n_count   <- Matrix::colSums(counts)

pixel_meta <- data.frame(
  spot          = barcodes,
  sample        = factor(sample, levels = sample_levels),
  x_st_um       = as.numeric(coords$x_st_um),
  y_st_um       = as.numeric(coords$y_st_um),
  region        = factor(coords$st_region, levels = region_levels),
  region_conf   = as.numeric(coords$vote_conf),
  nFeature_msi  = as.integer(n_feature),
  nCount_msi    = as.numeric(n_count),
  vendor_cluster = meta$Cluster,
  row.names     = barcodes,
  check.names   = FALSE
)

if (min_feat > 0) {
  keep <- pixel_meta$nFeature_msi >= min_feat
  cat(sprintf("filtering: %d of %d pixels retained (>= %d features)\n",
              sum(keep), nrow(pixel_meta), min_feat))
  counts <- counts[, keep, drop = FALSE]
  pixel_meta <- pixel_meta[keep, , drop = FALSE]
}

obj <- CreateSeuratObject(counts = counts, assay = "META",
                          meta.data = pixel_meta, project = "spatial_metabolomics")
cat(sprintf("object: %d m/z x %d pixels\n", nrow(obj), ncol(obj)))

saveRDS(DietSeurat(obj, assays = "META", layers = "counts"),
        file.path(obj_dir, "00_pixels_all.rds"))

## ---------------------------------------------------------------------------
## Per-section normalisation, clustering and maps
## ---------------------------------------------------------------------------
qc_rows  <- list()
scan_rows <- list()
size_rows <- list()
spot_rows <- list()

for (s in sample_levels) {
  cells <- colnames(obj)[obj$sample == s]
  if (!length(cells)) {
    warning("no pixels for sample ", s, "; skipped")
    next
  }
  cat("\n==", s, "==", length(cells), "pixels\n")
  sub <- obj[, cells]

  sub <- NormalizeData(sub, normalization.method = "LogNormalize",
                       scale.factor = 1e4, verbose = FALSE)
  sub <- FindVariableFeatures(sub, selection.method = "vst",
                              nfeatures = n_hvg, verbose = FALSE)
  sub <- ScaleData(sub, features = VariableFeatures(sub), verbose = FALSE)
  sub <- RunPCA(sub, npcs = n_pcs, verbose = FALSE)
  sub <- FindNeighbors(sub, dims = dims, verbose = FALSE)
  sub <- FindClusters(sub, resolution = res_grid, algorithm = 1, verbose = FALSE)
  sub <- RunUMAP(sub, dims = dims, seed.use = seed, verbose = FALSE)

  col_main <- paste0("META_snn_res.", main_res)
  cl <- as.integer(as.character(sub@meta.data[[col_main]]))
  sub$cluster_main <- factor(cl, levels = sort(unique(cl)))
  n_cl <- nlevels(sub$cluster_main)

  ## QC
  qc_rows[[s]] <- data.frame(
    sample = s,
    n_pixels = ncol(sub),
    n_features = nrow(sub),
    median_features = median(sub$nFeature_msi),
    median_counts = median(sub$nCount_msi),
    pct_region_assigned = round(100 * mean(!is.na(sub$region)), 2),
    median_region_conf = round(median(sub$region_conf, na.rm = TRUE), 3),
    n_clusters_main = n_cl
  )

  ## Resolution scan
  for (r in res_grid) {
    raw <- as.integer(as.character(sub@meta.data[[paste0("META_snn_res.", r)]]))
    tb  <- table(raw)
    scan_rows[[paste(s, r)]] <- data.frame(
      sample = s, resolution = r, n_clusters = length(tb),
      largest_frac = round(max(tb) / length(raw), 4),
      ari_vs_region = round(ari(raw, sub$region), 4)
    )
  }

  ## Cluster sizes
  tb <- table(sub$cluster_main)
  size_rows[[s]] <- data.frame(
    sample = s, cluster = as.integer(names(tb)),
    n_pixels = as.integer(tb), frac = round(as.numeric(tb) / sum(tb), 4)
  )

  ## Per-pixel table
  emb <- Embeddings(sub, "umap")
  spot_rows[[s]] <- data.frame(
    spot = colnames(sub),
    sample = s,
    cluster_main = as.integer(as.character(sub$cluster_main)),
    region = as.character(sub$region),
    x_st_um = round(sub$x_st_um, 2),
    y_st_um = round(sub$y_st_um, 2),
    UMAP1 = round(emb[, 1], 3),
    UMAP2 = round(emb[, 2], 3),
    row.names = NULL, check.names = FALSE
  )

  ## UMAP: clusters and the ST region used as reference
  cl_cols <- setNames(cluster_pal(n_cl), levels(sub$cluster_main))
  p1 <- DimPlot(sub, reduction = "umap", group.by = "cluster_main", label = TRUE,
                repel = TRUE, label.size = 3, pt.size = 0.4, cols = cl_cols) +
    ggtitle(sprintf("clusters (res=%.1f)", main_res)) +
    theme(legend.position = "right")
  p2 <- DimPlot(sub, reduction = "umap", group.by = "region", pt.size = 0.4,
                cols = region_cols) +
    ggtitle("ST region (reference)")
  ggsave(file.path(fig_dir, paste0("umap_", s, ".png")), p1 + p2,
         width = 10, height = 4.6, dpi = 200)

  ## Spatial cluster map, points sized to the pixel spacing
  d <- data.frame(x = sub$x_st_um, y = -sub$y_st_um, cl = sub$cluster_main)
  step_um <- nn_step(cbind(sub$x_st_um, sub$y_st_um))
  pad <- 30
  w_in <- 6.4
  h_in <- 5.4
  base_plot <- function(sz) {
    ggplot(d, aes(x, y, colour = cl)) +
      geom_point(size = sz, shape = 16, stroke = 0) +
      scale_colour_manual(values = cl_cols, drop = FALSE) +
      scale_x_continuous(expand = c(0, 0), limits = range(d$x) + c(-pad, pad)) +
      scale_y_continuous(expand = c(0, 0), limits = range(d$y) + c(-pad, pad)) +
      coord_fixed() +
      labs(x = "x (um)", y = "y (um)", colour = "cluster") +
      theme_spatial()
  }
  ps <- panel_size_in(base_plot(1), w_in, h_in)
  dx <- diff(range(d$x)) + 2 * pad
  dy <- diff(range(d$y)) + 2 * pad
  mm_per_um <- 25.4 * max(ps[["w"]] / dx, ps[["h"]] / dy)
  point_size <- step_um * mm_per_um / 0.762   # ggplot size 1 == 0.762 mm diameter

  cent <- aggregate(cbind(x, y) ~ cl, data = d, FUN = median)
  p3 <- base_plot(point_size) +
    geom_text(data = cent, aes(x, y, label = cl), inherit.aes = FALSE,
              colour = "grey15", size = 2.7, fontface = "bold") +
    labs(title = sprintf("%s  (res=%.1f, n=%d)", s, main_res, n_cl),
         subtitle = sprintf("per-section clustering; every dot = one %g um pixel", 50)) +
    theme(plot.title = element_text(size = 10, face = "bold"))
  ggsave(file.path(fig_dir, paste0("spatial_cluster_", s, ".png")), p3,
         width = w_in, height = h_in, dpi = 250)

  ## Keep what downstream scripts need; drop scale.data
  sub_out <- DietSeurat(sub, assays = "META", layers = c("counts", "data"),
                        dimreducs = c("pca", "umap"))
  saveRDS(sub_out, file.path(obj_dir, paste0(s, "_pixels.rds")))

  rm(sub, sub_out); gc(verbose = FALSE)
}

## ---------------------------------------------------------------------------
## Tables and summary figure
## ---------------------------------------------------------------------------
write.table(do.call(rbind, qc_rows), file.path(tab_dir, "qc_per_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
scan_df <- do.call(rbind, scan_rows)
write.table(scan_df, file.path(tab_dir, "cluster_resolution_scan.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, size_rows), file.path(tab_dir, "cluster_sizes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, spot_rows), file.path(tab_dir, "spot_clusters.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p1 <- ggplot(scan_df, aes(resolution, n_clusters, colour = sample)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  scale_colour_manual(values = sample_cols) +
  labs(x = "Louvain resolution", y = "number of clusters", colour = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top")
p2 <- ggplot(scan_df, aes(resolution, ari_vs_region, colour = sample)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  scale_colour_manual(values = sample_cols) +
  labs(x = "Louvain resolution", y = "ARI vs ST region", colour = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")
ggsave(file.path(fig_dir, "resolution_scan.png"), p1 + p2,
       width = 10, height = 4, dpi = 200)

## ---------------------------------------------------------------------------
## Session information and command line
## ---------------------------------------------------------------------------
writeLines(commandArgs(trailingOnly = FALSE), file.path(out_dir, "command.txt"))
sink(file.path(out_dir, "session_info.txt"))
cat("R version:", R.version.string, "\n")
for (p in c("Seurat", "SeuratObject", "Matrix", "ggplot2", "patchwork")) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")
  cat(sprintf("%s %s\n", p, v))
}
cat("\n")
print(sessionInfo())
sink()

cat("\nDONE ->", out_dir, "\n")
