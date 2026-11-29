#!/usr/bin/env Rscript
# ===========================================================================
# Map single-cell / single-nucleus spots (SM) onto spatial transcriptome (ST)
# spots of the same tissue section, then export an SM object labelled with the
# ST cluster of its nearest ST spot.
#
# Steps
#   1. rename SM barcodes       [sample]_[digits] -> [digits]_[new_sample]
#   2. repair the "pca.meta" reduction key (illegal characters)
#   3. rename the image slots of the SM object to the new sample names
#   4. rebuild orig.ident and validate the renamed object
#   5. FNN nearest-neighbour matching (auto flip + optional shift refinement)
#   6. QC figures / tables and export of the matched object
#
# Input : ST Seurat object `st`, SM Seurat object `sm`
# Output: <OUT_RDS> plus QC figures written to <OD>
# ===========================================================================

# ---------------------------------------------------------------------------
# 0. Configuration - edit the paths below before running
# ---------------------------------------------------------------------------
PROJ_DIR        <- "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2"
ST_RDS          <- file.path(PROJ_DIR, "02.R_object/G1.bin80_stRNA_XY.rds")
SM_RDS          <- "/data03/zhangy/data_local/KSXY-XN-DO24050701/seurat_sprna_spmeta_wnn.rds"
OD              <- file.path(PROJ_DIR, "02.R_object/batch13")
OUT_RDS         <- file.path(PROJ_DIR, "02.R_object/G1.sm_st.rds")
PIPELINE_SRC    <- file.path(PROJ_DIR, "stRNA_DZH/stRNA_basic/src")
PIPELINE_COMMON <- file.path(PROJ_DIR, "stRNA_DZH/pipeline_common.R")

CLUSTER_COL   <- "leiden_0.15"
# ST cluster -> region (fixed): 0 ~ "GT", 1 ~ "Xyl", 2 ~ "Phl", 3 ~ "Epi", 4 ~ "TB_EP"
CLUSTER_COLOR <- c("0" = "#9467BD", "1" = "#FEFE36", "2" = "#1f77b4",
                   "3" = "#ff7f0e", "4" = "#D62728")
IMAGE_ORDER   <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")

# old SM sample name -> new sample name (used for barcodes and image slots)
NAME_MAP <- c(
  V6_stem = "V6_node",
  V6_node = "V6_internode",
  V8_stem = "V8_internode_down",
  V8_node = "V8_internode_up"
)

# ---------------------------------------------------------------------------
# 1. Libraries and project helper functions
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(patchwork)
  library(Seurat)
  library(FNN)
})

UTIL_DIR  <- normalizePath(file.path(PIPELINE_SRC, "..", "utils"), mustWork = FALSE)
UTIL_LIBS <- sort(list.files(UTIL_DIR, pattern = "^[0-9]{2}\\..+\\.R$"))
if (!length(UTIL_LIBS) || UTIL_LIBS[1] != "00.common.R")
  stop("utils/00.common.R not found in: ", UTIL_DIR)
for (.f in UTIL_LIBS) source(file.path(UTIL_DIR, .f), encoding = "UTF-8")
source(PIPELINE_COMMON, encoding = "UTF-8")
rm(.f)
tpc_mkdir(OD)

# thin wrapper around the project figure-saving helper
save_fig <- function(p, name, width = NULL, height = NULL, scale = 1) {
  save_plot_tpc(od = OD, filename = name, plot = p, column = "double",
                width = width, height = height, units = "in", scale = scale,
                dpi = 600, png_dpi = NULL, eps = FALSE, tiff = FALSE,
                tiff_dpi = 600, bg = "white")
}

st <- readRDS(ST_RDS)
sm <- readRDS(SM_RDS)

# ---------------------------------------------------------------------------
# 2. Rename SM barcodes: "[sample]_[digits]" -> "[digits]_[new_sample]"
# ---------------------------------------------------------------------------
# all assays must share the same cell names, otherwise RenameCells() fails
assay_cell_n <- vapply(sm@assays, function(a) ncol(a), integer(1))
if (length(unique(assay_cell_n)) != 1L)
  stop("assays differ in cell number: ", paste(assay_cell_n, collapse = ", "))
stopifnot(identical(rownames(sm@meta.data), colnames(sm)))

old_bc <- colnames(sm)
parts  <- regmatches(old_bc, regexec("^(.+)_(\\d+)$", old_bc))
bad    <- lengths(parts) != 3L
if (any(bad))
  stop("barcodes are not in [sample]_[digits] format, e.g.: ",
       paste(head(old_bc[bad], 20), collapse = ", "))

sample_old <- vapply(parts, `[`, character(1), 2)
spot_id    <- vapply(parts, `[`, character(1), 3)

unmapped <- setdiff(unique(sample_old), names(NAME_MAP))
if (length(unmapped))
  stop("samples missing from NAME_MAP: ", paste(unmapped, collapse = ", "))

sample_new    <- unname(NAME_MAP[sample_old])
new_bc        <- paste(spot_id, sample_new, sep = "_")
names(new_bc) <- old_bc
if (anyDuplicated(new_bc))
  stop("duplicated new barcodes, e.g.: ",
       paste(head(unique(new_bc[duplicated(new_bc)])), collapse = ", "))

# ---------------------------------------------------------------------------
# 3. Repair the reduction key of "pca.meta" ("pca.meta_" -> "pcameta_")
#    Seurat requires keys to match ^[a-zA-Z][a-zA-Z0-9]*_$; an illegal key
#    makes RenameCells() / validObject() fail.
# ---------------------------------------------------------------------------
check_reduction_keys <- function(obj) {
  do.call(rbind, lapply(Reductions(obj), function(r) {
    dr <- obj[[r]]
    data.frame(reduction = r,
               key       = dr@key,
               key_legal = grepl("^[a-zA-Z][a-zA-Z0-9]*_$", dr@key),
               cols_ok   = all(startsWith(colnames(dr@cell.embeddings), dr@key)))
  }))
}

fix_reduction_key <- function(obj, reduction, new_key) {
  stopifnot(grepl("^[a-zA-Z][a-zA-Z0-9]*_$", new_key),
            !new_key %in% vapply(obj@reductions, function(x) x@key, character(1)))

  dr      <- obj[[reduction]]
  old_key <- dr@key
  # keep the trailing dimension number, replace only the key prefix
  new_cols <- paste0(new_key, sub("^.*?(\\d+)$", "\\1", colnames(dr@cell.embeddings)))

  colnames(dr@cell.embeddings) <- new_cols
  if (length(dr@feature.loadings))
    colnames(dr@feature.loadings) <- new_cols
  if (length(dr@feature.loadings.projected))
    colnames(dr@feature.loadings.projected) <- new_cols
  dr@key <- new_key

  obj[[reduction]] <- dr   # write back, triggers validObject()
  message(sprintf("[%s] key '%s' -> '%s'", reduction, old_key, new_key))
  obj
}

print(check_reduction_keys(sm))          # "pca.meta" reports key_legal = FALSE
sm <- fix_reduction_key(sm, "pca.meta", "pcameta_")
stopifnot(all(check_reduction_keys(sm)$key_legal))

# ---------------------------------------------------------------------------
# 4. Rename cells (assays / meta.data / reductions / graphs are updated)
# ---------------------------------------------------------------------------
sm2 <- RenameCells(sm, new.names = new_bc[colnames(sm)])

# order matters: "V6_node" must be freed before "V6_stem" takes that name
img_rename <- c(V6_node = "V6_internode",
                V6_stem = "V6_node",
                V8_stem = "V8_internode_down",
                V8_node = "V8_internode_up")
for (old_img in names(img_rename)) {
  new_img <- unname(img_rename[old_img])
  idx <- which(names(sm2@images) == old_img)
  if (!length(idx)) { warning("image slot not found: ", old_img); next }
  names(sm2@images)[idx] <- new_img
  sm2@images[[new_img]]@key <- paste0(new_img, "_")
}
stopifnot(all(IMAGE_ORDER %in% names(sm2@images)))

# rebuild orig.ident from the barcode map, then validate the result
sm2$orig.ident <- factor(sample_new[match(colnames(sm2), new_bc)],
                         levels = IMAGE_ORDER)
stopifnot(identical(colnames(sm2), unname(new_bc)),
          identical(rownames(sm2@meta.data), unname(new_bc)),
          all(rownames(sm2@meta.data) %in% new_bc))
for (img in names(sm2@images))
  stopifnot(all(rownames(sm2@images[[img]]@coordinates) %in% new_bc))
print(table(sm2$orig.ident))

# ---------------------------------------------------------------------------
# 5. Barcode overlap between ST and SM (informative only)
# ---------------------------------------------------------------------------
overlap_bc <- intersect(colnames(st), colnames(sm2))
message(sprintf("ST spots: %d | SM spots: %d | shared: %d (%.2f%% of ST)",
                ncol(st), ncol(sm2), length(overlap_bc),
                100 * length(overlap_bc) / ncol(st)))

# ---------------------------------------------------------------------------
# 6. Coordinate span of each slice
#    The two objects differ mainly by an origin shift, so centring the
#    coordinates is enough to make them comparable before matching.
# ---------------------------------------------------------------------------
slice_span <- function(obj, img) {
  co <- obj@images[[img]]@coordinates
  x  <- if ("x" %in% colnames(co)) co$x else co$imagecol
  y  <- if ("y" %in% colnames(co)) co$y else co$imagerow
  c(w = diff(range(x)), h = diff(range(y)))
}

span_tab <- do.call(rbind, lapply(IMAGE_ORDER, function(img) {
  s <- slice_span(st,  img)
  m <- slice_span(sm2, img)
  data.frame(slice   = img,
             st_w    = s[["w"]], st_h = s[["h"]],
             sm_w    = m[["w"]], sm_h = m[["h"]],
             ratio_w = s[["w"]] / m[["w"]],
             ratio_h = s[["h"]] / m[["h"]],
             row.names = NULL)
}))
print(span_tab, digits = 3)

# ---------------------------------------------------------------------------
# 7. Nearest-neighbour matching of SM spots on ST spots (per slice)
#    - both coordinate sets are centred first (midrange by default)
#    - the optional 4-way flip makes the matching robust to axis orientation
#    - an optional median shift removes the residual offset
#    - spots farther than max_dist_k * ST grid step are dropped
# ---------------------------------------------------------------------------
match_spots <- function(st, sm, img,
                        cluster_col  = CLUSTER_COL,
                        target_assay = "META",
                        st_cols      = c("x", "y"),
                        sm_cols      = c("row", "col"),
                        auto_flip    = TRUE,
                        center_mode  = c("midrange", "median", "mean"),
                        refine_shift = TRUE,
                        max_dist_k   = 0.75,
                        verbose      = TRUE) {
  center_mode <- match.arg(center_mode)

  st_c_raw <- st@images[[img]]@coordinates[, st_cols, drop = FALSE]
  sm_c_raw <- sm@images[[img]]@coordinates[, sm_cols, drop = FALSE]
  colnames(st_c_raw) <- c("x", "y")
  colnames(sm_c_raw) <- c("x", "y")

  # keep only SM spots that are present in the assay used for downstream work
  meta_cells <- colnames(sm[[target_assay]])
  sm_c_raw <- sm_c_raw[intersect(rownames(sm_c_raw), meta_cells), , drop = FALSE]
  st_c_raw <- st_c_raw[complete.cases(st_c_raw), , drop = FALSE]
  sm_c_raw <- sm_c_raw[complete.cases(sm_c_raw), , drop = FALSE]

  center_of <- function(m) switch(center_mode,
    midrange = (apply(m, 2, max) + apply(m, 2, min)) / 2,
    median   = apply(m, 2, median),
    mean     = colMeans(m))
  st_c <- sweep(as.matrix(st_c_raw), 2, center_of(st_c_raw), "-")
  sm_c <- sweep(as.matrix(sm_c_raw), 2, center_of(sm_c_raw), "-")

  st_span <- apply(st_c, 2, function(v) diff(range(v)))
  sm_span <- apply(sm_c, 2, function(v) diff(range(v)))
  if (verbose) {
    cat(sprintf("[%s] center=%s st_span=%s sm_span=%s ratio=%s\n", img, center_mode,
                paste(round(st_span), collapse = "/"),
                paste(round(sm_span), collapse = "/"),
                paste(round(st_span / sm_span, 3), collapse = "/")))
    if (any(abs(st_span / sm_span - 1) > 0.1))
      warning(sprintf("[%s] span ratio deviates from 1 by more than 10%%", img))
  }

  # query every SM spot against the ST reference set, keep the best flip
  flips <- if (auto_flip) list(c(1, 1), c(-1, 1), c(1, -1), c(-1, -1)) else list(c(1, 1))
  best  <- NULL
  for (fl in flips) {
    q   <- sweep(sm_c, 2, fl, "*")
    nn  <- FNN::get.knnx(st_c, q, k = 1)
    med <- median(nn$nn.dist[, 1], na.rm = TRUE)
    if (is.null(best) || med < best$med) best <- list(flip = fl, nn = nn, med = med)
  }
  if (verbose)
    cat(sprintf("[%s] flip=(%d,%d) med=%.2f\n", img, best$flip[1], best$flip[2], best$med))

  q  <- sweep(sm_c, 2, best$flip, "*")
  nn <- best$nn

  # optional refinement: remove the median residual shift if it lowers the error
  if (refine_shift) {
    resid   <- st_c[nn$nn.index[, 1], , drop = FALSE] - q
    shift   <- apply(resid, 2, median)
    nn_new  <- FNN::get.knnx(st_c, sweep(q, 2, shift, "+"), k = 1)
    med_old <- median(nn$nn.dist[, 1], na.rm = TRUE)
    med_new <- median(nn_new$nn.dist[, 1], na.rm = TRUE)
    if (med_new < med_old) {
      q  <- sweep(q, 2, shift, "+")
      nn <- nn_new
      if (verbose)
        cat(sprintf("[%s] shift-refine applied (%.1f, %.1f) med %.2f -> %.2f\n",
                    img, shift[1], shift[2], med_old, med_new))
    } else if (verbose) {
      cat(sprintf("[%s] shift-refine skipped (med %.2f -> %.2f)\n", img, med_old, med_new))
    }
  }

  # acceptance threshold: fraction of the ST grid step
  st_step  <- median(FNN::get.knn(st_c, k = 1)$nn.dist[, 1], na.rm = TRUE)
  max_dist <- max_dist_k * st_step
  if (verbose) {
    d <- nn$nn.dist[, 1]
    cat(sprintf("[%s] st_step=%.1f max_dist=%.1f\n", img, st_step, max_dist))
    cat(sprintf("[%s] SM->ST dist Q50/75/90/95 = %.1f/%.1f/%.1f/%.1f\n", img,
                quantile(d, .5), quantile(d, .75), quantile(d, .9), quantile(d, .95)))
  }

  idx <- nn$nn.index[, 1]
  res <- data.frame(
    sm_barcode = rownames(sm_c_raw),
    sm_x       = sm_c_raw$x,
    sm_y       = sm_c_raw$y,
    st_barcode = rownames(st_c_raw)[idx],
    st_cluster = as.character(st[[cluster_col]][rownames(st_c_raw)[idx], 1]),
    st_x       = st_c_raw$x[idx],
    st_y       = st_c_raw$y[idx],
    dist       = nn$nn.dist[, 1],
    st_image   = img,
    stringsAsFactors = FALSE
  )
  if (verbose) {
    n <- sum(res$dist <= max_dist)
    cat(sprintf("[%s] matched %d / %d = %.1f%%; %.2f SM spots per ST spot\n\n",
                img, n, nrow(res), 100 * n / nrow(res), nrow(res) / nrow(st_c_raw)))
  }
  res[res$dist <= max_dist, ]
}

# ---------------------------------------------------------------------------
# 8. Batch matching over all slices
# ---------------------------------------------------------------------------
all_matches <- do.call(rbind, lapply(IMAGE_ORDER, function(img) {
  if (!img %in% names(st@images))  { warning("ST object lacks image: ",  img); return(NULL) }
  if (!img %in% names(sm2@images)) { warning("SM object lacks image: ", img); return(NULL) }
  match_spots(st, sm2, img, cluster_col = CLUSTER_COL, target_assay = "META")
}))

print(aggregate(cbind(n_matched = dist) ~ st_image, data = all_matches, FUN = length))

# transfer the ST cluster label to the SM object
sm2$st_cluster <- NA_character_
sm2$st_cluster[match(all_matches$sm_barcode, colnames(sm2))] <- all_matches$st_cluster
sm2$match_status <- factor(ifelse(is.na(sm2$st_cluster), "unmatched", "matched"),
                           levels = c("matched", "unmatched"))
print(table(sm2$match_status))

# ---------------------------------------------------------------------------
# 9. QC figure: spatial distribution of unmatched SM spots
# ---------------------------------------------------------------------------
plot_list <- lapply(IMAGE_ORDER, function(img) {
  SpatialDimPlot(sm2, images = img, group.by = "match_status",
                 cols = c(matched = "grey55", unmatched = "red"),
                 pt.size.factor = 80, image.alpha = 0, crop = TRUE) &
    theme(plot.title = element_text(size = 10, face = "bold"),
          legend.position = "none")
})
# only the last panel keeps the legend
n <- length(plot_list)
plot_list[[n]] <- plot_list[[n]] &
  theme(legend.position  = "right",
        legend.title     = element_blank(),
        legend.text      = element_text(size = 8),
        legend.key.size  = unit(0.4, "cm"))

save_fig(wrap_plots(plot_list, ncol = 2), "02.sm.unmatched.spatial",
         width = 10, height = 8, scale = 1.2)

# ---------------------------------------------------------------------------
# 10. Quantitative check of the matching, per ST cluster
# ---------------------------------------------------------------------------
cluster_qc <- do.call(rbind, lapply(split(all_matches, all_matches$st_cluster), function(df) {
  x <- df$sm_x
  y <- df$sm_y
  bbox_area <- diff(range(x)) * diff(range(y))
  nn <- FNN::get.knn(cbind(x, y), k = 1)   # spread of matched SM spots
  data.frame(cluster      = df$st_cluster[1],
             n_matched    = nrow(df),
             n_st         = length(unique(df$st_barcode)),
             n_sm_total   = sum(sm2$st_cluster == df$st_cluster[1], na.rm = TRUE),
             med_dist     = round(median(df$dist), 2),
             p90_dist     = round(quantile(df$dist, 0.9), 2),
             bbox_area    = round(bbox_area, 0),
             nn_median    = round(median(nn$nn.dist[, 1]), 2),
             stringsAsFactors = FALSE)
}))
print(cluster_qc)

saveRDS(sm2, OUT_RDS)

# ---------------------------------------------------------------------------
# 11. Spatial views of the clustering (ST clusters vs. transferred clusters)
# ---------------------------------------------------------------------------
SpatialPlot(object = st, group.by = CLUSTER_COL, images = IMAGE_ORDER,
            cols = CLUSTER_COLOR, image.alpha = 1, image.scale = "lowres",
            crop = TRUE, ncol = 2, pt.size.factor = 1.6) %>%
  save_fig("01.st.cluster.SpatialPlot")

# raw SM annotation, plotted with the original image slot names
SpatialPlot(object = sm, group.by = "Cluster", images = names(NAME_MAP),
            image.alpha = 1, image.scale = "lowres",
            crop = TRUE, ncol = 2, pt.size.factor = 1.6) %>%
  save_fig("01.sm.cluster.SpatialPlot")

SpatialPlot(object = sm2, features = "nFeature_META", images = IMAGE_ORDER,
            image.alpha = 1, image.scale = "lowres",
            crop = TRUE, ncol = 2, pt.size.factor = 1.6) %>%
  save_fig("01.sm.nFeature_META.SpatialPlot")

fig_spatial_group(obj = st, group.by = CLUSTER_COL, colors = CLUSTER_COLOR, out = OD,
                  per_sample = FALSE, image.alpha = 0,
                  legend = TRUE, legend.title = NULL, legend.ncol = 1,
                  pt.size = 5, pt.size.factor = NULL, pt.uniform = NULL,
                  pt.size.data = NULL, pt.bin = NULL, pt.fill = NULL,
                  base.size = TPC_TEXT_SIZE,
                  title.size = TPC_TITLE_SIZE,
                  legend.size = TPC_LEGEND_SIZE,
                  sample_order = IMAGE_ORDER, title.hjust = 0.5,
                  tag = FALSE, dpi = 600,
                  panel.size = c("equal"), same.window = TRUE,
                  engine = c("seurat", "manual"),
                  flip = NULL, swap_xy = FALSE,
                  ncol = 2, width = NULL, height = NULL,
                  od = OD, prefix = "03.st.cluster_fig_spatial_group")

fig_spatial_group(obj = sm2, group.by = "st_cluster", colors = CLUSTER_COLOR, out = OD,
                  per_sample = FALSE, image.alpha = 0,
                  legend = TRUE, legend.title = NULL, legend.ncol = 1,
                  pt.size = 5, pt.size.factor = 2, pt.uniform = NULL,
                  pt.size.data = NULL, pt.bin = NULL, pt.fill = NULL,
                  base.size = TPC_TEXT_SIZE,
                  title.size = TPC_TITLE_SIZE,
                  legend.size = TPC_LEGEND_SIZE,
                  sample_order = IMAGE_ORDER, title.hjust = 0.5,
                  tag = FALSE, dpi = 600,
                  panel.size = c("equal"), same.window = TRUE,
                  engine = c("seurat", "manual"),
                  flip = NULL, swap_xy = FALSE,
                  ncol = 2, width = 14, height = 12,
                  od = OD, prefix = "03.sm.cluster_fig_spatial_group")
