#!/usr/bin/env Rscript
# Spatial abundance maps for selected m/z features.
#
# All sections are placed in one common micrometre coordinate system, at their
# true relative size and aligned at the bottom edge. Each dot represents one
# 50 um MSI pixel; its printed diameter is derived from the actual panel size so
# that the four sections share the same physical dot size. A 1 mm scale bar is
# added to every panel.
#
# Inputs:
#   <obj>   00_pixels_all.rds from 01_clustering_qc.R (counts layer + coordinates)
#   <ann>   02_annotation/curated_annotation.tsv (optional labels)
#   feature list: --features "140.0507-mz,307.0809-mz" or --feature_file
#                 (two columns: tag, feature; header optional)
#
# Outputs (<out>/03_abundance):
#   figures/<tag>_<feature>.png / .pdf
#   tables/abundance_summary.tsv
#   tables/layout_geometry.tsv
#
# Example:
#   Rscript 03_spatial_abundance.R --obj results/01_clustering/objects/00_pixels_all.rds \
#       --features "140.0507-mz,307.0809-mz" --out results

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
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

obj_file  <- get_arg("--obj", "results/01_clustering/objects/00_pixels_all.rds")
ann_file  <- get_arg("--ann", file.path("00_data", "00_data", "02_annotation",
                                        "curated_annotation.tsv"))
out_dir   <- file.path(get_arg("--out", "results"), "03_abundance")
feat_arg  <- get_arg("--features", NULL)
file_arg  <- get_arg("--feature_file", NULL)
spot_um   <- as.numeric(get_arg("--spot_um", "50"))
scale_max <- get_arg("--scale_max", NULL)
bg_col    <- get_arg("--bg", "black")
dpi       <- as.integer(get_arg("--dpi", "300"))
um_per_in <- as.numeric(get_arg("--um_per_in", "1200"))
gap_um    <- as.numeric(get_arg("--gap_um", "500"))

if (!file.exists(obj_file)) stop("object not found: ", obj_file, call. = FALSE)
if (!bg_col %in% c("black", "white")) stop("--bg must be black or white", call. = FALSE)

fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

fg_col <- if (bg_col == "black") "white" else "black"
sub_col <- if (bg_col == "black") "grey85" else "grey30"

sample_levels <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")
NORM_SCALE <- 1e4
PAD_UM  <- 30
BOT_UM  <- 620
SCALEBAR_UM <- 1000
DOT_MM_PER_SIZE <- 0.762     # ggplot point size 1 measures 0.762 mm on device

## ---------------------------------------------------------------------------
## Object and feature list
## ---------------------------------------------------------------------------
obj <- readRDS(obj_file)
counts <- LayerData(obj, assay = "META", layer = "counts")
counts <- as(counts, "CsparseMatrix")

if (!is.null(file_arg)) {
  first <- readLines(file_arg, n = 1)
  has_header <- grepl("feature", first, ignore.case = TRUE)
  spec <- read.delim(file_arg, header = has_header, stringsAsFactors = FALSE)
  if (ncol(spec) < 2) stop("feature file needs two columns: tag, feature", call. = FALSE)
  spec <- data.frame(tag = spec[[1]], feature = spec[[2]], stringsAsFactors = FALSE)
} else if (!is.null(feat_arg)) {
  f <- strsplit(feat_arg, ",")[[1]]
  spec <- data.frame(tag = f, feature = f, stringsAsFactors = FALSE)
} else {
  # No list given: fall back to the most abundant features detected in at
  # least half of the pixels. For figure production pass an explicit list.
  lib <- Matrix::colSums(counts)
  avg <- Matrix::rowMeans(counts)
  det <- tabulate(counts@i + 1L, nbins = nrow(counts)) / ncol(counts)
  cand <- names(avg)[det >= 0.5]
  if (!length(cand)) cand <- names(avg)
  cand <- cand[order(avg[cand], decreasing = TRUE)]
  cand <- cand[seq_len(min(12, length(cand)))]
  spec <- data.frame(tag = cand, feature = cand, stringsAsFactors = FALSE)
  message("no --features/--feature_file given; plotting the 12 most abundant features")
}

spec$feature <- as.character(spec$feature)
missing <- setdiff(spec$feature, rownames(counts))
if (length(missing)) stop("features not in object: ", paste(missing, collapse = ", "),
                          call. = FALSE)

## ---------------------------------------------------------------------------
## Annotation
## ---------------------------------------------------------------------------
ann <- NULL
if (file.exists(ann_file)) {
  ann <- read.delim(ann_file, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  ann <- ann[!duplicated(ann$mzname), , drop = FALSE]
}
if (is.null(ann)) {
  spec$name <- ""
  spec$form <- ""
  spec$note <- ""
  spec$kegg <- ""
  spec$ppm  <- NA_real_
} else {
  jj <- match(spec$feature, ann$mzname)
  spec$name <- ifelse(is.na(jj), "", ann$Name[jj])
  spec$form <- ifelse(is.na(jj), "", ann$Formula[jj])
  spec$note <- ifelse(is.na(jj), "", ann$Notation[jj])
  spec$kegg <- ifelse(is.na(jj), "", ann$KEGG[jj])
  spec$ppm  <- ifelse(is.na(jj), NA_real_, suppressWarnings(as.numeric(ann$ppm_calc[jj])))
}

## ---------------------------------------------------------------------------
## Normalisation: log1p(count / library size * 1e4)
## ---------------------------------------------------------------------------
lib <- Matrix::colSums(counts)
M <- as.matrix(counts[spec$feature, , drop = FALSE])
LN <- log1p(sweep(M, 2, lib, "/") * NORM_SCALE)
LN[!is.finite(LN)] <- 0
rownames(LN) <- spec$feature

## ---------------------------------------------------------------------------
## Common coordinate frame, true relative scale
## ---------------------------------------------------------------------------
meta <- obj@meta.data
tiles <- list()
coords <- list()
xcur <- 0

for (s in sample_levels) {
  idx <- which(as.character(meta$sample) == s)
  if (!length(idx)) next
  d <- data.frame(x = meta$x_st_um[idx], y = -meta$y_st_um[idx], cell = idx)
  dx <- diff(range(d$x))
  dy <- diff(range(d$y))
  d$x <- d$x - min(d$x) + xcur
  d$y <- d$y - min(d$y) + BOT_UM
  coords[[s]] <- d
  tiles[[s]] <- list(dx = dx, dy = dy, x0 = xcur,
                     label = sprintf("%s  (n=%s)", s, format(length(idx), big.mark = ",")))
  xcur <- xcur + dx + gap_um
}

DM0 <- do.call(rbind, coords)
rownames(DM0) <- NULL
CELL <- DM0$cell               # row order in DM0 -> column index in the object
DM0$v <- 0

DX  <- diff(range(DM0$x))
TOP <- max(DM0$y)
YTOP <- TOP + 430
XLIM <- c(min(DM0$x) - PAD_UM, max(DM0$x) + PAD_UM)
YLIM <- c(0, YTOP)

## ---------------------------------------------------------------------------
## Plot helpers
## ---------------------------------------------------------------------------
jet <- colorRampPalette(c("#000080", "#0000FF", "#00FFFF", "#FFFF00",
                          "#FF0000", "#800000"))(256)

panel_size_in <- function(p, w, h) {
  tmp <- tempfile(fileext = ".png")
  png(tmp, width = w, height = h, units = "in", res = 72)
  on.exit({dev.off(); unlink(tmp)}, add = TRUE)
  gt <- ggplotGrob(p)
  c(w = w - sum(grid::convertWidth(gt$widths, "in", valueOnly = TRUE)),
    h = h - sum(grid::convertHeight(gt$heights, "in", valueOnly = TRUE)))
}

theme_msi <- function() {
  theme_void() +
    theme(panel.background = element_rect(fill = bg_col, colour = NA),
          plot.background  = element_rect(fill = bg_col, colour = NA),
          legend.background = element_rect(fill = bg_col, colour = NA),
          legend.key = element_rect(fill = bg_col, colour = NA),
          legend.position = "right",
          legend.title = element_text(size = 9, colour = fg_col, hjust = 0),
          legend.text = element_text(size = 7.5, colour = fg_col),
          legend.key.height = unit(52, "mm"),
          legend.key.width = unit(4.2, "mm"),
          plot.title = element_text(size = 9.5, face = "bold", hjust = 0,
                                    colour = fg_col),
          plot.subtitle = element_text(size = 7.2, colour = sub_col, hjust = 0),
          plot.title.position = "plot",
          plot.margin = margin(2, 2, 2, 2))
}

make_plot <- function(d, title, idline, size_arg, lim, br) {
  p <- ggplot(d, aes(x, y, colour = v)) +
    geom_point(size = size_arg, shape = 16) +
    scale_colour_gradientn(
      colours = jet, limits = lim, breaks = br,
      labels = sub("\\.0$", "", sprintf("%.1f", br)),
      name = "Abundance",
      guide = guide_colourbar(barheight = unit(52, "mm"),
                              barwidth = unit(4.2, "mm"),
                              frame.colour = "grey30", ticks.colour = "grey30",
                              title.position = "top", title.hjust = 0)) +
    scale_x_continuous(expand = c(0, 0), limits = XLIM) +
    scale_y_continuous(expand = c(0, 0), limits = YLIM) +
    coord_fixed(ratio = 1)

  for (s in names(tiles)) {
    p <- p + annotate("text", x = tiles[[s]]$x0, y = TOP + 210,
                      label = tiles[[s]]$label, hjust = 0, vjust = 0,
                      size = 3.5, fontface = "bold", colour = fg_col)
  }

  x1 <- max(DM0$x) - 0.012 * DX
  x0 <- x1 - SCALEBAR_UM
  p +
    annotate("segment", x = x0, xend = x1, y = 250, yend = 250,
             linewidth = 1.9, colour = fg_col, lineend = "butt") +
    annotate("text", x = (x0 + x1) / 2, y = 130,
             label = sprintf("%g mm", SCALEBAR_UM / 1000),
             hjust = 0.5, vjust = 1, size = 3.4, colour = fg_col) +
    labs(title = title,
         subtitle = sprintf("%s\nlog1p(CP10k), colour scale 0-%.1f | true relative scale, one dot = one %g um pixel",
                            idline, lim[2], spot_um)) +
    theme_msi()
}

## ---------------------------------------------------------------------------
## Figure size and dot size, calibrated once
## ---------------------------------------------------------------------------
W <- (DX + 2 * PAD_UM) / um_per_in + 1.65
H <- YTOP / um_per_in + 0.85

ps <- panel_size_in(make_plot(DM0, "X", "Y", 1, c(0, 1), c(0, 1)), W, H)
um_per_in_eff <- max((DX + 2 * PAD_UM) / ps[["w"]], YTOP / ps[["h"]])
dot_mm <- spot_um / um_per_in_eff * 25.4 * 1.02   # 2% overlap to avoid white seams
size_arg <- dot_mm / DOT_MM_PER_SIZE

cat(sprintf("frame %.2f x %.2f mm | canvas %.2f x %.2f in | %.0f um/in | dot %.2f mm\n",
            DX / 1000, YTOP / 1000, W, H, um_per_in_eff, dot_mm))

## ---------------------------------------------------------------------------
## One figure per feature
## ---------------------------------------------------------------------------
summ <- vector("list", nrow(spec))

for (i in seq_len(nrow(spec))) {
  v <- LN[spec$feature[i], CELL]
  up <- if (!is.null(scale_max)) as.numeric(scale_max) else ceiling((max(v) + 0.2) * 10) / 10
  lim <- c(0, up)
  br <- sort(unique(c(pretty(c(0, up), n = 4), up)))
  br <- br[br >= 0 & br <= up]

  nm <- spec$name[i]
  if (!nzchar(nm)) nm <- "unannotated feature"
  title <- sprintf("%s (%s)  |  m/z %s  %s", nm, spec$form[i],
                   sub("-mz$", "", spec$feature[i]), spec$note[i])
  idline <- paste(c(sprintf("%s %s", spec$form[i], spec$note[i]),
                    if (nzchar(spec$kegg[i])) paste("KEGG", spec$kegg[i]),
                    if (is.finite(spec$ppm[i])) sprintf("mass error %.1f ppm", spec$ppm[i])),
                  collapse = "  |  ")

  d <- DM0
  d$v <- pmin(v, up)
  p <- make_plot(d, title, idline, size_arg, lim, br)

  stem <- file.path(fig_dir, paste0(spec$tag[i], "_", spec$feature[i]))
  ggsave(paste0(stem, ".png"), p, width = W, height = H, dpi = dpi, bg = bg_col,
         limitsize = FALSE)
  ggsave(paste0(stem, ".pdf"), p, width = W, height = H, device = "pdf", bg = bg_col,
         limitsize = FALSE)

  summ[[i]] <- data.frame(
    tag = spec$tag[i], feature = spec$feature[i],
    metabolite = spec$name[i], formula = spec$form[i], adduct = spec$note[i],
    kegg = spec$kegg[i], ppm = spec$ppm[i],
    ln_min = round(min(v), 3), ln_median = round(median(v), 3),
    ln_mean = round(mean(v), 3), ln_max = round(max(v), 3),
    scale_max = up, n_pixel = ncol(LN),
    spot_um = spot_um, dot_mm = round(dot_mm, 3),
    stringsAsFactors = FALSE
  )
  cat(sprintf("  %-14s %-12s | log1p %.2f-%.2f | scale 0-%.1f\n",
              spec$feature[i], substr(nm, 1, 20), min(v), max(v), up))
}

write.table(do.call(rbind, summ), file.path(tab_dir, "abundance_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

geom <- do.call(rbind, lapply(names(tiles), function(s) {
  data.frame(sample = s, tissue_w_um = round(tiles[[s]]$dx),
             tissue_h_um = round(tiles[[s]]$dy),
             n_pixel = sum(as.character(meta$sample) == s),
             um_per_in = round(um_per_in_eff, 1),
             dot_um = spot_um, dot_mm = round(dot_mm, 3),
             stringsAsFactors = FALSE)
}))
write.table(geom, file.path(tab_dir, "layout_geometry.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------------------------------------------------------------------------
## Session information
## ---------------------------------------------------------------------------
writeLines(commandArgs(trailingOnly = FALSE), file.path(out_dir, "command.txt"))
sink(file.path(out_dir, "session_info.txt"))
cat("R version:", R.version.string, "\n")
for (p in c("Seurat", "SeuratObject", "Matrix", "ggplot2")) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")
  cat(sprintf("%s %s\n", p, v))
}
cat("\n")
print(sessionInfo())
sink()

cat("\nDONE ->", out_dir, "\n")
