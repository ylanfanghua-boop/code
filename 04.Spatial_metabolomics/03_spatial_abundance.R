#!/usr/bin/env Rscript
# 03_spatial_abundance.R
# Spatial abundance maps of selected m/z features.
#
# The four sections are drawn in one common micrometre coordinate system at
# their true relative size, separated by 500 um and aligned at the bottom edge.
# One dot = one 50 um MSI pixel; the dot diameter is derived from the measured
# panel size so that it is identical in the four sections. A 1 mm scale bar and
# a feature-specific jet colour scale are added to every figure.
#
# Inputs
#   <obj>   objects/00_pixels_all.rds from 01_clustering_qc.R
#   <ann>   02_annotation/curated_annotation.tsv   optional labels
#   features: --feature_file (tag, feature; header optional) or --features
# Outputs (<out>/03_abundance)
#   figures/<tag>.png and .pdf
#   tables/abundance_summary.tsv, layout_geometry.tsv
#
# Rscript 03_spatial_abundance.R --obj results/01_clustering/objects/00_pixels_all.rds

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(grid)
})

## arguments
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  i <- match(key, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("missing value for ", key, call. = FALSE)
  args[i + 1]
}

obj_file <- get_arg("--obj", file.path("results", "01_clustering", "objects", "00_pixels_all.rds"))
ann_file <- get_arg("--ann", file.path("00_data", "00_data", "02_annotation",
                                       "curated_annotation.tsv"))
out_dir  <- file.path(get_arg("--out", "results"), "03_abundance")
feat_arg <- get_arg("--features", NULL)
file_arg <- get_arg("--feature_file", NULL)
spot_um  <- as.numeric(get_arg("--spot_um", "50"))
gap_um   <- as.numeric(get_arg("--gap_um", "500"))
dpi      <- as.integer(get_arg("--dpi", "250"))

if (!file.exists(obj_file)) stop("object not found: ", obj_file, call. = FALSE)

fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## feature list
default_features <- c(
  "140.0507-mz", "307.0809-mz", "365.1765-mz", "367.1924-mz", "362.1463-mz",
  "544.2292-mz", "816.6761-mz", "861.6442-mz", "149.0459-mz", "195.0511-mz",
  "144.0462-mz", "158.0615-mz", "203.0828-mz", "224.0113-mz", "135.0452-mz",
  "418.1492-mz", "466.0932-mz", "622.9961-mz", "211.1347-mz", "217.0307-mz",
  "370.8048-mz", "297.0242-mz", "264.8944-mz", "424.7903-mz", "173.0095-mz",
  "123.0326-mz", "179.0565-mz", "108.9021-mz", "109.0296-mz", "174.0133-mz",
  "116.0513-mz")

if (!is.null(file_arg)) {
  fl <- read.delim(file_arg, header = FALSE, stringsAsFactors = FALSE)
  if (ncol(fl) == 2) {
    spec <- data.frame(tag = fl[[1]], feature = fl[[2]], stringsAsFactors = FALSE)
  } else {
    spec <- data.frame(tag = sub("-mz$", "", fl[[1]]), feature = fl[[1]],
                       stringsAsFactors = FALSE)
  }
} else if (!is.null(feat_arg)) {
  f <- strsplit(feat_arg, ",")[[1]]
  spec <- data.frame(tag = sub("-mz$", "", f), feature = f, stringsAsFactors = FALSE)
} else {
  spec <- data.frame(tag = sub("-mz$", "", default_features),
                     feature = default_features, stringsAsFactors = FALSE)
}

## layout constants
sections <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")
BOT_UM   <- 600      # space below the tissue for the scale bar
PAD_UM   <- 30
UM_PER_IN <- 900     # initial canvas scale
DOT_K    <- 1.02
LEG_MM   <- 55
BAR_MM   <- 4
SCALEBAR <- 1000
BG <- "black"; FG <- "white"
JET <- colorRampPalette(c("#000080", "#0000FF", "#00FFFF", "#FFFF00",
                          "#FF0000", "#800000"))(256)

obj <- readRDS(obj_file)
cnt <- LayerData(obj[["META"]], layer = "counts")
lib <- Matrix::colSums(cnt)

## common coordinate system: sections side by side, bottom aligned
parts <- list(); offset <- 0
for (s in sections) {
  idx <- which(obj$section == s)
  d <- data.frame(spot = colnames(obj)[idx], section = s,
                  x = obj$x_um[idx], y = obj$y_um[idx], stringsAsFactors = FALSE)
  d$x <- d$x - min(d$x) + offset
  d$y <- max(d$y) - d$y                     # flip so that the panel can be drawn upwards
  parts[[s]] <- d
  offset <- offset + diff(range(d$x)) + gap_um
}
xy <- do.call(rbind, parts)
xy$y <- xy$y - min(xy$y)                    # bottom edge at 0
x_max <- max(xy$x) + PAD_UM
y_max <- max(xy$y)

lab <- do.call(rbind, lapply(parts, function(d)
  data.frame(x = mean(range(d$x)), y = y_max + 180, label = d$section[1],
             stringsAsFactors = FALSE)))
lab$label <- gsub("_", " ", lab$label)

bar_x1 <- x_max - 40
bar_x0 <- bar_x1 - SCALEBAR
bar_y  <- -BOT_UM / 2

# measure the drawn panel to convert um to printed mm
panel_size_in <- function(p, w, h) {
  tmp <- tempfile(fileext = ".png")
  png(tmp, width = w, height = h, units = "in", res = 72)
  on.exit({ dev.off(); unlink(tmp) }, add = TRUE)
  gt <- ggplotGrob(p)
  c(w = w - sum(convertWidth(gt$widths, "in", valueOnly = TRUE)),
    h = h - sum(convertHeight(gt$heights, "in", valueOnly = TRUE)))
}

base_plot <- function(d, lim, pt_size) {
  brk <- sort(unique(c(pretty(c(0, lim), 4), lim)))
  brk <- brk[brk >= 0 & brk <= lim]
  ggplot(d, aes(x, y, colour = v)) +
    geom_point(size = pt_size, shape = 16) +
    scale_colour_gradientn(
      colours = JET, limits = c(0, lim), breaks = brk,
      labels = sub("\\.0$", "", sprintf("%.1f", brk)), name = "Abundance",
      guide = guide_colourbar(barheight = unit(LEG_MM, "mm"),
                              barwidth = unit(BAR_MM, "mm"),
                              frame.colour = "grey30", ticks.colour = "grey30")) +
    scale_x_continuous(expand = c(0, 0), limits = c(-PAD_UM, x_max)) +
    scale_y_continuous(expand = c(0, 0), limits = c(-BOT_UM, y_max + 400)) +
    coord_fixed(ratio = 1, clip = "off") +
    annotate("segment", x = bar_x0, xend = bar_x1, y = bar_y, yend = bar_y,
             linewidth = 1.9, colour = FG, lineend = "butt") +
    annotate("text", x = (bar_x0 + bar_x1) / 2, y = bar_y - 130,
             label = "1 mm", size = 3.4, colour = FG) +
    geom_text(data = lab, aes(x = x, y = y, label = label),
              inherit.aes = FALSE, colour = FG, size = 3.1) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(panel.background = element_rect(fill = BG, colour = NA),
          plot.background  = element_rect(fill = BG, colour = NA),
          legend.background = element_rect(fill = BG, colour = NA),
          legend.key   = element_rect(fill = BG, colour = NA),
          legend.text  = element_text(size = 7.6, colour = FG),
          legend.title = element_text(size = 9, colour = FG, hjust = 0),
          plot.title   = element_text(size = 9.6, face = "bold", colour = FG, hjust = 0),
          plot.subtitle = element_text(size = 7.4, colour = "grey85", hjust = 0),
          plot.title.position = "plot",
          plot.margin = margin(4, 4, 4, 4))
}

## annotation used in titles
ann <- NULL
if (file.exists(ann_file)) {
  a <- read.delim(ann_file, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  ann <- a[!duplicated(a$mzname), c("mzname", "Name", "Formula", "Notation", "KEGG", "ppm_calc")]
}

W <- (x_max + PAD_UM) / UM_PER_IN + 1.55
H <- (y_max + BOT_UM + 400) / UM_PER_IN + 0.75

stats <- list(); geom_rows <- list()

for (i in seq_len(nrow(spec))) {
  f <- spec$feature[i]
  if (!f %in% rownames(cnt)) { warning("feature not in object: ", f); next }

  v <- log1p(as.numeric(cnt[f, ]) * 1e4 / lib)
  v[!is.finite(v)] <- 0
  xy$v <- v[match(xy$spot, colnames(cnt))]

  lim <- ceiling((max(xy$v) + 0.2) * 10) / 10

  # dot size from the panel size, identical for all four sections
  ps <- panel_size_in(base_plot(xy, lim, 1), W, H)
  um_per_in <- max((x_max + PAD_UM) / ps[["w"]], (y_max + BOT_UM + 400) / ps[["h"]])
  dot_mm <- spot_um / um_per_in * 25.4 * DOT_K
  pt_size <- (dot_mm * dpi / 25.4 - 2) / 8

  nm <- ""; id <- sprintf("m/z %s", sub("-mz$", "", f))
  if (!is.null(ann)) {
    j <- match(f, ann$mzname)
    if (!is.na(j)) {
      nm <- ifelse(is.na(ann$Name[j]), "", ann$Name[j])
      ppm <- suppressWarnings(as.numeric(ann$ppm_calc[j]))
      id <- paste(stats::na.omit(c(
        sprintf("%s %s", ann$Formula[j], ann$Notation[j]),
        if (nzchar(ann$KEGG[j])) paste("KEGG", ann$KEGG[j]),
        if (is.finite(ppm)) sprintf("%.1f ppm", ppm),
        sprintf("m/z %s", sub("-mz$", "", f)))), collapse = "  |  ")
    }
  }

  p <- base_plot(xy, lim, pt_size) +
    labs(title = sprintf("%s (%s)", if (nzchar(nm)) nm else f, sub("-mz$", "", f)),
         subtitle = sprintf("%s\nlog1p(count / pixel total x 1e4), colour scale 0-%.1f", id, lim))

  stem <- file.path(fig_dir, spec$tag[i])
  ggsave(paste0(stem, ".png"), p, width = W, height = H, dpi = dpi, bg = BG)
  ggsave(paste0(stem, ".pdf"), p, width = W, height = H, device = "pdf", bg = BG)

  geom_rows[[i]] <- data.frame(tag = spec$tag[i], feature = f, um_per_in = um_per_in,
                               dot_mm = dot_mm, scale_max = lim)
  stats[[i]] <- do.call(rbind, lapply(sections, function(s) {
    k <- obj$section == s
    data.frame(tag = spec$tag[i], feature = f, section = s, n_pixels = sum(k),
               n_zero = sum(cnt[f, k] == 0), max_abund = round(max(v[k]), 3),
               median_abund = round(median(v[k]), 3))
  }))
  cat(sprintf("  %-12s %-14s scale 0-%.1f  dot %.2f mm\n", spec$tag[i], f, lim, dot_mm))
}

write.table(do.call(rbind, stats), file.path(tab_dir, "abundance_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, geom_rows), file.path(tab_dir, "layout_geometry.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nDONE ->", out_dir, "\n")
