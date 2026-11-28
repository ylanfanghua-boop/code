#!/usr/bin/env Rscript
# =============================================================================
# 03.marker_cluster_plots.R
# -----------------------------------------------------------------------------
# Cluster marker figures of the integrated Stereo-seq object (maize stem, bin80).
#
# Sections
#   1. library / pipeline helpers
#   2. load the object once and scale it
#   3. Q1  UMAP and t-SNE of the clusters
#   4. Q3  marker heatmaps (Seurat + ComplexHeatmap), down-sampled heatmap and
#          per-cluster GO biological process summary
#   5. Q4  marker gene panels: top markers per cluster, user gene lists and the
#          genes lost by the upstream filter (re-plotted after renaming to IDs)
#   6. Q5  spatial grid of candidate genes
#   7. Q6  phytohormone gene-set spatial panels (xlsx sheet per hormone)
#   8. per-section UMAP / t-SNE of the single-sample objects
#
# Usage
#   Rscript 03.marker_cluster_plots.R
#
# Every path can be overridden from the environment, e.g.
#   OD_FIG=/data/figs RDS_IN=/data/obj.rds Rscript 03.marker_cluster_plots.R
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Configuration
# -----------------------------------------------------------------------------
env_or <- function(var, default) {
  value <- Sys.getenv(var)
  if (nzchar(value)) value else default
}

# Pipeline code: numbered helper libraries (00.common.R, ...) and common funcs.
PIPELINE_SRC    <- env_or("PIPELINE_SRC",
                          "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/stRNA_DZH/stRNA_basic/src")
PIPELINE_COMMON <- env_or("PIPELINE_COMMON",
                          "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/stRNA_DZH/pipeline_common.R")

# Inputs.
RDS_IN      <- env_or("RDS_IN",
                      "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/02.R_object/G1.bin80_stRNA_XY.rds")
VIS_CONFIG  <- env_or("VIS_CONFIG",
                      "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/stRNA_DZH/stRNA_basic/config/spatial_visualization.config")
MARKER_FILE <- env_or("MARKER_FILE",
                      "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/02.R_object/marker_analysis/G1.all.cluster.marker.xls")
GENE_MAP_ID <- env_or("GENE_MAP_ID",
                      "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/00.data_object/gene_id_name_bin80_h5ad/00.gene_id_name2.tsv")
GO_DIR      <- env_or("GO_DIR",
                      "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/02.R_object/03.ORA_GO_KEGG_3_id")
HORMONE_XLSX <- env_or("HORMONE_XLSX",
                       "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH/Harmony/Stereo_seq-ZeaMay4_DZH_result/ppt1/Add_gene_plot_Zeamay_height_And_Hormone3/玉米株高激素基因.xlsx")
SINGLE_DIR  <- env_or("SINGLE_DIR",
                      "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/03.single_sample_clustering/single_sample_clustering_h5ad")
SINGLE_OD   <- env_or("SINGLE_OD", file.path(SINGLE_DIR, "single_sample_clustering_h5ad_fig"))

# Output directories.
OD_FIG <- env_or("OD_FIG", "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2/02.R_object/Fig_batch4")

# Object settings.
CLUSTER_COL <- env_or("CLUSTER_COL", "leiden_0.15")
ASSAY       <- env_or("ASSAY", "Spatial")

# Cluster colours (Scanpy default_20 order) and section order of the panels.
# Cluster -> region (fixed): 0 ~ "GT", 1 ~ "Xyl", 2 ~ "Phl", 3 ~ "Epi", 4 ~ "TB_EP"
CLUSTER_COLORS <- c("0" = "#9467BD", "1" = "#FEFE36", "2" = "#1f77b4",
                    "3" = "#ff7f0e", "4" = "#D62728")
SECTION_ORDER  <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")

# Figure parameters.
TOP_N_MARKERS        <- 8      # markers per cluster in the heatmaps
HEATMAP_CELLS        <- 300    # bins per cluster in the first DoHeatmap
SAMPLE_N_TOTAL       <- 5000   # bins drawn in the down-sampled heatmap
SAMPLE_MIN_CLUSTER   <- 100    # minimum bins per cluster in that sample
SEED                 <- 1
GO_TOP_N             <- 5      # GO terms per cluster in the summary panel

# Arguments shared by every fig_marker_spatial_dim() call.
SPATIAL_ARGS <- list(
  cluster_col     = "cluster",
  gene_col        = "gene",
  id_col          = "gene_id",
  reductions      = c("umap", "tsne"),
  top_n           = 30,
  filter_pval     = 0.05,
  out             = "02.marker",
  sample_order    = paste(SECTION_ORDER, collapse = ","),
  pt.size         = 3,
  pt.size.embed   = 0.1,
  width           = 12,
  height          = 3,
  style           = "seurat",
  pad             = 1,
  same.window     = FALSE,
  bar_ratio       = 0.12,
  gene.label.size = 12,
  title.size      = 15,
  axis.size       = 10,
  legend.size     = 8,
  dpi             = 800,
  tiff            = FALSE,
  tiff_dpi        = 600,
  unify.spot      = TRUE
)

# -----------------------------------------------------------------------------
# 1. Libraries and pipeline helpers
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(readxl)
})

# Numbered helper libraries of the spatial pipeline (CFG, tpc_mkdir,
# save_plot_tpc, theme_ThePlantCell, fig_marker_spatial_dim, ...).
UTIL_DIR   <- normalizePath(file.path(PIPELINE_SRC, "..", "utils"), mustWork = FALSE)
CONFIG_DIR <- normalizePath(file.path(PIPELINE_SRC, "..", "config"), mustWork = FALSE)
UTIL_LIBS  <- sort(list.files(UTIL_DIR, pattern = "^[0-9]{2}\\..+\\.R$"))
if (length(UTIL_LIBS) == 0) {
  stop("no numbered helper library found in: ", UTIL_DIR)
}
if (UTIL_LIBS[1] != "00.common.R") {
  stop("utils/00.common.R must exist and come first (it provides CFG)")
}
for (.f in UTIL_LIBS) {
  source(file.path(UTIL_DIR, .f), encoding = "UTF-8")
  msg("sourced utils/", .f)
}
rm(.f)

source(PIPELINE_COMMON, encoding = "UTF-8")

options(error = function() {
  cat("\n===== ERROR TRACEBACK =====\n")
  traceback(2)
})

# Build the configuration: the config file is applied first, explicit command
# line values override it, then the columns of a sample.txt row (unused here,
# kept for the batch mode of the pipeline).
build_cfg_for <- function(opt, config_file = NULL, config_dir = NULL, row = NULL) {
  cfg <- CFG

  if (!is.null(config_file) && nzchar(config_file)) {
    path <- resolve_config_path(x = config_file, config_dir = config_dir)
    cfg  <- apply_config(cfg = cfg, file = path)
    msg("config: ", path)
  }

  ov <- list(assay = opt$assay, cluster_col = opt$cluster_col,
             label_col = opt$label_col, sample_col = opt$sample_col,
             group_col = opt$group_col, genes = opt$genes,
             marker_table = opt$marker_table, top_n = opt$top_n,
             reductions = opt$reductions, color_file = opt$color_file,
             sample_order = opt$sample_order, pt_factor = opt$pt_factor)
  ov <- ov[!vapply(ov, function(x) is.null(x) || !nzchar(as.character(x)),
                   logical(1))]
  cfg <- apply_overrides(cfg = cfg, ov = ov)

  if (!is.null(row)) {
    extra <- row[setdiff(names(row), c("sample", "rds", "config", "od"))]
    extra <- extra[vapply(extra, function(x) !is.na(x) && nzchar(x), logical(1))]
    if (length(extra) > 0) cfg <- apply_overrides(cfg = cfg, ov = extra)
  }
  cfg
}

# save_plot_tpc() with the journal defaults used throughout this script.
save_fig <- function(plot, filename, od = OD_FIG, column = "single",
                     width = 8, height = 8, dpi = 600) {
  args <- list(od = od, filename = filename, plot = plot,
               width = width, height = height, units = "in", scale = 1,
               dpi = dpi, png_dpi = NULL, eps = FALSE, tiff = FALSE,
               tiff_dpi = 600, bg = "white")
  if (!is.null(column)) args$column <- column
  do.call(save_plot_tpc, args)
}

# fig_marker_spatial_dim() with SPATIAL_ARGS, plus per-call overrides
# (a NULL override removes the argument, e.g. cluster_col = NULL).
spatial_call <- function(obj, od, ..., override = list()) {
  args <- utils::modifyList(SPATIAL_ARGS, override, keep.null = TRUE)
  do.call(fig_marker_spatial_dim, c(list(obj = obj, od = od, ...), args))
}

# -----------------------------------------------------------------------------
# 2. Load the object once and scale it
# -----------------------------------------------------------------------------
opt <- list()
opt$input  <- RDS_IN
opt$od     <- OD_FIG
opt$config <- VIS_CONFIG

cfg <- build_cfg_for(opt, opt$config, config_dir = NULL, row = NULL)
use_cfg(cfg, od = opt$od)

loaded <- load_seurat(RDS_IN, CFG$assay)   # the object is read exactly once
obj    <- loaded$obj
CFG$assay            <- loaded$assay
CFG$marker_from_file <- NULL

DefaultAssay(obj) <- ASSAY
obj <- ScaleData(obj, assay = ASSAY, features = rownames(obj))

tpc_mkdir(OD_FIG)

# -----------------------------------------------------------------------------
# 3. Q1: UMAP and t-SNE of the clusters
# -----------------------------------------------------------------------------
for (reduction in c("umap", "tsne")) {
  p <- DimPlot(obj, cols = CLUSTER_COLORS, reduction = reduction,
               group.by = CLUSTER_COL, pt.size = 0.5) +
    ggtitle("") +
    theme_ThePlantCell()
  save_fig(p, filename = paste0("Question1.", reduction),
           column = "single", width = 8, height = 8, dpi = 600)
}

# -----------------------------------------------------------------------------
# 4. Q3: marker heatmaps
# -----------------------------------------------------------------------------
# Top markers of each cluster: strongest up-regulation, then the highest
# detection fraction.
top_markers <- obj@misc$marker %>%
  filter(avg_log2FC > 1) %>%
  group_by(cluster) %>%
  arrange(desc(pct.1), p_val, desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = TOP_N_MARKERS) %>%
  ungroup() %>%
  pull(gene)

# Shared heatmap styling: no axis frame or tick marks, colour bar on the left.
heatmap_theme <- theme(
  axis.text.x  = element_blank(),
  axis.text.y  = element_text(size = 8),
  axis.title   = element_blank(),
  panel.border = element_blank(),
  axis.line    = element_blank(),
  axis.ticks   = element_blank(),
  panel.grid   = element_blank(),
  legend.position = "left"
)

heatmap_guides <- guides(fill   = guide_colorbar(title = "Expression"),
                         colour = "none",
                         color  = "none")

# Seurat heatmap of a subset of bins.
plot_do_heatmap <- function(obj, features, cells, raster = FALSE) {
  DoHeatmap(obj,
            features     = features,
            cells        = cells,
            assay        = ASSAY,
            slot         = "scale.data",
            group.colors = CLUSTER_COLORS,
            raster       = raster,
            label        = FALSE) +
    theme_ThePlantCell() +
    heatmap_theme +
    heatmap_guides
}

# 4.1 up to HEATMAP_CELLS bins per cluster
set.seed(SEED)
cells_300 <- unlist(
  lapply(split(rownames(obj@meta.data), obj[[CLUSTER_COL]]),
         function(cs) sample(cs, min(length(cs), HEATMAP_CELLS))),
  use.names = FALSE
)

save_fig(plot_do_heatmap(obj, top_markers, cells_300, raster = FALSE),
         filename = "Question3.1.Heatmap_top300cells",
         column = "double", width = 6, height = 8, dpi = 300)

# 4.2 ComplexHeatmap version (all bins taken above), png + pdf
complex_heatmap <- function(obj, features, cells, od, prefix) {
  mat <- GetAssayData(obj, assay = ASSAY, slot = "scale.data")[features, cells,
                                                               drop = FALSE]

  cluster_anno <- factor(obj@meta.data[cells, CLUSTER_COL],
                         levels = names(CLUSTER_COLORS))

  col_fun <- colorRamp2(c(-2, 0, 2), c("#FF00FF", "#000000", "#FFFF00"))

  ha <- HeatmapAnnotation(Cluster = cluster_anno,
                          col = list(Cluster = CLUSTER_COLORS),
                          show_annotation_name = FALSE,
                          show_legend = FALSE)

  ht <- Heatmap(mat,
                name = "Expression",
                col = col_fun,
                top_annotation = ha,
                cluster_rows = FALSE,
                cluster_columns = FALSE,
                show_column_names = FALSE,
                show_row_names = TRUE,
                row_names_side = "left",
                row_names_gp = gpar(fontsize = 8),
                row_names_max_width =
                  max_text_width(rownames(mat), gp = gpar(fontsize = 8)) * 1.1,
                column_split = cluster_anno,
                cluster_column_slices = FALSE,
                border = FALSE,
                use_raster = TRUE,
                raster_quality = 5,
                show_heatmap_legend = FALSE,
                width = unit(11, "cm"))

  lgd <- Legend(col_fun = col_fun,
                title = "Expression",
                title_gp = gpar(fontsize = 11, fontface = "bold"),
                labels_gp = gpar(fontsize = 10),
                legend_height = unit(4, "cm"))

  # Same layout for both devices: heatmap on the left, legend in the corner.
  draw_all <- function() {
    draw(ht, padding = unit(c(3, 3, 3, 10), "mm"))
    draw(lgd, x = unit(0.2, "cm"), y = unit(0.2, "cm"),
         just = c("left", "bottom"))
  }

  png(file.path(od, paste0(prefix, ".png")),
      width = 13, height = 8, units = "in", res = 300, bg = "white")
  draw_all()
  dev.off()

  pdf(file.path(od, paste0(prefix, ".pdf")), width = 13, height = 8)
  draw_all()
  dev.off()
}

complex_heatmap(obj, top_markers, cells_300, OD_FIG,
                "Question3.1.Heatmap_all_cells_ComplexHeatmap")

# 4.3 heatmap of SAMPLE_N_TOTAL bins, proportionally sampled with a minimum
#     number of bins per cluster
sample_cells_proportional <- function(cluster_vec, n_total, min_per_cluster) {
  tab     <- table(cluster_vec)
  n_cl    <- length(tab)
  n_alloc <- setNames(rep(min_per_cluster, n_cl), names(tab))

  if (sum(n_alloc) >= n_total) {
    # Not enough bins for the minimum quota: fall back to pure proportions.
    n_alloc <- round(prop.table(tab) * n_total)
  } else {
    # Give every cluster its minimum, then share the rest proportionally.
    extra   <- round(prop.table(tab) * (n_total - sum(n_alloc)))
    n_alloc <- n_alloc + extra

    # Correct the rounding drift on the largest / smallest clusters.
    diff_n <- n_total - sum(n_alloc)
    if (diff_n > 0) {
      ord <- order(tab, decreasing = TRUE)
      for (i in seq_len(diff_n)) {
        j <- ord[(i - 1) %% n_cl + 1]
        n_alloc[j] <- n_alloc[j] + 1
      }
    }
    if (diff_n < 0) {
      ord <- order(tab, decreasing = FALSE)
      for (i in seq_len(abs(diff_n))) {
        j <- ord[(i - 1) %% n_cl + 1]
        if (n_alloc[j] > min_per_cluster) n_alloc[j] <- n_alloc[j] - 1
      }
    }
  }

  # Never ask for more bins than a cluster contains.
  n_alloc <- pmin(n_alloc, as.numeric(tab))
  names(n_alloc) <- names(tab)
  n_alloc
}

set.seed(SEED)
cluster_vec <- obj[[CLUSTER_COL]]
n_per_cluster <- sample_cells_proportional(cluster_vec, SAMPLE_N_TOTAL,
                                           SAMPLE_MIN_CLUSTER)
message("bins sampled per cluster:")
print(n_per_cluster)

cells_sampled <- unlist(
  lapply(names(n_per_cluster), function(cl) {
    cs <- rownames(obj@meta.data)[cluster_vec == cl]
    sample(cs, size = n_per_cluster[cl], replace = FALSE)
  }),
  use.names = FALSE
)

# Keep the clusters contiguous in the heatmap.
cells_sampled <- cells_sampled[order(factor(cluster_vec[cells_sampled],
                                            levels = names(n_per_cluster)))]
message("bins drawn in the down-sampled heatmap: ", length(cells_sampled))
print(table(cluster_vec[cells_sampled]))

save_fig(plot_do_heatmap(obj, top_markers, cells_sampled, raster = TRUE),
         filename = "Question3.1.Heatmap_total5000",
         column = "double", width = 10, height = 8, dpi = 300)

# 4.4 GO biological process summary: top GO_TOP_N terms per cluster, one
#     coloured line per term, no axes.
GO_CLUSTER_COLORS <- c("c0" = "#9467BD", "c1" = "#FEFE36", "c2" = "#1f77b4",
                       "c3" = "#ff7f0e", "c4" = "#D62728")

# Read the GO enrichment tables: <group>.<cluster>.marker/.../BP_enrich.list
read_go_terms <- function(go_dir, top_n) {
  files <- list.files(go_dir, pattern = "Biological_Process_enrich\\.list$",
                      recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) stop("no GO biological process table in: ", go_dir)

  lapply(files, function(f) {
    cluster_dir <- basename(dirname(dirname(f)))          # e.g. G1.0.marker
    cluster_num <- sub("^G1\\.([0-9]+)\\.marker$", "\\1", cluster_dir)

    dat <- read.delim(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                      check.names = FALSE)

    # The adjusted p value column name depends on the enrichment tool.
    q_col <- intersect(c("qvalue", "q_value", "q.value", "Qvalue", "p.adjust",
                         "p_adj", "padj", "FDR"), colnames(dat))[1]
    if (is.na(q_col)) {
      stop("no q-value column in ", f, "\ncolumns: ",
           paste(colnames(dat), collapse = ", "))
    }

    dat %>%
      transmute(cluster     = paste0("c", cluster_num),
                cluster_num = as.numeric(cluster_num),
                term        = Description,
                q           = as.numeric(.data[[q_col]])) %>%
      arrange(q) %>%
      slice_head(n = top_n)
  }) %>%
    bind_rows() %>%
    arrange(cluster_num, q) %>%
    mutate(label = sprintf("%s: %s [q: %.3g]", cluster, term, q),
           y     = rev(seq_len(n())))
}

go_df <- read_go_terms(GO_DIR, GO_TOP_N)
print(go_df %>% count(cluster))

go_plot <- ggplot(go_df, aes(x = 0, y = y)) +
  geom_text(aes(label = label, color = cluster),
            hjust = 0, size = 5.5, fontface = "bold") +
  scale_color_manual(values = GO_CLUSTER_COLORS, guide = "none") +
  # Header bar above the term list.
  annotate("rect", xmin = 0, xmax = 1,
           ymin = max(go_df$y) + 1, ymax = max(go_df$y) + 2,
           fill = "#B7E4C7", color = NA) +
  annotate("text", x = 0.3, y = max(go_df$y) + 1.5,
           label = "GO term for each cluster",
           size = 6, fontface = "bold", color = "#1B4332") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, max(go_df$y) + 2.2), expand = c(0, 0)) +
  theme_void() +
  theme(plot.margin = margin(15, 30, 15, 20))

save_fig(go_plot, filename = "Question3.2.GO_BP_barplot2",
         column = NULL, width = 8, height = 8, dpi = 600)

# -----------------------------------------------------------------------------
# 5. Q4: marker gene spatial panels
# -----------------------------------------------------------------------------
# 5.1 top-30 markers per cluster, UMAP + t-SNE next to the four sections
od_top30 <- file.path(OD_FIG, "04.Question4_Top30")
tpc_mkdir(od_top30)
spatial_call(obj, od_top30, marker = MARKER_FILE)

# 5.2 an additional gene list (genes of a quantitative locus interval)
genes_region <- c(
  "Zm00001d053695", "Zm00001d053705", "Zm00001d053706", "Zm00001d053707",
  "Zm00001d053709", "Zm00001d053713", "Zm00001d053716", "Zm00001d053722",
  "Zm00001d053724", "Zm00001d053725", "Zm00001d053726", "Zm00001d053729",
  "Zm00001d053732", "Zm00001d053739", "Zm00001d053740", "Zm00001d053741",
  "Zm00001d053743", "Zm00001d053748", "Zm00001d053749", "Zm00001d053750",
  "Zm00001d053751", "Zm00001d053753", "Zm00001d053762", "Zm00001d053763",
  "Zm00001d053765", "Zm00001d053772", "Zm00001d053776", "Zm00001d053778",
  "Zm00001d053782", "Zm00001d053783", "Zm00001d053786", "Zm00001d033180",
  "Zm00001d033905", "Zm00001d022550"
)

od_region <- file.path(OD_FIG, "batch12_33genes_spatial_expression")
tpc_mkdir(od_region)
spatial_call(obj, od_region, marker = NULL,
             genes = genes_region[genes_region %in% rownames(obj)],
             override = list(cluster_col = NULL, gene_col = NULL, id_col = NULL))

# 5.3 genes dropped by the upstream detection filter: they are kept in the raw
#     matrix under their gene ID only, so the features are renamed to gene IDs
#     for these panels (the original names are restored afterwards).
genes_lost <- c("Zm00001d053707", "Zm00001d053729", "Zm00001d053741",
                "Zm00001d053749", "Zm00001d053753", "Zm00001d053765",
                "Zm00001d053782", "Zm00001d033180", "Zm00001d033905",
                "Zm00001d022550")

id_name <- read.table(GENE_MAP_ID, header = FALSE, sep = "\t", quote = NULL,
                      stringsAsFactors = FALSE)
gene_map <- setNames(as.character(id_name$V1), as.character(id_name$V2))

new_names <- unname(gene_map[rownames(obj)])
if (anyNA(new_names)) {
  stop("some features could not be mapped to a gene ID, check GENE_MAP_ID")
}
if (anyDuplicated(new_names)) {
  stop("the gene ID mapping produces duplicated features")
}

obj_id <- obj
rownames(obj_id) <- new_names

spatial_call(obj_id, od_region, marker = NULL,
             genes = genes_lost[genes_lost %in% rownames(obj_id)],
             override = list(cluster_col = NULL, gene_col = NULL, id_col = NULL))

# 5.4 a selection of markers from the marker table, labelled either by cluster
#     or by gene ID (both variants were used in the figure drafts).
genes_selected <- c("Zm00001d042541", "Zm00001d004689", "Zm00001d000506",
                    "Zm00001d039432", "Zm00001d004700", "Zm00001d029842",
                    "Zm00001d048202", "Zm00001d035605", "Zm00001d041067",
                    "Zm00001d029839", "Zm00001d009969", "Zm00001d035428")

marker_df <- read.table(MARKER_FILE, header = TRUE, sep = "\t", quote = "")
marker_selected <- marker_df %>% filter(gene_id %in% genes_selected)

for (variant in list(list(dir = "04.Question4_add12",  label_col = NULL),
                     list(dir = "04.Question4_add_12", label_col = "gene_id"))) {
  od_variant <- file.path(OD_FIG, variant$dir)
  tpc_mkdir(od_variant)
  spatial_call(obj, od_variant, marker = marker_selected,
               override = list(label_col = variant$label_col))
}

# -----------------------------------------------------------------------------
# 6. Q5: spatial grid of candidate genes (one row of sections per gene)
# -----------------------------------------------------------------------------
genes_q5 <- c("Zm00001d003911", "Zm00001d037246", "Zm00001d019881",
              "Zm00001d008569", "Zm00001d016463", "Zm00001d033369",
              "Zm00001d006750", "Zm00001d032359", "Zm00001d004591",
              "Zm00001d039284")

od_q5 <- file.path(OD_FIG, "05.Questions5")
tpc_mkdir(od_q5)

fig_marker_spatial_grid(
  obj,
  genes        = genes_q5,
  cluster      = NULL,
  od           = od_q5,
  prefix       = "Fig1.f",
  sample_order = SECTION_ORDER,
  min.cutoff   = 0,
  max.cutoff   = 2,
  style        = "seurat",
  pt.size      = 3,
  same.window  = FALSE,
  unify.spot   = TRUE,
  width        = 12,
  height       = NULL,             # automatic height, no empty strip
  pad          = 1,
  gene.label.size = 12,
  legend.size  = 8,
  ncol         = 2,                # genes per row in the combined figure
  dpi          = 800,
  tiff         = FALSE,
  tiff_dpi     = 600
)

# -----------------------------------------------------------------------------
# 7. Q6: phytohormone gene sets, one panel per sheet of the xlsx workbook
# -----------------------------------------------------------------------------
od_q6 <- file.path(OD_FIG, "06.Questions6")
tpc_mkdir(od_q6)

fig_geneset_spatial_dim(
  obj,
  xlsx         = HORMONE_XLSX,
  sheet_col    = "Gene ID",
  od           = od_q6,
  prefix       = "Spatial_{stat}_Expression",
  sample_order = SECTION_ORDER,
  reductions   = c("umap", "tsne"),

  # Layout identical to the marker panels above.
  style        = "seurat",
  pt.size      = 3,
  pt.size.embed = 0.1,
  width        = 12,
  height       = 3,
  pad          = 1,
  same.window  = FALSE,
  unify.spot   = TRUE,
  bar_ratio    = 0.12,
  gene.label.size = 12,
  title.size   = 15,
  axis.size    = 10,
  legend.size  = 8,
  dpi          = 800,
  tiff         = FALSE,
  tiff_dpi     = 600,

  # Panel 1: gene-set score per hormone.
  set.title      = "{set}-related Genes",
  combined       = TRUE,
  ncol.combined  = 3,

  # Panel 2: every gene of the set on its own.
  per_gene          = TRUE,
  gene.title        = "{set}:{gene}",
  gene.prefix       = "{prefix}.gene.{set}",
  gene.min.cutoff   = 0,
  gene.max.cutoff   = 2,
  max.genes.per.set = 2000,
  gene.combined     = FALSE
)

# -----------------------------------------------------------------------------
# 8. Per-section UMAP / t-SNE of the single-sample objects
# -----------------------------------------------------------------------------
# The single-sample objects were clustered with their own resolution, so the
# cluster column is given per section.
SINGLE_CLUSTER_COL <- c(V6_internode      = "leiden_0.2",
                        V6_node           = "leiden_0.3",
                        V8_internode_down = "leiden_0.29",
                        V8_internode_up   = "leiden_0.2")

# Match a requested reduction against the embeddings stored in the object.
match_reduction <- function(obj, red) {
  reds <- names(obj@reductions)
  hit  <- reds[tolower(reds) == tolower(red)]
  if (length(hit) == 0) NA_character_ else hit[1]
}

# Align a colour vector to the levels of a metadata column.
prepare_cluster_color <- function(meta_vals, cluster_color) {
  if (is.null(cluster_color)) return(NULL)
  levs <- if (is.factor(meta_vals)) levels(meta_vals)
          else sort(unique(as.character(meta_vals)))
  if (!is.null(names(cluster_color))) {
    out <- cluster_color[levs]
    return(out[!is.na(out)])
  }
  if (length(cluster_color) < length(levs)) {
    cluster_color <- rep_len(cluster_color, length(levs))
  }
  out <- cluster_color[seq_along(levs)]
  names(out) <- levs
  out
}

# Draw UMAP and t-SNE of one object.
plot_single_sample <- function(obj, section, od, cluster_col,
                               reductions = c("umap", "tsne"),
                               pt.size = 0.5, dpi = 600) {
  if (!cluster_col %in% colnames(obj@meta.data)) {
    warning("[", section, "] metadata has no column '", cluster_col,
            "', skipping", call. = FALSE)
    return(invisible(FALSE))
  }
  cols_use <- prepare_cluster_color(obj@meta.data[[cluster_col]],
                                    CLUSTER_COLORS)

  for (red in reductions) {
    red_match <- match_reduction(obj, red)
    if (is.na(red_match)) {
      warning("[", section, "] no reduction '", red, "', skipping",
              call. = FALSE)
      next
    }
    p <- DimPlot(obj, cols = cols_use, reduction = red_match,
                 group.by = cluster_col, pt.size = pt.size) +
      ggtitle("") +
      theme_ThePlantCell()
    save_fig(p, filename = sprintf("bin80_%s.01.%s", section, tolower(red)),
             od = od, column = "single", width = 8, height = 8, dpi = dpi)
    message("  saved: bin80_", section, ".01.", tolower(red))
  }
  invisible(TRUE)
}

tpc_mkdir(SINGLE_OD)
for (section in names(SINGLE_CLUSTER_COL)) {
  rds <- file.path(SINGLE_DIR, paste0(section, ".rds"))
  if (!file.exists(rds)) {
    warning("[", section, "] file not found: ", rds, call. = FALSE)
    next
  }
  message("===== ", section, " =====")
  plot_single_sample(readRDS(rds), section, SINGLE_OD,
                     cluster_col = SINGLE_CLUSTER_COL[[section]])
}

message("done: ", OD_FIG)
