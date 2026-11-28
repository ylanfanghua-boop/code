#!/usr/bin/env Rscript
# =============================================================================
# 02.find_all_markers.R
# -----------------------------------------------------------------------------
# Cluster marker discovery on the Harmony-integrated Stereo-seq object
# (maize stem, bin80).
#
# Steps
#   1. load the integrated object, normalise and scale the expression matrix
#   2. drop bins that lie outside the tissue (manually flagged barcodes)
#   3. convert gene symbols to gene IDs; symbols shared by several genes keep
#      the symbol so that no gene is lost
#   4. Wilcoxon rank-sum test, every cluster against all remaining clusters
#      (Seurat::FindAllMarkers)
#   5. marker filtering, gene ID annotation, TSV export and RDS output
#
# Usage
#   Rscript 02.find_all_markers.R
#
# Every path below can be overridden from the environment, e.g.
#   OD=/path/to/out RDS_IN=/path/to/object.rds Rscript 02.find_all_markers.R
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Configuration
# -----------------------------------------------------------------------------
env_or <- function(var, default) {
  value <- Sys.getenv(var)
  if (nzchar(value)) value else default
}

# Input object: integrated object produced by the clustering step.
RDS_IN <- env_or("RDS_IN",
                 "/work/home/acwa6ckat9/Stereoseq/ZeaMay_st_sm/batch_No_HVG/R_version/bin80_15.group2.rds")

# Output directory (marker / difference analysis tables and the final object).
OD <- env_or("OD",
             "/work/home/acwa6ckat9/Stereoseq/ZeaMay_st_sm/00.DZH/00.R_object")

# Gene ID / gene name table: V1 = gene ID, V2 = symbol (underscores),
# V3 = symbol with underscores replaced by dashes (= rownames of the object).
GENE_MAP <- env_or("GENE_MAP",
                   "/work/home/acwa6ckat9/Stereoseq/ZeaMay_st_sm/00.DZH/gene_id_name_bin80_h5ad/00.gene_id_name.tsv")

# Metadata column holding the cluster labels, and the assay to test.
# Cluster -> region (fixed): 0 ~ "GT", 1 ~ "Xyl", 2 ~ "Phl", 3 ~ "Epi", 4 ~ "TB_EP"
CLUSTER_COL <- env_or("CLUSTER_COL", "leiden_0.15")
ASSAY       <- env_or("ASSAY", "Spatial")

# Bins far outside the tissue of V6_internode: they were identified on the
# spatial cluster map and are removed before the marker analysis.
STRAY_BARCODES <- c("16492674419520_V6_internode", "40200893892240_V6_internode")

# Order of the sections in the spatial panel.
SECTION_ORDER <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")

# Marker thresholds: adjusted P value, log2 fold change, detection fraction in
# the cluster and excess detection fraction (pct.1 - pct.2).
MARKER_PADJ      <- 0.05
MARKER_LOG2FC    <- 0.5
MARKER_MIN_PCT1  <- 0.2
MARKER_MIN_PCT_DE <- 0.1

# -----------------------------------------------------------------------------
# 1. Libraries
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

# FindAllMarkers fits one model per cluster; allow large objects in parallel.
# "multicore" is the fastest choice on Linux, use "multisession" on Windows.
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 30)

# -----------------------------------------------------------------------------
# 2. Helpers
# -----------------------------------------------------------------------------
# Create a directory if it does not exist yet.
mk_folder <- function(path) {
  if (dir.exists(path)) {
    message("folder exists: ", path)
  } else {
    dir.create(path, recursive = TRUE, showWarnings = TRUE, mode = "0777")
    message("folder created: ", path)
  }
}

# Write one differential-expression / marker table to disk: the complete table
# plus one file per cluster. `sub` selects the slot in misc and the suffix.
export_DE <- function(seu, od, sample, sub = c("DE", "marker")) {
  sub    <- match.arg(sub)
  suffix <- if (sub == "DE") ".difference_analysis.xls" else ".marker.xls"
  df     <- seu@misc[[sub]]

  write.table(df,
              file = file.path(od, paste0(sample, ".all.cluster", suffix)),
              row.names = FALSE, quote = FALSE, sep = "\t")

  for (cl in levels(seu)) {
    cl_df <- dplyr::filter(df, cluster == cl)
    if (nrow(cl_df) > 0) {
      write.table(cl_df,
                  file = file.path(od, paste0(sample, ".", cl, suffix)),
                  row.names = FALSE, quote = FALSE, sep = "\t")
    } else {
      message("sample ", sample, " cluster ", cl, ": no entry for ", suffix)
    }
  }
}

# The output directory is needed from the first figure on.
mk_folder(OD)

# -----------------------------------------------------------------------------
# 3. Load the integrated object and normalise
# -----------------------------------------------------------------------------
seu <- readRDS(RDS_IN)

seu <- NormalizeData(seu,
                     normalization.method = "LogNormalize",
                     scale.factor = 10000,
                     verbose = TRUE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = TRUE)
Idents(seu) <- CLUSTER_COL

# -----------------------------------------------------------------------------
# 4. Remove the bins flagged as outside the tissue
# -----------------------------------------------------------------------------
to_remove <- intersect(STRAY_BARCODES, colnames(seu))
if (length(to_remove) > 0) {
  message("removing ", length(to_remove), " bin(s) outside the tissue")
  seu <- subset(seu, cells = setdiff(colnames(seu), to_remove))
}
seu_clean <- seu

# Spatial distribution of the clusters, same colour for a cluster in all
# sections.
clusters <- sort(unique(as.character(seu_clean[[CLUSTER_COL]])))
pal      <- setNames(scales::hue_pal()(length(clusters)), clusters)
images   <- intersect(SECTION_ORDER, names(seu_clean@images))

p <- SpatialDimPlot(seu_clean,
                    images   = images,
                    group.by = CLUSTER_COL,
                    label    = TRUE,
                    ncol     = 2,
                    crop     = TRUE) +
  scale_fill_manual(values = pal, drop = FALSE) +
  scale_color_manual(values = pal, drop = FALSE)
ggsave(file.path(OD, paste0(CLUSTER_COL, "_spatial_sections.pdf")),
       p, width = 14, height = 12)

# -----------------------------------------------------------------------------
# 5. Gene symbol -> gene ID
# -----------------------------------------------------------------------------
# The object stores gene symbols (V3). Symbols are not unique: 79 of them are
# shared by several gene models, so they cannot be replaced by IDs directly.
# Strategy: replace a symbol by its ID when the symbol is unique, keep the
# symbol when it is ambiguous (these genes are negligible for the clustering,
# most of them are not highly variable, but they are kept so that no gene is
# silently dropped).
gene_id_name  <- read.table(GENE_MAP, header = FALSE, sep = "\t", quote = "",
                            stringsAsFactors = FALSE)
colnames(gene_id_name) <- c("gene_id", "gene_name_us", "gene_name")
gene_id_name$gene_name <- gsub("_", "-", gene_id_name$gene_name)

# Symbols used by more than one gene model.
dup_names <- unique(gene_id_name$gene_name[
  duplicated(gene_id_name$gene_name) |
    duplicated(gene_id_name$gene_name, fromLast = TRUE)
])

# Unique symbol -> gene ID map.
map_df <- gene_id_name[!duplicated(gene_id_name$gene_name), c("gene_name", "gene_id")]
map    <- setNames(map_df$gene_id, map_df$gene_name)

# Rename every layer of every assay (the matrix itself is not changed, only
# the feature names), keeping ambiguous symbols and unmatched features as they
# are.
for (asm in Assays(seu_clean)) {
  for (ly in Layers(seu_clean[[asm]])) {
    mat <- LayerData(seu_clean[[asm]], layer = ly)
    rn  <- rownames(mat)
    if (is.null(rn)) next

    new_rn <- unname(map[rn])
    keep   <- is.na(new_rn) | new_rn == "" | rn %in% dup_names
    new_rn[keep] <- rn[keep]

    rownames(mat) <- new_rn
    LayerData(seu_clean[[asm]], layer = ly) <- mat
  }
}

# Keep the highly variable gene list consistent with the new feature names.
vf     <- VariableFeatures(seu_clean)
vf_new <- unname(map[vf])
keep   <- is.na(vf_new) | vf_new == "" | vf %in% dup_names
vf_new[keep] <- vf[keep]
VariableFeatures(seu_clean) <- vf_new

message("duplicated feature names after renaming: ",
        anyDuplicated(rownames(seu_clean)),
        " | HVGs kept: ", length(VariableFeatures(seu_clean)))

# Gene ID / gene name table stored with the object, used when exporting the
# differential expression tables.
seu_clean@misc$id_name <- gene_id_name[, c("gene_id", "gene_name")]

# -----------------------------------------------------------------------------
# 6. Cluster markers (Wilcoxon, cluster vs rest)
# -----------------------------------------------------------------------------
seu_clean <- NormalizeData(seu_clean,
                           normalization.method = "LogNormalize",
                           scale.factor = 10000,
                           verbose = TRUE)
seu_clean <- ScaleData(seu_clean, features = VariableFeatures(seu_clean),
                       verbose = TRUE)
Idents(seu_clean) <- CLUSTER_COL

# logfc.threshold = 0 keeps the complete table; the thresholds are applied
# afterwards (see MARKER_* below) so that the full statistics stay available.
seu_clean@misc$DE <- FindAllMarkers(seu_clean,
                                    assay            = ASSAY,
                                    slot             = "data",
                                    only.pos         = FALSE,
                                    min.pct          = 0.1,
                                    logfc.threshold  = 0,
                                    test.use         = "wilcox",
                                    verbose          = TRUE)

# Add the gene ID next to the feature name (ambiguous symbols stay as they are).
de_annot <- seu_clean@misc$DE %>%
  left_join(map_df, by = c("gene" = "gene_name")) %>%
  mutate(gene_id = ifelse(gene %in% dup_names, gene, gene_id))

seu_clean@misc$DE <- de_annot

# Marker selection: significant, up-regulated in the cluster, detected in at
# least 20 % of the bins of the cluster and enriched relative to the rest.
seu_clean@misc$marker <- de_annot %>%
  mutate(pct_de = pct.1 - pct.2) %>%
  filter(p_val_adj < MARKER_PADJ,
         avg_log2FC > MARKER_LOG2FC,
         pct.1 > MARKER_MIN_PCT1,
         pct_de > MARKER_MIN_PCT_DE)

message("markers per cluster:")
print(seu_clean@misc$marker %>%
        group_by(cluster) %>%
        summarise(n_genes = n(), .groups = "drop"))

# -----------------------------------------------------------------------------
# 7. Export
# -----------------------------------------------------------------------------
od_de <- file.path(OD, "difference_analysis")
mk_folder(od_de)
export_DE(seu = seu_clean, od = od_de, sample = "G1", sub = "DE")

od_marker <- file.path(OD, "marker_analysis")
mk_folder(od_marker)
export_DE(seu = seu_clean, od = od_marker, sample = "G1", sub = "marker")

saveRDS(seu_clean, file.path(OD, "G1.bin80_stRNA.rds"))
message("done: ", OD)
