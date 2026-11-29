#!/usr/bin/env Rscript
# ===========================================================================
# batch15: gene spatial plots and region-resolved expression profiles for the
#          ST + SM joint object
#
#   1. spatial plots of the selected marker gene panels (12 + 15 genes)
#   2. expressed genes / metabolites per sample and per sample x region
#   3. summary statistics -> one multi-sheet Excel file
#
# Metabolite filtering keeps a single criterion:
#   abundance (total counts in the region) >= the 75th percentile of the
#   non-zero metabolites of that region, i.e. abundance_Q75.
# ===========================================================================

# ---------------------------------------------------------------------------
# 0. Configuration - edit the paths below before running
# ---------------------------------------------------------------------------
PROJ_DIR         <- "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2"
OD_ALL           <- file.path(PROJ_DIR, "02.R_object/batch15")
ST_RDS           <- file.path(PROJ_DIR, "02.R_object/G1.bin80_stRNA_XY.geneid.rds")
SM_ST_RDS        <- file.path(PROJ_DIR, "02.R_object/G1.sm_st.rds")

PIPELINE_SRC     <- file.path(PROJ_DIR, "stRNA_DZH/stRNA_basic/src")
PIPELINE_COMMON  <- file.path(PROJ_DIR, "stRNA_DZH/pipeline_common.R")

GENE_ANNOT       <- "/DATA3/usr/litt/database/genome/Zea_mays/B73_RefGen_v4/gene_id_name.tsv"
SM_INFO_FILE     <- file.path(PROJ_DIR, "04.sm/File1_MSI_Identification.xlsx")

SAMPLE_ORDER <- c("V6_node", "V6_internode", "V8_internode_down", "V8_internode_up")
SAMPLES      <- c("V6_internode", "V6_node", "V8_internode_up", "V8_internode_down")

# ST cluster -> biological region (fixed):
#   0 ~ GT    Ground tissue（基本组织）
#   1 ~ Xyl   Xylem-associated region（木质部相关区域）
#   2 ~ Phl   Phloem-associated region（韧皮部相关区域）
#   3 ~ Epi   Epidermis-associated region（表皮相关区域）
#   4 ~ TB_EP Tiller Bud / Ear Primordium（分蘖芽 / 穗原基）
REGION_MAP   <- c("0" = "GT", "1" = "Xyl", "2" = "Phl", "3" = "Epi", "4" = "TB_EP")
# iteration / output order follows the cluster id order of REGION_MAP
REGIONS      <- unname(REGION_MAP)

# spot QC for genes (metabolites are not spot-QC filtered)
MIN_COUNT    <- 200
MIN_FEATURE  <- 100
# a feature must be detected in at least this many spots
MIN_SPOTS    <- 10
# single metabolite filter kept in this script
ABUNDANCE_QUANTILE <- 0.75

OD_GENE12  <- file.path(OD_ALL, "01.12genes.st.expression")
OD_GENE15  <- file.path(OD_ALL, "02.15genes.st.expression")
OD_REGION  <- file.path(OD_ALL, "04.Top.metabolism_KEGG")
STAT_XLSX  <- file.path(OD_REGION, "00.expressed_filter_statistics.xlsx")

# ---------------------------------------------------------------------------
# 1. Libraries and project helpers
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(data.table)
  library(readxl)
  library(openxlsx)
})

# numbered helper libraries from the spatial pipeline (CFG, tpc_mkdir,
# fig_marker_spatial_dim, ...)
UTIL_DIR  <- normalizePath(file.path(PIPELINE_SRC, "..", "utils"), mustWork = FALSE)
UTIL_LIBS <- sort(list.files(UTIL_DIR, pattern = "^[0-9]{2}\\..+\\.R$"))
if (!length(UTIL_LIBS) || UTIL_LIBS[1] != "00.common.R")
  stop("utils/00.common.R not found in: ", UTIL_DIR)
for (.f in UTIL_LIBS) source(file.path(UTIL_DIR, .f), encoding = "UTF-8")
source(PIPELINE_COMMON, encoding = "UTF-8")
rm(.f)

options(error = function() { cat("\n===== ERROR TRACEBACK =====\n"); traceback(2) })

mkdir <- function(x) dir.create(x, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 2. Selected marker genes and their spatial plots
# ---------------------------------------------------------------------------
genes1 <- c("Zm00001d013561", "Zm00001d027518", "Zm00001d007091", "Zm00001d043841",
            "Zm00001d028073", "Zm00001d014769", "Zm00001d041957", "Zm00001d023264",
            "Zm00001d011819", "Zm00001d023208", "Zm00001d020069", "Zm00001d016615")

genes2 <- c("Zm00001d003395", "Zm00001d033788", "Zm00001d034713", "Zm00001d028536",
            "Zm00001d048461", "Zm00001d037455", "Zm00001d053374", "Zm00001d024393",
            "Zm00001d025652", "Zm00001d020008", "Zm00001d034452", "Zm00001d034461",
            "Zm00001d024702", "Zm00001d049610", "Zm00001d046676")

# spatial + embedding plot of one gene per figure; genes missing from the
# object are reported in <out>_missing_genes.txt
plot_gene_panel <- function(obj, genes, od, out) {
  mkdir(od)
  args <- list(obj = obj, od = od, marker = NULL,
               cluster_col = NULL, gene_col = NULL, id_col = NULL,
               reductions = c("umap", "tsne"), top_n = 30, filter_pval = 0.05,
               out = out,
               sample_order = paste(SAMPLE_ORDER, collapse = ","),
               pt.size = 3, pt.size.embed = 0.1,
               width = 12, height = 3,
               style = "seurat", pad = 1,
               same.window = FALSE, bar_ratio = 0.12,
               gene.label.size = 12, title.size = 15,
               axis.size = 10, legend.size = 8,
               dpi = 800, tiff = FALSE, tiff_dpi = 600, unify.spot = TRUE)

  genes_found <- intersect(genes, rownames(obj))
  for (gene in genes_found) {
    args$genes <- gene
    do.call(fig_marker_spatial_dim, args)
  }

  missing <- setdiff(genes, rownames(obj))
  write.table(data.frame(gene = missing),
              file.path(od, paste0(out, "_missing_genes.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message(sprintf("[%s] plotted %d / %d genes, %d missing",
                  out, length(genes_found), length(genes), length(missing)))
}

obj_st <- readRDS(ST_RDS)
plot_gene_panel(obj_st, genes1, OD_GENE12, "12genes")
plot_gene_panel(obj_st, genes2, OD_GENE15, "15genes")

# ---------------------------------------------------------------------------
# 3. Load the joint SM-ST object and assign regions
# ---------------------------------------------------------------------------
if (!file.exists(SM_ST_RDS)) stop("file not found: ", SM_ST_RDS)
sm_st <- readRDS(SM_ST_RDS)

sm_st$region <- unname(REGION_MAP[as.character(sm_st$st_cluster)])

# guard: every ST cluster must map onto the five fixed regions
# (0 ~ GT, 1 ~ Xyl, 2 ~ Phl, 3 ~ Epi, 4 ~ TB_EP); NA = spot without an ST match
st_cl       <- as.character(sm_st$st_cluster)
bad_cluster <- setdiff(unique(na.omit(st_cl)), names(REGION_MAP))
if (length(bad_cluster))
  stop("ST cluster label(s) not in REGION_MAP: ", paste(bad_cluster, collapse = ", "))

# normalized expression of the Spatial assay (used for downstream views)
DefaultAssay(sm_st) <- "Spatial"
sm_st <- NormalizeData(sm_st, assay = "Spatial",
                       normalization.method = "LogNormalize",
                       scale.factor = 10000)

# ---------------------------------------------------------------------------
# 4. Helper functions for the region-wise expression tables
# ---------------------------------------------------------------------------
clean_ids <- function(x) {
  x <- trimws(as.character(x))
  unique(x[!is.na(x) & x != "" & x != "NA"])
}

# keep the spots shared by a matrix and the metadata, in identical order
align_matrix_meta <- function(mat, meta, label) {
  common <- intersect(colnames(mat), rownames(meta))
  if (!length(common)) stop(label, ": no shared spot between matrix and metadata")
  mat  <- mat[, common, drop = FALSE]
  meta <- meta[common, , drop = FALSE]
  if (!identical(colnames(mat), rownames(meta)))
    stop(label, ": spot order could not be aligned")
  list(mat = mat, meta = meta)
}

# features detected in >= min_spots spots, then annotated
# key         : column matched against the matrix rownames (gene_id / sm_id)
# distinct_by : column used to remove duplicated annotation rows
extract_features <- function(mat, annotation, key, distinct_by = key,
                             min_spots = MIN_SPOTS) {
  total    <- nrow(mat)
  keep_ids <- clean_ids(rownames(mat)[Matrix::rowSums(mat > 0) >= min_spots])
  out <- as.data.frame(annotation %>%
                         filter(.data[[key]] %in% keep_ids) %>%
                         distinct(.data[[distinct_by]], .keep_all = TRUE))
  list(data = out, total = total, retained = length(keep_ids),
       removed = total - length(keep_ids), annotated = nrow(out))
}

# ---------------------------------------------------------------------------
# 5. Gene and metabolite annotation tables
# ---------------------------------------------------------------------------
id_name <- read.table(GENE_ANNOT, header = FALSE, sep = "\t", quote = "",
                      stringsAsFactors = FALSE, col.names = c("gene_id", "gene_names"))
id_name <- id_name %>%
  filter(!is.na(gene_id), gene_id != "", !is.na(gene_names), gene_names != "") %>%
  distinct(gene_names, .keep_all = TRUE)

sm_info2 <- read_excel(SM_INFO_FILE, sheet = 1) %>%
  as.data.frame() %>%
  mutate(sm_id = gsub(" m/z.*", "-mz", as.character(`m/z`))) %>%
  filter(!is.na(sm_id), sm_id != "") %>%
  distinct(sm_id, .keep_all = TRUE)

# ---------------------------------------------------------------------------
# 6. Matrices and metadata
# ---------------------------------------------------------------------------
counts_all_mat <- GetAssayData(sm_st, assay = "Spatial", layer = "counts")
meta_all_mat   <- GetAssayData(sm_st, assay = "META",    layer = "counts")
meta_st        <- sm_st[[]]

gene_aligned    <- align_matrix_meta(counts_all_mat, meta_st, "Spatial")
counts_all_mat  <- gene_aligned$mat
meta_st_gene    <- gene_aligned$meta

meta_aligned    <- align_matrix_meta(meta_all_mat, meta_st, "META")
meta_all_mat    <- meta_aligned$mat
meta_st_meta    <- meta_aligned$meta

required_meta_cols <- c("orig.ident", "region")
if (!all(required_meta_cols %in% colnames(meta_st_gene)))
  stop("metadata lacks: ",
       paste(setdiff(required_meta_cols, colnames(meta_st_gene)), collapse = ","))

message("[Spatial matrix] ", nrow(counts_all_mat), " x ", ncol(counts_all_mat))
message("[META matrix] ", nrow(meta_all_mat), " x ", ncol(meta_all_mat))

# ---------------------------------------------------------------------------
# 7. Main loop: sample -> region
# ---------------------------------------------------------------------------
mkdir(OD_REGION)
sample_stats          <- list()
region_stats          <- list()
abundance_q75_stats   <- list()

for (smp in SAMPLES) {

  message("\n[SAMPLE] ", smp)
  sample_dir <- file.path(OD_REGION, smp)
  mkdir(sample_dir)

  sample_spots_gene <- intersect(rownames(meta_st_gene)[meta_st_gene$orig.ident == smp],
                                 colnames(counts_all_mat))
  sample_spots_meta <- intersect(rownames(meta_st_meta)[meta_st_meta$orig.ident == smp],
                                 colnames(meta_all_mat))
  if (!length(sample_spots_gene)) { warning("no Spatial spots: ", smp); next }
  if (!length(sample_spots_meta)) { warning("no META spots: ", smp);    next }

  # ---- 7.1 sample level: genes (with spot QC) ------------------------------
  gene_mat_sample <- counts_all_mat[, sample_spots_gene, drop = FALSE]
  qc_keep <- Matrix::colSums(gene_mat_sample) >= MIN_COUNT &
    Matrix::colSums(gene_mat_sample > 0) >= MIN_FEATURE
  qc_spots <- colnames(gene_mat_sample)[qc_keep]

  gene_res <- extract_features(gene_mat_sample[, qc_spots, drop = FALSE],
                               id_name, key = "gene_id", distinct_by = "gene_names")
  fwrite(gene_res$data, file.path(sample_dir, "all.expressed.gene.txt"), sep = "\t")

  # ---- 7.2 sample level: metabolites (no spot QC) --------------------------
  meta_res <- extract_features(meta_all_mat[, sample_spots_meta, drop = FALSE],
                               sm_info2, key = "sm_id")
  fwrite(meta_res$data, file.path(sample_dir, "all.expressed.metabolism.txt"), sep = "\t")

  sample_stats[[smp]] <- data.frame(
    sample                = smp,
    total_spots           = length(sample_spots_gene),
    gene_qc_retained_spots = length(qc_spots),
    gene_qc_removed_spots  = length(sample_spots_gene) - length(qc_spots),
    total_genes           = gene_res$total,
    removed_genes         = gene_res$removed,
    retained_genes        = gene_res$retained,
    annotated_genes       = gene_res$annotated,
    total_metabolites     = meta_res$total,
    removed_metabolites   = meta_res$removed,
    retained_metabolites  = meta_res$retained,
    annotated_metabolites = meta_res$annotated,
    stringsAsFactors = FALSE)

  message("  spots=", length(sample_spots_gene),
          " | QC spots=", length(qc_spots),
          " | genes=", gene_res$retained,
          " | metabolites=", meta_res$retained)

  # ---- 7.3 region level ----------------------------------------------------
  for (reg in REGIONS) {

    region_dir <- file.path(sample_dir, reg)
    mkdir(region_dir)

    region_spots_gene <- intersect(
      rownames(meta_st_gene)[meta_st_gene$orig.ident == smp & meta_st_gene$region == reg],
      colnames(counts_all_mat))
    region_spots_meta <- intersect(
      rownames(meta_st_meta)[meta_st_meta$orig.ident == smp & meta_st_meta$region == reg],
      colnames(meta_all_mat))
    if (!length(region_spots_gene) || !length(region_spots_meta)) {
      message("[SKIP] no spots: ", smp, " / ", reg)
      next
    }

    # genes: spot QC + detection filter
    gene_mat_region <- counts_all_mat[, region_spots_gene, drop = FALSE]
    region_qc_keep <- Matrix::colSums(gene_mat_region) >= MIN_COUNT &
      Matrix::colSums(gene_mat_region > 0) >= MIN_FEATURE
    region_qc_spots <- colnames(gene_mat_region)[region_qc_keep]

    gene_region_res <- extract_features(gene_mat_region[, region_qc_spots, drop = FALSE],
                                        id_name, key = "gene_id",
                                        distinct_by = "gene_names")
    fwrite(gene_region_res$data,
           file.path(region_dir, paste0(reg, ".expressed.gene.txt")), sep = "\t")

    # metabolites: all spots of the region, no spot QC
    meta_mat_region <- meta_all_mat[, region_spots_meta, drop = FALSE]
    meta_region_res <- extract_features(meta_mat_region, sm_info2, key = "sm_id")
    fwrite(meta_region_res$data,
           file.path(region_dir, paste0(reg, ".expressed.metabolism.txt")), sep = "\t")

    # per-metabolite detection / abundance statistics
    detected_spots <- Matrix::rowSums(meta_mat_region > 0)
    stats <- data.frame(
      metabolite     = rownames(meta_mat_region),
      detected_spots = as.numeric(detected_spots),
      prevalence     = as.numeric(detected_spots / ncol(meta_mat_region) * 100),
      total_counts   = as.numeric(Matrix::rowSums(meta_mat_region)),
      stringsAsFactors = FALSE) %>%
      left_join(sm_info2 %>% select(sm_id, KEGG, Name, Formula),
                by = c(metabolite = "sm_id"))
    fwrite(stats, file.path(region_dir, paste0(reg, ".metabolite_filter.stats.txt")),
           sep = "\t")

    # ---- abundance_Q75 filter --------------------------------------------
    # threshold = 75th percentile of the non-zero total counts of the region
    q75_threshold <- as.numeric(quantile(stats$total_counts[stats$total_counts > 0],
                                        probs = ABUNDANCE_QUANTILE, names = FALSE))
    keep_ids <- stats$metabolite[stats$total_counts >= q75_threshold &
                                   stats$total_counts > 0]

    fwrite(as.data.frame(sm_info2 %>% filter(sm_id %in% keep_ids)),
           file.path(region_dir,
                     paste0(reg, ".metabolite_filter.abundance_Q",
                            ABUNDANCE_QUANTILE * 100, ".txt")),
           sep = "\t")

    abundance_q75_stats[[paste(smp, reg, sep = "_")]] <- data.frame(
      sample            = smp,
      region            = reg,
      quantile          = ABUNDANCE_QUANTILE,
      threshold         = q75_threshold,
      total_metabolites = nrow(meta_mat_region),
      retained          = length(keep_ids),
      removed           = nrow(meta_mat_region) - length(keep_ids),
      stringsAsFactors = FALSE)

    region_stats[[paste(smp, reg, sep = "_")]] <- data.frame(
      sample                 = smp,
      region                 = reg,
      total_spots            = length(region_spots_gene),
      gene_qc_retained_spots = length(region_qc_spots),
      gene_qc_removed_spots  = length(region_spots_gene) - length(region_qc_spots),
      total_genes            = gene_region_res$total,
      removed_genes          = gene_region_res$removed,
      retained_genes         = gene_region_res$retained,
      annotated_genes        = gene_region_res$annotated,
      total_metabolites      = meta_region_res$total,
      removed_metabolites    = meta_region_res$removed,
      retained_metabolites   = meta_region_res$retained,
      annotated_metabolites  = meta_region_res$annotated,
      stringsAsFactors = FALSE)

    message("[DONE] ", smp, " / ", reg,
            " | spots=", length(region_spots_gene),
            " | genes=", gene_region_res$retained,
            " | metabolites=", meta_region_res$retained,
            " | Q75 kept=", length(keep_ids))
  }
}

# ---------------------------------------------------------------------------
# 8. Summary tables -> Excel
# ---------------------------------------------------------------------------
sheets <- list(
  Sample_summary  = bind_rows(sample_stats),
  Region_summary  = bind_rows(region_stats),
  Abundance_Q75   = bind_rows(abundance_q75_stats)
)

wb  <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", halign = "center",
                   valign = "center", border = "Bottom")
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = hdr)
  setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
  freezePane(wb, nm, firstRow = TRUE)
}
saveWorkbook(wb, STAT_XLSX, overwrite = TRUE)

message("\nDone. Tables are saved in ", OD_REGION)
