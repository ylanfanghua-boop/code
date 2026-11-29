#!/usr/bin/env Rscript
# ===========================================================================
# Region-level differential analysis of the merged SM (metabolite) object
#
#   1. assign region names to the ST clusters (0 ~ GT, 1 ~ Xyl, 2 ~ Phl,
#      3 ~ Epi, 4 ~ TB_EP)
#   2. TIC (relative counts) normalisation of the "META" assay
#   3. attach the metabolite annotation table (m/z -> compound information)
#   4. unpaired t-test and Wilcoxon rank-sum test for every comparison x region
#   5. export result tables and mean +/- SD bar plots
#
# Input : <SM_RDS>, produced by 01.ST_SM_spot_matching.R
# Output: <OD>/01.t_test, <OD>/02.wilcox_test
# ===========================================================================

# ---------------------------------------------------------------------------
# 0. Configuration - edit the paths below before running
# ---------------------------------------------------------------------------
PROJ_DIR        <- "/DATA2/users/litt/Stereoseq/Zea_mays_V6_V8/DZH2"
SM_RDS          <- file.path(PROJ_DIR, "02.R_object/G1.sm_st.rds")
SM_INFO_XLSX    <- file.path(PROJ_DIR, "04.sm/File1_MSI_Identification.xlsx")
OD              <- file.path(PROJ_DIR, "05.st_smt/03.DE_results_ttest_wilcox")
PIPELINE_COMMON <- file.path(PROJ_DIR, "stRNA_DZH/pipeline_common.R")
THEME_FILE      <- file.path(PROJ_DIR, "stRNA_DZH/Plant_cell_Theme.R")

SAMPLE_COL  <- "orig.ident"
CLUSTER_COL <- "region"
ASSAY_USE   <- "META"

# ST cluster -> biological region (fixed):
#   0 ~ GT    Ground tissue（基本组织）
#   1 ~ Xyl   Xylem-associated region（木质部相关区域）
#   2 ~ Phl   Phloem-associated region（韧皮部相关区域）
#   3 ~ Epi   Epidermis-associated region（表皮相关区域）
#   4 ~ TB_EP Tiller Bud / Ear Primordium（分蘖芽 / 穗原基）
REGION_MAP <- c("0" = "GT", "1" = "Xyl", "2" = "Phl", "3" = "Epi", "4" = "TB_EP")

# comparisons: the first (treated) group comes first
COMPARISONS <- list(
  V8up_vs_V8down        = c("V8_internode_up", "V8_internode_down"),
  V6internode_vs_V6node = c("V6_internode", "V6_node"),
  V6internode_vs_V8up   = c("V6_internode", "V8_internode_up"),
  V6node_vs_V8down      = c("V6_node", "V8_internode_down")
)

PADJ_CUTOFF   <- 0.05   # significance thresholds
LOG2FC_CUTOFF <- 1
MIN_PCT       <- 0.1    # detected in at least 10% of one of the two groups

# ---------------------------------------------------------------------------
# 1. Libraries and project helpers
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readxl)
})

source(PIPELINE_COMMON, encoding = "UTF-8")
source(THEME_FILE,      encoding = "UTF-8")
options(error = function() { cat("\n===== ERROR TRACEBACK =====\n"); traceback(2) })

OD_T_TEST <- file.path(OD, "01.t_test")
OD_WILCOX <- file.path(OD, "02.wilcox_test")
mk_folder(OD); mk_folder(OD_T_TEST); mk_folder(OD_WILCOX)

save_fig <- function(p, dir, name) {
  save_plot_tpc(od = dir, filename = name, plot = p, column = "double",
                width = NULL, height = NULL, units = "in", scale = 1,
                dpi = 600, png_dpi = NULL, eps = FALSE, tiff = FALSE,
                tiff_dpi = 600, bg = "white")
}

# ---------------------------------------------------------------------------
# 2. Load object, rename regions, prepare the META assay
# ---------------------------------------------------------------------------
sm2 <- readRDS(SM_RDS)

print(table(sm2$orig.ident))
print(table(sm2$orig.ident, sm2$st_cluster))

sm2$region <- unname(REGION_MAP[as.character(sm2$st_cluster)])
print(table(sm2$region, useNA = "ifany"))

# guard: every ST cluster must map onto the five fixed regions
# (0 ~ GT, 1 ~ Xyl, 2 ~ Phl, 3 ~ Epi, 4 ~ TB_EP); NA = SM spot without an ST match
st_cl        <- as.character(sm2$st_cluster)
bad_cluster  <- setdiff(unique(na.omit(st_cl)), names(REGION_MAP))
if (length(bad_cluster))
  stop("ST cluster label(s) not in REGION_MAP: ", paste(bad_cluster, collapse = ", "))
if (anyNA(sm2$region))
  message(sum(is.na(sm2$region)), " SM spot(s) without an ST match (region = NA)")

# TIC normalisation: divide each spot by its total ion current and rescale by
# the median TIC (relative counts), which is robust against outlier spots
DefaultAssay(sm2) <- ASSAY_USE
tic <- Matrix::colSums(sm2[["META"]]$counts)
sm2 <- NormalizeData(sm2, normalization.method = "RC",
                     scale.factor = median(tic), assay = ASSAY_USE)

# ---------------------------------------------------------------------------
# 3. Metabolite annotation table (used to annotate the DE results)
# ---------------------------------------------------------------------------
sm_info2 <- read_excel(SM_INFO_XLSX, sheet = 1) %>%
  as.data.frame() %>%
  mutate(sm_id = gsub(" m/z.*", "-mz", `m/z`))

# TB_EP is missing in V8_internode_down, so drop that region from the DE;
# sm2 (all spots) is kept for spatial visualisation. Spots without an ST match
# (region = NA) can never be part of a region comparison and are dropped too.
sm3 <- subset(sm2, cells = rownames(sm2@meta.data)[!is.na(sm2$region) &
                                                     sm2$region != "TB_EP"])
DefaultAssay(sm3) <- ASSAY_USE

# ---------------------------------------------------------------------------
# 4. Differential test: unpaired t-test or Wilcoxon rank-sum test
#    (per region x comparison, with BH correction inside each region)
# ---------------------------------------------------------------------------
expr_data <- FetchData(sm3, vars = c(SAMPLE_COL, CLUSTER_COL, rownames(sm3)))
colnames(expr_data)[1:2] <- c("sample", "cluster")
genes_to_test <- setdiff(colnames(expr_data), c("sample", "cluster"))

run_de_test <- function(comp_name, g1, g2, method = c("t.test", "wilcox")) {
  method  <- match.arg(method)
  results <- list()

  for (cl in unique(expr_data$cluster)) {
    sub_d <- expr_data[expr_data$cluster == cl & expr_data$sample %in% c(g1, g2), ]
    if (nrow(sub_d) < 20) next      # too few spots in this region

    res_list <- lapply(genes_to_test, function(gene) {
      x <- sub_d[[gene]][sub_d$sample == g1]
      y <- sub_d[[gene]][sub_d$sample == g2]
      if (length(x) < 5 || length(y) < 5) return(NULL)

      mean1 <- mean(x, na.rm = TRUE)
      mean2 <- mean(y, na.rm = TRUE)
      pct1  <- mean(x > 0)
      pct2  <- mean(y > 0)
      if (pct1 < MIN_PCT && pct2 < MIN_PCT) return(NULL)

      test <- tryCatch(
        if (method == "t.test")
          t.test(x, y, alternative = "two.sided", var.equal = FALSE)
        else
          wilcox.test(x, y, alternative = "two.sided", exact = FALSE),
        error = function(e) NULL)
      if (is.null(test)) return(NULL)

      data.frame(gene       = gene,
                 cluster    = cl,
                 comparison = comp_name,
                 method     = method,
                 mean_g1    = mean1,
                 mean_g2    = mean2,
                 sd_g1      = sd(x, na.rm = TRUE),
                 sd_g2      = sd(y, na.rm = TRUE),
                 pct_g1     = pct1,
                 pct_g2     = pct2,
                 n_g1       = length(x),
                 n_g2       = length(y),
                 log2FC     = log2((mean1 + 1e-6) / (mean2 + 1e-6)),
                 p_value    = test$p.value,
                 stringsAsFactors = FALSE)
    })

    res_df <- bind_rows(res_list)
    if (nrow(res_df) > 0) {
      res_df$p_adj <- p.adjust(res_df$p_value, method = "BH")
      results[[as.character(cl)]] <- res_df[order(res_df$p_value), ]
    }
  }
  results
}

run_all_comparisons <- function(method) {
  message("Running ", method, " ...")
  setNames(lapply(names(COMPARISONS), function(comp)
    run_de_test(comp, COMPARISONS[[comp]][1], COMPARISONS[[comp]][2], method = method)),
    names(COMPARISONS))
}

ttest_results  <- run_all_comparisons("t.test")
wilcox_results <- run_all_comparisons("wilcox")

# ---------------------------------------------------------------------------
# 5. Merge, annotate and export the result tables
# ---------------------------------------------------------------------------
ttest_all  <- bind_rows(lapply(ttest_results,  bind_rows)) %>%
  left_join(sm_info2, by = c(gene = "sm_id"))
wilcox_all <- bind_rows(lapply(wilcox_results, bind_rows)) %>%
  left_join(sm_info2, by = c(gene = "sm_id"))

ttest_sig  <- subset(ttest_all,  p_adj < PADJ_CUTOFF & abs(log2FC) > LOG2FC_CUTOFF)
wilcox_sig <- subset(wilcox_all, p_adj < PADJ_CUTOFF & abs(log2FC) > LOG2FC_CUTOFF)

# one file per comparison x region; suffix ".all.de" marks the full table
write_tab <- function(df, dir, name) {
  f <- file.path(dir, name)
  write.table(df, file = f, row.names = FALSE, col.names = TRUE,
              sep = "\t", quote = FALSE)
  cat(sprintf("  %5d rows -> %s\n", nrow(df), f))
}

write_by_group <- function(df, out_dir, suffix = "") {
  groups <- split(df, list(df$comparison, df$cluster), drop = TRUE)
  for (nm in names(groups)) {
    d    <- groups[[nm]]
    comp <- d$comparison[1]
    clus <- gsub("[^A-Za-z0-9_.-]", "_", d$cluster[1])   # keep file names safe
    outdir <- file.path(out_dir, comp)
    mk_folder(outdir)
    write_tab(d, outdir, paste0(comp, "_", clus, suffix, ".txt"))
  }
}

# aggregated tables
write_tab(ttest_all,  OD_T_TEST, "01.ttest_all_genes.txt")
write_tab(ttest_sig,  OD_T_TEST, "02.ttest_significant_genes.txt")
write_tab(wilcox_all, OD_WILCOX, "01.wilcox_all_genes.txt")
write_tab(wilcox_sig, OD_WILCOX, "02.wilcox_significant_genes.txt")

# per comparison x region tables (full table and significant table)
write_by_group(ttest_all,  OD_T_TEST, ".all.de")
write_by_group(ttest_sig,  OD_T_TEST, "")
write_by_group(wilcox_all, OD_WILCOX, ".all.de")
write_by_group(wilcox_sig, OD_WILCOX, "")

# ---------------------------------------------------------------------------
# 6. Bar plots: mean +/- SD of the top significant metabolites per region
# ---------------------------------------------------------------------------
plot_bar_batch <- function(results_list, method_name, od, top_n = 12) {
  for (comp in names(results_list)) {
    for (cl in names(results_list[[comp]])) {
      res <- results_list[[comp]][[cl]]
      if (is.null(res) || nrow(res) == 0) next

      sig_genes <- res$gene[res$p_adj < PADJ_CUTOFF & abs(res$log2FC) > LOG2FC_CUTOFF]
      genes <- if (length(sig_genes)) sig_genes else res$gene
      genes <- head(genes, top_n)

      plot_df <- res %>%
        filter(gene %in% genes) %>%
        select(gene, mean_g1, mean_g2, sd_g1, sd_g2) %>%
        pivot_longer(cols = c(mean_g1, mean_g2), names_to = "group", values_to = "mean") %>%
        mutate(sd    = ifelse(group == "mean_g1", sd_g1, sd_g2),
               group = ifelse(group == "mean_g1",
                              COMPARISONS[[comp]][1], COMPARISONS[[comp]][2]),
               gene  = factor(gene, levels = genes))

      sig_label <- res %>%
        filter(gene %in% genes) %>%
        mutate(y_pos = pmax(mean_g1 + sd_g1, mean_g2 + sd_g2) * 1.18,
               label = case_when(p_adj < 0.001 ~ "***",
                                 p_adj < 0.01  ~ "**",
                                 p_adj < 0.05  ~ "*",
                                 TRUE ~ "ns"))

      p <- ggplot(plot_df, aes(x = gene, y = mean, fill = group)) +
        geom_col(position = position_dodge(0.8), width = 0.7) +
        geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                      position = position_dodge(0.8), width = 0.25) +
        geom_text(data = sig_label, aes(x = gene, y = y_pos, label = label),
                  inherit.aes = FALSE, size = 3.8) +
        scale_fill_manual(values = c("#E64B35", "#4DBBD5")) +
        theme_classic(base_size = 11) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
              legend.position = "top") +
        labs(title = paste0(comp, " | Region ", cl, " | ", method_name),
             subtitle = paste0("Unpaired ", method_name, " (mean \u00b1 SD)"),
             y = "Expression", x = NULL, fill = "Sample")

      save_fig(p, od, paste0(method_name, "_", comp, "_region", cl, ".bar"))
    }
  }
}

box_od <- file.path(OD_T_TEST, "03.Top.sm.bar_plots")
mk_folder(box_od)
plot_bar_batch(ttest_results, "ttest", box_od)

box_od <- file.path(OD_WILCOX, "03.Top.sm.bar_plots")
mk_folder(box_od)
plot_bar_batch(wilcox_results, "wilcox", box_od)

message("\nDone. Tables and figures are saved in ", OD)
