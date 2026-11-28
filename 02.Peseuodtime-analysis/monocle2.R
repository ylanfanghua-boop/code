#!/home/research/software/miniconda3/envs/scRNAseq/bin/Rscript
#function usage
start_time <- proc.time()
usage <- function(){
  cat("script_name: monocle2.R
version: 1.0
author: litt
date: 2025.6
function: monocle2 analysis\n")
  cat(getopt(parameter_matrix, usage=TRUE))
  q(status=1)
}
library(getopt)
parameter_matrix <- matrix(c(
  'seurat', 's', 1, "character",'seurat rds object',
  'assay', 'a', 2, "character",'assay,default RNA',
  'column', 'l', 2, "character",'grouping column for the analysis (celltype / sample / ...), default celltype; used by DEG(~column), density/violin, trajectory color and root_cell matching',
  'cluster_col', 'c', 2, "character",'metadata column holding cluster ids, default clusters',
  'sample_col', 'p', 2, "character",'metadata column holding samples, default orig.ident',
  'label_col', 't', 2, "character",'metadata column holding cell labels / celltype, default labels',
  'n_ordering_genes', 'n', 2, "integer",'number of ordering genes selected, default 1000',
  'root_cell', 'R', 2, "character",'root cell for pseudotime origin: celltype_annotation name or cell barcode (optional)',
  'ordering_method', 'r', 2, "character",'Ordering genes selection method(HVG,dispersion,DEG), support multiple methods separated by comma',
  'extra_genes', 'm', 2, "character",'extra genes txt file (one gene per line, no header); force-added to ordering genes',
  'gene_set', 'G', 2, "character",'gene set txt file (one gene per line, no header, # = comment); ONLY for plotting: draw the key-gene dynamic expression figure (State | column | Pseudotime, one figure per gene) for EVERY gene in the file, into a separate folder <od>/gene_set_dynamics/ with the file named by the gene. It does NOT take part in ordering genes / trajectory (use -m/--extra_genes for that)',
  'go', 'g', 1, "character",'GO info, eg:GO.info',
  'kegg', 'k', 1, "character",'KEGG info, eg:KEGG.info',
  'suffix', 'f', 1, "character",'output file suffix',
  'filter_genes', 'F', 2, "character",'genes to remove: txt file (one per line) or regex, default ^RPS|^RPL|^MT-|^mt-',
  'remove_celltype', 'D', 2, "character",'celltypes to remove before pseudotime analysis (comma separated, eg: a4,a5)',
  'spatial', 'S', 2, "character",'draw spatial (stRNA) personalized plots for pseudotime: TRUE/FALSE, default TRUE (auto-skip if object has no spatial coordinates)',
  'only_spatial', 'O', 2, "character",'ONLY run step 7 (the spatial personalized plots 60-65) and skip everything expensive before it. TRUE = reuse the existing ordering_by_*/*cds_after_ordering*.rds cache (pseudotime/State already computed there) and skip: cds build + estimateDispersions, ordering gene selection (SCTransform / DEG / dispersion), DDRTree + orderCells, pipeline_after_orderCells (trajectory/density/violin/pie/branch+BEAM+enrichment). Use it to re-tune spatial figure options (pt.size / -M / -X / -Y / -A) in seconds instead of re-running the whole analysis. It also skips the -D cache invalidation, so previous results are not deleted. FALSE (default) = full pipeline',
  'strna_basic', 'y', 2, "character",'path to stRNA_basic dir (contains utils/00.common.R + Plant_cell_Theme.R); default auto-detect',
  'sample_order', 'A', 2, "character",'sample (spatial slice) order for EVERYTHING that involves sample levels: spatial slice panels / per-slice figures (60-62), flow / bin / autocorr figures (63-65), State pie facets, density / violin x axis, Trajectory_by_Sample legend; comma separated (eg: s1,s2); empty = object @images order',
  'sp_engine', 'M', 2, "character",'engine for the 60/61/62 spatial panels: manual (default: x = coord col 1, y = coord col 2 with y reversed -> matches the 63 flow / 64 bin maps and the h5ad pixel coordinates) or seurat (Seurat::SpatialPlot; it draws coord col 2 on the x axis, so h5ad/SlideSeq objects come out transposed). Seurat engine = manual + -X TRUE (verified: same transpose, same y flip)',
  'sp_swap_xy', 'X', 2, "character",'swap x/y on ALL pseudotime spatial figures 60-64: TRUE/FALSE, default FALSE (no transpose)',
  'sp_flip', 'Y', 2, "character",'mirror for ALL pseudotime spatial figures 60-64: auto (default: y -> row index grows downward, correct for h5ad pixel coords) / none / x / y / xy',
  'sp_pt_size', 'Z', 2, "character",'spot diameter for the 60/61/62 spatial panels, same convention as stRNA_basic::fig_marker_spatial_dim(): diameter = 40 x sp_pt_size data pixels (default 2.5 -> 100 px). The manual engine (default) draws 0.69 x that value so both engines look the same (set k_engine=1 in the code to get the strict geometric size). e.g. 2.5 = as in the reference call; increase for denser/overlapping spots. Only affects 60/61/62',
  'cluster_color', 'C', 2, "character",'fixed colors shared by cluster & labels columns, eg "0=#9467BD,1=#FEFE36,..." (comma separated; level name optional). Matched against the column factor levels: extra values/level names are DROPPED, levels without a supplied color keep the default palette',
  'state_color', 'T', 2, "character",'colors for the State column, eg "1=#872A37,2=#8DACFC" (default: discrete colorblind-friendly pool; unmatched level names dropped, missing levels keep the default)',
  'sample_color', 'P', 2, "character",'colors for the sample column (orig.ident), eg "V6_node=#005A18" (default: discrete colorblind-friendly pool; unmatched level names dropped, missing levels keep the default)',
  'label_color', 'L', 2, "character",'colors for the labels column (default: same palette as --cluster_color; unmatched level names dropped, missing levels keep the default)',
  'enrich_script', 'E', 2, "character",'absolute path of enrich_analysis.R used by branch enrichment; default auto (ENRICH_SCRIPT_PATH / script dir)',
  'workers', 'j', 2, "integer",'number of cores for all parallel work, default 20; <=1 = sequential. Drives BOTH the future backend used by SCTransform (sctransform::vst per-gene fitting) and monocle cores (BEAM / differentialGeneTest / branch-heatmap smoothing, which spawn PSOCK workers that each copy the expression matrix)',
  'od', 'o', 2, "character",'output path,default current directory',
  'help', 'h', 0, "logical",'usage'
), byrow = T, ncol = 5)
opt = getopt(parameter_matrix)
if(is.null(opt$seurat) || is.null(opt$go) || is.null(opt$kegg)){
    usage()
    cat(getopt(parameter_matrix, usage = T))
    q(status = 1)
}
suffix <- opt$suffix
#包
suppressMessages({
    library(Seurat)
    library(dplyr)
    library(magrittr)
    library(future)
    library(ggplot2)
    library(monocle) #monocle_2.30.0
    library(scales)
    library(viridis)
    library(ggforce)
    library(reshape2)
    library(patchwork)
})
options(future.globals.maxSize= 61474836480)

new_plot_cell_trajectory <- function(cds, x = 1, y = 2, color_by = "State",
                                     show_tree = TRUE, show_backbone = TRUE,
                                     backbone_color = "black",
                                     markers = NULL, use_color_gradient = FALSE,
                                     markers_linear = FALSE,
                                     show_cell_names = FALSE, show_state_number = FALSE,
                                     cell_size = 1.5,
                                     cell_link_size = 0.75, cell_name_size = 2, state_number_size = 2.9,
                                     show_branch_points = TRUE, theta = 0, ...) {
  requireNamespace("igraph")
   requireNamespace("Biobase")
  requireNamespace("monocle")
  gene_short_name <- NA
  sample_name <- NA
  sample_state <- pData(cds)$State
  data_dim_1 <- NA
  data_dim_2 <- NA
  lib_info_with_pseudo <- pData(cds)
  if (is.null(cds@dim_reduce_type)) {
    stop("Error: dimensionality not yet reduced.")
  }
  if (cds@dim_reduce_type == "ICA") {
    reduced_dim_coords <- reducedDimS(cds)
  } else if (cds@dim_reduce_type %in% c("simplePPT", "DDRTree")) {
    reduced_dim_coords <- reducedDimK(cds)
  } else {
    stop("Error: unrecognized dimensionality reduction method.")
  }
  # ===== 关键修复：select_() -> select() + all_of() =====
  ica_space_df <- Matrix::t(reduced_dim_coords) %>%
    as.data.frame() %>%
    dplyr::select(all_of(c(prin_graph_dim_1 = x, prin_graph_dim_2 = y))) %>%
    dplyr::mutate(sample_name = rownames(.), sample_state = rownames(.))
  dp_mst <- minSpanningTree(cds)
  if (is.null(dp_mst)) {
    stop("You must first call orderCells() before using this function")
  }
  edge_df <- dp_mst %>%
    igraph::as_data_frame() %>%
    dplyr::select(source = "from", target = "to") %>%
    dplyr::left_join(
      ica_space_df %>% dplyr::select(
        source = "sample_name",
        source_prin_graph_dim_1 = "prin_graph_dim_1",
        source_prin_graph_dim_2 = "prin_graph_dim_2"), by = "source") %>%
    dplyr::left_join(
      ica_space_df %>% dplyr::select(
        target = "sample_name",
        target_prin_graph_dim_1 = "prin_graph_dim_1",
        target_prin_graph_dim_2 = "prin_graph_dim_2"), by = "target")
  data_df <- t(monocle::reducedDimS(cds)) %>%
    as.data.frame() %>%
    dplyr::select(all_of(c(data_dim_1 = x, data_dim_2 = y))) %>%
    tibble::rownames_to_column("sample_name") %>%
    dplyr::mutate(sample_state) %>%
    dplyr::left_join(
      lib_info_with_pseudo %>%
        tibble::rownames_to_column("sample_name"), by = "sample_name")
  # ... 此处粘贴原 plot_cell_trajectory 剩余的 ggplot 绘图代码 ...
  return_rotation_mat <- function(theta) {
    theta <- theta / 180 * pi
    matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), nrow = 2)
  }
  rot_mat <- return_rotation_mat(theta)
  
  cn1 <- c("data_dim_1", "data_dim_2")
  cn2 <- c("source_prin_graph_dim_1", "source_prin_graph_dim_2")
  cn3 <- c("target_prin_graph_dim_1", "target_prin_graph_dim_2")
  data_df[, cn1] <- as.matrix(data_df[, cn1]) %*% t(rot_mat)
  edge_df[, cn2] <- as.matrix(edge_df[, cn2]) %*% t(rot_mat)
  edge_df[, cn3] <- as.matrix(edge_df[, cn3]) %*% t(rot_mat)
  
  markers_exprs <- NULL
  if (is.null(markers) == FALSE) {
    markers_fData <- subset(fData(cds), gene_short_name %in% markers)
    if (nrow(markers_fData) >= 1) {
      markers_exprs <- reshape2::melt(as.matrix(exprs(cds[row.names(markers_fData),])))
      colnames(markers_exprs)[1:2] <- c('feature_id','cell_id')
      markers_exprs <- merge(markers_exprs, markers_fData, by.x = "feature_id", by.y="row.names")
      #print (head( markers_exprs[is.na(markers_exprs$gene_short_name) == FALSE,]))
      markers_exprs$feature_label <- as.character(markers_exprs$gene_short_name)
      markers_exprs$feature_label[is.na(markers_exprs$feature_label)] <- markers_exprs$Var1
    }
  }
  if (is.null(markers_exprs) == FALSE && nrow(markers_exprs) > 0){
    data_df <- merge(data_df, markers_exprs, by.x="sample_name", by.y="cell_id")
    if(use_color_gradient) {
      if(markers_linear){
        g <- ggplot(data=data_df, aes(x=data_dim_1, y=data_dim_2)) + geom_point(aes(color= value), size=I(cell_size), na.rm = TRUE) + 
          scale_color_viridis(name = paste0("value"), ...) + facet_wrap(~feature_label)
        } else {
          g <- ggplot(data=data_df, aes(x=data_dim_1, y=data_dim_2)) + geom_point(aes(color=log10(value + 0.1)), size=I(cell_size), na.rm = TRUE) + 
              scale_color_viridis(name = paste0("log10(value + 0.1)"), ...) + facet_wrap(~feature_label)
        }
    } else {
      if(markers_linear){
        g <- ggplot(data=data_df, aes(x=data_dim_1, y=data_dim_2, size= (value * 0.1))) + facet_wrap(~feature_label)
      } else {
        g <- ggplot(data=data_df, aes(x=data_dim_1, y=data_dim_2, size=log10(value + 0.1))) + facet_wrap(~feature_label)
      }
    }
  } else {
    g <- ggplot(data=data_df, aes(x=data_dim_1, y=data_dim_2)) 
  }
  if (show_tree){
    g <- g + geom_segment(aes_string(x="source_prin_graph_dim_1", y="source_prin_graph_dim_2", xend="target_prin_graph_dim_1", yend="target_prin_graph_dim_2"), size=cell_link_size, linetype="solid", na.rm=TRUE, data=edge_df)
  }
  # FIXME: setting size here overrides the marker expression funtionality. 
  # Don't do it!
  if (is.null(markers_exprs) == FALSE && nrow(markers_exprs) > 0){
    if(use_color_gradient) {
      # g <- g + geom_point(aes_string(color = color_by), na.rm = TRUE)
    } else {
      g <- g + geom_point(aes_string(color = color_by), na.rm = TRUE)
    }
  }else {
    if(use_color_gradient) {
      # g <- g + geom_point(aes_string(color = color_by), na.rm = TRUE)
    } else {
      g <- g + geom_point(aes_string(color = color_by), size=I(cell_size), na.rm = TRUE)
    }
  }
  if (show_branch_points && cds@dim_reduce_type == 'DDRTree'){
    mst_branch_nodes <- cds@auxOrderingData[[cds@dim_reduce_type]]$branch_points
    branch_point_df <- ica_space_df %>%
      slice(match(mst_branch_nodes, sample_name)) %>%
      mutate(branch_point_idx = seq_len(n()))
    g <- g +
      geom_point(aes_string(x="prin_graph_dim_1", y="prin_graph_dim_2"),
                 size=5, na.rm=TRUE, branch_point_df) +
      geom_text(aes_string(x="prin_graph_dim_1", y="prin_graph_dim_2", label="branch_point_idx"),
                size=4, color="white", na.rm=TRUE, branch_point_df)
  }
  if (show_cell_names){
    g <- g + geom_text(aes(label=sample_name), size=cell_name_size)
  }
  if (show_state_number){
    g <- g + geom_text(aes(label = sample_state), size = state_number_size)
  }
  g <- g + 
    #scale_color_brewer(palette="Set1") +
    monocle:::monocle_theme_opts() + 
    xlab(paste("Component", x)) + 
    ylab(paste("Component", y)) +
    theme(legend.position="top", legend.key.height=grid::unit(0.35, "in")) +
    #guides(color = guide_legend(label.position = "top")) +
    theme(legend.key = element_blank()) +
    theme(panel.background = element_rect(fill='white'))
  g
}




# ---- 并行度统一入口：-j/--workers 同时驱动两个完全不同的并行后端 ----
#   ① future 后端：sctransform::vst 的逐基因参数拟合（SCTransform 最慢的一段）；
#   ② monocle 的 cores：mcesApply() → parallel::makeCluster(cores) 起 PSOCK 子进程，
#      用于 BEAM / differentialGeneTest / plot_genes_branched_heatmap 的曲线平滑。
# 两者**不会同时运行**（SCTransform 在选 ordering genes 阶段就结束，BEAM/DEG 在其后），
# 且彼此独立（future vs snow/BiocGenerics），所以用同一个数字不会互相加乘、不会报错。
# 唯一要留意的不是冲突而是内存：mcesApply 的 PSOCK worker 是独立 R 进程且会把
# exprs/pData/fData 复制过去（convert_to_dense=TRUE 还会把稀疏矩阵转稠密），
# cores=N 时内存约需 N × 单份矩阵 → 不要超过物理核数、也不要超过可用内存。
# ⚠ 不要把 cores 取自 future::nbrOfWorkers()：Windows 上 supportsMulticore() 为 FALSE
#   会让它变成 1（vst 的并行确实关掉了），但 monocle 的 PSOCK 并行在 Windows 上照样可用。
resolve_workers <- function(workers = 20L) {
  n <- suppressWarnings(as.integer(workers))
  if (length(n) != 1L || is.na(n) || n < 1L) n <- 20L   # 未传/非法 → 默认 20
  n
}

# ---- 并行后端：sctransform::vst 内部是靠 future_lapply 做逐基因拟合的 ----
# vst() → get_model_pars() 里：
#   n_workers <- 1; if (parallelly::supportsMulticore()) n_workers <- future::nbrOfWorkers()
#   然后按 n_workers 把 bin 内基因切块交给 future_lapply()。
# 所以【只 library(future) 而不 plan()】= 默认 sequential、nbrOfWorkers() == 1
# → 逐基因 GLM/NB 拟合完全串行（这正是 SCTransform 最慢的一段）。
# 注意：只有 step1（参数估计）吃这个并行；step2 求残差是普通 for 循环，设 plan 无效。
# 用 multicore（fork，不复制 globals，比 multisession 省内存更快）；
# Windows 上 parallelly::supportsMulticore() 为 FALSE，自动回退 sequential。
# 必须在 SCTransform 之前设置；-j/--workers 默认 20（<=1 或平台不支持则串行）。
set_future_plan <- function(workers = 20L) {
  n <- suppressWarnings(as.integer(workers))
  if (length(n) != 1L || is.na(n)) n <- 20L          # 未传/非法 → 默认 20
  sup <- requireNamespace("parallelly", quietly = TRUE) &&
         isTRUE(parallelly::supportsMulticore())
  par <- sup && n > 1L
  # ⚠ 无论走哪条分支都真的调一次 plan()：否则 n<=1 时 plan 根本不被改写，
  #    外层/其它脚本先前设过的并行计划会继续生效（-j 1 关不掉并行）。
  if (par) {
    par <- tryCatch({ future::plan("multicore", workers = n); TRUE },
                    error = function(e) FALSE)
  }
  if (!par) future::plan("sequential")
  cat(sprintf("[future] plan=%s, nbrOfWorkers()=%d（vst 逐基因拟合并行；step2 求残差仍串行）\n",
              if (par) "multicore" else "sequential", future::nbrOfWorkers()))
  if (!sup) {
    cat("[future] 提示：parallelly::supportsMulticore() 为 FALSE（如 Windows），vst 内部 n_workers 恒为 1\n")
  } else if (!par && n <= 1L) {
    cat("[future] 提示：-j <= 1，按顺序执行（不做并行拟合）\n")
  } else if (!par) {
    cat("[future] 提示：multicore 计划启动失败，已回退顺序执行\n")
  }
  invisible(future::nbrOfWorkers())
}
n_workers <- resolve_workers(opt$workers)   # 本脚本所有并行的统一核数（future + monocle cores）
set_future_plan(n_workers)

mc_cores <- n_workers   # monocle 侧核数（下面预检失败会降到 1）
if (n_workers > 1L) {
  .dc <- tryCatch(parallel::detectCores(logical = FALSE), error = function(e) NA_integer_)
  if (!is.na(.dc) && n_workers > .dc)
    cat(sprintf(paste0("[并行] 提示：-j %d 超过物理核数 %d。monocle 的 cores 会为 BEAM/DEG/热图起 %d 个\n",
                       "        PSOCK 子进程，每个都复制一份表达矩阵（可能很吃内存），建议 <= 物理核数\n"),
                n_workers, .dc, n_workers))
  rm(.dc)
}

set.seed(123)



# ---- 加载通用工具：同目录 utils.R 函数脚本 + 跨模块 pipeline_common.R ----
.pipeline_get_dir <- function() {
    args0 <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", args0[grepl("^--file=", args0)])
    if (length(f) > 0) dirname(normalizePath(f)) else getwd()
}
.pipeline_script_dir <- tryCatch(.pipeline_get_dir(), error = function(e) getwd())
SCRIPT_DIR <- .pipeline_script_dir    # 保留供函数内使用（外部富集脚本同目录）
source(file.path(.pipeline_script_dir, "utils.R"))
source(file.path(.pipeline_script_dir, "../../../pipeline_common.R"))
rm(.pipeline_get_dir, .pipeline_script_dir)

# ---- 自检：根目录 pipeline_common.R 是否已更新到含 2026-09-29 PDF 字体修正的版本 ----
# 旧版在 family="Arial" 下让 PDF 设备报 `invalid font type`（PNG 正常，矢量图默默缺失）。
# utils.R 里已做幂等兜底（把 ArialMT/Helvetica 注册成 "Arial"，见 ensure_pdf_arial_local），
# 但根目录那个文件很容易漏同步 —— 这里明确告警一下（不影响主流程）。
if (!exists("ensure_pdf_arial", mode = "function")) {
    warning(paste0("[monocle2.R] 部署的 pipeline_common.R 是旧版（没有 ensure_pdf_arial）：",
                   "PDF 出图可能在 family=\"Arial\" 时报 `invalid font type`（PNG 正常）。",
                   "本次已用 utils.R 的兜底注册把 \"Arial\" 写进 pdfFonts()，但请尽快更新该文件。"),
            call. = FALSE)
}

# ---- 空间转录组个性化绘图函数库（复用 stRNA_basic/utils；无空间坐标时自动跳过）----
# 注：必须在这里 source（options(error) 稍后在本脚本重新设置；spatial_utils.R 内部
#     载入 stRNA_basic 函数库时会临时备份/还原 error handler，不会覆盖 fail-fast）
source(file.path(SCRIPT_DIR, "spatial_utils.R"))

# ---- enrich_analysis.R 路径 ----
# 优先用 -E/--enrich_script 指定（部署位置变化时无需改脚本）；否则用内置部署路径，
# 不存在再回退到本脚本同目录（SCRIPT_DIR）。
ENRICH_SCRIPT_PATH <- if (!is.null(opt$enrich_script) && nzchar(opt$enrich_script))
  opt$enrich_script else
  "/DATA3/usr/litt/pipeline/customed/scRNA_DZH/Pseudotime/v1.0/R/enrich_analysis.R"
# pipeline_common.R 会把 error handler 改成"只打印 traceback、不退出"，
# 导致某一步失败后脚本仍静默继续（如 estimateDispersions 失败 → 后续
# dispersionTable 报 "no dispersion model found"）。本脚本需要 fail-fast：
# 任何错误立即退出，并打印真实错误消息（geterrmessage），便于定位。
options(error = function() {
  cat("\n[monocle2.R ERROR] ", geterrmessage(), "\n", sep = "")
  # 同时写进文件日志（stdout 可能被块缓冲，这里保证能落盘）
  if (exists("run_log", mode = "function")) {
    tryCatch(run_log("[ERROR] ", geterrmessage()), error = function(e) NULL)
  }
  traceback(2)
  quit(save = "no", status = 1)
})

#函数

# ---- 输出文件命名：{NN}_{suffix}.{base}.{ext}；NN 按输出顺序编号 ----
out_seq <- 0L
reset_out_seq <- function() out_seq <<- 0L
ofile <- function(base, ext = "") {
  out_seq <<- out_seq + 1L
  if (!is.null(suffix) && nzchar(suffix)) paste0(sprintf("%02d_%s.%s", out_seq, suffix, base), ext)
  else                                   paste0(sprintf("%02d_%s", out_seq, base), ext)
}

# ---- 轨迹图后处理：紧凑图例 + 修复主图文字层重叠（分支点编号等） ----
# new_plot_cell_trajectory 主图文字层只有分支点编号（show_branch_points）/State 编号；
# 直接把文字层替换为 ggrepel（无 ggrepel 时缩小字号+check_overlap 丢弃重叠项），
# 图例压缩 key/文字，条目多时排多列。
polish_trajectory <- function(p, color_by = NULL, n_items = NULL, label_size = 2.4) {
  # 1) 图例紧凑化
  p <- p + theme(
    legend.position = "right",
    legend.key.size = unit(0.30, "cm"),
    legend.text = element_text(size = 8.5),
    legend.title = element_text(size = 9, face = "bold"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 3),
    legend.spacing.y = unit(0.4, "mm"),
    legend.background = element_rect(fill = "white", color = NA)
  )
  if (!is.null(color_by) && !is.null(n_items) && n_items >= 8) {
    p <- p + guides(color = guide_legend(
      ncol = 2, byrow = TRUE,
      override.aes = list(size = 1.6, alpha = 1)
    ))
  }
  # 2) 主图文字层防重叠：ggrepel 优先，否则缩小+check_overlap
  txt_idx <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1)))
  if (length(txt_idx) > 0) {
    txt_layers <- p$layers[txt_idx]
    p$layers[txt_idx] <- NULL
    for (l in txt_layers) {
      dat <- tryCatch(as.data.frame(l$data), error = function(e) NULL)
      if (is.null(dat) || nrow(dat) == 0 || is.null(l$mapping)) next
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(
          data = dat, mapping = l$mapping,
          size = label_size, color = "black",
          max.overlaps = Inf,
          box.padding = 0.3, point.padding = 0.15,
          segment.size = 0.25, segment.color = "grey40",
          min.segment.length = 0,
          family = pipeline_font_family
        )
      } else {
        p <- p + geom_text(
          data = dat, mapping = l$mapping,
          size = label_size, color = "black",
          check_overlap = TRUE
        )
      }
    }
  }
  p
}

# ---- 长标签换行：facet strip / 轴标签通用 ----
# 为什么需要：facet_wrap 的 strip 只有一行、不会自动折行，名字比面板宽时会被画布边缘
# 裁掉（表现为“标题显示不全”）；而 NC 双栏总宽上限 183mm，不能一味加宽。
# 策略：优先在分隔符（_ . - / 空格）处断行，找不到合适分隔符再按字符数硬切。
.wrap_axis_label <- function(x, width = 14L) {
  width <- max(4L, as.integer(width))
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s) || nchar(s) <= width) return(s)
    out <- character(0)
    rest <- s
    while (nchar(rest) > width) {
      cand <- gregexpr("[_./ -]", rest)[[1]]
      cand <- cand[cand > 1 & cand <= width]
      cut <- if (length(cand) > 0) max(cand) else width
      out <- c(out, substr(rest, 1, cut))
      rest <- substring(rest, cut + 1)
    }
    paste(c(out, rest), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

# ============================================================================
# 基因列表 txt 读取（一行一个基因，无 header；空行与 # 注释行忽略）
# ----------------------------------------------------------------------------
# -m/--extra_genes（强制加入排序基因）与 -G/--gene_set（只出图）共用。
read_gene_list <- function(file) {
  genes <- trimws(readLines(file, warn = FALSE))
  unique(genes[nzchar(genes) & !grepl("^#", genes)])
}

# ============================================================================
# 关键基因动态表达图（单基因 × 3 面板：State | <column> | Pseudotime）
# ----------------------------------------------------------------------------
# 分支热图 top 基因（第 7 步分支分析内）与 -G/--gene_set 基因集（第 8 步）共用同一套
# 画法，保证两类图完全一致：
#   * p1/p2 的 color 与 x 轴分组相同 → 图例冗余，去掉；p3 的连续色条影响排版，也去掉；
#   * 3 个子图 x 轴 label 均旋转 45° 防重叠（子图2 类别多时重叠）；
#   * 字号调小、图幅加宽，让文字不占过多空间。
# 返回 patchwork 组合图，输出目录与文件名由调用方决定。
gene_dynamics_plot <- function(cds, g, column, cds_colors = NULL,
                               title = g, base_size = 10) {
  sci_theme_big <- theme_pipeline(base_size = base_size)
  .rot_x <- theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8.5))
  # 各列统一配色（legend 已关，这里只保证点的颜色与其它图一致）
  .lv_st <- sort(unique(as.character(pData(cds)$State)))
  .sc_state <- .pal_scale(if (is.null(cds_colors)) NULL else .cds_pal("State", .lv_st), .lv_st)
  .sc_ct    <- .pal_scale(if (is.null(cds_colors)) NULL else cds_colors$column,
                          .cds_levels(pData(cds)[[column]]))
  p1 <- plot_genes_jitter(cds[g, ], grouping = "State", color_by = "State",
                          cell_size = 0.5, ncol = 1, min_expr = 0.1) +
    .sc_state + sci_theme_big + ggtitle("State") +
    .rot_x + theme(legend.position = "none")
  p2 <- plot_genes_jitter(cds[g, ], grouping = column, color_by = column,
                          cell_size = 0.5, ncol = 1, min_expr = 0.1) +
    .sc_ct + sci_theme_big + ggtitle(column) +
    .rot_x + theme(legend.position = "none")
  p3 <- plot_genes_in_pseudotime(cds[g, ], color_by = "Pseudotime",
                                 cell_size = 0.5, ncol = 1, min_expr = 0.1) +
    viridis::scale_color_viridis(option = "C") +
    sci_theme_big + ggtitle("Pseudotime") +
    .rot_x + theme(legend.position = "none")
  (p1 + p2 + p3) +
    plot_layout(ncol = 3) +
    plot_annotation(title = title,
                    theme = theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5)))
}

Monocle2_Branch_Analysis <- function(cds, 
                                     order_gene,
                                     column = "celltype",
                                     od, 
                                     beam_qval = 1e-4, 
                                     beam_gene_n = 400, 
                                     heatmap_k = 3, 
                                     cores = 20,
                                     go_file = NULL,      # GO 注释文件路径
                                     kegg_file = NULL,    # KEGG 注释文件路径
                                     cds_colors = NULL) { # 各列统一配色（cds_colors$State / $labels）
  print_with_time("Starting Monocle2 Branch Analysis...")
  mk_folder(od)
  # ====================== 分支点提取 ======================
  branch_points <- NULL
  if ("DDRTree" %in% names(cds@auxOrderingData)) {
    aux <- cds@auxOrderingData[["DDRTree"]]
    branch_points <- aux$branch_points
  }
  if (is.null(branch_points) || length(branch_points) == 0) {
    branch_nodes <- tryCatch(monocle:::branch_nodes(cds), error = function(e) NULL)
    if (!is.null(branch_nodes)) branch_points <- branch_nodes
  }
  if (is.null(branch_points) || length(branch_points) == 0) {
    print_with_time("No branch points detected. Skipping branch analysis.")
    return(NULL)
  }
  print_with_time(paste("Detected", length(branch_points), "branch points:", 
                       paste(branch_points, collapse = ", ")))
  # ====================== SCI 主题 (pipeline_common 的 NC 风格) ======================
  sci_theme <- theme_pipeline(base_size = 11)
  # ====================== 分支点循环 ======================
  for (i in seq_along(branch_points)) {
    bp_name <- branch_points[i]
    bp_index <- i                        # ← 必须使用数字索引
    branch_dir <- file.path(od, paste0("branch_point_", i, "_", bp_name))
    mk_folder(branch_dir)
    reset_out_seq()   # 每个 branch_point 目录内独立编号
    print_with_time(paste("Processing branch point:", bp_name, "(index =", bp_index, ")"))
    # ==================== BEAM 分析（最耗时；BEAM_cache.rds 存在则跳过） ====================
    beam_cache <- file.path(branch_dir, "BEAM_cache.rds")
    if (file.exists(beam_cache)) {
      print_with_time(paste("Loaded BEAM cache:", beam_cache))
      BEAM_res <- readRDS(beam_cache)
    } else {
      BEAM_res <- tryCatch(
        run_with_cores("BEAM", function(k) with_single_thread_env(BEAM(cds[order_gene, ],
                                                branch_point = bp_index,
                                                progenitor_method = "duplicate",
                                                cores = k)),
                       cores = cores,
                       log_fun = if (exists("run_log", mode = "function")) run_log else NULL),
        error = function(e) {
          print_with_time(paste("BEAM failed at", bp_name, ":", e$message))
          NULL
        }
      )
      if (!is.null(BEAM_res)) saveRDS(BEAM_res, beam_cache)
    }
    if (is.null(BEAM_res)) next
    saveRDS(BEAM_res, file.path(branch_dir, ofile("BEAM_res", ".rds")))
    write.table(BEAM_res, file.path(branch_dir, ofile("BEAM_res", ".txt")), 
                sep = "\t", quote = FALSE, row.names = TRUE)
    # 提取显著基因
    sig_genes <- BEAM_res %>% 
      filter(qval <= beam_qval) %>% 
      slice_min(qval, n = beam_gene_n) %>% 
      rownames()
    if (length(sig_genes) < 15) {
      print_with_time(paste("Too few significant genes at branch", bp_name))
      next
    }
    write.table(sig_genes, file.path(branch_dir, ofile("BEAM_genes", ".txt")),row.names = FALSE, col.names = FALSE, quote = FALSE)
    # ==================== 分支热图（最耗时；branched_heatmap_cache_v2.rds 存在则直接读取，避免重算） ====================
    # 只计算一次（return_heatmap=TRUE），同时用于出图(png+pdf, NC 规格) 与 聚类信息；
    # 出图直接绘制缓存结果的 ph_res$gtable（不再重算），失败时兜底重新绘图。
    # show_rownames=FALSE：不画基因名（基因名太多必重叠），按用户要求去除标签。
    hm_cache <- file.path(branch_dir, "branched_heatmap_cache_v2.rds")
    if (file.exists(hm_cache)) {
      print_with_time(paste("Loaded branched heatmap cache:", hm_cache))
      hm <- readRDS(hm_cache)
    } else {
      hm <- tryCatch(
        run_with_cores("plot_genes_branched_heatmap", function(k)
          with_single_thread_env(plot_genes_branched_heatmap(
            cds[sig_genes, ],
            branch_point = bp_index,
            num_clusters = heatmap_k,
            cores = k,
            use_gene_short_name = TRUE,
            show_rownames = FALSE,
            return_heatmap = TRUE
          )),
          cores = cores,
          log_fun = if (exists("run_log", mode = "function")) run_log else NULL),
        error = function(e) {
          print_with_time(paste("branched heatmap failed:", e$message))
          NULL
        })
      if (!is.null(hm)) saveRDS(hm, hm_cache)
    }
    if (!is.null(hm)) {
      # 出图：优先直接绘制缓存的 gtable（快，无基因名）；无 gtable 时退回重新绘图
      hm_gtable <- tryCatch(
        if (!is.null(hm$ph_res)) hm$ph_res$gtable else hm$ph$gtable,
        error = function(e) NULL)
      if (!is.null(hm_gtable)) {
        save_plot_dev(
          branch_dir,
          ofile(paste0("branch_point_", i, "Branchs_Heatmap")),
          local({g <- hm_gtable;
                 function() { grid::grid.newpage(); grid::grid.draw(g) }}),
          width = NC_WIDTH_1_5, height = 180, units = "mm", dpi = 600
        )
      } else {
        save_plot_dev(
          branch_dir,
          ofile(paste0("branch_point_", i, "Branchs_Heatmap")),
          local({cds_f <- cds; sg <- sig_genes; bi <- bp_index; hk <- heatmap_k;
                 function() plot_genes_branched_heatmap(
                   cds_f[sg, ],
                   branch_point = bi,
                   num_clusters = hk,
                   cores = cores,
                   use_gene_short_name = TRUE,
                   return_heatmap = FALSE,
                   show_rownames = FALSE
                 )}),
          width = NC_WIDTH_1_5, height = 180, units = "mm", dpi = 600
        )
      }
      # 保存聚类信息（plot_genes_branched_heatmap 的返回结构随 monocle 版本变化：
      # ph$tree_row 或 ph_res$tree_row，两者取到哪个算哪个）
      tree_row <- tryCatch(hm$ph$tree_row, error = function(e) NULL)
      if (is.null(tree_row)) tree_row <- tryCatch(hm$ph_res$tree_row, error = function(e) NULL)
      if (is.null(tree_row)) {
        print_with_time("分支热图缺 tree_row（无法 cutree），跳过基因聚类表与富集分析")
      } else {
      clusters <- cutree(tree_row, k = heatmap_k)
      cluster_df <- data.frame(gene = names(clusters), cluster = clusters)
      write.table(cluster_df, file.path(branch_dir, ofile("heatmap_cluster_gene", ".txt")),
                  sep = "\t", row.names = FALSE, quote = FALSE)
      # ====================== 富集分析部分（新增） ======================
      enrich_out <- file.path(branch_dir, "enrichment")
      mk_folder(enrich_out)
      reset_out_seq()   # enrichment 子目录内独立编号
      GO_out <- file.path(enrich_out, "GO_KEGG_enrichment")
      mk_folder(GO_out)
      for (k in seq_len(heatmap_k)) {
        genes_in_cluster <- cluster_df %>% filter(cluster == k) %>% pull(gene)
        if (length(genes_in_cluster) == 0) next
        
        write.table(genes_in_cluster, 
                    file.path(enrich_out, ofile(paste0("c", k, "_heatmap_cluster_gene_for_enrichment"), ".txt")),
                    sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
      }
      # 执行外部富集分析脚本（enrich_analysis.R 固定绝对路径 + 当前相同 Rscript）
      if (!is.null(go_file) && !is.null(kegg_file)) {
        enrich_script <- if (file.exists(ENRICH_SCRIPT_PATH)) ENRICH_SCRIPT_PATH else {
          warning(paste0("[monocle2.R] 固定路径不存在，回退 SCRIPT_DIR: ", ENRICH_SCRIPT_PATH))
          file.path(SCRIPT_DIR, "enrich_analysis.R")
        }
        rscript_bin  <- file.path(R.home("bin"), "Rscript")
        if (!file.exists(rscript_bin)) rscript_bin <- "Rscript"   # 兜底：用 PATH 里的
        enrich_args <- c(
          enrich_script,
          "-i", enrich_out,
          "-g", go_file,
          "-k", kegg_file,
          "-o", GO_out
        )
        print_with_time(paste("Running enrichment for branch", bp_name))
        system2(rscript_bin, args = enrich_args, wait = FALSE)
      }
      # ====================== 关键基因动态表达图（取 top 基因；按基因分开绘制） ======================
      # 每个表达模块只取 top 基因（按 BEAM qval 升序=最显著优先，默认 6 个），不再画全部基因；
      # 每个基因单独一张图（1 基因 × 3 面板：State | celltype | Pseudotime）。
      # 画法统一在 gene_dynamics_plot()（-G/--gene_set 的基因集图共用同一函数）。
      n_top_genes <- 6
      for (k in seq_len(heatmap_k)) {
        marker_genes <- cluster_df %>% filter(cluster == k) %>% pull(gene)
        if (length(marker_genes) == 0) next
        # 按 BEAM qval 排序取 top（最显著优先；缺失值排最后）
        qvals <- BEAM_res[marker_genes, "qval"]
        qvals[is.na(qvals)] <- Inf
        marker_genes <- marker_genes[order(qvals)]
        top_genes <- head(marker_genes, min(n_top_genes, length(marker_genes)))
        if (length(top_genes) == 0) next
        for (g in top_genes) {
          combined_plot <- gene_dynamics_plot(
            cds, g, column, cds_colors,
            title = paste("Branch", bp_name, "- Cluster", k, "-", g))
          # 文件名含基因名（非法字符转 _）；报告 glob *_genes_* 兼容
          g_safe <- gsub("[^A-Za-z0-9._-]", "_", g)
          filename <- ofile(paste0("Cluster", k, "_genes_", g_safe))
          # 1 基因 × 3 面板：图幅加大（NC 双栏内 3 列，每列 60mm 宽 × 100mm 高）
          sz_jt <- calc_figure_size(n_panels = 3, ncol = 3,
                                    min_panel_w = 60, min_panel_h = 100,
                                    max_width_mm = NC_WIDTH_DOUBLE)
          save_plot_nc(od = enrich_out, filename = filename, plot = combined_plot,
                       width_mm = sz_jt$width_mm, height_mm = sz_jt$height_mm)
        }
      }
      }
    }
  }
  print_with_time("Monocle2 Branch Analysis completed successfully!")
}


# ============================================================================
# State × 分类变量（细胞类型 / 样本 / cluster / 分组列）的组成与关联强度
# ----------------------------------------------------------------------------
# 需求（用户）：pipeline_after_orderCells 里新增 CellType / Sample 等与 State 的相关性结果，
# 用柱状图或其它形式展示。
# 三个层次，互相印证：
#   ① 组成（100% 堆叠柱，两个方向）：各类别的 State 占比 + 各 State 的类别占比 —— 看"谁含什么"；
#   ② 残差热图：卡方标准化残差，|z| > 2 的格子 = 显著富集/缺失 —— 看"谁富集在谁里"；
#   ③ 关联强度（柱状图）：卡方 p 值 + Cramér's V —— 量化"这个列与 State 有多强关系"，
#      V 与类别数无关，多个列之间可以直接横向排序比较。
# 落表：
#   <NN>.State_category_composition.txt  长表：列 / 类别 / State / n / 类别内占比 / State 内占比 / 标准化残差
#   <NN>.State_category_association.txt  每列一行：类别数 / 细胞数 / 卡方 / 自由度 / p / 星号 / Cramér's V / 检验方法
# 出图（编号接在 State 饼图之后）：
#   <NN>.State_composition_by_<列>       上=各类别的 State 占比，下=各 State 的类别占比
#   <NN>.State_residual_<列>             标准化残差热图（带数值标注，格子不多时）
#   <NN>.State_association_summary       Cramér's V 柱状图 + p 值星号（列间比较）
# ============================================================================
State_category_association <- function(cds, cols = NULL, od,
                                       cds_colors = NULL, state_col = "State",
                                       cluster_col = NULL, label_col = NULL,
                                       sample_col = NULL, column = NULL,
                                       n_mc = 2000L, max_levels = 60L,
                                       do_residual = TRUE, theme_fun = NULL) {
    mk_folder(od)
    if (is.null(theme_fun)) theme_fun <- theme_pipeline(base_size = 11)
    pd <- as.data.frame(pData(cds))
    if (!state_col %in% colnames(pd)) {
        print_with_time(paste0("[State 关联] 缺少 ", state_col, " 列，跳过"))
        return(invisible(NULL))
    }
    # ---- 要分析哪些列：显式给就用给的；否则自动挑（身份列 + 名字像"细胞类型/分组"的列）----
    #   ⚠ 自动挑列时要去掉"同一件事的不同命名"：一个对象里常有 orig.ident / sample / batch
    #     三列其实都是样本（只是叫法不同）→ 画三套一模一样的图纯属噪音（用户 2026-09-29 反馈）。
    #     判定见 utils.R 的 .same_grouping()（双向 1:1 映射 = 同一个划分）；显式 cols= 时不去重。
    #   优先级：cluster_col > label_col > sample_col > column > 其它（身份列是用户显式配的）。
    if (is.null(cols) || length(cols) == 0) {
        base_cols <- stats::na.omit(as.character(c(cluster_col, label_col, sample_col, column)))
        pat   <- "cell|label|annot|type|cluster|sample|group|state|batch"
        maybe <- colnames(pd)[grepl(pat, colnames(pd), ignore.case = TRUE)]
        more  <- maybe[vapply(maybe, function(c1) {
            v <- pd[[c1]]
            (is.character(v) || is.factor(v)) &&
                length(unique(stats::na.omit(as.character(v)))) >= 2L
        }, logical(1))]
        cand <- unique(c(base_cols, more))
        cand <- cand[!is.na(cand) & nzchar(cand) & cand %in% colnames(pd) & cand != state_col]
        keep <- character(0); drop <- character(0)
        for (c1 in cand) {
            same <- if (exists(".same_grouping", mode = "function") && length(keep) > 0)
                keep[vapply(keep, function(c2) .same_grouping(pd[[c2]], pd[[c1]]), logical(1))]
            else character(0)
            if (length(same) > 0) drop <- c(drop, sprintf("%s（与 %s 同源）", c1, same[1]))
            else keep <- c(keep, c1)
        }
        if (length(drop) > 0)
            print_with_time(paste0("[State 关联] 自动跳过与已有列同源的重复列：",
                                   paste(drop, collapse = ", ")))
        cols <- keep
    }
    cols <- unique(as.character(cols))
    cols <- cols[!is.na(cols) & nzchar(cols) & cols %in% colnames(pd) & cols != state_col]
    if (length(cols) == 0) {
        print_with_time("[State 关联] 没有可用的分类列，跳过")
        return(invisible(NULL))
    }
    lv_state <- .cds_levels(pd[[state_col]])
    if (length(lv_state) < 2L) {
        print_with_time("[State 关联] State 只有一个水平，跳过")
        return(invisible(NULL))
    }
    st_f <- factor(as.character(pd[[state_col]]), levels = lv_state)
    # ---- 紧凑标题 / 坐标轴字号（用户 2026-09-29 报“title / label 字号太大、显示不全”）----
    # 这几张图都是窄幅（~90mm），而 theme_pipeline(base_size = 11) 的标题是 12pt 粗体：
    # 例 “State x celltype_annotation standardized residuals (|z| > 2 …)” 约 66 字符
    # ≈ 66 × 0.62 em × 12pt × 0.3528 ≈ 173mm → 直接被画布裁掉。
    # 所以：标题 9pt 并把长标题折行（≤42 字符/行），坐标轴与图例再收小一档。
    .wrap_title <- function(x, width = 42L) {
        if (exists(".wrap_axis_label", mode = "function")) .wrap_axis_label(x, width)
        else x
    }
    # 离散 x 轴标签自适应：按「该图实际可用宽度 ÷ 列数」反推每行能放多少字符，
    # 再取能装下（≤ 3 行）的最大字号。用于样本名/celltype 名很长时（用户 2026-09-29：
    # 16_V8_labels.State_residual_orig.ident.png 的 x 轴 label 显示不全，要求缩小字号）。
    #   字宽估算：粗体 Arial ≈ 0.62 em/字符；1 pt = 0.3528 mm。
    .xlab_fit <- function(labels, n_col, avail_mm, size_max = 8, size_min = 5,
                          max_lines = 3) {
        lab <- as.character(labels)
        lab <- lab[!is.na(lab)]
        n_col <- max(1L, as.integer(n_col))
        per   <- max(6, as.numeric(avail_mm) / n_col)          # 每列可用宽 (mm)
        longest <- if (length(lab) > 0) max(nchar(lab), na.rm = TRUE) else 0
        if (!is.finite(longest) || longest < 1) longest <- 1
        for (sz in seq(size_max, size_min, by = -0.5)) {
            # 留 15% 安全余量：0.62em/字符 是估算值（斜体/宽字母会超），宁多折一行也别被裁
            w <- max(4L, floor((per * 0.85 - 0.8) / (0.62 * sz * 0.3528)))
            if (ceiling(longest / w) <= max_lines)
                return(list(size = sz, width = w, lines = as.integer(ceiling(longest / w)),
                            per = per))
        }
        w <- max(4L, floor((per * 0.85 - 0.8) / (0.62 * size_min * 0.3528)))
        list(size = size_min, width = w, lines = as.integer(ceiling(longest / w)), per = per)
    }
    # ⚠ 图内文字**不要**擅自转 ASCII：中文/重音字符在 cairo 设备上是正常的，
    #   转 ASCII 反而会把中文列名变成 "???"。2026-09-29 那个 "invalid font type"
    #   的根因不在字符集，而在 PDF 设备 + Arial 字体（见 pipeline_common.R 的 save_plot）。
    .cmp_theme <- ggplot2::theme(
        plot.title   = ggplot2::element_text(size = 9, face = "bold", hjust = 0.5,
                                            lineheight = 1.0,
                                            margin = ggplot2::margin(b = 2)),
        plot.caption = ggplot2::element_text(size = 7, hjust = 0),
        axis.text    = ggplot2::element_text(size = 8),
        axis.title   = ggplot2::element_text(size = 8.5, face = "bold"),
        legend.title = ggplot2::element_text(size = 8, face = "bold"),
        legend.text  = ggplot2::element_text(size = 7.5),
        plot.margin  = ggplot2::margin(3, 6, 3, 3))
    pal_state <- if (!is.null(cds_colors) && length(cds_colors$State) > 0)
        .palette_for(cds_colors$State, lv_state) else
        .palette_for(stats::setNames(scales::hue_pal(l = 65, c = 100)(length(lv_state)),
                                     lv_state), lv_state)
    print_with_time(paste0("[State 关联] 参与比较的列（", length(cols), "）：",
                           paste(cols, collapse = ", ")))
    long <- list(); stat_rows <- list()
    for (cn in cols) {
        lv <- .cds_levels(pd[[cn]])
        if (length(lv) < 2L) {
            print_with_time(paste0("[State 关联] ", cn, "：只有 ", length(lv), " 个水平，跳过"))
            next
        }
        if (length(lv) > max_levels) {
            print_with_time(paste0("[State 关联] ", cn, "：", length(lv), " 个水平 > max_levels(",
                                   max_levels, ")，跳过"))
            next
        }
        xs <- factor(as.character(pd[[cn]]), levels = lv)
        st <- tryCatch(.assoc_state(xs, pd[[state_col]], n_mc = n_mc),
                       error = function(e) NULL)
        if (is.null(st)) {
            print_with_time(paste0("[State 关联] ", cn, "：细胞数不足或无法建列联表，跳过"))
            next
        }
        # ⚠ .cds_key_of() 依赖顶层解析出的 cluster_col_name/sample_col_name/label_col_name
        #   三个全局变量（本脚本里一定有），但别处复用/单测环境下可能没有 → 取不到就按
        #   "column" 走（用 cds_colors$column 那套色，最差也只是换个配色，不该中断分析）。
        key   <- tryCatch(if (exists(".cds_key_of", mode = "function")) .cds_key_of(cn) else "column",
                          error = function(e) "column")
        pal_c <- if (!is.null(cds_colors) && length(cds_colors[[key]]) > 0)
            .palette_for(cds_colors[[key]], lv) else
            .palette_for(stats::setNames(scales::hue_pal(l = 65, c = 100)(length(lv)), lv), lv)
        # ---- 长表：两种占比 + 标准化残差 ----
        tb <- as.data.frame(st$tab, stringsAsFactors = FALSE)
        colnames(tb) <- c("State", "Category", "n")
        tb$column <- cn
        rs <- tapply(tb$n, tb$Category, sum)
        ss <- tapply(tb$n, tb$State, sum)
        tb$prop_within_category <- tb$n / as.numeric(rs[as.character(tb$Category)])
        tb$prop_within_state    <- tb$n / as.numeric(ss[as.character(tb$State)])
        tb$stdres <- if (!is.null(st$stdres)) {
            m <- st$stdres
            m[cbind(match(tb$State, rownames(m)), match(tb$Category, colnames(m)))]
        } else NA_real_
        long[[length(long) + 1L]] <- tb[, c("column", "Category", "State", "n",
                                            "prop_within_category", "prop_within_state",
                                            "stdres")]
        stat_rows[[length(stat_rows) + 1L]] <- data.frame(
            column = cn, n_levels = length(lv), n_cells = st$n, chi2 = st$chi2,
            df = st$df, p_value = st$p, p_signif = st$stars, cramers_v = st$V,
            test = st$method, stringsAsFactors = FALSE)
        print_with_time(sprintf("[State 关联] %s：%d 个类别，卡方 p = %s，Cramér's V = %.3f（%s）",
                                cn, length(lv), format.pval(st$p, digits = 3, eps = 1e-4),
                                st$V, st$method))
        if (exists("run_log", mode = "function"))
            run_log("[State 关联] ", cn, "：", length(lv), " 个类别，Cramér's V = ",
                    signif(st$V, 3), "，p = ", format.pval(st$p, digits = 3, eps = 1e-4),
                    "（", st$method, "）")
        cn_safe <- gsub("[^A-Za-z0-9._-]", "_", cn)
        # ---- 图 1：两个方向的 100% 堆叠柱 ----
        # x 轴标签（= 类别名，如样本名 / celltype）自适应：折行 + 缩字号
        .avail1 <- min(NC_WIDTH_DOUBLE, max(90, length(lv) * 7))
        .fit_c  <- .xlab_fit(lv, length(lv), .avail1)
        .lab_c  <- stats::setNames(.wrap_title(lv, .fit_c$width), lv)
        pA <- ggplot2::ggplot(data.frame(x = xs, State = st_f),
                              ggplot2::aes(x = .data$x, fill = .data$State)) +
            ggplot2::geom_bar(position = "fill", width = 0.74,
                              colour = "white", linewidth = 0.22) +
            ggplot2::scale_fill_manual(values = pal_state) +
            ggplot2::scale_x_discrete(labels = .lab_c) +
            ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                        expand = ggplot2::expansion(mult = c(0, 0.02))) +
            ggplot2::labs(x = NULL, y = "Proportion of cells", fill = "State",
                          title = .wrap_title(paste0("State composition by ", cn), 30L)) +
            theme_fun + .cmp_theme +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1,
                                                               vjust = 1,
                                                               size = .fit_c$size))
        pB <- ggplot2::ggplot(data.frame(State = st_f, Cat = xs),
                              ggplot2::aes(x = .data$State, fill = .data$Cat)) +
            ggplot2::geom_bar(position = "fill", width = 0.74,
                              colour = "white", linewidth = 0.22) +
            ggplot2::scale_fill_manual(values = pal_c) +
            ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                        expand = ggplot2::expansion(mult = c(0, 0.02))) +
            ggplot2::labs(x = "State", y = "Proportion of cells", fill = cn,
                          title = .wrap_title(paste0(cn, " composition by State"), 30L)) +
            theme_fun + .cmp_theme
        pAB <- tryCatch(pA / pB, error = function(e) pA)     # patchwork 上下拼版
        sz1 <- calc_figure_size(n_x = max(length(lv), length(lv_state)), n_y = 2,
                                n_panels = 2, ncol = 1, mm_per_x = 7,
                                min_panel_w = 90, min_panel_h = 62 + 4 * (.fit_c$lines - 1),
                                max_width_mm = NC_WIDTH_DOUBLE)
        save_plot_nc(od = od, filename = ofile(paste0("State_composition_by_", cn_safe)),
                     plot = pAB, width_mm = sz1$width_mm, height_mm = sz1$height_mm)
        # ---- 图 2：标准化残差热图（谁富集在谁里）----
        if (isTRUE(do_residual) && !is.null(st$stdres)) {
            m  <- st$stdres
            l  <- max(2, ceiling(max(abs(m), na.rm = TRUE)))
            rdf <- data.frame(
                State = rep(rownames(m), times = ncol(m)),
                Category = rep(colnames(m), each = nrow(m)),
                stdres = as.vector(m), stringsAsFactors = FALSE)
            # x 轴标签（类别名）自适应：同一列名可能很长（样本名），折行 + 缩字号
            .avail2 <- min(NC_WIDTH_DOUBLE, max(90, ncol(m) * 8))
            .fit_r  <- .xlab_fit(colnames(m), ncol(m), .avail2)
            .lab_r  <- stats::setNames(.wrap_title(colnames(m), .fit_r$width), colnames(m))
            pR <- ggplot2::ggplot(rdf, ggplot2::aes(x = .data$Category, y = .data$State,
                                                    fill = .data$stdres)) +
                ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
                ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "grey96",
                                              high = "#B2182B", midpoint = 0,
                                              limits = c(-l, l), name = "Std. residual") +
                ggplot2::scale_x_discrete(labels = .lab_r) +
                ggplot2::labs(x = NULL, y = NULL,
                              title = .wrap_title(paste0("State x ", cn, " residuals"), 38L),
                              caption = "red = enriched, blue = depleted (|z| > 2)") +
                theme_fun + .cmp_theme +
                ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1,
                                                                   vjust = 1,
                                                                   size = .fit_r$size),
                               panel.grid = ggplot2::element_blank())
            if (nrow(rdf) <= 240)
                pR <- pR + ggplot2::geom_text(
                    ggplot2::aes(label = sprintf("%.1f", .data$stdres)),
                    size = 2.3, colour = "grey15")
            sz2 <- calc_figure_size(n_x = ncol(m), n_y = nrow(m), n_panels = 1, ncol = 1,
                                    mm_per_x = 8, min_panel_w = 90,
                                    min_panel_h = 55 + 4 * (.fit_r$lines - 1),
                                    max_width_mm = NC_WIDTH_DOUBLE)
            save_plot_nc(od = od, filename = ofile(paste0("State_residual_", cn_safe)),
                         plot = pR, width_mm = sz2$width_mm, height_mm = sz2$height_mm)
        }
    }
    if (length(long) == 0) return(invisible(NULL))
    write.table(do.call(rbind, long),
                file.path(od, ofile("State_category_composition", ".txt")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    sdf <- do.call(rbind, stat_rows)
    write.table(sdf, file.path(od, ofile("State_category_association", ".txt")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    # ---- 图 3：关联强度汇总（Cramer's V 柱状图 + p 值星号）----
    # 轴标题用 ASCII 的 "Cramer's V"：这个 é 对含义没有影响，没必要写进图里
    # （2026-09-29 那次 invalid font type 的真根因是 PDF 设备 + Arial 字体，
    #  与这个字符无关；见 pipeline_common.R 顶部的说明）。
    sdf$column <- factor(sdf$column, levels = sdf$column[order(sdf$cramers_v)])
    # 变量名（列名）可能很长 → 换行后再上轴（否则被画布裁掉）
    .lab_v <- stats::setNames(.wrap_title(levels(sdf$column), 18L), levels(sdf$column))
    # 柱旁标显著性（实测：柱子很高时右侧文字会被画布裁掉）
    #   → 长柱（V > 0.6）把标签放到柱子内部（白字、右对齐），短柱仍放柱子右侧。
    .lab_txt <- sprintf("%s  p=%s", sdf$p_signif,
                        format.pval(sdf$p_value, digits = 2, eps = 1e-4))
    .in_bar  <- sdf$cramers_v > 0.6
    pV <- ggplot2::ggplot(sdf, ggplot2::aes(x = .data$column, y = .data$cramers_v)) +
        ggplot2::geom_col(width = 0.66, fill = "#0072B2",
                          colour = "grey25", linewidth = 0.25) +
        ggplot2::geom_text(data = sdf[!.in_bar, , drop = FALSE],
                           ggplot2::aes(label = .lab_txt[!.in_bar]),
                           hjust = -0.05, size = 2.5, colour = "grey15") +
        ggplot2::geom_text(data = sdf[.in_bar, , drop = FALSE],
                           ggplot2::aes(label = .lab_txt[.in_bar]),
                           hjust = 1.1, size = 2.5, colour = "white") +
        ggplot2::scale_x_discrete(labels = .lab_v) +
        ggplot2::scale_y_continuous(
            limits = c(0, min(1, max(0.2, max(sdf$cramers_v) * 1.35))),
            # 右侧留 6%：V 接近 1 时柱子不会直接顶到面板边缘
            expand = ggplot2::expansion(mult = c(0, 0.06))) +
        ggplot2::coord_flip() +
        ggplot2::labs(x = NULL, y = "Cramer's V",
                      title = "State association (Cramer's V)") +
        theme_fun + .cmp_theme +
        ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
    szV <- calc_figure_size(n_y = nrow(sdf), n_panels = 1, ncol = 1, mm_per_x = 8,
                            min_panel_w = 90, min_panel_h = 55,
                            max_width_mm = NC_WIDTH_DOUBLE)
    save_plot_nc(od = od, filename = ofile("State_association_summary"), plot = pV,
                 width_mm = szV$width_mm, height_mm = szV$height_mm)
    invisible(sdf)
}


pipeline_after_orderCells <- function(cds, 
                                      column = "celltype", 
                                      sample_col = "orig.ident",
                                      cluster_col = NULL,
                                      label_col = NULL,
                                      od, 
                                      my_palette,
                                      order_gene,
                                      go_info = NULL,
                                      kegg_info = NULL,
                                      beam_qval = 1e-4,
                                      beam_gene_n = 400,
                                      heatmap_k = 3,
                                      cores = 20,
                                      gene_set_file = NULL,   # -G/--gene_set 基因集文件：只出动态表达图，不参与排序/轨迹
                                      cds_colors = NULL   # 各列统一配色（见脚本"cds 各列全局统一配色"块）
                                      ) {
  
  mk_folder(od)
  print_with_time("Starting Monocle2 post-orderCells pipeline...")
  # ====================== 1. 输出元数据 ======================
  write.table(pData(cds), 
              file.path(od, ofile("cell_pseudotime_state", ".txt")),
              sep = "\t", quote = FALSE, row.names = TRUE)
  
  df <- as.data.frame(pData(cds))
  # ---- 样本顺序（-A/--sample_order）：分面 / 横轴 / 图例都按它排 ----
  #   * 涉及样本水平顺序的列 = sample 列（-p/--sample_col）与 column（column 就是样本列时）；
  #   * 轨迹图是按 pData(cds) 的列着色，密度/小提琴/饼图用下面的 df —— 所以统一
  #     在 pData 上把这两列转成"按 sample_order 排列的 factor"，两边同时生效；
  #   * 与样本名对不上的类别（如细胞类型）完全不受影响；失败时只提示，不影响主流程。
  .so <- if (exists("get_sample_order", mode = "function")) get_sample_order() else character(0)
  if (length(.so) > 0) {
      .so_cols <- unique(stats::na.omit(c(sample_col, column)))
      .so_cols <- .so_cols[!is.na(.so_cols) & nzchar(.so_cols)]
      .ok <- tryCatch({
          pd  <- as.data.frame(pData(cds))
          hit <- intersect(.so_cols, colnames(pd))
          if (length(hit) > 0) {
              for (.c in hit) pd[[.c]] <- sample_factor(pd[[.c]], .so)
              pData(cds) <- pd      # 轨迹图 By_Sample / By_<column> 的图例顺序
          }
          TRUE
      }, error = function(e) {
          print_with_time(paste0("[样本顺序] 更新 cds pData 失败（已忽略）: ",
                                 conditionMessage(e)))
          FALSE
      })
      if (isTRUE(.ok))
          print_with_time(paste0("[样本顺序] 分面/横轴/图例按 ",
                                 paste(.so, collapse = " > ")))
  }
  df <- as.data.frame(pData(cds))
  # ---- 各列统一配色（cds_colors，见脚本"cds 各列全局统一配色"块）----
  #   State: cds_colors$State；sample: cds_colors$sample；labels: my_palette(= cds_colors$labels)
  pal_state  <- if (!is.null(cds_colors)) cds_colors$State else NULL
  pal_sample <- if (!is.null(cds_colors) && length(cds_colors$sample) > 0)
      cds_colors$sample else color_list$sample
  # ====================== 2. SCI级别主题定义 (pipeline_common 的 NC 风格) ======================
  sci_theme <- theme_pipeline(base_size = 11)
  # ====================== 3. Trajectory 子图（拆分输出，每张独立 PDF+PNG） ======================
  p_traj1 <- new_plot_cell_trajectory(cds, color_by = column) + 
    scale_color_manual(values = my_palette) +
    ggtitle(paste("By", column)) +
    sci_theme +
    theme(legend.position = "right")
  p_traj2 <- new_plot_cell_trajectory(cds, color_by = "Pseudotime") +
    viridis::scale_color_viridis(option = "C", end = 0.95) +   # 更适合SCI的viridis配色
    ggtitle("Pseudotime") +
    sci_theme
  # State 配色：cds_colors$State（同一 State 在所有图里同一个颜色）；没给则沿用旧的 hue_pal
  lv_state_traj <- sort(unique(as.character(pData(cds)$State)))
  sc_state <- .pal_scale(if (is.null(pal_state)) NULL else .cds_pal("State", lv_state_traj),
                         lv_state_traj)
  if (is.null(sc_state)) sc_state <- scale_color_manual(
      values = scales::hue_pal(l = 65, c = 100)(length(unique(cds$State))))
  p_traj3 <- new_plot_cell_trajectory(cds, color_by = "State") +
    sc_state +
    ggtitle("State") +
    sci_theme
  # sample 配色：cds_colors$sample（按 -p/--sample_col 指定的列着色）
  # 万一对象里没有 sample 列（极罕见，orig.ident 通常必然存在），退回按分析分组列 column 出图，
  # 目的是保证报告模板里 glob 无条件引用的 *Trajectory_by_Sample*.png 一定存在
  keep_sample <- !is.null(pal_sample) && length(pal_sample) > 0 &&
      !is.na(sample_col) && sample_col %in% colnames(pData(cds))
  traj4_by  <- if (keep_sample) sample_col else column
  traj4_pal <- if (keep_sample) .cds_pal("sample", .cds_levels(pData(cds)[[sample_col]])) else my_palette
  lv_sample_traj <- .cds_levels(pData(cds)[[traj4_by]])
  if (!keep_sample)
      print_with_time(paste0("[配色] sample 列不可用（", sample_col,
                             "），Trajectory_by_Sample 改按 ", column, " 着色"))
  p_traj4 <- new_plot_cell_trajectory(cds, color_by = traj4_by) +
    .pal_scale(traj4_pal, lv_sample_traj) +   # sample 统一配色
    ggtitle(if (keep_sample) paste0("Sample (", sample_col, ")") else traj4_by) +
    sci_theme
  # 图例紧凑化 + 主图 label（分支点编号等）防重叠
  n_ct <- length(unique(as.character(pData(cds)[[column]])))
  p_traj1 <- polish_trajectory(p_traj1, color_by = column, n_items = n_ct)
  p_traj2 <- polish_trajectory(p_traj2)
  p_traj3 <- polish_trajectory(p_traj3)
  p_traj4 <- polish_trajectory(p_traj4, color_by = traj4_by, n_items = length(lv_sample_traj))
  # 拆分输出：每张子图独立保存（1.5 栏宽），不再输出 2×2 组合图
  save_plot_nc(od, ofile("Trajectory_by_CellType"),   p_traj1, column = "1.5", height_mm = 115)
  save_plot_nc(od, ofile("Trajectory_by_Pseudotime"), p_traj2, column = "1.5", height_mm = 115)
  save_plot_nc(od, ofile("Trajectory_by_State"),      p_traj3, column = "1.5", height_mm = 115)
  save_plot_nc(od, ofile("Trajectory_by_Sample"),     p_traj4, column = "1.5", height_mm = 115)
  # ====================== 4. Pseudotime Density (SCI优化) ======================
  density_p <- ggplot(df, aes(x = Pseudotime, colour = .data[[column]], fill = .data[[column]])) +
    geom_density(alpha = 0.25, linewidth = 0.85) +
    scale_fill_manual(values = my_palette) +
    scale_color_manual(values = my_palette) +
    labs(x = "Pseudotime", y = "Density") +
    sci_theme +
    theme(legend.position = "right", legend.title = element_blank())
  save_plot_nc(od, ofile("Pseudotime_density_by_cluster"), density_p,
               column = "double", height_mm = 110)
  # ====================== 5. Pseudotime Violin + Box (SCI优化) ======================
  violin_p <- ggplot(df, aes(x = .data[[column]], y = Pseudotime, fill = .data[[column]])) +
    geom_violin(trim = TRUE, alpha = 0.75, linewidth = 0.4) +
    geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.85, linewidth = 0.45) +
    scale_fill_manual(values = my_palette) +
    labs(x = NULL, y = "Pseudotime") +
    sci_theme +
    theme(axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1, size = 9),
          axis.text.y = element_text(size = 10),
          legend.position = "none",
          plot.margin = margin(10, 10, 4, 10))
  # 宽度随细胞类型数自适应（NC 双栏上限 183mm）；高度加大避免主图过小、标签占空间
  sz_vl <- calc_figure_size(n_x = length(unique(df[[column]])), n_y = 1,
                            n_panels = 1, ncol = 1,
                            mm_per_x = 9, min_panel_w = 80, min_panel_h = 100,
                            max_width_mm = NC_WIDTH_DOUBLE)
  save_plot_nc(od, ofile("Pseudotime_violin_by_cluster"), violin_p,
               width_mm = sz_vl$width_mm, height_mm = sz_vl$height_mm)
  # ====================== 6. State 分布饼图 (SCI优化) ======================
  # State 分布饼图：分面优先用 sample 列（-p/--sample_col），没有就退回分组列 column
  pie_by <- if (!is.na(sample_col) && sample_col %in% colnames(df)) sample_col else column
  state_dist <- df %>% 
    group_by(.data[[pie_by]], State) %>% 
    tally() %>% 
    group_by(.data[[pie_by]]) %>% 
    mutate(percentage = n / sum(n) * 100)
  # State 配色与轨迹图 / 状态空间图保持全局一致（cds_colors$State）
  lv_pie <- sort(unique(df$State))
  state_colors <- if (is.null(pal_state)) setNames(
      colorRampPalette(RColorBrewer::brewer.pal(9, "Set2"))(length(lv_pie)), lv_pie)
    else .palette_for(.cds_pal("State", lv_pie), lv_pie)
  # ---- 分面标题（样本/分组名）“显示不全”的修法 ----
  #   strip 不会自动折行，名字比面板宽就会被画布裁掉；NC 双栏上限 183mm 也不能无限加宽：
  #   ① 长名字自动换行（优先在 _ . - / 空格处断）；② 字号随最长名字自适应；
  #   ③ 每行字数决定最小格宽，格子要更宽时自动减列（等于把每格加宽），总宽不超 183mm。
  pie_lv    <- if (is.factor(state_dist[[pie_by]])) levels(state_dist[[pie_by]]) else
    unique(as.character(state_dist[[pie_by]]))
  pie_lv    <- pie_lv[!is.na(pie_lv) & nzchar(pie_lv)]
  # 只在数据里出现过的水平才建分面（等价 facet_wrap(drop = TRUE)，不出现空面板）
  pie_lv    <- pie_lv[pie_lv %in% as.character(state_dist[[pie_by]])]
  if (length(pie_lv) == 0L) pie_lv <- unique(as.character(state_dist[[pie_by]]))
  pie_n     <- max(1L, length(pie_lv))
  pie_chars <- suppressWarnings(max(nchar(pie_lv), na.rm = TRUE))
  if (!is.finite(pie_chars) || pie_chars < 1L) pie_chars <- 10L
  strip_sz  <- if (pie_chars > 24) 8 else if (pie_chars > 16) 9.5 else
    if (pie_chars > 10) 11 else 12.5
  if (pie_chars > 20L) {                       # 每行最多 20 字符，多行均分
    wrap_lines <- ceiling(pie_chars / 20)
    wrap_w     <- max(10L, as.integer(ceiling(pie_chars / wrap_lines)))
  } else {
    wrap_w     <- pie_chars
  }
  pie_lab   <- stats::setNames(.wrap_axis_label(pie_lv, wrap_w), pie_lv)
  state_dist$.pie_facet <- factor(unname(pie_lab[as.character(state_dist[[pie_by]])]),
                                  levels = unname(pie_lab))
  # 最小格宽(mm)：按最长一行文字估宽（粗体 Arial ≈ 0.62 em/字符，1pt = 0.3528mm）+ 两侧留白
  strip_need <- 0.62 * strip_sz * 0.3528 * min(wrap_w, pie_chars) + 8
  pie_min_w  <- max(60, min(ceiling(strip_need), NC_WIDTH_DOUBLE))
  pie_ncol   <- max(1L, min(2L, pie_n, as.integer(floor(NC_WIDTH_DOUBLE / pie_min_w))))
  print_with_time(paste0("[饼图] 分面列=", pie_by, "（", pie_n, " 个，最长 ", pie_chars,
                         " 字符）→ 每行 ", wrap_w, " 字符换行、标题字号 ", strip_sz,
                         "、列数 ", pie_ncol, "、单格宽 ", pie_min_w, "mm"))
  pie_p <- ggplot(state_dist, aes(x = "", y = percentage, fill = factor(State))) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.8) +
    coord_polar(theta = "y") +
    facet_wrap(~ .pie_facet, ncol = pie_ncol) +
    scale_fill_manual(values = state_colors) +
    labs(fill = "State") +
    theme_void(base_size = 11) +
    sci_theme +
    theme(axis.text = element_blank(),
          axis.ticks = element_blank(),
          strip.text = element_text(size = strip_sz, face = "bold",
                                    lineheight = 0.95,
                                    margin = margin(2, 2, 2, 2)),
          legend.position = "right")
  # 饼图分面: 尺寸随样本数自适应（NC 双栏上限）
  sz_pi <- calc_figure_size(n_panels = pie_n, ncol = pie_ncol,
                            min_panel_w = pie_min_w, min_panel_h = 60,
                            max_width_mm = NC_WIDTH_DOUBLE)
  save_plot_nc(od, ofile("State_distribution_Pie"), pie_p,
               width_mm = sz_pi$width_mm, height_mm = sz_pi$height_mm)
  # ====================== 6b. State × 类别（细胞类型 / 样本 / cluster）相关性 ======================
  # 堆叠柱（两个方向）+ 标准化残差热图 + Cramér's V 柱状图 + 两张落表；
  # 列自动取：cluster/labels/sample/分组列 + 名字像“细胞类型 / 分组”的字符列（可用 cols= 指定）。
  print_with_time("Running State x category association...")
  tryCatch(
      State_category_association(cds = cds, od = od, cds_colors = cds_colors,
                                 cluster_col = cluster_col, label_col = label_col,
                                 sample_col = sample_col, column = column),
      error = function(e) print_with_time(paste0(
          "[State 关联] 分析失败（仅影响这几张图）: ", conditionMessage(e))))
  # ====================== 7. 分支分析 ======================
  print_with_time("Running Branch Analysis...")
  Monocle2_Branch_Analysis(
    cds = cds,
    order_gene = order_gene,
    column = column,
    od = od,
    beam_qval = beam_qval,
    beam_gene_n = beam_gene_n,
    heatmap_k = heatmap_k,
    cores = cores,
    go_file = go_info,
    kegg_file = kegg_info,
    cds_colors = cds_colors
  )
  # ====================== 8. 基因集动态表达图（-G/--gene_set） ======================
  # 与第 7 步分支分析里的"关键基因动态表达图"同一套画法（gene_dynamics_plot）：
  # 单基因 × 3 面板（State | <column> | Pseudotime），每个基因单独一张图。
  # 与 -m/--extra_genes 的区别：这里的基因**只出图**，不参与 ordering genes / 轨迹推断。
  # 输出到单独目录 <od>/gene_set_dynamics/，文件名即基因名（非法字符转 _，不加编号前缀）。
  # 放在分支分析之外，所以即使轨迹没有分支点（第 7 步会直接 return）这部分图照样会出。
  if (!is.null(gene_set_file) && nzchar(gene_set_file)) {
    tryCatch({
      if (!file.exists(gene_set_file))
        stop(paste0("gene_set 文件不存在: ", gene_set_file))
      gene_set_out <- file.path(od, "gene_set_dynamics")
      mk_folder(gene_set_out)
      set_genes <- read_gene_list(gene_set_file)
      miss_genes <- setdiff(set_genes, rownames(cds))
      if (length(miss_genes) > 0)
        print_with_time(paste0("[gene_set] ", length(miss_genes),
                               " 个基因不在表达矩阵中，已跳过: ",
                               paste(head(miss_genes, 10), collapse = ", "),
                               if (length(miss_genes) > 10) " ..." else ""))
      set_genes <- intersect(set_genes, rownames(cds))
      print_with_time(paste0("[gene_set] 出图 ", length(set_genes), " 个基因 → ", gene_set_out))
      # 1 基因 × 3 面板：图幅与分支 top 基因图完全一致（每列 60mm 宽 × 100mm 高）
      sz_set <- calc_figure_size(n_panels = 3, ncol = 3,
                                 min_panel_w = 60, min_panel_h = 100,
                                 max_width_mm = NC_WIDTH_DOUBLE)
      for (g in set_genes) {
        p_set <- tryCatch(
          gene_dynamics_plot(cds, g, column, cds_colors, title = g),
          error = function(e) {
            print_with_time(paste0("[gene_set] 基因 ", g, " 出图失败（已跳过）: ",
                                   conditionMessage(e)))
            NULL
          })
        if (is.null(p_set)) next
        # 文件名 = 基因名（非法字符转 _）；这里不用 ofile()，避免加编号前缀
        g_safe <- gsub("[^A-Za-z0-9._-]", "_", g)
        save_plot_nc(od = gene_set_out, filename = g_safe, plot = p_set,
                     width_mm = sz_set$width_mm, height_mm = sz_set$height_mm)
      }
      print_with_time("[gene_set] 基因集动态表达图完成")
    }, error = function(e) print_with_time(paste0(
        "[gene_set] 分析失败（仅影响这部分图）: ", conditionMessage(e))))
  }
  print_with_time("Pipeline after orderCells completed successfully!")
}


seu = readRDS(opt$seurat)
#parameter
# assay 名解析：-a 指定（存在的）> "RNA"（存在时，保持旧行为）> 对象 DefaultAssay > Assays()[1]
# stRNA 的对象（h5ad2seurat 生成）assay 常叫 "Spatial" 且没有 "RNA"，
# 硬编码 "RNA" 会在 DefaultAssay<- 处直接报 `'arg' should be “Spatial”`。
assay_type = resolve_assay(seu, ifelse(is.null(opt$assay), "RNA", opt$assay))
if (is.null(assay_type))
    stop("[assay] 输入对象中没有任何 assay（Assays() 为空），请检查输入 rds")
print_with_time(sprintf("[assay] 使用 assay '%s'（对象 assay: %s）",
                        assay_type, paste(Seurat::Assays(seu), collapse = ", ")))
# ---- 列名：column（分析分组列）+ 三类身份列 cluster / sample / label ----
# column(-l)：拟时序分析的"分组列" —— DEG 的 ~column、密度/小提琴/轨迹按列着色、root_cell
#   匹配都用它。它**不一定**是细胞类型：研究"同一种细胞在不同样本中的发育"时传 -l sample。
# cluster_col(-c) / sample_col(-p) / label_col(-t)：三类身份列（各自的配色与出图用它们）；
#   column 与其中某一列同名时，该列就用那一套颜色（保证"同列同色"）。
cluster_col <- ifelse(is.null(opt$cluster_col), "clusters", opt$cluster_col)
sample_col  <- ifelse(is.null(opt$sample_col),  "orig.ident", opt$sample_col)
label_col   <- ifelse(is.null(opt$label_col),   "labels", opt$label_col)

# 列名解析：找不到想要的列就按备选名回退，并把最终用到的列打印出来
.resolve_col <- function(want, alt = character(0), meta) {
    for (c1 in c(want, alt)) {
        if (!is.null(c1) && length(c1) == 1 && !is.na(c1) && nzchar(c1) && c1 %in% meta)
            return(as.character(c1))
    }
    NA_character_
}
.available_cols  <- colnames(seu@meta.data)
cluster_col_name <- .resolve_col(cluster_col, c("seurat_clusters", "leiden_0.15", "cluster"), .available_cols)
sample_col_name  <- .resolve_col(sample_col,  c("orig.ident", "sample"), .available_cols)
label_col_name   <- .resolve_col(label_col,   character(0), .available_cols)
column           <- .resolve_col(ifelse(is.null(opt$column), "celltype", opt$column),
                                 c(label_col_name, cluster_col_name), .available_cols)
if (is.na(column))
    stop("[列名] -l/--column 指定的列不在对象里（可用列：",
         paste(.available_cols, collapse = ", "), "）")
for (.x in list(c("cluster_col", cluster_col_name, cluster_col),
                c("sample_col",  sample_col_name,  sample_col),
                c("label_col",   label_col_name,   label_col))) {
    if (is.na(.x[2]))
        print_with_time(paste0("[列名] ", .x[1], "（", .x[3], "）不在对象里，相应配色/出图会跳过"))
    else if (!identical(.x[2], .x[3]))
        print_with_time(paste0("[列名] ", .x[1], "：找不到 ", .x[3], "，改用 ", .x[2]))
}
print_with_time(paste0("[列名] column=", column, "（分析分组列），cluster_col=", cluster_col_name,
                       "，sample_col=", sample_col_name, "，label_col=", label_col_name))
rm(.available_cols, .x)
root_cell <- if (is.null(opt$root_cell)) NULL else opt$root_cell
od = ifelse(is.null(opt$od), "./", opt$od)
mk_folder(od)

# ============================================================================
# 运行日志（终端 + 文件，每行立即落盘）
# ----------------------------------------------------------------------------
# 为什么需要：脚本被 paralleltask / 重定向到文件 运行时，R 的 stdout 是**块缓冲**的 ——
# 跑到 SCTransform / DDRTree / BEAM 这种长步骤时可能十几分钟什么都看不到（看着就像
# "没有结果输出"），进程被 OOM 杀掉时缓冲里的内容也会全部丢掉。
# 所以另写一份文件日志：<od>/00_run_log.txt（每行 append 一次，关文件即落盘）。
# 任何时候都能用它确认"跑到哪一步了 / 在哪一步报的错"。
# ============================================================================
RUN_LOG_FILE <- file.path(od, "00_run_log.txt")
run_log <- function(...) {
    line <- paste0(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), paste0(...))
    cat(line, "\n", sep = "")
    if (!is.null(RUN_LOG_FILE))
        tryCatch(cat(line, "\n", sep = "", file = RUN_LOG_FILE, append = TRUE),
                 error = function(e) NULL)
    invisible(line)
}

# 本次运行的关键参数（出问题时先看这几行）
run_log("========== monocle2.R 开始 ==========")
run_log("[参数] seurat=", opt$seurat, " | assay=", assay_type, " | column=", column,
        " | root=", if (is.null(root_cell)) "NA" else root_cell)
run_log("[参数] ordering_method=", if (is.null(opt$ordering_method)) "HVG" else opt$ordering_method,
        " | n_ordering_genes=", if (is.null(opt$n_ordering_genes)) "1000" else opt$n_ordering_genes,
        " | workers=", if (is.null(opt$workers)) "20" else opt$workers,
        " | spatial=", if (is.null(opt$spatial)) "TRUE" else opt$spatial)
run_log("[参数] od=", od, "（本日志 = ", RUN_LOG_FILE, "）")

# ---- monocle 的 PSOCK 并行单独预检（-j 对两条后端仍取同一个数，但降级要分开处理）----
# differentialGeneTest / BEAM / plot_genes_branched_heatmap 走 monocle:::mcesApply()
# → parallel::makeCluster(cores)（PSOCK 子进程，**无论 cores 是几都无条件起集群**）。
# 起不来时它不会自己退化成串行，而是抛
#   `Error in makePSOCKcluster(...): Cluster setup failed. N of N workers failed to connect.`
# 并把整个分析打断（用户 2026-09-29 实报：30 of 30 workers failed to connect）。
# 所以先花 1~2 秒试起 2 个 worker：起不来就把 monocle 侧的 cores 降到 1（cores = 1 时
# differentialGeneTest 走 smartEsApply、根本不建集群），并把排查信息写进日志。
if (n_workers > 1L) {
    if (isTRUE(mc_preflight(2L, quiet = TRUE))) {
        run_log("[并行] monocle PSOCK 预检通过：BEAM/differentialGeneTest/分支热图 用 cores = ",
                mc_cores)
    } else {
        mc_cores <- 1L
        run_log("[并行] monocle PSOCK 预检**失败**：",
                if (is.null(MC_PREFLIGHT_ERR)) "未知" else MC_PREFLIGHT_ERR)
        run_log("[并行] → 这三步改用 cores = 1（串行，结果不变只是慢）；",
                "future 那路（SCTransform）不受影响")
        for (.l in mc_diag_text()) run_log(.l)
        rm(.l)
    }
}

# ---- 空间图方向 / 引擎（-M/-X/-Y）：设置一次，60~64 全部一致 ----
#   背景：h5ad2seurat 把 obsm['spatial'] 的“像素坐标”直接写成 (x = 第1列, y = 第2列)，
#   而像素坐标的 y 是**图像行号、向下增长** → 正确画法 = x 直读、y 轴取反（flip = "y"）。
#   默认即这个（”auto”）且对所有空间图 60~64 一致。
#   * 想完全照搬 Seurat::SpatialPlot / stRNA_basic 的观感：-M seurat（等价 -X TRUE -Y none）
#     —— 它会把坐标第 2 列画在 x 轴（转置），仅当你确实要那个观感时才用。
.sp_flag <- function(x, default = FALSE) {
    if (is.null(x) || length(x) == 0 || is.na(x[1]) || !nzchar(trimws(as.character(x[1]))))
        return(default)
    v <- toupper(trimws(as.character(x[1])))
    if (v %in% c("TRUE", "T", "YES", "Y", "1")) TRUE
    else if (v %in% c("FALSE", "F", "NO", "N", "0")) FALSE else default
}
.sp_flip_arg <- function(x) {     # NULL / "" / "auto" / "NA" → NULL（= 自动：无底图补 y 镜像）
    if (is.null(x) || length(x) == 0 || is.na(x[1])) return(NULL)
    v <- tolower(trimws(as.character(x[1])))
    if (!nzchar(v) || v %in% c("auto", "na", "nan", "null")) return(NULL)
    v
}
sp_engine  <- tolower(trimws(if (is.null(opt$sp_engine)) "manual" else as.character(opt$sp_engine)))
if (!sp_engine %in% c("manual", "seurat")) {
    warning(sprintf("[monocle2.R] -M/--sp_engine = '%s' 不认识，按 manual 处理（可选 manual / seurat）", sp_engine))
    sp_engine <- "manual"
}
sp_swap_xy <- .sp_flag(opt$sp_swap_xy, FALSE)
sp_flip    <- .sp_flip_arg(opt$sp_flip)
# -M seurat：Seurat 引擎等价于“默认图转置一次” → 把 63/64（手工图，没有 Seurat 版）
# 也一起转置，否则同一份结果里会出现两种方向（用户明确要求“所有涉及组织位置的图方向一致”）。
# 只有在用户没显式给 -X 时才自动；显式 -X FALSE 可以强制“60/61/62 用 Seurat 观感、63/64 保持默认”。
if (identical(sp_engine, "seurat") && is.null(opt$sp_swap_xy)) {
    sp_swap_xy <- TRUE
    run_log("[空间图] -M seurat → 自动 swap_xy = TRUE（让 63/64 手工图与 60/61/62 同一方向）")
}
run_log("[空间图] 方向: engine=", sp_engine, "，swap_xy=", sp_swap_xy, "，flip=",
        if (is.null(sp_flip)) "auto（无底图时补 y 镜像：y = 图像行号向下）" else sp_flip,
        "（60~64 全部一致；实测 Seurat::SpatialPlot 的图 = 默认图转置一次 → 想与 ",
        "stRNA_basic 的图完全对得上就加 -X TRUE，或 -M seurat）")

# ---- -O/--only_spatial：只跑第 7 步（60~65 空间图），跳过上游全部耗时步骤 ----
#   适用：只是想重新调空间图的参数（点大小 / -M / -X / -Y / -A …）而不想再跑
#   SCTransform + estimateDispersions + DDRTree + 主流程图 + BEAM + 富集（几十分钟到几小时）。
#   用法：-O TRUE，并保证该 sample 的输出目录里已有
#         ordering_by_<方法>/*cds_after_ordering*.rds（完整跑过一次就会留下；
#         里面已经算了 Pseudotime 与 State，直接拿来做空间图）。
#   ⚠ -O 下不会做 -D/remove_celltype 的缓存失效检查（否则会把要用的缓存删掉），
#     只在参数与缓存记录不一致时提醒一句。
only_spatial <- .sp_flag(opt$only_spatial, FALSE)
if (isTRUE(only_spatial))
    run_log("[模式] -O/--only_spatial = TRUE：只跑第 7 步（60~65 空间图）；",
            "复用 ordering_by_*/*cds_after_ordering*.rds，跳过 cds 构建/estimateDispersions/选基因/ DDRTree/主流程图/分支分析")
if (isTRUE(only_spatial) && !isTRUE(.sp_flag(opt$spatial, TRUE)))
    stop(paste0("[模式] -O/--only_spatial = TRUE 但不能同时把 -S/--spatial 设为 FALSE",
                "（那样一张空间图也不会出）；请把 -S 设为 TRUE 或去掉 -O"))

# 找 -O 要复用的 cds 缓存：先看本次 -r 对应的 method_dir，再在 od 下递归找，取最新修改的那个。
# 返回长度 1 的路径；找不到则 stop()。抽成函数是为了能单测（见 test/_test_only_spatial.R）。
.find_cds_cache <- function(method_dir, od, pattern = "cds_after_ordering.*\\.rds$") {
    cand <- list.files(method_dir, pattern = pattern, full.names = TRUE)
    if (length(cand) == 0)
        cand <- list.files(od, pattern = pattern, recursive = TRUE, full.names = TRUE)
    if (length(cand) == 0)
        stop(sprintf(paste0("[只跑空间图 -O] 找不到 cds_after_ordering*.rds 缓存",
                            "（找了 %s 和 %s 下面）。\n",
                            "  这个缓存是完整跑一次时由 DDRTree/orderCells 那一步写下的；\n",
                            "  请先去掉 -O 完整跑一次（或把 -r 换成已经有缓存的 ordering_method）。"),
                     method_dir, od))
    cand[order(file.mtime(cand), decreasing = TRUE)][1]
}
# 60/61/62 的 spot 直径（与 fig_marker_spatial_dim 同口径：直径 = 40 × sp_pt_size 数据像素）
sp_pt_size <- suppressWarnings(as.numeric(if (is.null(opt$sp_pt_size)) NA else opt$sp_pt_size))
if (length(sp_pt_size) != 1L || !is.finite(sp_pt_size) || sp_pt_size <= 0) sp_pt_size <- 2.5
run_log("[空间图] 60/61/62 点大小: -Z/--sp_pt_size = ", sp_pt_size, "（目标直径 ", 40 * sp_pt_size,
        " 数据像素；手工引擎按实测口径 ×0.69 折算，与 fig_marker_spatial_dim 观感一致）")

# ---- 样本顺序：-A/--sample_order（空间图切片顺序 + 分面/横轴/图例顺序）----
#   见 utils.R 的"样本（切片）顺序统一入口"：设置一次，本模块的图（State 饼图分面、
#   密度/小提琴横轴、轨迹 By_Sample 图例）与 stRNA_basic 函数库的图都按同一条顺序。
sample_order_vec <- set_sample_order(opt$sample_order)

# ---- 删除指定细胞类型：-D/--remove_celltype（逗号分隔，如 a4,a5）----
# 先用剩余细胞做拟时序分析（所有下游结果均不含被删除的细胞类型）。
# 删除参数变化时自动清理旧缓存（estimateDispersions/HVG/DEG/DDRTree 及分支分析），
# 避免沿用旧细胞集的缓存导致结果错误。
# ⚠ -O/--only_spatial 时**不清理**：它要用的正是那些缓存（清了就只能重算）。
if (isTRUE(only_spatial)) {
    .mk  <- file.path(od, ".remove_celltype")
    .old <- if (file.exists(.mk)) {
        v <- trimws(readLines(.mk, warn = FALSE)); if (length(v) > 0) v[1] else ""
    } else NA_character_
    .new <- paste(sort(unique(parse_ct_list(opt$remove_celltype))), collapse = ",")
    run_log("[模式] -O：跳过缓存失效检查（不清除 cds/HVG/DEG/DDRTree/分支缓存）；本次 -D = ",
            if (nzchar(.new)) .new else "（空）",
            if (!is.na(.old)) paste0("，缓存记录 = ", if (nzchar(.old)) .old else "（空）") else
                "，缓存目录里没有 .remove_celltype 记录")
    if (!is.na(.old) && !identical(.old, .new) && (nzchar(.old) || nzchar(.new)))
        print_with_time(paste0("[模式] ⚠ -O 本次 -D/remove_celltype（",
                               if (nzchar(.new)) .new else "空", "）与缓存生成时（",
                               if (nzchar(.old)) .old else "空",
                               "）不同：空间图用的细胞集会以缓存为准（如需按新参数重算，请去掉 -O 完整跑一次）"))
    rm(.mk, .old, .new)
} else {
sync_remove_cache(
    od = od,
    remove = opt$remove_celltype,
    cache_files = c(
        "cds_prepared*.rds",                            # estimateSizeFactors/Dispersions 缓存
        "ordering_by_*/hvg_cache.rds",                  # SCTransform/HVG 缓存
        "ordering_by_*/differentialGeneTest_cache.rds",  # DEG 缓存
        "ordering_by_*/*.cds_after_ordering.rds"         # DDRTree/orderCells 缓存
    ),
    cache_dirs = c("ordering_by_*/branch_point_*")       # 分支分析结果（BEAM/热图）
    , log_file = RUN_LOG_FILE
)
}
.ct_rm <- remove_celltypes(seu, column = column, remove = opt$remove_celltype)
seu <- .ct_rm$seu
if (length(.ct_rm$removed) > 0) {
    run_log("[细胞类型删除] 已删除 ", length(.ct_rm$removed), " 个细胞类型的细胞：",
            paste(.ct_rm$removed, collapse = ", "), "；剩余细胞 ", ncol(seu))
}
if (length(.ct_rm$removed) > 0 && !is.null(root_cell) && root_cell %in% .ct_rm$removed) {
    stop(sprintf("[细胞类型删除] root_cell '%s' 在删除列表中，请修改 -R/root_cell 或删除参数", root_cell))
}

# ============================================================================
# cds 各列的全局统一配色（cluster / labels / State / sample）
# ----------------------------------------------------------------------------
# 目的：同一个列在**所有**图里用同一套颜色（轨迹图 / 密度图 / 小提琴图 / 饼图 /
#       分支图 / 空间图），且列与列之间不共用颜色 —— 否则同一批图里分不清某个
#       蓝色到底是 State 还是 labels。
# 配色来源（红绿色盲友好；生成与校验见工作区 .gen_cvd_palette*.py / .check_palette_cvd.py）：
#   * cluster / labels  : 用户提供的固定值（下方 .cluster_color_fixed），
#                         -C/--cluster_color、-L/--label_color 可覆盖
#   * State / sample    : 从四套 TPC_PAL（GROUP+SAMPLE+CLUSTER+CELLTYPE 合并后剔除
#                         近白/近灰的"可用离散色"）里挑；State 预生成 1..6 槽（超出同规则补）
# 选色规则（保证"离散 + 容易区分"，不会出现渐变感）：
#   ① 硬排除与其它列已用颜色 ΔE00 < 10 的色（不够时 10→8→6 逐步放宽）；
#   ② 余下用"贪心最远点"挑：每次取离已选集合最远的那个 —— 所以前 k 个色永远尽量好区分；
#   ③ 色差 = CIEDE2000，并在 正常/红色盲/绿色盲 三视图下取最差值（同 .check_palette_cvd.py）。
#
# 参数（命令行；值格式 level=#RRGGBB，逗号分隔；level 可省略 → 按类别顺序对应）：
#   -c/--cluster_col    cluster 列名（默认 clusters，自动回退 seurat_clusters/leiden_0.15/cluster）
#   -p/--sample_col     sample 列名（默认 orig.ident，自动回退 sample）
#   -t/--label_col      labels/细胞类型列名（默认 labels）
#   -l/--column         分析分组列（默认 celltype → 回退 labels/cluster；可以是样本列）
#   -C/--cluster_color  cluster 列（默认 = 内置固定值）
#   -T/--state_color    State 列（默认 = 从候选离散色池挑，预生成 1..6）
#   -P/--sample_color   sample 列（默认 = 从候选离散色池挑）
#   -L/--label_color    labels / 细胞类型列（默认 = 与 cluster 列同一套颜色）
# 例：-C '0=#9467BD,1=#FEFE36' -T '#882255,#56B4E9' -P 'V6_node=#005A18'
# 结果：cds_colors$cluster / $labels / $State / $sample / $column（命名向量：level -> color）；
#       所有列都先把**默认色**定下来，再用命令行颜色按 level 覆盖：
#         * 带 level 名 → 只覆盖同名 level，名字对不上的一律丢弃；
#         * 不带名字   → 按 levels 顺序覆盖前 k 个，多出的一律丢弃；
#         * 缺的 level → 保留默认色（不会因为只给了 2 个色就把其余弄丢）。
#       levels 一律取因子的 levels（非因子按自然序），所以颜色与图例类别始终对得上。
#       $column 的取色：column 与 cluster/sample/labels 某一列同名 → 直接用那一套（同列同色）；
#       自定义列（如 celltype_annotation）→ 默认从色池挑，再用命令行给的命名配色按 level 名覆盖。
#       my_palette = cds_colors$column 那一套（轨迹/密度/小提琴/分支 jitter 都按 column 着色）。
# ============================================================================

# ---- 主题里的 TPC_PAL_*（红绿色盲友好、四套互不重复）----
if (!exists("TPC_PAL_GROUP")) {
    .theme_file <- normalizePath(file.path(SCRIPT_DIR, "..", "..", "..", "Plant_cell_Theme.R"),
                                 mustWork = FALSE)
    if (file.exists(.theme_file)) {
        tryCatch(suppressMessages(source(.theme_file, encoding = "UTF-8")),
                 error = function(e) print_with_time(paste0(
                     "[配色] 载入 Plant_cell_Theme.R 失败，使用内置兜底调色板：",
                     conditionMessage(e))))
    } else {
        print_with_time(paste0("[配色] 未找到 Plant_cell_Theme.R（", .theme_file,
                               "），使用内置兜底调色板"))
    }
    rm(.theme_file)
}
.pal_group_pool  <- if (exists("TPC_PAL_GROUP")) TPC_PAL_GROUP else
    c("#882255", "#56B4E9", "#CC79A7", "#1B9E77", "#BEBADA", "#FCCDE5",
      "#4DAF4A", "#004488", "#B4B24C", "#66C176")
.pal_sample_pool <- if (exists("TPC_PAL_SAMPLE")) TPC_PAL_SAMPLE else
    c("#005A18", "#932800", "#E5C494", "#BD9AFF", "#187B36", "#7570B3",
      "#E6AB02", "#8DACFC", "#872A37", "#F388DF", "#CD65BA", "#66A61E")
.pal_cluster_pool <- if (exists("TPC_PAL_CLUSTER")) TPC_PAL_CLUSTER else
    c("#FFD92F", "#A84297", "#66C2A5", "#004CFF", "#00796C", "#429D55",
      "#005B36", "#BC80BD", "#377EB8", "#53BFB0", "#EF4D98", "#006DF8")
.pal_celltype_pool <- if (exists("TPC_PAL_CELLTYPE")) TPC_PAL_CELLTYPE else
    c("#00584D", "#8F902A", "#4191D3", "#841D76", "#B44A02", "#E993C2",
      "#80B1D3", "#B2DF8A", "#007C54", "#984EA3", "#742C80", "#A65628")

# ---- 内置的固定 cluster 配色（用户提供；cluster 与 labels 两列共用）----
#      Cluster -> region（固定）：0 ~ "GT", 1 ~ "Xyl", 2 ~ "Phl", 3 ~ "Epi", 4 ~ "TB_EP"
.cluster_color_fixed <- c(
    '0' = '#9467BD',
    '1' = '#FEFE36',
    '2' = '#1f77b4',
    '3' = '#ff7f0e',
    '4' = '#D62728'
)

# ---- 配色小工具 ----
# 色池不够时补明暗变体（tpc_extend 来自 Plant_cell_Theme.R）
.extend_pal <- function(pal, n) {
    pal <- unname(as.character(pal))
    if (n <= 0) return(character(0))
    if (length(pal) == 0) return(rep(NA_character_, n))   # 无色源 → NA，由 .palette_for 兜底
    if (length(pal) >= n) return(pal[seq_len(n)])
    if (exists("tpc_extend")) return(as.character(tpc_extend(pal, n)))
    rep(pal, length.out = n)
}
# 类别取值顺序：因子按 levels，其余按"数字优先"自然排序；
# 再按样本顺序（-A/--sample_order）重排：名字对得上的水平按指定顺序在前，
# 其余保持原顺序 —— 这样 sample 列（或 column = 样本列）的图例 / 横轴顺序与空间图
# 的切片顺序一致（对 cluster 之类对不上的列没有任何影响）。
.cds_levels <- function(x, order = NULL) {
    if (is.factor(x)) {
        lv <- levels(x)
    } else {
        v <- unique(as.character(x)); v <- v[!is.na(v) & nzchar(v)]
        if (length(v) == 0) return(character(0))
        n <- suppressWarnings(as.numeric(v))
        lv <- if (all(!is.na(n))) v[order(n)] else sort(v)
    }
    ord <- if (is.null(order) && exists("get_sample_order", mode = "function"))
        get_sample_order() else as.character(order)
    if (length(ord) > 0) lv <- c(ord[ord %in% lv], setdiff(lv, ord))
    lv
}
# 颜色是否合法（非法值直接剔除，避免画图时才报错）
.color_ok <- function(x) vapply(x, function(c1)
    isTRUE(tryCatch({ grDevices::col2rgb(c1); TRUE }, error = function(e) FALSE)),
    logical(1))
# 解析命令行配色："a=#882255,b=#56B4E9" 或 "#882255,#56B4E9"
.parse_color_arg <- function(x, levels = NULL) {
    if (is.null(x) || length(x) == 0) return(NULL)
    s <- paste(as.character(x), collapse = ",")
    if (!nzchar(trimws(s))) return(NULL)
    p <- trimws(unlist(strsplit(s, "[,;[:space:]]+")))
    p <- p[nzchar(p)]
    if (length(p) == 0) return(NULL)
    if (any(grepl("=", p))) {
        out <- stats::setNames(trimws(sub("^[^=]*=", "", p)), trimws(sub("=.*$", "", p)))
    } else {
        out <- p
        if (!is.null(levels) && length(levels) == length(out)) names(out) <- as.character(levels)
    }
    # ⚠ 不能写成 out[!duplicated(names(out))]：位置式（无名字）时 names(out) 为 NULL →
    #   duplicated(NULL) 是 logical(0) → out[logical(0)] 直接把整串颜色清空（静默丢参数）。
    if (!is.null(names(out)) && any(nzchar(names(out)))) out <- out[!duplicated(names(out))]
    ok <- .color_ok(out)
    if (any(!ok)) print_with_time(paste0("[配色] 忽略无效颜色: ", paste(out[!ok], collapse = ", ")))
    out[ok]
}
# 命令行配色里给了名字但数据里没有该 level 时提醒（否则用户会以为“颜色不生效”是 bug）
.warn_unmatched_colors <- function(arg, levels, flag) {
    if (is.null(arg) || length(arg) == 0) return(invisible(NULL))
    nm <- names(arg); if (is.null(nm)) return(invisible(NULL))
    nm <- nm[nzchar(nm)]
    if (length(nm) == 0) return(invisible(NULL))
    lv <- as.character(levels)
    miss <- setdiff(nm, lv)
    if (length(miss) > 0)
        print_with_time(paste0("[配色] ", flag, " 里这些 level 在数据中不存在，颜色未生效：",
                               paste(miss, collapse = ", "),
                               "（实际 level：", paste(utils::head(lv, 20), collapse = ", "), "）"))
    invisible(NULL)
}

# ---- 命令行颜色合并到默认配色（按列的实际 levels）----
# levels 取自因子 levels（非因子按自然序，见 .cds_levels），上下两种情况都按它对齐：
#   ① 命令行带 level 名（level=#RRGGBB）→ 只覆盖**同名** level；名字对不上的一律丢弃（不按位置乱套）；
#   ② 命令行不带名字（#a,#b,...）→ 按 levels 顺序覆盖前 k 个，多出的一律丢弃；
#   ③ 没被覆盖到的 level → 保留默认色（cluster/labels = 内置固定色 / labels-from-cluster；
#      State/sample/自定义列 = 候选离散色池），不会因为用户只给了 2 个色就把其余弄丢。
.apply_color_arg <- function(pal, levels, arg) {
    levels <- as.character(levels)
    if (is.null(arg) || length(arg) == 0 || length(levels) == 0) return(pal)
    if (length(pal) == 0 || is.null(names(pal)))
        pal <- stats::setNames(rep(NA_character_, length(levels)), levels)
    out <- pal
    nm <- names(arg); if (is.null(nm)) nm <- rep("", length(arg))
    named <- nzchar(nm)
    if (any(named)) {                                   # ① 同名覆盖
        idx <- which(named & nm %in% levels)
        if (length(idx) > 0) out[nm[idx]] <- unname(arg[idx])
    }
    if (any(!named)) {                                  # ② 位置式覆盖前 k 个
        pos <- which(!named)
        k <- min(length(pos), length(levels))
        out[levels[seq_len(k)]] <- unname(arg[pos[seq_len(k)]])
    }
    miss <- levels[is.na(out[levels]) | !nzchar(out[levels])]   # ③ 剩余兜底（理论上不会发生）
    if (length(miss) > 0) out[miss] <- .pick_colors(miss, .cds_cvd_pool)
    out
}

# ---- 色差：CIELAB + 红绿色盲模拟 + CIEDE2000 ----
# 与工作区 .check_palette_cvd.py 同一套指标：正常 / protanopia / deuteranopia
# 三种视觉下各算一次 CIEDE2000，取**最小值**（>=10 很清楚，>=5 能看出不同）
.srgb_to_lin <- function(v) ifelse(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055)^2.4)
.lin_to_srgb <- function(v) {
    v <- pmin(pmax(as.numeric(v), 0), 1)
    ifelse(v <= 0.0031308, 12.92 * v, 1.055 * v^(1 / 2.4) - 0.055)
}
# 线性 sRGB -> CIELAB(D65)
.lin_to_lab <- function(lin) {
    xyz <- matrix(c(0.4124564, 0.3575761, 0.1804375,
                    0.2126729, 0.7151522, 0.0721750,
                    0.0193339, 0.1191920, 0.9503041), nrow = 3, byrow = TRUE) %*% as.numeric(lin)
    xyz <- as.numeric(xyz) / c(0.95047, 1, 1.08883)
    f <- function(t) ifelse(t > (6/29)^3, t^(1/3), t/(3 * (6/29)^2) + 4/29)
    fv <- f(xyz)
    c(116 * fv[2] - 16, 500 * (fv[1] - fv[2]), 200 * (fv[2] - fv[3]))
}
# 红绿色盲（Viénot/Brettel 线性近似）
.cvd_mats <- list(
    protanopia   = matrix(c(0.56667, 0.43333, 0, 0.55833, 0.44167, 0,
                            0, 0.24167, 0.75833), nrow = 3, byrow = TRUE),
    deuteranopia = matrix(c(0.625, 0.375, 0, 0.7, 0.3, 0, 0, 0.3, 0.7),
                          nrow = 3, byrow = TRUE)
)
.color_lab <- function(hex, view = "normal") {
    lin <- .srgb_to_lin(grDevices::col2rgb(hex) / 255)
    if (view %in% names(.cvd_mats)) lin <- .srgb_to_lin(.lin_to_srgb(.cvd_mats[[view]] %*% lin))
    .lin_to_lab(lin)
}
# CIEDE2000 色差
.de00 <- function(lab1, lab2) {
    L1 <- lab1[1]; a1 <- lab1[2]; b1 <- lab1[3]
    L2 <- lab2[1]; a2 <- lab2[2]; b2 <- lab2[3]
    C1 <- sqrt(a1^2 + b1^2); C2 <- sqrt(a2^2 + b2^2)
    Cb <- (C1 + C2) / 2
    G  <- if (Cb > 0) 0.5 * (1 - sqrt(Cb^7 / (Cb^7 + 25^7))) else 0.5
    a1p <- (1 + G) * a1; a2p <- (1 + G) * a2
    C1p <- sqrt(a1p^2 + b1^2); C2p <- sqrt(a2p^2 + b2^2)
    h1p <- if (C1p > 0) (atan2(b1, a1p) * 180 / pi) %% 360 else 0
    h2p <- if (C2p > 0) (atan2(b2, a2p) * 180 / pi) %% 360 else 0
    dLp <- L2 - L1; dCp <- C2p - C1p
    dhp <- 0
    if (C1p * C2p > 0) {
        dhp <- h2p - h1p
        if (dhp > 180) dhp <- dhp - 360 else if (dhp < -180) dhp <- dhp + 360
    }
    dHp <- 2 * sqrt(C1p * C2p) * sin(dhp * pi / 360)
    Lbp <- (L1 + L2) / 2; Cbp <- (C1p + C2p) / 2
    if (C1p * C2p > 0) {
        hbp <- (h1p + h2p) / 2
        if (abs(h1p - h2p) > 180) hbp <- hbp + (if (hbp < 180) 180 else -180)
    } else {
        hbp <- h1p + h2p
    }
    T <- 1 - 0.17 * cos((hbp - 30) * pi / 180) + 0.24 * cos(2 * hbp * pi / 180) +
         0.32 * cos((3 * hbp + 6) * pi / 180) - 0.20 * cos((4 * hbp - 63) * pi / 180)
    dtheta <- 30 * exp(-((hbp - 275) / 25)^2)
    Rc <- if (Cbp > 0) 2 * sqrt(Cbp^7 / (Cbp^7 + 25^7)) else 0
    Sl <- 1 + (0.015 * (Lbp - 50)^2) / sqrt(20 + (Lbp - 50)^2)
    Sc <- 1 + 0.045 * Cbp
    Sh <- 1 + 0.015 * Cbp * T
    Rt <- -sin(2 * dtheta * pi / 180) * Rc
    sqrt((dLp / Sl)^2 + (dCp / Sc)^2 + (dHp / Sh)^2 + Rt * (dCp / Sc) * (dHp / Sh))
}
# 两个颜色"看起来有多不像"：三视图 ΔE00 取最小（越小越容易看混）
.color_de <- function(c1, c2) {
    tryCatch(min(vapply(c("normal", "protanopia", "deuteranopia"), function(v)
        .de00(.color_lab(c1, v), .color_lab(c2, v)), numeric(1))),
        error = function(e) 99)
}
# 能不能当"离散分类色"：别太白（白底上看不见）/太黑/太灰（与 .gen_cvd_palette*.py 同一尺度）
.color_usable <- function(hex) {
    lab <- tryCatch(.color_lab(hex), error = function(e) NULL)
    if (is.null(lab)) return(FALSE)
    L <- lab[1]; C <- sqrt(lab[2]^2 + lab[3]^2)
    is.finite(L) && L >= 18 && L <= 82 && C >= 12
}
# ---- 候选池：四套 TPC_PAL 合并 + 只留"可用离散色" ----
.cds_pool_raw <- unique(c(.pal_group_pool, .pal_sample_pool,
                          .pal_cluster_pool, .pal_celltype_pool))
.cds_cvd_pool <- .cds_pool_raw[vapply(.cds_pool_raw, .color_usable, logical(1))]
if (length(.cds_cvd_pool) == 0) .cds_cvd_pool <- .cds_pool_raw

# 从色池挑 n 个"彼此最不像"的颜色（贪心最远点，与 .gen_cvd_palette*.py 同思路）：
#   ① 先排除与 used（别的列已用颜色）ΔE00 < min_de 的色（不够就 10→8→6 逐步放宽）；
#   ② 再每次取"离已选集合最近距离最大"的那个 —— 前 k 个色永远尽量好区分（不会出现渐变感）。
.distinct_from <- function(pool, n, used = character(0), min_de = 10) {
    pool <- unique(unname(as.character(pool)))
    used <- unique(unname(as.character(used)))
    if (n <= 0 || length(pool) == 0) return(character(0))
    cand <- pool
    if (length(used) > 0) {
        for (thr in c(min_de, min_de * 0.8, min_de * 0.6, 0)) {
            cand <- pool[vapply(pool, function(a)
                all(vapply(used, function(b) .color_de(a, b) >= thr, logical(1))),
                logical(1))]
            if (length(cand) >= n) break
        }
        if (length(cand) < n)
            print_with_time(paste0("[配色] 与其它列相近的色无法完全避开（可用 ", length(cand),
                                   " 个 / 需要 ", n, " 个），已尽量挑最不像的组合"))
    }
    sel <- character(0)
    while (length(sel) < n && length(cand) > 0) {
        sc <- if (length(sel) == 0) {
            if (length(used) == 0) rep(1, length(cand)) else
                vapply(cand, function(a)
                    min(vapply(used, function(b) .color_de(a, b), numeric(1))), numeric(1))
        } else {
            vapply(cand, function(a)
                min(vapply(sel, function(b) .color_de(a, b), numeric(1))), numeric(1))
        }
        j <- which.max(sc)
        sel <- c(sel, cand[j]); cand <- cand[-j]
    }
    sel
}
# 为 levels 定色：
#   ① 池里带名字且能对上 levels → 按名字取（用户 -C/-T/-P/-L 指定的颜色优先）；
#   ② 其余：greedy = TRUE（默认色池）用 .distinct_from() 挑"彼此最远"的；
#           greedy = FALSE（用户自己给的配色）按给定顺序取，不重排；
#   ③ 还不够就从 extra_pool（四套 TPC_PAL 合并的可用离散色）继续挑；
#   ④ 仍不够才用明暗变体（并告警：类别太多时颜色会不够离散）
.pick_colors <- function(levels, pool, used = character(0), min_de = 10,
                         extra_pool = .cds_cvd_pool, greedy = TRUE) {
    levels <- as.character(levels); n <- length(levels)
    if (n == 0) return(stats::setNames(character(0), character(0)))
    nm   <- names(pool)                  # ⚠ as.character() 会丢掉 names，先取
    pool <- unname(as.character(pool))
    out  <- stats::setNames(rep(NA_character_, n), levels)
    if (!is.null(nm) && any(nm %in% levels)) {
        m <- match(levels, nm)
        out[!is.na(m)] <- pool[m[!is.na(m)]]
        pool <- pool[is.na(match(nm, levels))]
    }
    rest <- levels[is.na(out)]
    if (length(rest) > 0) {
        used2 <- unique(c(used, out[!is.na(out)]))
        cand  <- if (isTRUE(greedy)) .distinct_from(pool, length(rest), used2, min_de)
                 else pool[seq_len(min(length(rest), length(pool)))]
        need  <- length(rest) - length(cand)
        if (need > 0 && !is.null(extra_pool) && length(extra_pool) > 0) {
            cand <- c(cand, .distinct_from(extra_pool, need, unique(c(used2, cand)), min_de))
            need <- length(rest) - length(cand)
        }
        if (need > 0) {
            print_with_time(paste0("[配色] 色池不足，", need,
                                   " 个类别只能用明暗变体（类别太多时颜色会不够离散）"))
            cand <- c(cand, .extend_pal(c(pool, extra_pool), need))
        }
        out[rest] <- cand[seq_along(rest)]
    }
    out
}
# 按 levels 取色；pal 里缺的 level 用 hue_pal 兜底（保证不会出现灰色 NA 点）
.palette_for <- function(pal, levels) {
    levels <- as.character(levels)
    if (length(levels) == 0) return(stats::setNames(character(0), character(0)))
    if (is.null(pal) || length(pal) == 0)
        return(stats::setNames(scales::hue_pal(l = 65, c = 100)(length(levels)), levels))
    hit <- pal[levels]
    miss <- is.na(hit) | !nzchar(hit)
    if (any(miss)) hit[miss] <- scales::hue_pal(l = 65, c = 100)(sum(miss))
    stats::setNames(unname(hit), levels)
}
# 生成离散 color/fill 标度（pal 为空返回 NULL，调用方走原逻辑）
.pal_scale <- function(pal, levels, aesthetic = "colour") {
    if (is.null(pal) || length(pal) == 0) return(NULL)
    vals <- .palette_for(pal, levels)
    if (length(vals) == 0) return(NULL)
    if (identical(aesthetic, "fill")) scale_fill_manual(values = vals)
    else scale_color_manual(values = vals)
}

# ---- 1) cluster / labels（用户提供的固定值，两列共用）----
# cluster 列已在上面按 -c/--cluster_col 解析成 cluster_col_name（见"列名"段）
.cluster_cols_arg <- .parse_color_arg(opt$cluster_color)
.pal_cluster_base <- .cluster_color_fixed           # 默认色（无 -C 时）
lv_cluster <- if (!is.na(cluster_col_name)) .cds_levels(seu@meta.data[[cluster_col_name]]) else character(0)
lv_labels  <- if (!is.na(label_col_name)) .cds_levels(seu@meta.data[[label_col_name]]) else character(0)
# 默认按固定值定色，再用 -C 按 level 名/位置覆盖（多余的丢、缺的保持默认）
pal_cluster <- .apply_color_arg(.pick_colors(lv_cluster, .pal_cluster_base, greedy = FALSE),
                                lv_cluster, .cluster_cols_arg)
.warn_unmatched_colors(.cluster_cols_arg, lv_cluster, "-C/--cluster_color")

# labels 列默认与 cluster 列同色：labels 由 cluster 归并而来时，按"该 label 里最常见的
# cluster"取色 → 同一细胞类型在 cluster 图与 label 图里颜色一致；对不上时按类别顺序取色。
.labels_from_cluster <- function(obj, label_col, cluster_col, pal, levels) {
    n <- length(levels)
    # 对应不上时：保持给定配色的顺序（用户给的色不该被重排），不够的从候选池补
    positional <- function() .pick_colors(levels, pal, greedy = FALSE)
    if (n == 0) return(stats::setNames(character(0), character(0)))
    if (length(pal) < n || is.na(cluster_col) || identical(label_col, cluster_col))
        return(positional())
    clu <- as.character(obj@meta.data[[cluster_col]])
    lv_c <- .cds_levels(clu)
    cmap <- if (!is.null(names(pal)) && all(lv_c %in% names(pal))) pal[lv_c]
            else if (length(pal) >= length(lv_c)) stats::setNames(.extend_pal(unname(pal), length(lv_c)), lv_c)
            else return(positional())
    base <- cmap[clu]
    lab  <- as.character(obj@meta.data[[label_col]])
    out <- vapply(levels, function(L) {
        v <- base[lab == L]; v <- v[!is.na(v)]
        if (length(v) == 0) return(NA_character_)
        names(sort(table(v), decreasing = TRUE))[1]
    }, character(1))
    if (any(is.na(out)) || anyDuplicated(out) > 0) return(positional())
    stats::setNames(out, levels)
}
.labels_cols_arg <- .parse_color_arg(opt$label_color)
# labels 的色源：优先"cluster 列实际用的那套"（含按名字对应），没有 cluster 列时用固定值
.pal_label_src <- if (length(pal_cluster) > 0) pal_cluster else .pal_cluster_base
# 默认按 cluster 归并关系定色，再用 -L 按 level 名/位置覆盖（多余的丢、缺的保持默认）
pal_labels <- if (length(lv_labels) > 0) {
    .apply_color_arg(.labels_from_cluster(seu, label_col_name, cluster_col_name,
                                          .pal_label_src, lv_labels),
                     lv_labels, .labels_cols_arg)
} else {
    character(0)
}
.warn_unmatched_colors(.labels_cols_arg, lv_labels, "-L/--label_color")

# ---- 2) sample：默认从候选离散色池挑（避开 cluster/labels 已用色），再用 -P 覆盖 ----
.sample_cols_arg <- .parse_color_arg(opt$sample_color)
lv_sample <- if (!is.na(sample_col_name)) .cds_levels(seu@meta.data[[sample_col_name]]) else character(0)
.used_1 <- unique(c(unname(pal_cluster), unname(pal_labels)))
pal_sample <- .apply_color_arg(
    if (length(lv_sample) == 0) character(0)
    else .pick_colors(lv_sample, .cds_cvd_pool, used = .used_1),
    lv_sample, .sample_cols_arg)
.warn_unmatched_colors(.sample_cols_arg, lv_sample, "-P/--sample_color")

# ---- 3) State：同样从候选离散色池挑，避开前面三列已用的颜色 ----
# State 是 monocle 跑完 orderCells 才有的列，这里先把 1..N 的颜色定下来
# （N 默认 6 = 常见 State 数，前 6 个色都经过"两两最远"挑选；真实 State 更多时
#   由 .cds_pal() 按同一套规则继续补，不会退回随手 hue_pal）
.state_slots <- 6L
.state_cols_arg <- .parse_color_arg(opt$state_color)
lv_state_slots <- if ("State" %in% colnames(seu@meta.data)) .cds_levels(seu@meta.data[["State"]]) else as.character(seq_len(.state_slots))
.used_2 <- unique(c(.used_1, unname(pal_sample)))
pal_state <- .apply_color_arg(
    .pick_colors(lv_state_slots, .cds_cvd_pool, used = .used_2),
    lv_state_slots, .state_cols_arg)
.warn_unmatched_colors(.state_cols_arg, lv_state_slots, "-T/--state_color")

# column（分析分组列）用哪套颜色：
#   与 cluster / sample / label 某一列同名 → 直接用那一套（保证"同列同色"）；
#   都不是（自定义列，如 celltype_annotation）→ **先按 level 名套用命令行给的 -C/-L/-T/-P 颜色**
#   （用户明确写了 GT=#9467BD 就该生效，否则会出现“参数颜色不匹配”的观感），
#   没套上的 level 再从候选池挑、并避开前面所有列已用的颜色。
.cds_key_of <- function(col) {
    keys <- c(cluster = cluster_col_name, sample = sample_col_name, labels = label_col_name)
    hit <- names(keys)[!is.na(keys) & keys == col]
    if (length(hit) > 0) hit[1] else "column"
}
# 命令行给过的 level->color（按名字，去重保留先出现的：-C > -L > -P > -T）
.pal_user_named <- local({
    ps <- list(.cluster_cols_arg, .labels_cols_arg, .sample_cols_arg, .state_cols_arg)
    ps <- Filter(function(z) !is.null(z) && length(z) > 0 && !is.null(names(z)) && any(nzchar(names(z))), ps)
    if (length(ps) == 0) NULL else {
        ac <- unlist(ps, use.names = TRUE)
        ac[!duplicated(names(ac))]
    }
})
.col_key  <- .cds_key_of(column)
lv_column <- if (!is.na(column)) .cds_levels(seu@meta.data[[column]]) else character(0)
.used_col <- unique(unname(c(pal_cluster, pal_labels, pal_sample, pal_state)))
pal_column <- if (identical(.col_key, "column"))
    .apply_color_arg(.pick_colors(lv_column, .cds_cvd_pool, used = .used_col),
                     lv_column, .pal_user_named) else character(0)
if (identical(.col_key, "column") && length(pal_column) > 0 && !is.null(.pal_user_named)) {
    .hit_col <- intersect(names(.pal_user_named), lv_column)
    if (length(.hit_col) > 0)
        print_with_time(paste0("[配色] column=", column, " 有 ", length(.hit_col),
                               " 个 level 直接套用了命令行配色：",
                               paste(sprintf("%s=%s", .hit_col, unname(pal_column[.hit_col])), collapse = ", ")))
    rm(.hit_col)
}
# 命令行命名配色里如果某个 level 名在所有列里都不存在 → 明确提示（多半是名字写错/对象换了）
.dead_names <- setdiff(names(.pal_user_named),
                       unique(c(lv_cluster, lv_labels, lv_sample, lv_state_slots, lv_column)))
if (length(.dead_names) > 0)
    print_with_time(paste0("[配色] 命令行配色里这些 level 名在所有列中都不存在，未生效：",
                           paste(.dead_names, collapse = ", ")))
rm(.dead_names)

cds_colors <- list(cluster = pal_cluster, labels = pal_labels,
                   sample = pal_sample, State = pal_state)
cds_colors$column <- if (identical(.col_key, "column")) pal_column else cds_colors[[.col_key]]

# 已被占用的颜色（超出预生成槽位时补色要避开它们）
.cds_used <- unique(unname(c(pal_cluster, pal_labels, pal_sample, pal_state, pal_column)))
# 按列取色：预生成槽位不够时，用同一套池/避让规则补（而不是随便 hue_pal）
.cds_pal <- function(col, levels) {
    pal <- cds_colors[[col]]
    levels <- as.character(levels)
    if (is.null(pal) || length(pal) == 0 || length(levels) == 0) return(pal)
    miss <- setdiff(levels, names(pal))
    if (length(miss) > 0) {
        print_with_time(paste0("[配色] ", col, " 有 ", length(miss),
                               " 个类别超出预生成槽位（", length(pal), " 个），按同一套规则补色"))
        pal <- c(pal, .pick_colors(miss, .cds_cvd_pool, used = .cds_used))
    }
    pal
}

# ---- 兼容旧变量：color_list（assign_colors）+ my_palette（labels 列）----
# assign_colors 仍保留（group 等列还有别处用），但 cluster/celltype/sample 三列改用上面的统一配色
color_list <- assign_colors(
    seu,
    sample_col = sample_col_name,
    group_col  = "group",
    cluster_col = cluster_col_name,
    celltype_col = label_col_name
)
color_list$cluster  <- cds_colors$cluster
color_list$celltype <- cds_colors$labels
color_list$sample   <- cds_colors$sample
# my_palette = column（分析分组列）那一套颜色：轨迹图 By_<column> / 密度图 / 小提琴图 /
# 分支 jitter 都按 column 着色，所以这里必须用 column 对应的配色（而不是固定用 labels 那套）
my_palette <- .cds_pal(.col_key, lv_column)
if (length(my_palette) == 0)
    my_palette <- if (length(cds_colors$labels) > 0) cds_colors$labels else color_celltype_40

# 打印（逗号分隔那一行可直接复制给 -C/-T/-P/-L）
print_with_time("[配色] cds 各列全局统一配色（列内一致、列间自动避开相近色、红绿色盲友好）")
for (.nm in names(cds_colors)) {
    .pl <- cds_colors[[.nm]]
    if (length(.pl) == 0) next
    cat("  ", .nm, " (", length(.pl), "): ", paste(unname(.pl), collapse = ","), "\n", sep = "")
}
suppressWarnings(rm(list = c(".nm", ".pl", ".used_1", ".used_2", ".pal_label_src",
                            ".cluster_cols_arg", ".labels_cols_arg",
                            ".sample_cols_arg", ".state_cols_arg",
                            ".pal_user_named", ".used_col")))


# ---- 空间转录组个性化绘图：载入 stRNA_basic 函数库（-S FALSE 可关；无坐标自动跳过）----
# 会在 od/ordering_by_*/ 下额外输出 60~65 号图：
#   60 伪时序空间图 / 61 细胞类型空间图 / 62 State 空间图
#   63 伪时序梯度流场图（箭头 = pseudotime 增大方向）/ 64 网格平滑伪时序
#   65 伪时序空间自相关（Moran's I / Geary's C + 置换检验 + Moran 散点图 + csv）
sp_init(lib = opt$strna_basic, enabled = opt$spatial)

ordering_method <- "HVG"
if(!is.null(opt$ordering_method)){
    ordering_method <- opt$ordering_method
}
ordering_methods <- unique(
    trimws(
        unlist(
            strsplit(
                ordering_method,
                ","
            )
        )
    )
)
print(ordering_methods)
run_log("[方法] 本次将依次运行: ", paste(ordering_methods, collapse = ", "))
if (!"DEG" %in% ordering_methods) {
  run_log("[提示] -r 未包含 DEG → 不会输出「按 column=", column,
          " 分组」的分组间差异基因表 differentialGeneTest.txt",
          "（轨迹图/密度图/BEAM/空间图不受影响）；",
          "若本次想看的是分组间（如不同 sample）的差异基因，请把 -r 写成 DEG 或 HVG,DEG。")
}
valid_methods <- c(
    "HVG",
    "dispersion",
    "DEG"
)
if(any(!ordering_methods %in% valid_methods)){
    stop(
        paste0(
            "Unsupported ordering_method: ",
            paste(
                ordering_methods[
                    !ordering_methods %in%
                    valid_methods
                ],
                collapse=","
            )
        )
    )
}
extra_genes <- if (is.null(opt$extra_genes)) NULL else opt$extra_genes
# ---- 基因集文件（-G/--gene_set）：只出"关键基因动态表达图"，不参与排序基因/轨迹推断 ----
gene_set_file <- if (is.null(opt$gene_set)) NULL else opt$gene_set
if (!is.null(gene_set_file) && !nzchar(gene_set_file)) gene_set_file <- NULL
if (!is.null(gene_set_file) && !file.exists(gene_set_file)) {
    warning(sprintf("[monocle2.R] gene_set 文件不存在，忽略: %s", gene_set_file))
    gene_set_file <- NULL
}
n_ordering_genes <- ifelse(is.null(opt$n_ordering_genes), 1000, as.integer(opt$n_ordering_genes))


# 输入 rds 已按 celltype 处理, 不再降采样
#
print_with_time(paste0("seurat cell number: ",ncol(seu)))

# ---- 缓存：已构建的 cds（含 estimateSizeFactors + estimateDispersions + detectGenes） ----
# estimateDispersions 最耗时；cds_prepared.rds 存在则直接读取，跳过重复计算
# ⚠ -O/--only_spatial 时整块跳过：空间图不需要 cds（Pseudotime/State 从 cds 缓存读）。
if (isTRUE(only_spatial)) {
  cds <- NULL
  expressed_genes <- character(0)
  run_log("[模式] -O：跳过 cds 构建（estimateSizeFactors/estimateDispersions/detectGenes）")
} else {
cds_prepared_rds <- file.path(od, "cds_prepared.rds")
if (file.exists(cds_prepared_rds)) {
  print_with_time(paste("Loaded prepared cds, skip estimateDispersions:", cds_prepared_rds))
  cds <- readRDS(cds_prepared_rds)
  run_log("[cds] 复用缓存（跳过 estimateDispersions）：", cds_prepared_rds)
} else {
  run_log("[cds] 正在构建 CellDataSet（estimateSizeFactors + estimateDispersions + detectGenes）…")
  # 提取表达矩阵
  expression_data <- get_assay_data(seu, assay = assay_type, slot = 'counts')

  # 提取细胞元数据
  cell_metadata <- seu@meta.data
  # 提取基因信息
  gene_annotation <- data.frame(gene_short_name = rownames(expression_data),row.names = rownames(expression_data))
  # 创建 CellDataSet 对象
  # 官方文档要求：estimateSizeFactors()/estimateDispersions() 仅对
  #   negbinomial()/negbinomial.size() 的 expressionFamily 可用。
  # newCellDataSet 的默认 expressionFamily 就是 VGAM::negbinomial.size()，
  # 此处显式写出与文档完全一致（数据为 counts 时用 negbinomial.size()）。
  cds <- newCellDataSet(expression_data,
                          phenoData = new("AnnotatedDataFrame", data = cell_metadata),
                          featureData = new("AnnotatedDataFrame", data = gene_annotation),
                          lowerDetectionLimit = 0.1,
                          expressionFamily = negbinomial.size())
  cds <- estimateSizeFactors(cds)
  # estimateDispersions 依赖 dplyr 已删除的 select_/group_by_（由 pipeline_common.R 的
  # patch_dplyr_underscore_verbs 补丁恢复）。失败时直接打印真实错误消息再退出（避免被
  # options(error) 吞掉消息）；dispersion / dispersionTable 方法依赖此步。
  cds <- tryCatch(
    estimateDispersions(cds),
    error = function(e) {
      run_log("[ERROR] estimateDispersions 失败：", conditionMessage(e))
      cat("\n[monocle2.R] estimateDispersions 失败：\n",
          conditionMessage(e),
          "\n（estimateSizeFactors 已在上一步调用、expressionFamily 为 negbinomial.size()，均已满足官方文档要求。\n",
          "  真实错误来自 estimateDispersions 内部（最可能：Parametric dispersion fit failed——\n",
          "  大样本拟合不收敛；或 dplyr 补丁未生效导致的 select_/group_by_ 报错）。\n",
          "  请把上方红字错误消息发回来以便进一步定位。\n",
          "  若确为 Parametric dispersion fit failed：可尝试降低 n_ordering_genes（如 1000→500）或\n",
          "  对 dispersion 方法用更小的 min_cells_detected（estimateDispersions(..., min_cells_detected)）。\n",
          sep = "")
      quit(save = "no", status = 1)
    }
  )
  cds <- detectGenes(cds,min_expr=0.1)
  saveRDS(cds, cds_prepared_rds)
  print_with_time(paste("Saved prepared cds:", cds_prepared_rds))
  run_log("[cds] 构建完成并缓存：", cds_prepared_rds)
}
expressed_genes = row.names(subset(fData(cds),num_cells_expressed >= 10))
}   # end of: !only_spatial（cds 构建块）
#--------------------------------------
#Ordering genes selection - 批量运行所有方法
#c("HVG", "dispersion", "DEG")
#--------------------------------------
for(gene_method in ordering_methods){
  method_dir <- file.path(od, paste0("ordering_by_", gene_method))
  mk_folder(method_dir)
  reset_out_seq()   # 每个 ordering_by_* 目录内独立编号
  cat("\n", strrep("=", 60), "\n", sep="")
  cat("Ordering Method:", gene_method, "→", method_dir, "\n")
  cat(strrep("=", 60), "\n")
  run_log("--- ordering_by_", gene_method, " 开始（", method_dir, "）---")
  cds_temp <- NULL
  if (isTRUE(only_spatial)) {
    # ====================== -O：只跑第 7 步 ======================
    # 从已有缓存读回“已完成 orderCells 的 cds”（里面就有 Pseudotime / State），
    # 不再跑选基因 / DDRTree / 主流程图 / 分支分析。
    .cache   <- .find_cds_cache(method_dir, od)
    cds_temp <- readRDS(.cache)
    run_log("[模式] -O：复用 cds 缓存 ", .cache, "（", ncol(cds_temp), " 个细胞；",
            "Pseudotime/State/Pseudotime 直接取自缓存，不重算）")
    if (!startsWith(normalizePath(.cache, mustWork = FALSE),
                    normalizePath(method_dir, mustWork = FALSE)))
      run_log("[模式] ⚠ -O 找到的缓存不在本次 -r 对应的目录（", method_dir,
              "）下：本次 60~65 图会写进 ", method_dir, "，但拟时序/State 取自上面那个缓存；",
              "若想写到缓存所在目录，请把 -r 改成对应的 ordering_method")
    rm(.cache)
  } else {
  # ====================== 1. 选择 Ordering Genes ======================
  if(gene_method == "HVG"){
      # ==================== 重新计算 HVG（输入 rds 已按 celltype 处理, 不再降采样, 直接用 seu） ====================
      # SCTransform 最耗时；hvg_cache.rds 存在则直接读取，跳过 SCTransform
      hvg_cache <- file.path(method_dir, "hvg_cache.rds")
      if (file.exists(hvg_cache)) {
        print_with_time(paste("Loaded HVG cache:", hvg_cache))
        hvgs <- readRDS(hvg_cache)
        run_log("[HVG] 复用缓存：(跳过 SCTransform) ", hvg_cache)
      } else {
        print_with_time("Re-calculating HVG on Seurat object (seu)...")
        run_log("[HVG] 跑 SCTransform（variable.features.n = ", n_ordering_genes,
                "；这一步最耗时，日志会停在这里一段时间）…")
        # 注意：不设置 options(Seurat.object.assay.version="v4")——SeuratObject>=5.0.0 中
        #   GetAssayData(slot=) 已 defunct，强制 v4 会让 SCTransform 内部调用 slot 而报错。
        # 在 seu 上重新找 HVG（用局部副本, 避免影响后续 seu 使用）
        seu_hvg <- seu
        # ⚠ 不能硬编码 "RNA"：-a/--assay 可能是 "Spatial" 等（stRNA 对象常见），
        #   对象里没有 "RNA" 时 DefaultAssay(seu_hvg) <- "RNA" 会报
        #   match.arg: 'arg' should be “Spatial”。这里按对象实际 assay 解析。
        hvg_assay <- if (assay_type %in% Seurat::Assays(seu_hvg)) assay_type
                     else resolve_assay(seu_hvg, assay_type)
        if (is.null(hvg_assay))
          stop("[HVG] 输入对象中没有任何 assay，无法计算高变基因")
        print_with_time(sprintf("[HVG] 使用 assay '%s'（对象 assay: %s）",
                                hvg_assay, paste(Seurat::Assays(seu_hvg), collapse = ", ")))
        DefaultAssay(seu_hvg) <- hvg_assay
        # Seurat 5 读取旧版(v4) RDS 时 assay 仍是 Assay 类；此时会派发到
        #   SCTransform.Assay，其内部调用 GetAssayData(slot=)（SeuratObject>=5 已 defunct）。
        # 故先将 assay 转为 Assay，不用Seurat 5.3（layer接口存在bug），使用Seurat 5.1.0分析。
        if (inherits(seu_hvg[[hvg_assay]], "Assay5") && !inherits(seu_hvg[[hvg_assay]], "Assay")) {
          print_with_time(paste0("Converting assay '", hvg_assay, "' to Assay for SCTransform compatibility..."))
          seu_hvg[[hvg_assay]] <- as(seu_hvg[[hvg_assay]], "Assay")
        }
        # 先标准化（强烈推荐）；高变基因数按 n_ordering_genes 截取，控制下游规模
        # ⚠ SCTransform.Seurat 的 assay 形参默认写死 "RNA"（Seurat 5.0.x 实测），
        #   所以必须显式传 assay = hvg_assay；否则在只有 "Spatial" assay 的对象上
        #   报 "'RNA' not found in this Seurat object"。
        # ⚠ 内存/耗时：本脚本只需要 VariableFeatures()（seu_hvg 是局部副本，用完即弃），
        #   所以关掉三个"全基因级"的大矩阵：
        #     conserve.memory = TRUE        → 不生成 全基因 x 全细胞 的 residual 矩阵
        #     return.only.var.genes = TRUE  → scale.data 只保留高变基因
        #     do.correct.umi = FALSE        → 不再算一遍校正后的 counts（又一份全矩阵）
        #   旧参数（conserve.memory=FALSE + return.only.var.genes=FALSE）会在
        #   "Determine variable features" 之后对**全部基因**做 clip + ScaleData：
        #   22670 x 11254 时就是 2 GB 稠密矩阵的多次拷贝（本机同一份代码实测
        #   SCT scale.data = 全部基因 4000x1500；新参数只有 500x1500），
        #   极易把服务器拖进 swap —— 表现就是十几小时不出结果、也不写任何文件。
        #   实测（Seurat 5.0.1，小数据）：两套参数的 VariableFeatures 完全一致。
        sct_method <- tryCatch(utils::getS3method("SCTransform", "Seurat"),
                               error = function(e) NULL)
        sct_args <- list(object = seu_hvg,
                         variable.features.n = as.integer(n_ordering_genes),
                         return.only.var.genes = TRUE,
                         conserve.memory = TRUE,
                         do.correct.umi = FALSE,
                         verbose = TRUE)
        if (!is.null(sct_method)) {
          fml <- names(formals(sct_method))
          sct_args$assay <- hvg_assay          # 见上：默认值是 "RNA"，必须显式传
          if (!"..." %in% fml)                 # 形参不全的版本，只保留认识的参数
            sct_args <- sct_args[names(sct_args) %in% fml]
        }
        seu_hvg <- do.call(SCTransform, sct_args)
        hvgs <- VariableFeatures(seu_hvg)
        saveRDS(hvgs, hvg_cache)
        run_log("[HVG] SCTransform 完成：", length(hvgs), " 个高变基因（缓存 ", hvg_cache, "）")
      }
      # 导入到 cds 对象
      fData(cds)$vst.variable <- rownames(fData(cds)) %in% hvgs
      order_gene <- rownames(fData(cds)[fData(cds)$vst.variable == TRUE, ])
      order_gene <- intersect(order_gene, expressed_genes)
      cat("HVG genes selected:", length(order_gene), "\n")
  } else if(gene_method == "dispersion"){
      # 防御：若顶部 estimateDispersions 未成功存储模型（如被跳过），这里立即重估
      if (is.null(cds@dispFitInfo[["blind"]])) {
        print_with_time("Dispersion model missing; estimating dispersions now...")
        cds <- estimateDispersions(cds)
      }
      disp_table <- dispersionTable(cds)
      write.table(disp_table, file.path(method_dir, ofile("dispersionTable", ".txt")),
                  sep="\t", quote=FALSE, row.names=FALSE)
      # 判据只用 mean_expression / dispersion_empirical / dispersion_fit，
      # 而 dispersion 模型是 "blind"（对分组完全盲，dispFitInfo[["blind"]]）→
      # 本方法与 column（细胞类型 / 样本 / 组织）无关，用哪个分组结果都一样。
      cand <- subset(disp_table,
                     mean_expression >= 0.1 &
                     dispersion_empirical >= dispersion_fit)
      order_gene <- cand$gene_id
      order_gene <- intersect(order_gene, expressed_genes)
      cat("Dispersion genes selected:", length(order_gene), "\n")
      if (nrow(cand) > 0) {
        run_log("[dispersion] 满足判据(mean>=0.1 & empirical>=fit)的基因 ", nrow(cand),
                " 个；dispersion_empirical ",
                signif(min(cand$dispersion_empirical), 3), " ~ ",
                signif(max(cand$dispersion_empirical), 3),
                "（中位 ", signif(stats::median(cand$dispersion_empirical), 3), "）。",
                "本方法不看 column/分组（blind dispersion），选的是全局高离散基因。")
      } else {
        run_log("[dispersion] ⚠ 没有任何基因满足判据（mean_expression>=0.1 且 empirical>=fit）→ ",
                "ordering genes 为空，DDRTree 会失败。请检查表达矩阵是否已 log/是否正确取到 counts。")
      }
      if (nrow(cand) > n_ordering_genes) {
        run_log("[dispersion] 注意：候选 ", nrow(cand), " 个 > n_ordering_genes(",
                n_ordering_genes, ")，会被 head() 截断，而 dispersionTable 的行序不是按离散度排序的",
                "→ 实际用的是「满足判据的前 ", n_ordering_genes,
                " 个」而不是「最离散的前 ", n_ordering_genes,
                " 个」；若想要按离散度取 top N，请告知（排序后再截断）。")
      }
  } else if(gene_method == "DEG"){
      # differentialGeneTest 最耗时（逐基因 GLM 拟合）；缓存 rds 存在则直接读取
      deg_cache <- file.path(method_dir, "differentialGeneTest_cache.rds")
      if (file.exists(deg_cache)) {
        print_with_time(paste("Loaded differentialGeneTest cache:", deg_cache))
        diff_test <- readRDS(deg_cache)
        run_log("[DEG] 复用缓存：", deg_cache)
      } else {
        run_log("[DEG] differentialGeneTest(~", column,
                ") 开始（逐基因 GLM，最耗时；请求 cores=", mc_cores,
                if (mc_cores < n_workers) paste0("，PSOCK 预检失败已降级（-j=", n_workers, "）") else "",
                "）…")
        diff_test <- tryCatch(
          run_with_cores("differentialGeneTest(~", function(k)
            with_single_thread_env(differentialGeneTest(cds[expressed_genes,],
                                 fullModelFormulaStr = paste0("~", column),
                                 cores = k)),
            cores = mc_cores,
            log_fun = run_log),
          error = function(e) {
            # 非集群类错误（真的模型/数据问题）不掩盖：写日志 + 报错退出（保持 fail-fast）
            run_log("[ERROR] differentialGeneTest 失败：", conditionMessage(e))
            stop(e)
          }
        )
        saveRDS(diff_test, deg_cache)
        run_log("[DEG] 完成并缓存：", deg_cache)
      }
      Marker <- diff_test %>%
        filter(qval < 0.01, num_cells_expressed > 50) %>%
        arrange(qval)
      write.table(Marker, file.path(method_dir, ofile("differentialGeneTest", ".txt")),
                  sep="\t", quote=FALSE, row.names=TRUE)
      run_log("[DEG] 按 column=", column, " 分组：qval<0.01 且 num_cells_expressed>50 的基因 ",
              nrow(Marker), " 个 → ", ofile("differentialGeneTest", ".txt"))
      
      deg_num <- min(n_ordering_genes, nrow(Marker))   # 按 n_ordering_genes 截取
      order_gene <- rownames(Marker[1:deg_num, ])
      cat("DEG genes selected:", length(order_gene), "\n")
  }
  # ====================== 2. 过滤核糖体和线粒体等基因（-F/--filter_genes：txt 文件一行一个基因，或正则） ======================
  is_drop <- make_gene_filter(opt$filter_genes)
  order_gene <- order_gene[!is_drop(order_gene)]
  # 统一按 n_ordering_genes 截取，控制下游运行规模
  order_gene <- head(order_gene, n_ordering_genes)
  # 强制加入用户指定的额外基因（extra_genes：txt 文件，一行一个基因，无 header）——
  # 在 head() 截取之后追加，确保这些基因一定进入排序基因集合
  if (!is.null(extra_genes) && nzchar(extra_genes)) {
    if (!file.exists(extra_genes)) {
      warning(sprintf("[monocle2.R] extra_genes 文件不存在，忽略: %s", extra_genes))
    } else {
      add_genes <- intersect(read_gene_list(extra_genes), rownames(cds))
      order_gene <- unique(c(order_gene, add_genes))
      print_with_time(paste("extra_genes: 已强制加入", length(add_genes), "个基因"))
    }
  }
  # ====================== 3. 保存 Ordering Genes ======================
  run_log("[order_gene] ", gene_method, "：", length(order_gene), " 个基因")
  saveRDS(order_gene, file.path(method_dir, ofile(paste0("order_gene_", gene_method), ".rds")))
  ###
  write.table(order_gene, file.path(method_dir, ofile(paste0("order_gene_", gene_method), ".txt")),
              row.names=FALSE, col.names=FALSE, quote=FALSE)
  
  # ====================== 4. SCI级别 Ordering Genes 图 ======================
  cds_temp <- cds   # 避免污染原始 cds
  cds_temp <- setOrderingFilter(cds_temp, order_gene)
  p_order <- plot_ordering_genes(cds_temp) + 
    theme_pipeline(base_size = 11)
  save_plot_nc(od = method_dir,
               filename = ofile("plot_ordering_genes"),
               plot = p_order,
               column = "1.5", height_mm = 90)
  # ====================== 5. 降维 + 轨迹推断 ======================
  # 最耗时: DDRTree 降维 + orderCells; cds_after_ordering.rds 存在则直接读取
  cds_ordered_rds <- file.path(method_dir, ofile("cds_after_ordering", ".rds"))
  if (file.exists(cds_ordered_rds)) {
    print_with_time(paste0("Ordered cds found, loading: ", cds_ordered_rds))
    cds_temp <- readRDS(cds_ordered_rds)
    run_log("[DDRTree] 复用缓存：", cds_ordered_rds)
  } else {
    print_with_time(paste("Running DDRTree and orderCells for", gene_method))
    run_log("[DDRTree] reduceDimension + orderCells …（若列数/细胞多，这一步会较久）")
    cds_temp <- reduceDimension(cds_temp, method = 'DDRTree', verbose = TRUE)
    cds_temp <- orderCells(cds_temp)
    # cds_temp <- orderCells(cds_temp, root_state = 3, reverse = TRUE)  # 如需可取消注释
    saveRDS(cds_temp, cds_ordered_rds)
    run_log("[DDRTree] 完成并缓存：", cds_ordered_rds)
  }
  # ====================== 5.5 root 检测与重定向 ======================
  # root_cell 按 celltype_annotation 列匹配（关注 pData 的 celltype_annotation/Pseudotime/State）。
  # 逻辑：要求 celltype_annotation == root_cell 的细胞其平均 Pseudotime 最小；
  # 若不是最小，则取 root_cell 占比最高的 State（设为 x，不固定为 3），
  # 用 orderCells(root_state=x, reverse=TRUE) 重新定向，保证伪时序起点为该细胞类型。
  if (!is.null(root_cell) && nzchar(root_cell) && toupper(root_cell) != "NA") {
    pdata_cds <- pData(cds_temp)
    #ca_col <- "celltype_annotation"
    ca_col <- column
    if (ca_col %in% colnames(pdata_cds) && root_cell %in% as.character(pdata_cds[[ca_col]])) {
      root_bcs <- rownames(pdata_cds)[as.character(pdata_cds[[ca_col]]) == root_cell]
    } else if (root_cell %in% rownames(pdata_cds)) {
      root_bcs <- root_cell   # 兼容直接给单个细胞 barcode
    } else {
      warning(sprintf("[monocle2.R] root_cell '%s' 未在 %s 列或细胞 barcode 中找到，跳过 root 定向", root_cell, ca_col))
      root_bcs <- character(0)
    }
    if (length(root_bcs) > 0) {
      pt_vec <- pdata_cds$Pseudotime
      names(pt_vec) <- rownames(pdata_cds)
      # 参考最小值：有 celltype_annotation 列则按各细胞类型平均 Pseudotime 的最小值；
      # 否则退化为与全局最小 Pseudotime 比较。
      if (ca_col %in% colnames(pdata_cds)) {
        ct_means <- tapply(pt_vec, as.character(pdata_cds[[ca_col]]), mean, na.rm = TRUE)
        root_mean_pt <- mean(pt_vec[root_bcs], na.rm = TRUE)
        ref_min <- min(ct_means, na.rm = TRUE)
      } else {
        root_mean_pt <- min(pt_vec[root_bcs], na.rm = TRUE)
        ref_min <- min(pt_vec, na.rm = TRUE)
      }
      if (root_mean_pt > ref_min + 1e-6) {
        # root_cell 平均伪时序不是最小 → 找 root_cell 占比最高的 State 作为 root_state
        state_tab <- table(as.integer(pdata_cds[root_bcs, "State"]))
        root_state_x <- as.integer(names(state_tab)[which.max(state_tab)])
        print_with_time(sprintf("root_cell '%s' 平均 pseudotime(%.3f) 非最小，取占比最高 State = %d，重新定向: orderCells(root_state=%d, reverse=TRUE)",
                                root_cell, root_mean_pt, root_state_x, root_state_x))
        cds_temp <- orderCells(cds_temp, root_state = root_state_x, reverse = TRUE)
        saveRDS(cds_temp, cds_ordered_rds)
        print_with_time("Re-oriented cds 已保存回缓存。")
      } else {
        print_with_time(sprintf("root_cell '%s' 平均 pseudotime(%.3f) 已最小，无需重定向", root_cell, root_mean_pt))
      }
    }
  }
  # ====================== 6. 运行后续完整分析 ======================
  print_with_time(paste("Running pipeline_after_orderCells for", gene_method))
  run_log("[主流程图] pipeline_after_orderCells 开始（编号 01-39：轨迹/密度/小提琴/饼图/State 关联/分支分析；-G 基因集动态表达图另存 gene_set_dynamics/）…")
  pipeline_after_orderCells(
    cds = cds_temp, 
    column = column, 
    sample_col = sample_col_name,
    cluster_col = cluster_col_name,
    label_col   = label_col_name,
    od = method_dir,                    # 每个 method 独立目录
    my_palette = my_palette,
    cds_colors = cds_colors,
    order_gene = order_gene,
    beam_qval = 1e-4,
    beam_gene_n = 400,
    heatmap_k = 3,
    cores = mc_cores,                       # monocle 侧核数（PSOCK 预检失败 → 1）
    go_info = opt$go,
    kegg_info = opt$kegg,
    gene_set_file = gene_set_file
  )
  run_log("[主流程图] pipeline_after_orderCells 完成")
  }   # end of: !only_spatial（第 1~6 步：选基因 / DDRTree / 主流程图 / 分支分析）
  # ====================== 7. 空间转录组个性化绘图 ======================
  # 在同一个 ordering_by_{方法}/ 目录下追加 60~65 号空间图（每个方法一套，
  # 因为不同 ordering 方法的 pseudotime/State 不同，空间图也跟着不同）。
  # 单独 tryCatch：空间图失败不影响已完成的非空间分析结果。
  # ---- 空间图就绪状态先记一行日志 ----
  #   sp_ready() 是 sp_init()（本脚本前面调用过一次）的结果：
  #   TRUE = 已载入 stRNA_basic 函数库；FALSE = 参数关闭 / 找不到 00.common.R / 载入报错
  #   —— 此时下面整套空间图一张都不出，所以必须把原因写进日志（否则像"悄悄没跑"）。
  .sp_ok <- isTRUE(sp_ready())
  run_log("[空间图] sp_ready() = ", .sp_ok,
          if (.sp_ok) paste0("（", sp_reason(), "）")
          else paste0("（跳过空间图；原因：", sp_reason(), "）"))
  if (.sp_ok) {
    tryCatch({
      run_log("[空间图] pseudotime_spatial_report 开始（编号 60-65）…")
      # 60/61/62 的默认版式（2026-09-29 起与 stRNA_basic::fig_marker_spatial_dim 对齐）：
      #   pt.size = 2.5 → 40 × 2.5 = 100 数据像素直径；手工引擎按实测系数 SP_PT_K = 0.69
      #   折算成 geom_point(size)（观感与 style = "seurat" 的参考图一致）；
      #   图幅 12 × 3 in、pad = 1 pt、切片一行排开（ncol = 切片数）。
      run_log("[空间图] 60/61/62 默认版式：pt.size = ", sp_pt_size, "（= ", 40 * sp_pt_size,
              " 数据像素直径；对齐 fig_marker_spatial_dim）、width = 12 in、height = 3 in、pad = 1 pt、",
              "ncol = 切片数（一行排开）；点大小换算写在下一条 [点大小] 日志里")
      pd_cds <- as.data.frame(pData(cds_temp))
      pt_vec <- pd_cds$Pseudotime
      names(pt_vec) <- rownames(pd_cds)
      st_vec <- if ("State" %in% colnames(pd_cds))
        stats::setNames(as.character(pd_cds$State), rownames(pd_cds)) else NULL
      .sp_made <- pseudotime_spatial_report(
        obj          = seu,
        cells        = rownames(pd_cds),
        pt           = pt_vec,
        pt_name      = ".Pseudotime",
        group_col    = column,
        group_colors = .cds_pal(.cds_key_of(column), .cds_levels(pd_cds[[column]])),
        state        = st_vec,
        state_col    = "State",
        # ⚠ 用 .cds_levels()（数字串按数值排；与其它图的水平顺序一致）而不是 sort()：
        #   字符排序会把 State 排成 "1","10","2",…；而空间图 62 的图例顺序就是取这个顺序。
        state_colors = .cds_pal("State", .cds_levels(pd_cds$State)),
        od           = method_dir,
        suffix       = suffix,
        num          = 60L,
        sample_order = opt$sample_order,
        engine       = sp_engine,
        swap_xy      = sp_swap_xy,
        flip         = sp_flip,
        pt.size      = sp_pt_size          # -Z/--sp_pt_size（60/61/62 的 spot 直径口径）
      )
      # 真正出来的图组（60/61/62/63/64/65…）记下来，便于一眼核对"哪几张没出"
      run_log("[空间图] 拟时序空间图完成：", length(.sp_made), " 组（",
              if (length(.sp_made) > 0) paste(.sp_made, collapse = ", ") else "无", "）")
      # ---- 落盘核对：把本目录里 60~69 的空间图文件实际列出来 ----
      #   为什么：日志说"出图成功"但用户翻目录只看到前几张时，光看日志无从判断
      #   （2026-09-29 用户报"有些分析到 62 就截止了…没有对应图片"）。现在日志直接给出
      #   文件清单（png/pdf 分开），一眼就能对上去。
      .sp_files <- sort(list.files(method_dir, pattern = "^6[0-9]_", full.names = FALSE))
      .sp_png <- .sp_files[grepl("\\.png$", .sp_files, ignore.case = TRUE)]
      run_log("[空间图] 落盘核对：", method_dir, " 下 60~69 共 ", length(.sp_files),
              " 个文件（PNG ", length(.sp_png), " 个）")
      if (length(.sp_files) > 0)
          run_log("[空间图] 文件名：", paste(.sp_files, collapse = ", "))
      rm(.sp_files, .sp_png)
    }, error = function(e)
      print_with_time(paste0("[空间图] 拟时序空间个性化绘图失败（仅影响空间图）: ",
                             conditionMessage(e))))
  } else {
    print_with_time(paste0("[空间图] 跳过空间图：", sp_reason()))
  }
  # ====================== 8. 输出清单自检 ======================
  # 保存失败是"静默"的（save_plot/save_plot_tpc 内部 tryCatch，只打印一行），
  # 这里把本目录的产出清点一遍，便于一眼核对"图到底有没有出全"。
  report_output_inventory(method_dir, label = paste0("ordering_by_", gene_method),
                          log_file = RUN_LOG_FILE)
  # ---- 收尾核对：再列一次 60~69 的空间图（确认它们确实还在目录里）----
  #   用户 2026-09-29 报“日志说 6/6 出图成功，但翻目录只到 62”：这里给出
  #   ① 图组编号（60~65）② PNG 个数 ③ 目录绝对路径 —— 一眼就能对上是“没出图”还是“看错位置/排序”。
  .sp_end <- sort(list.files(method_dir, pattern = "^6[0-9]_.*\\.png$", full.names = FALSE))
  .sp_grp <- sort(unique(sub("^([0-9]{2})_.*$", "\\1", .sp_end)))
  run_log("[空间图] 收尾核对：", method_dir, " 下 60~69 图组 = ",
          if (length(.sp_grp) > 0) paste(.sp_grp, collapse = ", ") else "（无）",
          "（PNG ", length(.sp_end), " 个，含各切片的单图）",
          if (length(.sp_grp) > 0 && !"65" %in% .sp_grp)
              " ⚠ 缺 65（Moran 图）" else "")
  if (length(.sp_end) > 0)
      run_log("[空间图] 收尾核对文件名：", paste(.sp_end, collapse = ", "))
  rm(.sp_end, .sp_grp)
  run_log("--- ordering_by_", gene_method, " 完成 ---")
  print_with_time(paste("Completed:", gene_method, "\n"))
}
print_with_time("All ordering methods analysis completed!")
run_log("========== monocle2.R 全部完成 ==========")
message(paste0("program time-consuming: ", (proc.time() - start_time)[3][[1]]," s"))