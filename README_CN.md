[English](./README.md) | **简体中文**

# 玉米茎节空间转录组 + 空间代谢组联合分析 —— 代码说明

本目录收录玉米（*Zea mays* B73）茎纵切材料 **Stereo-seq 空间转录组（ST）** 与 **空间代谢组（SM）**
联合分析的交付代码。共 4 个切片，ST 数据为 bin80（80 × 80 DNB），SM 数据为 50 µm MSI 像素：

| 简写 | 切片名 | 说明 |
| --- | --- | --- |
| V6 | `V6_internode` | V6 期节间 |
| V6 | `V6_node` | V6 期节 |
| V8 | `V8_internode_down` | V8 期节间（下段） |
| V8 | `V8_internode_up` | V8 期节间（上段） |

ST 聚类（`leiden_0.15`）得到 5 个解剖区域，**全流程统一使用如下注释映射**：

```
0 ~ "GT"; 1 ~ "Xyl"; 2 ~ "Phl"; 3 ~ "Epi"; 4 ~ "TB_EP"
```

| cluster | 区域缩写 | 全称 | 中文 |
| --- | --- | --- | --- |
| 0 | `GT` | Ground tissue | 基本组织 |
| 1 | `Xyl` | Xylem-associated region | 木质部相关区域 |
| 2 | `Phl` | Phloem-associated region | 韧皮部相关区域 |
| 3 | `Epi` | Epidermis-associated region | 表皮相关区域 |
| 4 | `TB_EP` | Tiller Bud / Ear Primordium（TB/EP） | 分蘖芽 / 穗原基 |

（代码中的标签统一写作 `TB_EP`，对应 TB/EP。）

该映射在 `03.Region_DE_enrichment/02.SM_region_DE_analysis.R` 与
`03.Region_gene_metabolite_expression.R` 中以 `REGION_MAP` 实现；各脚本的 cluster 配色
（`CLUSTER_COLOR(S)` / `REGION_COLORS` / `monocle2.R` 的 `.cluster_color_fixed`）也按
0→4 的顺序依次取值，修改任一文件时必须同步。

整套分析包含四个模块：**① ST 空间聚类；② 拟时序（monocle2）；③ 区域水平联合分析；④ 像素水平空间代谢组分析**。模块 04 为独立的 SM 分析分支，使用已配准的像素数据。

```mermaid
flowchart LR
  A["SAW v8.0.1<br/>bin80 h5ad ×4"] --> B["01. 空间聚类<br/>scanpy 单样本 + Harmony 整合<br/>Seurat marker"]
  B --> C["02. 拟时序<br/>monocle2 轨迹 / State / 分支"]
  B --> D["03-1. SM 点位匹配<br/>FNN 最近邻映射到 ST"]
  D --> E["03-2. 区域水平代谢物差异<br/>t-test / Wilcoxon"]
  D --> F["03-3. 区域基因-代谢物表达谱<br/>空间图 + 汇总 Excel"]
  B --> F
  C --> F
  G["MSI 矩阵 + 已配准坐标"] --> H["04-1. 像素 QC 与逐切片 Louvain 聚类"]
  H --> I["04-2. 差异代谢物 / pseudobulk / 相关性"]
  H --> J["04-3. 空间丰度图"]
```

---

## 目录总览

```
code/
├── 01.spatial_clustering/          # 空间聚类与 marker（Python scanpy + R Seurat）
│   ├── 01.run_spatial_clustering.sh
│   ├── config_harmony_EN.txt
│   ├── method_spatial_clustering.md
│   ├── modules/
│   │   ├── Anndata_analysis.py
│   │   ├── base.py
│   │   ├── multi_analysis.py
│   │   └── multi_sample_integrate.py
│   ├── utils/
│   ├── 02.find_all_markers.R
│   └── 03.marker_cluster_plots.R
├── 02.Peseuodtime-analysis/        # monocle2 拟时序
│   ├── monocle2.R
│   └── run_monocle2_single.sh
├── 03.Region_DE_enrichment/        # ST + SM 区域水平分析
│   ├── 01.ST_SM_spot_matching.R
│   ├── 02.SM_region_DE_analysis.R
│   └── 03.Region_gene_metabolite_expression.R
└── 04.Spatial_metabolomics/      # 像素水平空间代谢组分析
    ├── 01_clustering_qc.R
    ├── 02_cluster_markers.R
    ├── 03_spatial_abundance.R
    └── methods.txt
```

> 目录名 `02.Peseuodtime-analysis` 中的拼写（Peseuodtime）为交付时既有的目录名，脚本路径按此引用，未做更名。

---

## 01. 空间聚类（`01.spatial_clustering/`）

### 流程

| 步骤 | 入口 | 内容 | 主要产物 |
| --- | --- | --- | --- |
| step 1 | `modules/Anndata_analysis.py` | **单样本分析**：QC（UMI / 基因数 / 线粒体比例 / 可配置基因集打分）、文库大小归一化 + `log1p`、`seurat_v3` HVG（3000）、PCA(30)、kNN(k=30)、t-SNE、UMAP、Leiden(0.15)、cluster marker | `<sample>.single.h5ad` |
| step 2 | `modules/multi_sample_integrate.py` | **多样本整合**：合并 4 个单样本对象（outer join，`batch` 列记录来源）、重新归一化/HVG/PCA、**Harmony**（θ=2，≤20 次迭代）、重算邻接图 / t-SNE / UMAP / Leiden、cluster marker、组间（sample vs sample）差异 | `<group>.group.h5ad` |
| 后续 | `02.find_all_markers.R` | 整合对象上的 Seurat `FindAllMarkers`（Wilcoxon，每个 cluster vs 其余），阈值过滤、基因 ID 注释、TSV/RDS 导出 | marker 表 + 对象 rds |
| 后续 | `03.marker_cluster_plots.R` | 全部 marker 相关图：UMAP/t-SNE、marker 热图、GO BP 汇总、候选基因空间图、激素基因集空间面板、单样本 UMAP/t-SNE | 图件 |

`method_spatial_clustering.md` 是对应的方法学描述（英文，可直接用于论文 Methods），
其中记录了 QC 阈值、归一化、HVG、降维聚类参数、Harmony 参数、混合度（mixing score）定义、
marker 与组间差异的筛选条件。

### `01.run_spatial_clustering.sh`

一键运行 step 1 + step 2 的驱动脚本，所有配置项都可用环境变量覆盖：

| 变量 | 作用 | 默认值 |
| --- | --- | --- |
| `PYTHON` | 提供 scanpy / anndata / harmonypy / leidenalg 的解释器 | conda `Stereo` 环境 |
| `MODULES` | 流水线模块目录 | 脚本同级 `modules/` |
| `CONFIG_SINGLE` / `CONFIG_MULTI` | step 1 / step 2 配置文件 | `config_harmony_EN.txt` |
| `BASEDIR` | 输入 h5ad 目录（每切片一个 `<sample>.<bin>.h5ad`） | `.../ZeaMay_st_sm/00.h5ad` |
| `BIN` | bin 分辨率 | `bin80` |
| `OUT_ROOT` | 输出根目录 | `.../01.clustering` |
| `SAMPLES` | 参与分析的切片及其顺序 | 4 个切片 |
| `SUFFIX_GROUP` | 整合模式：`1` = 仅合并不去批次；`batch` = Harmony | `batch` |
| `STEP` | 要执行的步骤，`1`、`2` 或 `1 2` | `1 2` |

组字符串约定：`<组名>:<case1>__<case2>_vs_<ctrl1>__<ctrl2>/<后缀>`；
对照组留空（`_vs_/batch`）时只做 cluster 水平分析、跳过样本间比较。

输出结构：

```
<OUT_ROOT>/<BIN>/00.single/   # 单样本 h5ad
<OUT_ROOT>/<BIN>/multi/       # 整合对象、cluster_DE/、sample_DE/、marker 计数表
<OUT_ROOT>/<BIN>/logs/        # 每样本日志 + 整合日志
```

> 说明：step 2 的 `modules/multi_sample_integrate.py` 已随本目录提供，它继承
> `Anndata_analysis` 并复用 `utils/`；`multi_analysis.py` 同样以子进程方式调用它。

### `config_harmony_EN.txt`

Tab 分隔的 `key <TAB> value` 两列文本，`#` 开头为注释。主要分组：

- 软件路径 / 项目信息（`Rscript`、`python`、`library`、`species`、`Genome` …）
- 基因命名与配色（`gene_name`、`color_palette`）
- 过滤阈值（`filter`、`minUMI/maxUMI`、`minGene/maxGene`、`mt_percent`、`mincell`、
  `mito_gene`、`rm_hvg_geneset`、`add_hvg_geneset`）
- 降维聚类（`variable_Gene`、`nPC`、`n_neighbors`、`min_dist`、`resolution`、`perplexity`）
- 整合（`regress_out`、`harmony_max_iter`、`harmony_theta`、`integration_umap`）
- 分析与注释（`topn`、`pts`、`spot_size`、`size`、`annotation_method`、`Padjust`、`pvalue`、`FC`）
- 可选的 GO/KEGG/PPI 数据库路径

修改阈值时只改本文件，脚本内不再硬编码。

### `modules/`

| 文件 | 说明 |
| --- | --- |
| `Anndata_analysis.py` | 单样本 scanpy 分析主体：QC 与小提琴/散点质控图、归一化、HVG、PCA/UMAP/t-SNE、Leiden、marker 与 dot/heatmap/violin/空间表达图；空间图点大小可由 config 的 `spot_size` / `size` 覆盖 |
| `base.py` | `Base` 基类与公共函数：`paths_from_args()`（解析 `-i/-o/-c/-s` 等参数路径）、`count_cluster_genes()`（统计 marker 数目表）、`safe_save_df()` |
| `multi_analysis.py` | 多样本分析驱动：按 config 的 `group` 拆出 case/control，逐组提交 `multi_sample_integrate.py`，再汇总 cluster marker 与上/下调 marker 数量表 |
| `multi_sample_integrate.py` | step 2 主体：`multi_h5ad_analysis(Anndata_analysis)` 完成合并、Harmony、重聚类、cluster marker 与样本间差异 |

### `utils/`（Python 公共库）

| 文件 | 说明 |
| --- | --- |
| `config.py` | `ConfigParser`：读取 tab 分隔配置文件 |
| `io.py` | `mkfolder()`（`makedirs` 语义）、`create_symlink_if_not_exists()` |
| `logger.py` | `print_with_time()`、`Logger`：带时间戳日志 |
| `parser.py` | `DataParser`：命令行 / 元数据解析 |
| `colors.py` | 离散调色板定义 |
| `runner.py` | `RInterface`：写 shell 脚本并用 `paralleltask` 本地多任务执行、`.done` 断点续跑 |
| `rm_utils.py` | 上述功能的兼容副本（早期版本签名） |

### `02.find_all_markers.R`

整合对象上的 marker 发现，全部路径与阈值可用环境变量覆盖（`RDS_IN`、`OD`、`GENE_MAP`、
`CLUSTER_COL`、`ASSAY` …）：

1. 读取整合后的 Seurat 对象，归一化 + scale；
2. 去除组织外 stray bin（`STRAY_BARCODES`，人工在空间聚类图上确认的 V6_internode 离群点）；
3. 基因 symbol → 基因 ID 映射（一对多时保留 symbol，避免丢基因）；
4. `Seurat::FindAllMarkers`（Wilcoxon，cluster vs 其余）；
5. 按 `p_val_adj < 0.05`、`avg_log2FC > 0.5`、`pct.1 > 0.2`、`pct.1 - pct.2 > 0.1`
   过滤（阈值均为文件顶部常量），输出 TSV 与 RDS。

### `03.marker_cluster_plots.R`

marker 相关所有图件，按节组织（文件头注释同步列出）：

| 节 | 内容 |
| --- | --- |
| Q1 | cluster 的 UMAP / t-SNE |
| Q3 | marker 热图（Seurat + ComplexHeatmap）、降采样热图、每 cluster 的 GO BP 汇总 |
| Q4 | marker 基因面板：每 cluster top marker、用户指定基因列表、被上游过滤掉的基因（改名后重绘） |
| Q5 | 候选基因的空间网格图 |
| Q6 | 植物激素基因集空间面板（xlsx 每个 sheet 一个激素） |
| 末节 | 各单样本对象的 UMAP / t-SNE |

依赖上游 `stRNA_DZH/stRNA_basic/src`（编号工具库 `00.common.R` 等）、`pipeline_common.R`、
`config/spatial_visualization.config`，路径均在文件 0 节集中配置。

---

## 02. 拟时序（`02.Peseuodtime-analysis/`）

### `monocle2.R`

基于 Seurat 对象的 monocle2 拟时序全流程，`getopt` 传参（`Rscript monocle2.R -h` 查看完整说明）。主要环节：

1. Seurat → `CellDataSet`（支持 `Spatial` assay；SCTransform / 内置归一化）；
2. **排序基因选择**：`-r/--ordering_method` 支持 `HVG`、`dispersion`、`DEG` 及其组合，每种方法在
   `ordering_by_<方法>/` 下独立出一整套结果；`-m/--extra_genes` 可强制加入排序基因；
3. `DDRTree` 降维 + `orderCells`（`-R/--root_cell` 指定起点细胞类型或 barcode）；
4. 轨迹图、密度图、小提琴图、State 饼图、State × 分组关联检验；
5. **分支分析**（BEAM + 分支热图 + 分支基因 GO/KEGG 富集，富集脚本由 `-E/--enrich_script` 指定，
   默认自动寻找 `enrich_analysis.R`）；
6. 关键基因动态表达图（`-G/--gene_set`，只出图不参与排序）；
7. **空间个性化图（60–65）**：切片面板、flow/bin/自相关图等，方向与点径由
   `-M/-X/-Y/-Z` 控制，切片顺序由 `-A` 控制；
8. 配色：cluster / labels / sample / State 四列全局统一、红绿色盲友好，可用
   `-C/-T/-P/-L` 指定。

实用的工程性参数：

- `-D/--remove_celltype`：分析前删除指定细胞类型，并**自动失效相关缓存**；
- `-O/--only_spatial`：只跑第 7 步空间图，直接复用 `ordering_by_*/*cds_after_ordering*.rds`
  缓存，几秒内可反复调图；
- `-j/--workers`：同时驱动 `sctransform` 的 future 后端与 monocle 的 PSOCK 并行；
- 缓存：`hvg_cache.rds`、`differentialGeneTest_cache.rds`、`cds_after_ordering.rds`、
  `branch_point_*` 等，重复运行自动跳过耗时步骤。

### `run_monocle2_single.sh`

单个 monocle2 任务的可运行示例（`V6_labels`，分组列 `labels`，起点 `GT`），
同时作为调参 / 排错模板。批量运行使用流水线里的 Slurm 数组任务（`run_monocle2_pseudotime.slurm`
+ `monocle2_jobs.tsv`，不在此目录）。脚本内集中定义：R 解释器、流水线目录、GO/KEGG 注释、
基因过滤表、marker 基因集、样本顺序、cluster 配色。

---

## 03. 区域水平联合分析（`03.Region_DE_enrichment/`）

三个脚本按顺序执行，配置均集中在各文件 0 节（路径、区域映射、比较组、阈值）。

### `01.ST_SM_spot_matching.R` —— SM 点位映射到 ST

把空间代谢组（SM，含有物理坐标与 `META` assay 的 spot 级 Seurat 对象）按坐标匹配到同一张切片的 ST spot，
使每个 SM spot 获得其最近 ST spot 的 cluster 标签，从而在**区域水平**比较代谢物。

1. 重命名 SM barcode：`[sample]_[digits]` → `[digits]_[new_sample]`（`NAME_MAP` 维护新旧样本名对应）；
2. 修复 `pca.meta` 降维键的非法字符（`pca.meta_` → `pcameta_`）；
3. 同步重命名 image slot、重建 `orig.ident` 并校验；
4. 每个切片用 **FNN 最近邻**匹配（自动尝试坐标翻转 + 可选整体平移微调）；
5. QC 图件与统计表；
6. 导出带 `st_cluster` 标签的 SM 对象（`OUT_RDS`，供 02/03 使用）。

### `02.SM_region_DE_analysis.R` —— 区域水平代谢物差异

- `REGION_MAP` 按固定映射把 ST cluster 转为区域名：`0 ~ "GT"; 1 ~ "Xyl"; 2 ~ "Phl"; 3 ~ "Epi"; 4 ~ "TB_EP"`，
  映射后做一致性校验（出现 0–4 以外的标签直接报错，无 ST 匹配的 spot 记为 `NA` 并排除在差异检验之外）；
- `META` assay 做 TIC（相对计数）归一化，并挂接 `m/z` → 化合物注释表；
- `TB_EP` 在 `V8_internode_down` 中缺失，差异检验对象 `sm3` 整体剔除该区域
  （`sm2` 仍保留全部 spot 用于空间可视化）；
- 对 `COMPARISONS` 中的 4 组比较（`V8up_vs_V8down`、`V6internode_vs_V6node`、
  `V6internode_vs_V8up`、`V6node_vs_V8down`）× 5 个区域分别做**非配对 t 检验**与
  **Wilcoxon 秩和检验**，区域内 BH 校正；
- 显著标准：`p_adj < 0.05` 且 `|log2FC| > 1`，并要求任一组检出比例 ≥ 10%；
- 输出：`01.t_test/`、`02.wilcox_test/`（每个比较 × 区域一张全表 + 显著表），
  以及 top 显著代谢物的 mean ± SD 柱状图。

### `03.Region_gene_metabolite_expression.R` —— 区域基因 / 代谢物表达谱

- 两组候选基因面板（12 个 + 15 个）的空间表达图；
- 逐样本、样本 × 区域统计**检出基因 / 检出代谢物**，并做注释；
- 代谢物筛选口径（本脚本唯一标准）：区域内总丰度 ≥ 该区域非零代谢物丰度的
  **75% 分位数**（`ABUNDANCE_QUANTILE = 0.75`）；
- 基因侧 QC：spot `nCount ≥ 200`、`nFeature ≥ 100`，feature 至少 10 个 spot 检出；
- 汇总为一个多 sheet Excel：`Sample_summary` / `Region_summary` / `Abundance_Q75`
  （`00.expressed_filter_statistics.xlsx`）。

---

## 04. 像素水平空间代谢组分析（`04.Spatial_metabolomics/`）

本模块使用 MALDI-2 MSI 数据（Bruker timsTOF fleX，50 µm 像素）。原始导出对象包含 3,761 个 m/z 特征及 26,375 个像素。由于未采集 MS/MS，化合物鉴定为基于精确质量的推定注释。四张切片分别聚类，避免因检测灵敏度差异而产生批次驱动的聚类。ST 区域标签用于解剖参考，不作为 SM 聚类输入；不同切片的 SM cluster 编号相互独立。

### 输入数据

```text
00_data/00_data/
├── 01_counts_mtx/
│   ├── counts.mtx
│   ├── features.tsv
│   ├── barcodes.tsv
│   └── meta.tsv
├── 02_annotation/curated_annotation.tsv
└── 07_register/pixel_coords_st_frame.tsv
```

注释表可选；配准坐标是必需输入。注释筛选及 ST–MSI 配准属于上游预处理，三个 R 脚本不执行这些步骤。`methods.txt` 记录了注释筛选（质量误差 ≤10 ppm）、相似变换配准和 kNN 区域标签转移（k=5，最近距离 ≤60 µm，一致率 ≥60%）。

### `01_clustering_qc.R` — 像素质控与聚类

- 读取稀疏矩阵、元数据及配准坐标，移除无配准坐标的像素；统计检出特征数、总离子计数及区域标签。默认不按特征数过滤（`--min_features 0`）。
- 每张切片独立进行 LogNormalize（10,000）、vst 高变特征选择（2,000）、scale、PCA（30 个 PC）、邻接图（前 15 个 PC）、Louvain 聚类（分辨率 0.1–0.9，默认主分辨率 0.4）和 UMAP。
- 使用调整兰德指数（ARI）评估聚类与 ST 区域的一致性。
- 输出 `01_clustering/objects/00_pixels_all.rds`、各切片 `*_pixels.rds`、QC/分辨率扫描/cluster 大小/像素标签表及 UMAP、空间聚类图。

### `02_cluster_markers.R` — 差异代谢物与 cluster 相关性

- 每张切片内通过 `presto::wilcoxauc` 进行 cluster vs rest Wilcoxon 秩和检验及 BH 校正。默认条件为 `padj < 0.05`、`abs(logFC) >= 1`（自然对数尺度）及 `pct_in >= 10`（cluster 内至少 10% 的像素检出）；每个 cluster 输出前 10 个显著特征。
- 合并各切片显著特征的并集，计算 cluster 平均归一化 log 丰度（pseudobulk），在各切片内部按特征进行 Z-score，绘图截断至 ±2.5，使用 Euclidean 距离与 complete linkage 聚类。
- 根据区域在 cluster 中的比例相对于该切片背景比例的富集倍数赋予 `region_like` 标签；基于所有共有特征的 cluster 均值计算 Pearson 相关性，而非仅使用显著特征。
- 输出 `02_cluster_markers/tables/` 中的完整/显著 marker 表、`top_markers.tsv`、`union_features.tsv`、`cluster_region_like.tsv`、`cluster_mean_z.tsv` 和相关性矩阵，以及 `figures/` 中的热图。

### `03_spatial_abundance.R` — 空间丰度图

- 按 `log1p(count / pixel library size × 10000)` 计算相对丰度；用 `--features` 或两列 `--feature_file`（tag、feature）指定 m/z 特征。
- 四张切片按 V6 node、V6 internode、V8 internode down、V8 internode up 排列，底边对齐，保留真实相对尺寸，默认间距 500 µm，像素直径对应 50 µm，统一 1 mm 比例尺。
- 默认使用 jet 色阶，每个特征共享跨切片色标，范围为 0 至该特征最大值加 0.2 后向上取整至 0.1；可用 `--scale_max` 指定上限。
- 输出 `03_abundance/figures/` 下每个特征的 PNG/PDF，以及 `tables/abundance_summary.tsv`、`tables/layout_geometry.tsv`。

### 运行示例（仓库根目录）

```bash
Rscript 04.Spatial_metabolomics/01_clustering_qc.R --data 00_data/00_data --out results

Rscript 04.Spatial_metabolomics/02_cluster_markers.R \
  --objdir results/01_clustering/objects \
  --ann 00_data/00_data/02_annotation/curated_annotation.tsv \
  --out results

Rscript 04.Spatial_metabolomics/03_spatial_abundance.R \
  --obj results/01_clustering/objects/00_pixels_all.rds \
  --features "140.0507-mz,307.0809-mz" --out results
```

### 可重复性及注意事项

- `methods.txt` 记录 R 4.5.3、Seurat 5.5.1、SeuratObject 5.4.0、Matrix 1.7-6、presto 1.1.0、ggplot2 4.0.3、patchwork 1.3.2、pheatmap、RColorBrewer 1.1-3；每个脚本记录 `command.txt` 与 `session_info.txt`。聚类及 marker 脚本默认随机种子为 20261026。
- 每种组织条件仅有单张切片，像素不是独立生物学重复；差异检验应结合效应量与跨切片趋势解释。
- `presto::wilcoxauc` 的 `pct_in` 采用 0–100 百分数尺度；默认 `--pct_in 10` 对应 10% 检出阈值。
- ST 区域固定映射为 0 = GT、1 = Xyl、2 = Phl、3 = Epi、4 = TB_EP。模块 04 直接读取 `st_region`，SM cluster 编号独立于 ST 区域编号。

---

## 运行环境

| 模块 | 依赖 |
| --- | --- |
| 04 | R + `Seurat`、`Matrix`、`ggplot2`、`patchwork`、`presto`、`pheatmap`、`RColorBrewer`；已导出的 MSI 矩阵及配准坐标 |
| 01 step 1/2 | Python 3 + `scanpy`、`anndata`、`harmonypy`、`leidenalg`、`matplotlib`（conda `Stereo` 环境）；`paralleltask`（`utils/runner.py`） |
| 01 R 脚本 / 02 / 03 | R + `Seurat`、`dplyr`、`ComplexHeatmap`、`patchwork`、`FNN`、`monocle2`、`getopt`、`openxlsx`、`readxl`、`data.table` |
| 上游流水线（外部依赖） | `stRNA_DZH/stRNA_basic/src/*.R`、`pipeline_common.R`、`Plant_cell_Theme.R`、`config/spatial_visualization.config` |
| 参考数据 | *Zea mays* B73 RefGen_v4 基因组与注释、`gene_id_name` 映射表、线粒体/质体/核糖体基因表、玉米 GO/KEGG 注释、SM 化合物鉴定表 |

---

## 使用注意

1. **路径需改**：R 脚本（`02.find_all_markers.R`、`03.marker_cluster_plots.R`、`02/03` 三个脚本）
   的输入输出路径写在文件开头的“0. Configuration”段，换机器时只改这一段即可；
   前两个 R 脚本另支持环境变量覆盖。
2. **参数集中在配置**：01 的所有阈值/参数在 `config_harmony_EN.txt`；03 的比较组、
   区域映射、显著阈值在脚本 0 节。
3. **区域命名固定**：`0 ~ "GT"; 1 ~ "Xyl"; 2 ~ "Phl"; 3 ~ "Epi"; 4 ~ "TB_EP"`，
   该映射贯穿 02/03 的全部结果与 cluster 配色顺序，改动前需同步所有脚本。
4. **可重跑性**：monocle2 有分级缓存，`-O` 可只重绘空间图；`02.find_all_markers.R`
   的 stray bin 列表为人工确认结果，换数据时需重新核对。
5. **目录名拼写**：`02.Peseuodtime-analysis` 保持原样，脚本与文档引用均按此路径。
