**English** | [简体中文](./README_CN.md)

# Integrated Spatial Transcriptomic and Metabolomic Analysis of Maize Stem Nodes — Code Documentation

This repository contains the analysis code for integrating **Stereo-seq spatial transcriptomics (ST)** and **spatial metabolomics (SM)** of longitudinal stem sections of maize (*Zea mays* B73). The dataset comprises four tissue sections, with ST at bin80 resolution (80 × 80 DNBs) and SM at 50 µm MSI pixel resolution:

| Stage | Section name | Description |
| --- | --- | --- |
| V6 | `V6_internode` | V6-stage internode |
| V6 | `V6_node` | V6-stage node |
| V8 | `V8_internode_down` | V8-stage internode (lower segment) |
| V8 | `V8_internode_up` | V8-stage internode (upper segment) |

ST clustering (`leiden_0.15`) identifies five anatomical regions. **The following annotation mapping is used consistently throughout the workflow:**

```
0 ~ "GT"; 1 ~ "Xyl"; 2 ~ "Phl"; 3 ~ "Epi"; 4 ~ "TB_EP"
```

| Cluster | Region abbreviation | Full name | Chinese name |
| --- | --- | --- | --- |
| 0 | `GT` | Ground tissue | 基本组织 |
| 1 | `Xyl` | Xylem-associated region | 木质部相关区域 |
| 2 | `Phl` | Phloem-associated region | 韧皮部相关区域 |
| 3 | `Epi` | Epidermis-associated region | 表皮相关区域 |
| 4 | `TB_EP` | Tiller bud / ear primordium (TB/EP) | 分蘖芽 / 穗原基 |

(The label `TB_EP` is used consistently in the code to represent TB/EP.)

This mapping is implemented as `REGION_MAP` in `03.Region_DE_enrichment/02.SM_region_DE_analysis.R` and `03.Region_gene_metabolite_expression.R`. Cluster color assignments (`CLUSTER_COLOR(S)` / `REGION_COLORS` / `.cluster_color_fixed` in `monocle2.R`) also follow the cluster order 0–4. Any changes must be synchronized across the relevant files.

The workflow comprises four modules: **(1) ST spatial clustering; (2) pseudotime analysis (monocle2); (3) region-level integrative analysis; and (4) pixel-level spatial metabolomics.** Module 04 is a separate SM analysis branch using registered pixel data.

```mermaid
flowchart LR
  A["SAW v8.0.1<br/>bin80 h5ad ×4"] --> B["01. Spatial clustering<br/>Single-sample scanpy + Harmony integration<br/>Seurat markers"]
  B --> C["02. Pseudotime analysis<br/>monocle2 trajectories / State / branches"]
  B --> D["03-1. SM spot matching<br/>FNN nearest-neighbor mapping to ST"]
  D --> E["03-2. Region-level differential metabolites<br/>t-test / Wilcoxon"]
  D --> F["03-3. Regional gene and metabolite profiles<br/>Spatial plots + Excel summary"]
  B --> F
  C --> F
  G["MSI matrix + registered coordinates"] --> H["04-1. Pixel QC and per-section Louvain clustering"]
  H --> I["04-2. Differential metabolites / pseudobulk / correlations"]
  H --> J["04-3. Spatial abundance maps"]
```

---

## Repository Structure

```
code/
├── 01.spatial_clustering/          # Spatial clustering and markers (Python scanpy + R Seurat)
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
├── 02.Peseuodtime-analysis/        # monocle2 pseudotime analysis
│   ├── monocle2.R
│   └── run_monocle2_single.sh
├── 03.Region_DE_enrichment/        # Region-level ST and SM analysis
│   ├── 01.ST_SM_spot_matching.R
│   ├── 02.SM_region_DE_analysis.R
│   └── 03.Region_gene_metabolite_expression.R
└── 04.Spatial_metabolomics/      # Pixel-level spatial metabolomics
    ├── 01_clustering_qc.R
    ├── 02_cluster_markers.R
    ├── 03_spatial_abundance.R
    └── methods.txt
```

> The original spelling of `02.Peseuodtime-analysis` (Peseuodtime) is retained to preserve compatibility with existing script paths.

---

## 01. Spatial Clustering (`01.spatial_clustering/`)

### Workflow

| Step | Entry point | Description | Main output |
| --- | --- | --- | --- |
| step 1 | `modules/Anndata_analysis.py` | **Single-sample analysis**: QC (UMI counts, gene counts, mitochondrial proportion, configurable gene-set scoring), library-size normalization + `log1p`, `seurat_v3` HVG selection (3,000), PCA (30), kNN (k=30), t-SNE, UMAP, Leiden (0.15), and cluster markers | `<sample>.single.h5ad` |
| step 2 | `modules/multi_sample_integrate.py` | **Multi-sample integration**: merge four single-sample objects (outer join, with sample origin recorded in `batch`), repeat normalization/HVG selection/PCA, **Harmony** (θ=2, ≤20 iterations), recompute the neighborhood graph / t-SNE / UMAP / Leiden, identify cluster markers and perform between-group (sample vs. sample) differential analysis | `<group>.group.h5ad` |
| Downstream | `02.find_all_markers.R` | Seurat `FindAllMarkers` on the integrated object (Wilcoxon, each cluster vs. all others), threshold-based filtering, gene ID annotation, and TSV/RDS export | Marker tables + RDS object |
| Downstream | `03.marker_cluster_plots.R` | Marker-related visualizations: UMAP/t-SNE, marker heatmaps, GO BP summaries, spatial plots of candidate genes, spatial panels of hormone-related gene sets, and single-sample UMAP/t-SNE | Figures |

`method_spatial_clustering.md` provides the corresponding English methodological description, suitable for the Methods section of a manuscript. It documents QC thresholds, normalization, HVG selection, dimensionality reduction and clustering parameters, Harmony parameters, the definition of the mixing score, and filtering criteria for markers and between-group differential analysis.

### `01.run_spatial_clustering.sh`

Driver script for running steps 1 and 2 together. All configuration settings can be overridden using environment variables:

| Variable | Description | Default |
| --- | --- | --- |
| `PYTHON` | Python interpreter providing scanpy / anndata / harmonypy / leidenalg | conda `Stereo` environment |
| `MODULES` | Pipeline module directory | `modules/` alongside the script |
| `CONFIG_SINGLE` / `CONFIG_MULTI` | Configuration files for steps 1 and 2 | `config_harmony_EN.txt` |
| `BASEDIR` | Input h5ad directory (one `<sample>.<bin>.h5ad` per section) | `.../ZeaMay_st_sm/00.h5ad` |
| `BIN` | Bin resolution | `bin80` |
| `OUT_ROOT` | Root output directory | `.../01.clustering` |
| `SAMPLES` | Sections included in the analysis and their order | Four sections |
| `SUFFIX_GROUP` | Integration mode: `1` = merge without batch correction; `batch` = Harmony | `batch` |
| `STEP` | Steps to execute: `1`, `2`, or `1 2` | `1 2` |

Group string convention: `<group_name>:<case1>__<case2>_vs_<ctrl1>__<ctrl2>/<suffix>`.
When the control group is empty (`_vs_/batch`), only cluster-level analysis is performed, and between-sample comparisons are skipped.

Output structure:

```
<OUT_ROOT>/<BIN>/00.single/   # Single-sample h5ad files
<OUT_ROOT>/<BIN>/multi/       # Integrated objects, cluster_DE/, sample_DE/, marker count tables
<OUT_ROOT>/<BIN>/logs/        # Per-sample logs and integration logs
```

> The step 2 script `modules/multi_sample_integrate.py` is included in this repository. It inherits from `Anndata_analysis` and reuses `utils/`; `multi_analysis.py` also invokes it as a subprocess.

### `config_harmony_EN.txt`

A two-column, tab-delimited text file in `key <TAB> value` format, with comments beginning with `#`. The main parameter groups are:

- Software paths / project information (`Rscript`, `python`, `library`, `species`, `Genome` …)
- Gene naming and color schemes (`gene_name`, `color_palette`)
- Filtering thresholds (`filter`, `minUMI/maxUMI`, `minGene/maxGene`, `mt_percent`, `mincell`, `mito_gene`, `rm_hvg_geneset`, `add_hvg_geneset`)
- Dimensionality reduction and clustering (`variable_Gene`, `nPC`, `n_neighbors`, `min_dist`, `resolution`, `perplexity`)
- Integration (`regress_out`, `harmony_max_iter`, `harmony_theta`, `integration_umap`)
- Analysis and annotation (`topn`, `pts`, `spot_size`, `size`, `annotation_method`, `Padjust`, `pvalue`, `FC`)
- Optional GO/KEGG/PPI database paths

To modify thresholds, edit this configuration file rather than hard-coding values in the scripts.

### `modules/`

| File | Description |
| --- | --- |
| `Anndata_analysis.py` | Core single-sample scanpy analysis: QC and violin/scatter QC plots, normalization, HVG selection, PCA/UMAP/t-SNE, Leiden, markers and dot plots/heatmaps/violin plots/spatial expression plots. Spatial plot point sizes can be overridden using `spot_size` / `size` in the configuration. |
| `base.py` | `Base` class and shared functions: `paths_from_args()` (parses paths from arguments such as `-i/-o/-c/-s`), `count_cluster_genes()` (generates marker count tables), and `safe_save_df()` |
| `multi_analysis.py` | Multi-sample analysis driver: parses case/control groups from the `group` configuration, submits `multi_sample_integrate.py` for each group, and summarizes cluster markers and upregulated/downregulated marker counts |
| `multi_sample_integrate.py` | Core step 2 implementation: `multi_h5ad_analysis(Anndata_analysis)` performs merging, Harmony integration, reclustering, cluster marker identification, and between-sample differential analysis |

### `utils/` (Shared Python Utilities)

| File | Description |
| --- | --- |
| `config.py` | `ConfigParser`: reads tab-delimited configuration files |
| `io.py` | `mkfolder()` (with `makedirs` semantics), `create_symlink_if_not_exists()` |
| `logger.py` | `print_with_time()`, `Logger`: timestamped logging |
| `parser.py` | `DataParser`: command-line argument and metadata parsing |
| `colors.py` | Discrete color palette definitions |
| `runner.py` | `RInterface`: generates shell scripts, executes local parallel tasks using `paralleltask`, and supports resuming via `.done` checkpoints |
| `rm_utils.py` | Compatibility copies of the above utilities (earlier function signatures) |

### `02.find_all_markers.R`

Identifies markers in the integrated object. All paths and thresholds can be overridden using environment variables (`RDS_IN`, `OD`, `GENE_MAP`, `CLUSTER_COL`, `ASSAY` …):

1. Load the integrated Seurat object, normalize and scale the data.
2. Remove stray bins outside the tissue (`STRAY_BARCODES`, outliers in V6_internode manually identified from spatial clustering plots).
3. Map gene symbols to gene IDs (retain symbols for one-to-many mappings to avoid losing genes).
4. Run `Seurat::FindAllMarkers` (Wilcoxon, each cluster vs. all others).
5. Filter using `p_val_adj < 0.05`, `avg_log2FC > 0.5`, `pct.1 > 0.2`, and `pct.1 - pct.2 > 0.1` (all thresholds are constants defined at the top of the script), and export TSV and RDS files.

### `03.marker_cluster_plots.R`

Generates marker-related figures, organized into the following sections (also listed in the script header):

| Section | Description |
| --- | --- |
| Q1 | Cluster UMAP / t-SNE |
| Q3 | Marker heatmaps (Seurat + ComplexHeatmap), downsampled heatmaps, and GO BP summaries for each cluster |
| Q4 | Marker gene panels: top markers per cluster, user-defined gene lists, and genes filtered out upstream (replotted after renaming) |
| Q5 | Spatial grid plots of candidate genes |
| Q6 | Spatial panels of plant hormone-related gene sets (one hormone per Excel worksheet) |
| Final section | UMAP / t-SNE for each single-sample object |

This script depends on the upstream `stRNA_DZH/stRNA_basic/src` directory (numbered utility scripts such as `00.common.R`), `pipeline_common.R`, and `config/spatial_visualization.config`. All paths are configured in Section 0 of the script.

---

## 02. Pseudotime Analysis (`02.Peseuodtime-analysis/`)

### `monocle2.R`

A complete monocle2 pseudotime workflow based on Seurat objects, with command-line arguments parsed by `getopt` (run `Rscript monocle2.R -h` for full usage information). The main steps are:

1. Convert Seurat objects to `CellDataSet` (supports the `Spatial` assay; SCTransform / built-in normalization).
2. **Ordering gene selection**: `-r/--ordering_method` supports `HVG`, `dispersion`, `DEG`, and combinations thereof. Each method produces a separate set of results under `ordering_by_<method>/`. Use `-m/--extra_genes` to forcibly include additional ordering genes.
3. Perform `DDRTree` dimensionality reduction and `orderCells` (`-R/--root_cell` specifies the starting cell type or barcode).
4. Generate trajectory plots, density plots, violin plots, State pie charts, and association tests between State and groups.
5. **Branch analysis**: BEAM, branch heatmaps, and GO/KEGG enrichment of branch-associated genes. The enrichment script is specified by `-E/--enrich_script`, with `enrich_analysis.R` automatically located by default.
6. Plot dynamic expression of key genes (`-G/--gene_set`; visualization only, not used for ordering).
7. **Customized spatial plots (60–65)**: section panels, flow/bin/autocorrelation plots, etc. Orientation and point size are controlled by `-M/-X/-Y/-Z`, and section order by `-A`.
8. Color schemes are consistent globally for cluster, labels, sample, and State, are red–green color vision deficiency friendly, and can be specified using `-C/-T/-P/-L`.

Useful workflow parameters:

- `-D/--remove_celltype`: remove specified cell types before analysis and **automatically invalidate relevant caches**.
- `-O/--only_spatial`: run only the spatial plotting step (step 7), reusing cached `ordering_by_*/*cds_after_ordering*.rds` files to regenerate plots within seconds.
- `-j/--workers`: controls both the `sctransform` future backend and monocle PSOCK parallelization.
- Caches: `hvg_cache.rds`, `differentialGeneTest_cache.rds`, `cds_after_ordering.rds`, `branch_point_*`, etc. Computationally intensive steps are automatically skipped on subsequent runs.

### `run_monocle2_single.sh`

A runnable example of a single monocle2 job (`V6_labels`, grouping column `labels`, starting region `GT`), also serving as a template for parameter tuning and troubleshooting. Batch execution uses Slurm array jobs in the pipeline (`run_monocle2_pseudotime.slurm` + `monocle2_jobs.tsv`, not included in this directory). The script defines the R interpreter, pipeline directory, GO/KEGG annotations, gene filtering lists, marker gene sets, sample order, and cluster color schemes in one place.

---

## 03. Region-Level Integrative Analysis (`03.Region_DE_enrichment/`)

The three scripts are executed sequentially. Configuration settings (paths, region mapping, comparison groups, and thresholds) are centralized in Section 0 of each script.

### `01.ST_SM_spot_matching.R` — Mapping SM Spots to ST

Spatial metabolomics (SM) spots, represented by a spot-level Seurat object containing physical coordinates and a `META` assay, are matched by coordinates to ST spots in the same tissue section. Each SM spot inherits the cluster label of its nearest ST spot, enabling **region-level** metabolite comparisons.

1. Rename SM barcodes: `[sample]_[digits]` → `[digits]_[new_sample]` (`NAME_MAP` maintains the correspondence between old and new sample names).
2. Correct invalid characters in the `pca.meta` dimensionality reduction key (`pca.meta_` → `pcameta_`).
3. Rename image slots accordingly, reconstruct `orig.ident`, and validate the changes.
4. Perform **FNN nearest-neighbor matching** for each section (automatically try coordinate flipping, with optional global translation adjustment).
5. Generate QC figures and summary statistics tables.
6. Export the SM object with `st_cluster` labels (`OUT_RDS`, used by scripts 02/03).

### `02.SM_region_DE_analysis.R` — Region-Level Differential Metabolite Analysis

- Convert ST clusters to region names using the fixed `REGION_MAP`: `0 ~ "GT"; 1 ~ "Xyl"; 2 ~ "Phl"; 3 ~ "Epi"; 4 ~ "TB_EP"`. Validate consistency after mapping (labels outside 0–4 trigger an error; spots without an ST match are assigned `NA` and excluded from differential tests).
- Apply TIC (total ion current; relative counts) normalization to the `META` assay and attach the `m/z`-to-compound annotation table.
- Because `TB_EP` is absent from `V8_internode_down`, exclude this region entirely from the differential testing object `sm3` (`sm2` retains all spots for spatial visualization).
- Perform **unpaired t-tests** and **Wilcoxon rank-sum tests** separately for the four comparisons in `COMPARISONS` (`V8up_vs_V8down`, `V6internode_vs_V6node`, `V6internode_vs_V8up`, `V6node_vs_V8down`) × five regions, with BH correction within each region.
- Significance criteria: `p_adj < 0.05` and `|log2FC| > 1`, with a detection proportion ≥10% in at least one group.
- Outputs: `01.t_test/` and `02.wilcox_test/` (one full results table and one significant results table per comparison × region), together with mean ± SD bar plots of the top significant metabolites.

### `03.Region_gene_metabolite_expression.R` — Regional Gene Expression and Metabolite Abundance Profiles

- Spatial expression plots for two candidate gene panels (12 and 15 genes).
- Quantify and annotate **detected genes and metabolites** per sample and per sample × region.
- Metabolite filtering criterion (the sole criterion used in this script): total abundance within a region ≥ the **75th percentile** of nonzero metabolite abundances in that region (`ABUNDANCE_QUANTILE = 0.75`).
- Gene-level QC: spots with `nCount ≥ 200` and `nFeature ≥ 100`; features must be detected in at least 10 spots.
- Summarize results in a multi-sheet Excel workbook containing `Sample_summary`, `Region_summary`, and `Abundance_Q75` (`00.expressed_filter_statistics.xlsx`).

---

## 04. Pixel-level Spatial Metabolomics (`04.Spatial_metabolomics/`)

This module analyzes MALDI-2 MSI data acquired on a Bruker timsTOF fleX at a pixel size of 50 µm. The exported vendor object contains 3,761 m/z features and 26,375 pixels. Compound identities are putative accurate-mass annotations because no MS/MS fragmentation was acquired. Sections are clustered separately to avoid clustering driven by differences in detection sensitivity. ST region labels serve as anatomical references rather than clustering inputs; SM cluster numbers are independent between sections.

### Input data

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

The annotation table is optional; registered coordinates are required. Annotation curation and ST–MSI registration are upstream preprocessing steps not implemented in these three R scripts. `methods.txt` documents annotation filtering (mass error ≤10 ppm), similarity-transform registration, and k-nearest-neighbor region label transfer (k=5, nearest distance ≤60 µm, agreement ≥60%).

### `01_clustering_qc.R` — Pixel QC and clustering

- Load the sparse matrix, metadata and registered coordinates; remove pixels without registered coordinates and summarize detected features, total ion counts and region labels. No feature-count filtering is applied by default (`--min_features 0`).
- Process each section separately using LogNormalize (scale factor 10,000), vst variable feature selection (2,000 features), scaling, PCA (30 PCs), neighbor graph construction (first 15 PCs), Louvain clustering (resolutions 0.1–0.9; main resolution 0.4), and UMAP.
- Assess agreement with ST regions using the adjusted Rand index (ARI).
- Outputs: `01_clustering/objects/00_pixels_all.rds`, per-section `*_pixels.rds`, QC/resolution scan/cluster size/pixel label tables, UMAP plots and spatial cluster maps.

### `02_cluster_markers.R` — Differential metabolites and cluster correlations

- Within each section, compare each cluster against all remaining pixels using the Wilcoxon rank-sum test implemented in `presto::wilcoxauc`, with BH correction. Default criteria are `padj < 0.05`, `abs(logFC) >= 1` (natural-log scale), and `pct_in >= 10` (at least 10% of pixels in the cluster). Export the top 10 significant features per cluster.
- Pool the union of significant features across sections, calculate cluster mean normalized log abundances (pseudobulk), and Z-score each feature within its own section. Clip heatmap values at ±2.5 and perform hierarchical clustering using Euclidean distance and complete linkage.
- Assign `region_like` labels based on enrichment of each region relative to its section-wide background fraction. Calculate Pearson correlations from cluster mean profiles using all shared features, not only significant features.
- Outputs: full and significant marker tables, `top_markers.tsv`, `union_features.tsv`, `cluster_region_like.tsv`, `cluster_mean_z.tsv`, and correlation matrices under `02_cluster_markers/tables/`, together with heatmaps under `figures/`.

### `03_spatial_abundance.R` — Spatial abundance maps

- Calculate relative abundance as `log1p(count / pixel library size × 10000)`; specify m/z features via `--features` or a two-column `--feature_file` (tag, feature).
- Arrange sections in the order V6 node, V6 internode, V8 internode down, and V8 internode up, bottom-aligned at true relative scale, with default 500 µm gaps, 50 µm pixels and a common 1 mm scale bar.
- Use a jet color map with a shared scale across sections for each feature, ranging from zero to the feature maximum plus 0.2 rounded upward to 0.1. Override the upper bound using `--scale_max` if needed.
- Outputs: PNG/PDF maps for each feature under `03_abundance/figures/`, plus `tables/abundance_summary.tsv` and `tables/layout_geometry.tsv`.

### Example commands (from the repository root)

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

### Reproducibility and interpretation notes

- `methods.txt` reports R 4.5.3, Seurat 5.5.1, SeuratObject 5.4.0, Matrix 1.7-6, presto 1.1.0, ggplot2 4.0.3, patchwork 1.3.2, pheatmap, and RColorBrewer 1.1-3. Each script records `command.txt` and `session_info.txt`; the clustering and marker scripts default to seed 20261026.
- Each tissue condition is represented by a single section. Pixels are not independent biological replicates; interpret differential tests alongside effect sizes and consistency across sections.
- `presto::wilcoxauc` reports `pct_in` on a 0–100 percentage scale; the default `--pct_in 10` corresponds to 10% detection.
- The fixed ST mapping is 0 = GT, 1 = Xyl, 2 = Phl, 3 = Epi, 4 = TB_EP. Module 04 reads `st_region` directly; SM cluster numbers are independent of ST region IDs.

---

## Software Environment and Dependencies

| Module | Dependencies |
| --- | --- |
| 04 | R + `Seurat`, `Matrix`, `ggplot2`, `patchwork`, `presto`, `pheatmap`, `RColorBrewer`; exported MSI matrix and registered coordinates |
| 01 steps 1/2 | Python 3 + `scanpy`, `anndata`, `harmonypy`, `leidenalg`, `matplotlib` (conda `Stereo` environment); `paralleltask` (`utils/runner.py`) |
| 01 R scripts / 02 / 03 | R + `Seurat`, `dplyr`, `ComplexHeatmap`, `patchwork`, `FNN`, `monocle2`, `getopt`, `openxlsx`, `readxl`, `data.table` |
| Upstream pipeline (external dependencies) | `stRNA_DZH/stRNA_basic/src/*.R`, `pipeline_common.R`, `Plant_cell_Theme.R`, `config/spatial_visualization.config` |
| Reference data | *Zea mays* B73 RefGen_v4 genome and annotation, `gene_id_name` mapping table, mitochondrial/plastid/ribosomal gene lists, maize GO/KEGG annotations, and SM compound identification table |

---

## Usage Notes

1. **Update paths:** Input and output paths in the R scripts (`02.find_all_markers.R`, `03.marker_cluster_plots.R`, and the three scripts referenced under `02/03`) are defined in the initial “0. Configuration” section. Modify this section when moving to another machine. The first two R scripts also support environment variable overrides.
2. **Centralized configuration:** All thresholds and parameters for module 01 are defined in `config_harmony_EN.txt`. Comparison groups, region mapping, and significance thresholds for module 03 are defined in Section 0 of the scripts.
3. **Fixed region naming:** `0 ~ "GT"; 1 ~ "Xyl"; 2 ~ "Phl"; 3 ~ "Epi"; 4 ~ "TB_EP"`. This mapping is used throughout the results of modules 02/03 and determines cluster color order. Synchronize all relevant scripts before making changes.
4. **Rerunning analyses:** monocle2 uses hierarchical caching; `-O` allows spatial plots to be regenerated independently. The stray bin list in `02.find_all_markers.R` was manually verified and must be reassessed when using new data.
5. **Directory spelling:** `02.Peseuodtime-analysis` is retained unchanged, and all script and documentation references follow this path.
