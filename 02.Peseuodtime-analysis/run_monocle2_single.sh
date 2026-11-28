#!/usr/bin/env bash
# =============================================================================
# run_monocle2_single.sh
# -----------------------------------------------------------------------------
# Runnable example: one monocle2 pseudotime job of the maize stem ST + SM
# project (sample "V6_labels", grouping column "labels").
#
# Use it as a template for a quick manual run / debugging. For the full batch
# (8 jobs, one Slurm array task each) use run_monocle2_pseudotime.slurm with
# monocle2_jobs.tsv instead.
#
# Usage
#   bash run_monocle2_single.sh             # run this job
#   bash run_monocle2_single.sh --help      # print this header and exit
#   Rscript monocle2.R -h                   # the R script's own usage
# =============================================================================

set -euo pipefail

if [[ "${1:-}" == "--help" || "${1:-}" == "-h" ]]; then
  # Print the header comment block (line 2 up to the first empty line).
  sed -n '2,/^$/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
  exit 0
fi

# -----------------------------------------------------------------------------
# 1. Executables and shared reference files
# -----------------------------------------------------------------------------
# R of the conda env providing Seurat / monocle2 / getopt.
RSCRIPT="${RSCRIPT:-/work/home/acwa6ckat9/miniconda3/envs/saw/bin/Rscript}"

# Project root: holds rds/, the annotation files and the pipeline copy.
PROJECT_ROOT="${PROJECT_ROOT:-/work/home/acwa6ckat9/Stereoseq/ZeaMay_st_sm/03.Pseudotime}"

# Pipeline code.
PIPELINE_DIR="${PIPELINE_DIR:-$PROJECT_ROOT/color_patch/stRNA_DZH}"
MONOCLE2_R="${MONOCLE2_R:-$PIPELINE_DIR/Pseudotime/v1.0/R/monocle2.R}"
ENRICH_R="${ENRICH_R:-$PIPELINE_DIR/Pseudotime/v1.0/R/enrich_analysis.R}"
STRNA_BASIC="${STRNA_BASIC:-$PIPELINE_DIR/stRNA_basic}"

# Reference files shared by all jobs.
GO_ANNOT="$PROJECT_ROOT/maize_GO_annotation.tsv"
KEGG_ANNOT="$PROJECT_ROOT/maize_KEGG_annotation.tsv"
GENE_FILTER="$PROJECT_ROOT/cp_mt_rb_genes_name.txt"   # genes dropped from the ordering set
GENE_SET="$PROJECT_ROOT/all_gene_name_marker.txt"     # plot-only marker genes

# -----------------------------------------------------------------------------
# 2. Parameters of this job
# -----------------------------------------------------------------------------
SEURAT_RDS="rds/pseudotime_rds1.sct.rds"   # Seurat object to analyse
ASSAY="Spatial"                            # assay holding the expression matrix
COLUMN="labels"                            # metadata column used for grouping
OUT_DIR="MONOCLE2_result_batch2/V6_labels" # output directory (created if absent)
SUFFIX="V6_labels"                         # run name / output file suffix
ROOT_CELL="GT"                             # pseudotime origin: cell type annotation
MARKER_FILE="all_gene_name_marker.txt"      # extra ordering genes, one per line
SAMPLE_ORDER="V6_node,V6_internode"         # order of the spatial slices

# Colours, shared by the cluster ids and the anatomical regions.
# Cluster -> region (fixed): 0 ~ "GT" (Ground tissue), 1 ~ "Xyl" (Xylem-associated),
#   2 ~ "Phl" (Phloem-associated), 3 ~ "Epi" (Epidermis-associated),
#   4 ~ "TB_EP" (Tiller Bud / Ear Primordium)
CLUSTER_COLORS="0=#9467BD,1=#FEFE36,2=#1f77b4,3=#ff7f0e,4=#D62728"
REGION_COLORS="GT=#9467BD,Xyl=#FEFE36,Phl=#1f77b4,Epi=#ff7f0e,TB_EP=#D62728"

# Relative paths above are resolved from the project root.
cd "$PROJECT_ROOT"
mkdir -p "$OUT_DIR"

# -----------------------------------------------------------------------------
# 3. Run monocle2
# -----------------------------------------------------------------------------
# -s  Seurat object                          -> SEURAT_RDS
# -a  assay with the expression matrix       -> ASSAY
# -l  grouping column (labels / sample)      -> COLUMN
# -n  number of ordering genes               -> 3000
# -r  ordering gene selection method         -> HVG,dispersion
# -g  GO annotation                          -> GO_ANNOT
# -k  KEGG annotation                        -> KEGG_ANNOT
# -f  output file suffix / run name          -> SUFFIX
# -o  output directory                       -> OUT_DIR
# -F  genes excluded from the ordering set   -> GENE_FILTER
# -S  draw spatial pseudotime figures        -> TRUE
# -y  utilities of the spatial pipeline      -> STRNA_BASIC
# -A  sample order of the spatial slices     -> SAMPLE_ORDER
# -E  enrichment script for branch genes     -> ENRICH_R
# -j  number of workers                      -> 30
# -C  cluster colours                        -> CLUSTER_COLORS
# -L  region / label colours                 -> REGION_COLORS
# -X  swap x/y on the spatial figures        -> TRUE
# -O  TRUE = redraw spatial figures only     -> FALSE (full pipeline)
# -G  genes drawn as dynamic expression figs -> GENE_SET
# -R  pseudotime origin (celltype / barcode) -> ROOT_CELL
# -m  extra genes forced into ordering set   -> MARKER_FILE
"$RSCRIPT" "$MONOCLE2_R" \
  -s "$SEURAT_RDS" \
  -a "$ASSAY" \
  -l "$COLUMN" \
  -n 3000 \
  -r HVG,dispersion \
  -g "$GO_ANNOT" \
  -k "$KEGG_ANNOT" \
  -f "$SUFFIX" \
  -o "$OUT_DIR" \
  -F "$GENE_FILTER" \
  -S TRUE \
  -y "$STRNA_BASIC" \
  -A "$SAMPLE_ORDER" \
  -E "$ENRICH_R" \
  -j 30 \
  -C "$CLUSTER_COLORS" \
  -L "$REGION_COLORS" \
  -X TRUE \
  -O FALSE \
  -G "$GENE_SET" \
  -R "$ROOT_CELL" \
  -m "$MARKER_FILE"

echo "[done] results written to $OUT_DIR"

# =============================================================================
# Appendix: remaining options of monocle2.R that this job does not use
# -----------------------------------------------------------------------------
#   -c, --cluster_col      metadata column holding cluster ids (default: clusters)
#   -p, --sample_col       metadata column holding samples (default: orig.ident)
#   -t, --label_col        metadata column holding cell labels (default: labels)
#   -D, --remove_celltype  cell types removed before the analysis, comma separated
#   -M, --sp_engine        spatial panel engine: manual (default) or seurat
#   -Y, --sp_flip          mirror the spatial figures: auto / none / x / y / xy
#   -Z, --sp_pt_size       spot diameter of the spatial panels (default 2.5)
#   -T, --state_color      colours of the State column
#   -P, --sample_color     colours of the sample column
#   -h, --help             usage of monocle2.R
# =============================================================================
