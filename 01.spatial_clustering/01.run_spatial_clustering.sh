#!/usr/bin/env bash
# =============================================================================
# run_spatial_clustering.sh
# -----------------------------------------------------------------------------
# Spatial clustering of Stereo-seq sections of the maize stem (two steps).
#
#   step 1  per-sample analysis      -> modules/Anndata_analysis.py
#           QC, normalisation, HVG selection, PCA / tSNE / UMAP, Leiden
#           clustering and cluster markers -> <sample>.single.h5ad
#
#   step 2  multi-sample integration -> modules/multi_sample_integrate.py
#           merge the single-sample objects, Harmony batch correction,
#           re-clustering, cluster markers and sample-vs-sample DE
#           -> <group>.group.h5ad
#
# Usage
#   bash run_spatial_clustering.sh          # step 1, then step 2
#   STEP=1 bash run_spatial_clustering.sh   # step 1 only
#   STEP=2 bash run_spatial_clustering.sh   # step 2 only
#
# The suffix of GROUP_STR selects the integration mode:
#   /1      merge the samples only, no batch correction
#   /batch  run Harmony batch correction (default)
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# 1. Settings (every value can be overridden from the environment)
# -----------------------------------------------------------------------------
# Directory of this script; the pipeline modules and configs live next to it.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# Python interpreter of the conda environment providing scanpy / anndata /
# harmonypy / leidenalg.
PYTHON="${PYTHON:-/home/research/software/miniconda3/envs/Stereo/bin/python}"

# Pipeline modules (Anndata_analysis.py, multi_sample_integrate.py, utils/).
MODULES="${MODULES:-$SCRIPT_DIR/modules}"

# Config files: they may be shared, or a dedicated single-sample config can be
# given for step 1 (e.g. a different resolution).
CONFIG_SINGLE="${CONFIG_SINGLE:-$SCRIPT_DIR/config_harmony_EN.txt}"
CONFIG_MULTI="${CONFIG_MULTI:-$SCRIPT_DIR/config_harmony_EN.txt}"

# Input h5ad directory (one <sample>.<bin>.h5ad per section) and the binning
# resolution produced by SAW (bin20 / bin50 / bin80 ...).
BASEDIR="${BASEDIR:-/work/home/acwa6ckat9/Stereoseq/ZeaMay_st_sm/00.h5ad}"
BIN="${BIN:-bin80}"

# Output root: <OUT_ROOT>/<BIN>/00.single for step 1, <OUT_ROOT>/<BIN>/multi
# for step 2.
OUT_ROOT="${OUT_ROOT:-/work/home/acwa6ckat9/Stereoseq/ZeaMay_st_sm/01.clustering}"
OD_SINGLE="$OUT_ROOT/$BIN/00.single"
OD_MULTI="$OUT_ROOT/$BIN/multi"
LOG_DIR="$OUT_ROOT/$BIN/logs"

# Sections to analyse, in the order used to build the group string.
SAMPLES=(V6_internode V6_node V8_internode_down V8_internode_up)

# Group for step 2: "<name>:<case1>__<case2>_vs_<ctrl1>__<ctrl2>/<suffix>".
# An empty control side ("_vs_/batch") keeps the cluster-level analysis only
# and skips the sample-vs-sample comparison.
SUFFIX_GROUP="${SUFFIX_GROUP:-batch}"

# Threads used by the steps that accept parallel work.
THREADS="${THREADS:-30}"

# Steps to run: 1, 2 or "1 2".
STEP="${STEP:-1 2}"

# -----------------------------------------------------------------------------
# 2. Helpers
# -----------------------------------------------------------------------------
log() { echo "[$(date '+%F %T')] $*"; }

require_file() {
  if [[ ! -e "$1" ]]; then
    echo "[error] file not found: $1" >&2
    exit 1
  fi
}

# Join the remaining arguments with the given separator (empty input -> empty).
join_by() {
  local sep="$1"; shift
  local out="" x
  for x in "$@"; do
    if [[ -z "$out" ]]; then
      out="$x"
    else
      out="$out$sep$x"
    fi
  done
  printf '%s' "$out"
}

for f in "$PYTHON" "$MODULES/Anndata_analysis.py" "$MODULES/multi_sample_integrate.py" \
         "$CONFIG_SINGLE" "$CONFIG_MULTI"; do
  require_file "$f"
done

mkdir -p "$OD_SINGLE" "$OD_MULTI" "$LOG_DIR"

# -----------------------------------------------------------------------------
# 3. Step 1: per-sample analysis (one process per section)
# -----------------------------------------------------------------------------
run_step1() {
  log "step 1: per-sample analysis ($BIN, ${#SAMPLES[@]} sections)"
  local pids=() sample h5ad od log_file
  for sample in "${SAMPLES[@]}"; do
    h5ad="$BASEDIR/$sample.$BIN.h5ad"
    od="$OD_SINGLE"
    log_file="$LOG_DIR/$sample.single.log"
    require_file "$h5ad"
    mkdir -p "$od"
    log "  submit $sample -> $od"
    "$PYTHON" "$MODULES/Anndata_analysis.py" \
      -i "$h5ad" \
      -o "$od" \
      -c "$CONFIG_SINGLE" \
      -s "$sample" \
      > "$log_file" 2>&1 &
    pids+=("$!")
  done
  # Fail the whole step as soon as one sample fails.
  for pid in "${pids[@]}"; do
    wait "$pid"
  done
  log "step 1 finished"
}

# -----------------------------------------------------------------------------
# 4. Step 2: multi-sample integration (Harmony) and joint clustering
# -----------------------------------------------------------------------------
run_step2() {
  local h5ads=() sample h5ad
  for sample in "${SAMPLES[@]}"; do
    h5ad="$OD_SINGLE/$sample.single.h5ad"
    require_file "$h5ad"
    h5ads+=("$h5ad")
  done

  # Comma separated input list expected by multi_sample_integrate.py.
  local input
  input="$(join_by ',' "${h5ads[@]}")"

  # "<name>:case1__case2_vs_control/batch"; the case side is every section,
  # so the run only reports cluster markers (no control group supplied).
  local case_str group_str
  case_str="$(join_by '__' "${SAMPLES[@]}")"
  group_str="G1:${case_str}_vs_/${SUFFIX_GROUP}"

  log "step 2: multi-sample integration"
  log "  group: $group_str"
  "$PYTHON" "$MODULES/multi_sample_integrate.py" \
    -i "$input" \
    -o "$OD_MULTI" \
    -c "$CONFIG_MULTI" \
    -g "$group_str" \
    2>&1 | tee "$LOG_DIR/multi_sample_integrate.log"
  log "step 2 finished -> $OD_MULTI"
}

# -----------------------------------------------------------------------------
# 5. Entry point
# -----------------------------------------------------------------------------
for s in $STEP; do
  case "$s" in
    1) run_step1 ;;
    2) run_step2 ;;
    *) echo "[error] unknown STEP '$s' (allowed: 1 2)" >&2; exit 1 ;;
  esac
done

log "all requested steps completed"
