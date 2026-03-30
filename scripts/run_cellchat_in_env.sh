#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SKILL_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

PARAMS_FILE="${SKILL_DIR}/references/cellchat_params.txt"
INPUT_H5AD=""
INPUT_SEURAT_RDS=""
INPUT_SEURAT_RDATA=""
CELLCHAT_RDS=""
OUTPUT_DIR=""
FIG_DIR=""
SETUP_CHOICE=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --params)
      PARAMS_FILE="$2"
      shift 2
      ;;
    --input)
      INPUT_H5AD="$2"
      shift 2
      ;;
    --input-seurat-rds)
      INPUT_SEURAT_RDS="$2"
      shift 2
      ;;
    --input-seurat-rdata)
      INPUT_SEURAT_RDATA="$2"
      shift 2
      ;;
    --input-seurat-r)
      INPUT_SEURAT_RDS="$2"
      shift 2
      ;;
    --cellchat-rds)
      CELLCHAT_RDS="$2"
      shift 2
      ;;
    --output)
      OUTPUT_DIR="$2"
      shift 2
      ;;
    --fig)
      FIG_DIR="$2"
      shift 2
      ;;
    --setup)
      SETUP_CHOICE="$2"
      shift 2
      ;;
    *)
      echo "[ERROR] Unknown argument: $1" >&2
      exit 1
      ;;
  esac
done

if [[ -z "${OUTPUT_DIR}" || -z "${FIG_DIR}" ]]; then
  echo "[ERROR] Required: --output <output_dir> --fig <fig_dir>" >&2
  exit 1
fi

mode_count=0
[[ -n "${INPUT_H5AD}" ]] && mode_count=$((mode_count + 1))
[[ -n "${INPUT_SEURAT_RDS}" ]] && mode_count=$((mode_count + 1))
[[ -n "${INPUT_SEURAT_RDATA}" ]] && mode_count=$((mode_count + 1))
[[ -n "${CELLCHAT_RDS}" ]] && mode_count=$((mode_count + 1))

if [[ ${mode_count} -gt 1 ]]; then
  echo "[ERROR] Use exactly one input mode: --input <h5ad> OR --input-seurat-rds <seurat.rds> OR --input-seurat-rdata <seurat.RData> OR --cellchat-rds <cellchat.rds>" >&2
  exit 1
fi

if [[ ${mode_count} -eq 0 ]]; then
  echo "[ERROR] Provide one input mode: --input <h5ad> OR --input-seurat-rds <seurat.rds> OR --input-seurat-rdata <seurat.RData> OR --cellchat-rds <cellchat.rds>." >&2
  exit 1
fi

if [[ -n "${INPUT_H5AD}" && ! -f "${INPUT_H5AD}" ]]; then
  echo "[ERROR] Input h5ad not found: ${INPUT_H5AD}" >&2
  exit 1
fi

if [[ -n "${INPUT_SEURAT_RDS}" && ! -f "${INPUT_SEURAT_RDS}" ]]; then
  echo "[ERROR] Input Seurat rds not found: ${INPUT_SEURAT_RDS}" >&2
  exit 1
fi

if [[ -n "${INPUT_SEURAT_RDATA}" && ! -f "${INPUT_SEURAT_RDATA}" ]]; then
  echo "[ERROR] Input Seurat RData not found: ${INPUT_SEURAT_RDATA}" >&2
  exit 1
fi

if [[ -n "${CELLCHAT_RDS}" && ! -f "${CELLCHAT_RDS}" ]]; then
  echo "[ERROR] Input CellChat rds not found: ${CELLCHAT_RDS}" >&2
  exit 1
fi
if [[ ! -f "${PARAMS_FILE}" ]]; then
  echo "[ERROR] Params file not found: ${PARAMS_FILE}" >&2
  exit 1
fi

PARAMS_DIR="$(cd "$(dirname "${PARAMS_FILE}")" && pwd)"

resolve_path() {
  local p="$1"
  if [[ -z "${p}" ]]; then
    echo ""
  elif [[ "${p}" = /* ]]; then
    echo "${p}"
  else
    echo "${PARAMS_DIR}/${p}"
  fi
}

read_kv_file() {
  local file="$1"
  while IFS= read -r line || [[ -n "$line" ]]; do
    line="$(echo "$line" | sed 's/[[:space:]]*$//')"
    [[ -z "$line" || "$line" =~ ^# ]] && continue
    [[ "$line" != *"="* ]] && continue
    local key="${line%%=*}"
    local val="${line#*=}"
    key="$(echo "$key" | xargs)"
    val="${val%%#*}"
    val="$(echo "$val" | xargs)"
    printf -v "$key" "%s" "$val"
  done < "$file"
}

read_kv_file "${PARAMS_FILE}"

RUNTIME_ROOT_DEFAULT="${SKILL_DIR}/_runtime"
: "${runtime_mamba_root_prefix:=${RUNTIME_ROOT_DEFAULT}/micromamba-root}"
: "${runtime_conda_pkgs_dirs:=${RUNTIME_ROOT_DEFAULT}/micromamba-pkgs}"
: "${runtime_env_prefix:=${RUNTIME_ROOT_DEFAULT}/skill-envs/cellchat}"
: "${runtime_r_libs_user:=${RUNTIME_ROOT_DEFAULT}/skill-envs/cellchat-rlibs}"
: "${setup_mode:=auto}"
: "${group_col:=auto}"
: "${seurat_assay:=auto}"
: "${seurat_rdata_object:=}"
: "${expr_layer:=auto}"
: "${max_cells:=20000}"
: "${random_seed:=123}"
: "${x_angle_default:=45}"
: "${x_angle_dense:=30}"
: "${dense_label_threshold:=12}"
: "${pmel_focus_analysis:=true}"
: "${pmel_focus_group:=PMEL_high}"
: "${pmel_group_regex:=^PMEL_}"

if [[ -z "${SETUP_CHOICE}" ]]; then
  SETUP_CHOICE="${setup_mode}"
fi
SETUP_CHOICE="$(echo "${SETUP_CHOICE}" | tr '[:upper:]' '[:lower:]')"
if [[ "${SETUP_CHOICE}" != "yes" && "${SETUP_CHOICE}" != "no" && "${SETUP_CHOICE}" != "auto" ]]; then
  echo "[ERROR] --setup must be yes|no|auto" >&2
  exit 1
fi

PMEL_FOCUS_ANALYSIS="$(echo "${pmel_focus_analysis}" | tr '[:upper:]' '[:lower:]')"
if [[ "${PMEL_FOCUS_ANALYSIS}" != "true" && "${PMEL_FOCUS_ANALYSIS}" != "false" && "${PMEL_FOCUS_ANALYSIS}" != "1" && "${PMEL_FOCUS_ANALYSIS}" != "0" && "${PMEL_FOCUS_ANALYSIS}" != "yes" && "${PMEL_FOCUS_ANALYSIS}" != "no" ]]; then
  PMEL_FOCUS_ANALYSIS="true"
fi

MICROMAMBA_BIN="${RUNTIME_ROOT_DEFAULT}/tools/bin/micromamba"
if [[ ! -x "${MICROMAMBA_BIN}" ]]; then
  MICROMAMBA_BIN="$(command -v micromamba || true)"
fi
if [[ -z "${MICROMAMBA_BIN}" ]]; then
  echo "[ERROR] micromamba not found. Run setup_linux_env.sh first." >&2
  exit 1
fi

export MAMBA_ROOT_PREFIX="${runtime_mamba_root_prefix}"
export CONDA_PKGS_DIRS="${runtime_conda_pkgs_dirs}"
export R_LIBS_USER="${runtime_r_libs_user}"

deps_ok() {
  [[ -f "${runtime_env_prefix}/conda-meta/history" ]] || return 1

  "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" python - <<'PY' >/dev/null 2>&1
import anndata, numpy, pandas, scipy, h5py
print("python_ok")
PY
  [[ $? -eq 0 ]] || return 1

"${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" Rscript - <<'RS' >/dev/null 2>&1
ok <- TRUE
for (pkg in c("CellChat","Matrix","data.table","ggplot2","dplyr","future","SeuratObject")) {
  if (!suppressWarnings(requireNamespace(pkg, quietly = TRUE))) ok <- FALSE
}
quit(status = ifelse(ok, 0, 1))
RS
  [[ $? -eq 0 ]] || return 1
  return 0
}

run_setup() {
  echo "[INFO] Running environment setup for cellchat"
  local setup_params
  setup_params="$(mktemp)"
  cat > "${setup_params}" <<EOF
mamba_root_prefix = ${runtime_mamba_root_prefix}
conda_pkgs_dirs = ${runtime_conda_pkgs_dirs}
env_prefix = ${runtime_env_prefix}
r_libs_user = ${runtime_r_libs_user}
pip_cache_dir = ${RUNTIME_ROOT_DEFAULT}/pip-cache
r_packages_file = references/r_packages.txt
cellchat_repo = jinworks/CellChat
cran_mirror = https://cloud.r-project.org
EOF
  if bash "${SKILL_DIR}/scripts/setup_linux_env.sh" --params "${setup_params}"; then
    rm -f "${setup_params}"
  else
    rm -f "${setup_params}"
    return 1
  fi
}

if [[ "${SETUP_CHOICE}" == "yes" ]]; then
  run_setup
elif [[ "${SETUP_CHOICE}" == "no" ]]; then
  if ! deps_ok; then
    echo "[ERROR] Env/dependencies not ready while --setup no was requested." >&2
    exit 1
  fi
else
  if deps_ok; then
    echo "[INFO] Existing env + packages detected, skip setup."
  else
    run_setup
  fi
fi

if ! deps_ok; then
  echo "[ERROR] Env check failed after setup/check stage." >&2
  exit 1
fi

mkdir -p "${OUTPUT_DIR}" "${FIG_DIR}" "${OUTPUT_DIR}/prepared"

if [[ -n "${INPUT_H5AD}" ]]; then
  echo "[INFO] Preparing h5ad input (sampling if needed)"
  "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" python "${SKILL_DIR}/scripts/prepare_cellchat_input.py" \
    --input-h5ad "${INPUT_H5AD}" \
    --output-dir "${OUTPUT_DIR}/prepared" \
    --group-col "${group_col}" \
    --expr-layer "${expr_layer}" \
    --max-cells "${max_cells}" \
    --seed "${random_seed}"

  echo "[INFO] Running CellChat analysis and visualization"
  "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" Rscript "${SKILL_DIR}/scripts/run_cellchat_analysis.R" \
    --input-dir "${OUTPUT_DIR}/prepared" \
    --output-dir "${OUTPUT_DIR}" \
    --fig-dir "${FIG_DIR}" \
    --params "${PARAMS_FILE}"
elif [[ -n "${INPUT_SEURAT_RDS}" || -n "${INPUT_SEURAT_RDATA}" ]]; then
  INPUT_SEURAT_R="${INPUT_SEURAT_RDS}"
  if [[ -n "${INPUT_SEURAT_RDATA}" ]]; then
    INPUT_SEURAT_R="${INPUT_SEURAT_RDATA}"
  fi
  echo "[INFO] Preparing Seurat R object input (sampling if needed): ${INPUT_SEURAT_R}"
  if [[ -n "${seurat_rdata_object}" ]]; then
    "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" Rscript "${SKILL_DIR}/scripts/prepare_cellchat_input_from_seurat.R" \
      --input-r "${INPUT_SEURAT_R}" \
      --rdata-object "${seurat_rdata_object}" \
      --output-dir "${OUTPUT_DIR}/prepared" \
      --group-col "${group_col}" \
      --assay "${seurat_assay}" \
      --expr-layer "${expr_layer}" \
      --max-cells "${max_cells}" \
      --seed "${random_seed}"
  else
    "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" Rscript "${SKILL_DIR}/scripts/prepare_cellchat_input_from_seurat.R" \
      --input-r "${INPUT_SEURAT_R}" \
      --output-dir "${OUTPUT_DIR}/prepared" \
      --group-col "${group_col}" \
      --assay "${seurat_assay}" \
      --expr-layer "${expr_layer}" \
      --max-cells "${max_cells}" \
      --seed "${random_seed}"
  fi

  echo "[INFO] Running CellChat analysis and visualization"
  "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" Rscript "${SKILL_DIR}/scripts/run_cellchat_analysis.R" \
    --input-dir "${OUTPUT_DIR}/prepared" \
    --output-dir "${OUTPUT_DIR}" \
    --fig-dir "${FIG_DIR}" \
    --params "${PARAMS_FILE}"
else
  echo "[INFO] Plotting from existing CellChat object: ${CELLCHAT_RDS}"
  "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" Rscript "${SKILL_DIR}/scripts/plot_cellchat_from_rds.R" \
    --cellchat-rds "${CELLCHAT_RDS}" \
    --output-dir "${OUTPUT_DIR}" \
    --fig-dir "${FIG_DIR}" \
    --params "${PARAMS_FILE}"
fi

if [[ "${PMEL_FOCUS_ANALYSIS}" == "true" || "${PMEL_FOCUS_ANALYSIS}" == "1" || "${PMEL_FOCUS_ANALYSIS}" == "yes" ]]; then
  if [[ -f "${OUTPUT_DIR}/cellchat_result.rds" ]]; then
    echo "[INFO] Running PMEL focus pathway analysis"
    "${MICROMAMBA_BIN}" run -p "${runtime_env_prefix}" Rscript "${SKILL_DIR}/scripts/analyze_pmel_pathways.R" \
      --cellchat-rds "${OUTPUT_DIR}/cellchat_result.rds" \
      --output-dir "${OUTPUT_DIR}" \
      --fig-dir "${FIG_DIR}" \
      --focus-group "${pmel_focus_group}" \
      --pmel-regex "${pmel_group_regex}" \
      --x-angle-default "${x_angle_default}" \
      --x-angle-dense "${x_angle_dense}" \
      --dense-label-threshold "${dense_label_threshold}"
  else
    echo "[WARN] Skip PMEL focus analysis because cellchat_result.rds is missing."
  fi
fi

echo "[OK] CellChat pipeline finished."
