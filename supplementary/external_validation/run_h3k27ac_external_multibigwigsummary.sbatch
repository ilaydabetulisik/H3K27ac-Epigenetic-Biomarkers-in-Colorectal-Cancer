#!/bin/bash
#SBATCH -J h3k27ac_ext_mtx
#SBATCH -p YOUR_PARTITION
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -o h3k27ac_external_matrix.%j.out
#SBATCH -e h3k27ac_external_matrix.%j.err

set -euo pipefail

BASE="${BASE:?Set BASE}"
MARK="${MARK:-H3K27AC}"
EXTERNAL_DIR="${EXTERNAL_DIR:-${BASE}/external/GSE166254}"
OUT_DIR="${OUT_DIR:-${EXTERNAL_DIR}/classifier_validation/${MARK}}"
SCRIPT_DIR="${SCRIPT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}/supplementary/external_validation}"
SIF_DEEPTOOLS="${SIF_DEEPTOOLS:-${HOME}/singularity_cache/deeptools_3.5.6--pyhdfd78af_0.sif}"
SIF_R="${SIF_R:-${HOME}/singularity_cache/bioconductor_3.19.sif}"
RLIB="${RLIB:-${HOME}/Rlibs/chipseq_annot_bioc319}"
FEATURE_SETS="${FEATURE_SETS:-limma_FDR005_LFC05_UP_DOWN,DiffBind_FDR_UP_DOWN}"

mkdir -p "${BASE}/logs" "${OUT_DIR}/matrices"

echo "[INFO] Job started: $(date)"
echo "[INFO] Host: $(hostname)"
echo "[INFO] BASE: ${BASE}"
echo "[INFO] OUT_DIR: ${OUT_DIR}"
echo "[INFO] FEATURE_SETS: ${FEATURE_SETS}"

apptainer exec \
  -B "${BASE}:${BASE}" \
  -B "$RLIB:$RLIB:ro" \
  -B "${SCRIPT_DIR}:${SCRIPT_DIR}:ro" \
  "${SIF_R}" \
  env R_LIBS_USER="${RLIB}" BASE="${BASE}" MARK="${MARK}" EXTERNAL_DIR="${EXTERNAL_DIR}" OUT_DIR="${OUT_DIR}" \
  Rscript "${SCRIPT_DIR}/prepare_h3k27ac_external_classifier_inputs.R"

BIGWIG_LIST="${OUT_DIR}/${MARK}_external_matched_bigwigs.list"
LABEL_LIST="${OUT_DIR}/${MARK}_external_matched_bigwig_labels.list"
if [[ ! -s "${BIGWIG_LIST}" ]]; then
  echo "[ERROR] Missing or empty bigWig list: ${BIGWIG_LIST}" >&2
  exit 1
fi

mapfile -t BWFILES < "${BIGWIG_LIST}"
mapfile -t LABELS < "${LABEL_LIST}"

IFS=',' read -r -a SETS <<< "${FEATURE_SETS}"
for SET in "${SETS[@]}"; do
  BED="${OUT_DIR}/features/${MARK}_${SET}.bed"
  RAW="${OUT_DIR}/matrices/${MARK}_${SET}.external_multiBigwigSummary.tsv"
  NPZ="${OUT_DIR}/matrices/${MARK}_${SET}.external_multiBigwigSummary.npz"
  echo "[INFO] Running multiBigwigSummary for ${SET}: ${BED}"
  if [[ ! -s "${BED}" ]]; then
    echo "[ERROR] Missing feature BED: ${BED}" >&2
    exit 1
  fi

  apptainer exec \
    -B "${BASE}:${BASE}" \
    "${SIF_DEEPTOOLS}" \
    multiBigwigSummary BED-file \
      --BED "${BED}" \
      --bwfiles "${BWFILES[@]}" \
      --labels "${LABELS[@]}" \
      --outRawCounts "${RAW}" \
      --outFileName "${NPZ}" \
      --numberOfProcessors "${SLURM_CPUS_PER_TASK:-8}"
done

echo "[INFO] Job finished: $(date)"
