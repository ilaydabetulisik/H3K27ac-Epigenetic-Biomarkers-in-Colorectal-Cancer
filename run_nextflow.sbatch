#!/bin/bash
#SBATCH -J chipseq_nf
#SBATCH -p YOUR_PARTITION
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 48:00:00
#SBATCH -o slurm-%j.out
#SBATCH -e slurm-%j.err

set -euo pipefail

BASE="${BASE:-$(pwd)}"
WORKFLOW_DIR="${WORKFLOW_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
SAMPLESHEET="${SAMPLESHEET:-${WORKFLOW_DIR}/assets/samplesheet.csv}"
OUTDIR="${OUTDIR:-${BASE}/results}"
WORKDIR="${WORKDIR:-${BASE}/work}"
STEP="${STEP:-}"
PARAMS_FILE="${PARAMS_FILE:-params.balanced.yaml}"

cd "${WORKFLOW_DIR}"

source /etc/profile.d/modules.sh 2>/dev/null || true
source "${HOME}/.bashrc" 2>/dev/null || true
source "${HOME}/.bash_profile" 2>/dev/null || true
source "${HOME}/.profile" 2>/dev/null || true

module load Java 2>/dev/null || module load java 2>/dev/null || module load Java/17 2>/dev/null || true
module load Nextflow 2>/dev/null || module load nextflow 2>/dev/null || module load Nextflow/25.04.7 2>/dev/null || module load Nextflow/25.04.6 2>/dev/null || true

if ! command -v nextflow >/dev/null 2>&1; then
    for nf in \
        "${HOME}/bin/nextflow" \
        "${HOME}/.local/bin/nextflow" \
        "/usr/local/bin/nextflow" \
        "/usr/bin/nextflow"
    do
        if [[ -x "${nf}" ]]; then
            export PATH="$(dirname "${nf}"):${PATH}"
            break
        fi
    done
fi

if ! command -v nextflow >/dev/null 2>&1; then
    echo "[ERROR] nextflow command not found in batch environment." >&2
    echo "[ERROR] Interactive shell may have Nextflow in PATH; run 'which nextflow' and add that directory to PATH in this sbatch script." >&2
    exit 127
fi

echo "[INFO] Using Nextflow: $(command -v nextflow)"
nextflow -version

export NXF_HOME="${NXF_HOME:-$HOME/.nextflow}"
export NXF_OPTS="-Xms1g -Xmx8g"

mkdir -p "${OUTDIR}/pipeline_info"
mkdir -p "${WORKDIR}"

step_args=()
if [[ -n "$STEP" ]]; then step_args=(--step "$STEP"); fi

nextflow run main.nf \
  -c nextflow.config \
  -profile slurm \
  -params-file "${PARAMS_FILE}" \
  --samplesheet "${SAMPLESHEET}" \
  --outdir "${OUTDIR}" \
  "${step_args[@]}" \
  -work-dir "${WORKDIR}" \
  -with-report "${OUTDIR}/pipeline_info/report.html" \
  -with-trace "${OUTDIR}/pipeline_info/trace.txt" \
  -with-timeline "${OUTDIR}/pipeline_info/timeline.html" \
  -resume
