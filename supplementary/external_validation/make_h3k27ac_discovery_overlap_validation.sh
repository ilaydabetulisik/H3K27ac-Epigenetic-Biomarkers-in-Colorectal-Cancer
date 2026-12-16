#!/usr/bin/env bash
# Direction-specific H3K27ac discovery overlap:
# DiffBind UP/DOWN, limma-QN UP/DOWN, and Li2021 gain/lost.

set -euo pipefail

BASE="${BASE:?Set BASE}"
MARK="${MARK:-H3K27AC}"
OUTDIR="${OUTDIR:-${BASE}/results/discovery_overlap_validation/${MARK}}"
BEDTOOLS_SIF="${BEDTOOLS_SIF:-${HOME}/singularity_cache/bedtools_2.31.1--hf5e1c6e_2.sif}"
R_SIF="${R_SIF:-${HOME}/singularity_cache/bioconductor_3.19.sif}"
RLIB="${RLIB:-${HOME}/Rlibs/chipseq_annot_bioc319}"
APPTAINER="${APPTAINER:-$(command -v apptainer || true)}"
if [[ -z "${APPTAINER}" ]]; then
  APPTAINER="${SINGULARITY:-$(command -v singularity || true)}"
fi
if [[ -z "${APPTAINER}" ]]; then
  echo "ERROR: Could not find apptainer or singularity in PATH. Set APPTAINER=/path/to/apptainer and rerun." >&2
  exit 1
fi

DIFF_UP="${DIFF_UP:-${BASE}/results/annotation/input_beds_diffbind/${MARK}.DiffBind_DESeq2_FDR.UP_in_TUMOR.bed}"
DIFF_DOWN="${DIFF_DOWN:-${BASE}/results/annotation/input_beds_diffbind/${MARK}.DiffBind_DESeq2_FDR.DOWN_in_TUMOR.bed}"

LIMMA_COMBINED="${LIMMA_COMBINED:-${BASE}/results/limma/${MARK}/${MARK}.limma_QN_FDR005_LFC05.bed}"
LIMMA_ALL="${LIMMA_ALL:-${BASE}/results/limma/${MARK}/${MARK}.limma_QN_ALL.tsv}"
LIMMA_UP="${LIMMA_UP:-${BASE}/results/annotation/input_beds/${MARK}.limma_QN_FDR005_LFC05.UP_in_TUMOR.bed}"
LIMMA_DOWN="${LIMMA_DOWN:-${BASE}/results/annotation/input_beds/${MARK}.limma_QN_FDR005_LFC05.DOWN_in_TUMOR.bed}"

# Set these explicitly if auto-detection does not find the Li2021 source BEDs.
LI_GAIN="${LI_GAIN:-${BASE}/annotations/Li2021/Li2021_gainVEL.hg38.bed}"
LI_LOST="${LI_LOST:-${BASE}/annotations/Li2021/Li2021_lostVEL.hg38.bed}"
LI_XLSX="${LI_XLSX:-}"

mkdir -p "${OUTDIR}/beds"

need_file() {
  local label="$1"
  local path="$2"
  if [[ ! -s "${path}" ]]; then
    echo "Missing ${label}: ${path}" >&2
    exit 1
  fi
}

bt() {
  "${APPTAINER}" exec \
    -B "${BASE}:${BASE}" \
    "${BEDTOOLS_SIF}" \
    bedtools "$@"
}

count_bed() {
  if [[ -s "$1" ]]; then wc -l < "$1" | tr -d ' '; else echo 0; fi
}

sort_bed3() {
  awk 'BEGIN{OFS="\t"} $1 !~ /^#/ && NF >= 3 {print $1,$2,$3}' "$1" \
    | sort -k1,1 -k2,2n -k3,3n
}

autodetect_li_bed() {
  local kind="$1"
  local found
  found="$(
    find "${BASE}" -type f -name "*.bed" 2>/dev/null \
      | grep -Ei "Li2021|li2021|Li_|VEL|VSEL" \
      | grep -Ei "${kind}" \
      | grep -Evi "overlap|WRONG|UP_in_TUMOR|DOWN_in_TUMOR" \
      | head -1 || true
  )"
  printf "%s" "${found}"
}

if [[ -z "${LI_GAIN}" ]]; then
  if [[ -n "${LI_XLSX}" ]]; then
    LI_GAIN="${OUTDIR}/beds/Li2021_Data3_GAIN_VEL.from_excel.bed"
  else
    LI_GAIN="$(autodetect_li_bed "gain")"
  fi
fi
if [[ -z "${LI_LOST}" ]]; then
  if [[ -n "${LI_XLSX}" ]]; then
    LI_LOST="${OUTDIR}/beds/Li2021_Data4_LOST_VEL.from_excel.bed"
  else
    LI_LOST="$(autodetect_li_bed "lost")"
  fi
fi

need_file "DiffBind UP" "${DIFF_UP}"
need_file "DiffBind DOWN" "${DIFF_DOWN}"

if [[ -n "${LI_XLSX}" ]]; then
  need_file "Li2021 Excel workbook" "${LI_XLSX}"
  EXTRACT_LI_PY="${OUTDIR}/extract_li2021_data3_data4_to_bed.py"
  cat > "${EXTRACT_LI_PY}" <<'PY'
import sys
from pathlib import Path

try:
    from openpyxl import load_workbook
except ImportError as e:
    raise SystemExit("Python package openpyxl is required to read the Li2021 xlsx file.") from e

xlsx, gain_out, lost_out = map(Path, sys.argv[1:4])
wb = load_workbook(xlsx, read_only=True, data_only=True)

def find_sheet(prefix, fallback_index):
    for name in wb.sheetnames:
        if name.lower().startswith(prefix.lower()):
            return wb[name]
    return wb.worksheets[fallback_index]

def norm(x):
    return str(x).strip().lower() if x is not None else ""

def write_bed(ws, out_path):
    header_row = None
    colmap = {}
    for i, row in enumerate(ws.iter_rows(values_only=True), start=1):
        vals = [norm(v) for v in row]
        if "chr" in vals and "start" in vals and "end" in vals:
            header_row = i
            colmap = {v: idx for idx, v in enumerate(vals)}
            break
    if header_row is None:
        raise SystemExit(f"Could not find Chr/Start/End header in sheet {ws.title}")

    chr_i = colmap["chr"]
    start_i = colmap["start"]
    end_i = colmap["end"]
    n = 0
    with out_path.open("w") as out:
        for row in ws.iter_rows(min_row=header_row + 1, values_only=True):
            chrom = row[chr_i] if chr_i < len(row) else None
            start = row[start_i] if start_i < len(row) else None
            end = row[end_i] if end_i < len(row) else None
            if chrom is None or start is None or end is None:
                continue
            chrom = str(chrom).strip()
            if not chrom.startswith("chr"):
                continue
            try:
                start = int(float(start))
                end = int(float(end))
            except Exception:
                continue
            if end <= start:
                continue
            out.write(f"{chrom}\t{start}\t{end}\n")
            n += 1
    print(f"{ws.title}: wrote {n} regions to {out_path}")

gain_ws = find_sheet("Data3", 2)
lost_ws = find_sheet("Data4", 3)
write_bed(gain_ws, gain_out)
write_bed(lost_ws, lost_out)
PY

  python3 "${EXTRACT_LI_PY}" "${LI_XLSX}" "${LI_GAIN}" "${LI_LOST}"
fi

if [[ -z "${LIMMA_UP}" || -z "${LIMMA_DOWN}" ]]; then
  need_file "limma ALL table" "${LIMMA_ALL}"
fi
need_file "Li2021 gain BED; set LI_GAIN=/path/to/gain.bed" "${LI_GAIN}"
need_file "Li2021 lost BED; set LI_LOST=/path/to/lost.bed" "${LI_LOST}"

DIFF_UP3="${OUTDIR}/beds/${MARK}.DiffBind_UP.bed"
DIFF_DOWN3="${OUTDIR}/beds/${MARK}.DiffBind_DOWN.bed"
LIMMA_UP3="${OUTDIR}/beds/${MARK}.limma_UP.bed"
LIMMA_DOWN3="${OUTDIR}/beds/${MARK}.limma_DOWN.bed"
LI_GAIN3="${OUTDIR}/beds/Li2021_gain.bed"
LI_LOST3="${OUTDIR}/beds/Li2021_lost.bed"

sort_bed3 "${DIFF_UP}" > "${DIFF_UP3}"
sort_bed3 "${DIFF_DOWN}" > "${DIFF_DOWN3}"
sort_bed3 "${LI_GAIN}" > "${LI_GAIN3}"
sort_bed3 "${LI_LOST}" > "${LI_LOST3}"

if [[ -n "${LIMMA_UP}" && -n "${LIMMA_DOWN}" ]]; then
  need_file "limma UP" "${LIMMA_UP}"
  need_file "limma DOWN" "${LIMMA_DOWN}"
  sort_bed3 "${LIMMA_UP}" > "${LIMMA_UP3}"
  sort_bed3 "${LIMMA_DOWN}" > "${LIMMA_DOWN3}"
else
  LIMMA_SPLIT_R="${OUTDIR}/split_limma_fdr005_lfc05.R"
  cat > "${LIMMA_SPLIT_R}" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
infile <- args[[1]]
up_out <- args[[2]]
down_out <- args[[3]]

x <- read.delim(infile, check.names = FALSE, stringsAsFactors = FALSE)
nm <- names(x)

pick <- function(cands) {
  hit <- cands[cands %in% nm]
  if (length(hit) == 0) NA_character_ else hit[[1]]
}

chr_col <- pick(c("chr", "chrom", "chromosome", "seqnames", "seqname"))
start_col <- pick(c("start", "Start"))
end_col <- pick(c("end", "End"))
lfc_col <- pick(c("logFC", "tumor_logFC", "Fold"))
fdr_col <- pick(c("adj.P.Val", "FDR", "padj", "qvalue"))
region_col <- pick(c("region_id", "Region", "peak_id", "ID"))

if (any(is.na(c(lfc_col, fdr_col)))) {
  stop("Could not find logFC/FDR columns in limma table. Columns: ", paste(nm, collapse = ", "))
}

if (any(is.na(c(chr_col, start_col, end_col)))) {
  if (is.na(region_col)) {
    region_col <- nm[[1]]
  }
  region <- x[[region_col]]
  m <- regexec("^(chr[^:]+):([0-9]+)[:-]([0-9]+)$", region)
  parts <- regmatches(region, m)
  ok <- lengths(parts) == 4
  if (!any(ok)) {
    stop("Could not find coordinate columns or parse region IDs. Columns: ", paste(nm, collapse = ", "))
  }
  chr <- rep(NA_character_, nrow(x))
  start <- rep(NA_integer_, nrow(x))
  end <- rep(NA_integer_, nrow(x))
  chr[ok] <- vapply(parts[ok], `[`, character(1), 2)
  start[ok] <- as.integer(vapply(parts[ok], `[`, character(1), 3))
  end[ok] <- as.integer(vapply(parts[ok], `[`, character(1), 4))
} else {
  chr <- x[[chr_col]]
  start <- as.integer(x[[start_col]])
  end <- as.integer(x[[end_col]])
}

lfc <- as.numeric(x[[lfc_col]])
fdr <- as.numeric(x[[fdr_col]])
ok <- !is.na(chr) & !is.na(start) & !is.na(end) & is.finite(lfc) & is.finite(fdr)

up <- data.frame(chr = chr[ok & fdr <= 0.05 & lfc >= 0.5],
                 start = start[ok & fdr <= 0.05 & lfc >= 0.5],
                 end = end[ok & fdr <= 0.05 & lfc >= 0.5])
down <- data.frame(chr = chr[ok & fdr <= 0.05 & lfc <= -0.5],
                   start = start[ok & fdr <= 0.05 & lfc <= -0.5],
                   end = end[ok & fdr <= 0.05 & lfc <= -0.5])

write.table(up, up_out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(down, down_out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

message("limma UP: ", nrow(up))
message("limma DOWN: ", nrow(down))
RSCRIPT

  "${APPTAINER}" exec \
    -B "${BASE}:${BASE}" \
    -B "$RLIB:$RLIB:ro" \
    "${R_SIF}" \
    env R_LIBS_USER="${RLIB}" \
    Rscript "${LIMMA_SPLIT_R}" "${LIMMA_ALL}" "${LIMMA_UP3}.unsorted" "${LIMMA_DOWN3}.unsorted"

  sort_bed3 "${LIMMA_UP3}.unsorted" > "${LIMMA_UP3}"
  sort_bed3 "${LIMMA_DOWN3}.unsorted" > "${LIMMA_DOWN3}"
  rm -f "${LIMMA_UP3}.unsorted" "${LIMMA_DOWN3}.unsorted"
fi

if [[ "$(count_bed "${LIMMA_UP3}")" == "0" || "$(count_bed "${LIMMA_DOWN3}")" == "0" ]]; then
  echo "ERROR: limma UP/DOWN BED creation returned zero rows." >&2
  echo "Check LIMMA_ALL=${LIMMA_ALL}" >&2
  exit 1
fi

intersect_u() {
  local a="$1"
  local b="$2"
  local out="$3"
  if [[ "$(count_bed "${a}")" == "0" || "$(count_bed "${b}")" == "0" ]]; then
    : > "${out}"
  else
    bt intersect -u -a "${a}" -b "${b}" > "${out}"
  fi
}

triple_intersect() {
  local a="$1"
  local b="$2"
  local c="$3"
  local out="$4"
  local tmp="${out}.tmp"
  intersect_u "${a}" "${b}" "${tmp}"
  intersect_u "${tmp}" "${c}" "${out}"
  rm -f "${tmp}"
}

# Same-direction overlaps.
intersect_u "${DIFF_UP3}" "${LIMMA_UP3}" "${OUTDIR}/beds/UP.DiffBind_overlap_limma.bed"
intersect_u "${DIFF_UP3}" "${LI_GAIN3}" "${OUTDIR}/beds/UP.DiffBind_overlap_Li2021_gain.bed"
intersect_u "${LIMMA_UP3}" "${LI_GAIN3}" "${OUTDIR}/beds/UP.limma_overlap_Li2021_gain.bed"

intersect_u "${DIFF_DOWN3}" "${LIMMA_DOWN3}" "${OUTDIR}/beds/DOWN.DiffBind_overlap_limma.bed"
intersect_u "${DIFF_DOWN3}" "${LI_LOST3}" "${OUTDIR}/beds/DOWN.DiffBind_overlap_Li2021_lost.bed"
intersect_u "${LIMMA_DOWN3}" "${LI_LOST3}" "${OUTDIR}/beds/DOWN.limma_overlap_Li2021_lost.bed"

SUMMARY="${OUTDIR}/${MARK}.discovery_overlap_summary.tsv"
{
  printf "mark\tdirection\tcomparison\tdenominator_set\tn_denominator\tn_overlap\tpercent_of_denominator\n"
  for row in \
    "UP DiffBind_UP_vs_limma_UP limma_UP ${LIMMA_UP3} ${OUTDIR}/beds/UP.DiffBind_overlap_limma.bed" \
    "UP DiffBind_UP_vs_Li2021_gain DiffBind_UP ${DIFF_UP3} ${OUTDIR}/beds/UP.DiffBind_overlap_Li2021_gain.bed" \
    "UP limma_UP_vs_Li2021_gain limma_UP ${LIMMA_UP3} ${OUTDIR}/beds/UP.limma_overlap_Li2021_gain.bed" \
    "DOWN DiffBind_DOWN_vs_limma_DOWN limma_DOWN ${LIMMA_DOWN3} ${OUTDIR}/beds/DOWN.DiffBind_overlap_limma.bed" \
    "DOWN DiffBind_DOWN_vs_Li2021_lost DiffBind_DOWN ${DIFF_DOWN3} ${OUTDIR}/beds/DOWN.DiffBind_overlap_Li2021_lost.bed" \
    "DOWN limma_DOWN_vs_Li2021_lost limma_DOWN ${LIMMA_DOWN3} ${OUTDIR}/beds/DOWN.limma_overlap_Li2021_lost.bed"
  do
    set -- ${row}
    direction="$1"
    comparison="$2"
    denominator_set="$3"
    denominator="$4"
    overlap="$5"
    n_denominator="$(count_bed "${denominator}")"
    n_overlap="$(count_bed "${overlap}")"
    pct="$(awk -v n="${n_overlap}" -v d="${n_denominator}" 'BEGIN{if(d>0){printf "%.2f", 100*n/d}else{printf "0.00"}}')"
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "${MARK}" "${direction}" "${comparison}" "${denominator_set}" "${n_denominator}" "${n_overlap}" "${pct}"
  done
} > "${SUMMARY}"

SETS="${OUTDIR}/${MARK}.discovery_overlap_set_sizes.tsv"
{
  printf "mark\tset\tdirection\tn_regions\n"
  printf "%s\tDiffBind_UP\tUP\t%s\n" "${MARK}" "$(count_bed "${DIFF_UP3}")"
  printf "%s\tlimma_UP\tUP\t%s\n" "${MARK}" "$(count_bed "${LIMMA_UP3}")"
  printf "%s\tLi2021_gain\tUP\t%s\n" "${MARK}" "$(count_bed "${LI_GAIN3}")"
  printf "%s\tDiffBind_DOWN\tDOWN\t%s\n" "${MARK}" "$(count_bed "${DIFF_DOWN3}")"
  printf "%s\tlimma_DOWN\tDOWN\t%s\n" "${MARK}" "$(count_bed "${LIMMA_DOWN3}")"
  printf "%s\tLi2021_lost\tDOWN\t%s\n" "${MARK}" "$(count_bed "${LI_LOST3}")"
} > "${SETS}"

echo "Wrote summary: ${SUMMARY}"
