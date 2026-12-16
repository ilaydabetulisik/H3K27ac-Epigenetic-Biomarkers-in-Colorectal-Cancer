#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DiffBind)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx[1] == length(args)) stop("Missing value for ", flag)
  args[idx[1] + 1]
}

parse_summits <- function(x) {
  lx <- tolower(as.character(x))
  if (lx %in% c("false", "f", "0", "none", "null", "na")) return(FALSE)
  as.integer(x)
}

mark          <- get_arg("--mark", "mark")
samplesheet   <- get_arg("--samplesheet")
summits       <- parse_summits(get_arg("--summits", "false"))
fdr_cut       <- as.numeric(get_arg("--fdr", "0.05"))
lfc_cut       <- as.numeric(get_arg("--lfc", "1.0"))
consensus_bed <- get_arg("--consensus")

if (is.null(samplesheet)) stop("--samplesheet is required")
if (is.null(consensus_bed)) stop("--consensus is required")
if (!file.exists(consensus_bed)) stop("Consensus BED not found: ", consensus_bed)

ss <- read.csv(samplesheet, stringsAsFactors = FALSE)

req <- c("SampleID", "Condition", "Replicate", "bamReads", "Peaks", "patient_id")
if (!all(req %in% colnames(ss))) {
  stop("samplesheet missing required columns: ", paste(setdiff(req, colnames(ss)), collapse = ", "))
}

if (!("PeakCaller" %in% colnames(ss))) ss$PeakCaller <- "narrow"
if (!("batch" %in% colnames(ss))) ss$batch <- "batch1"

ss$Condition <- factor(ss$Condition)
if ("NORMAL" %in% levels(ss$Condition)) {
  ss$Condition <- relevel(ss$Condition, ref = "NORMAL")
}
ss$patient_id <- factor(ss$patient_id)
ss$batch <- factor(ss$batch)

cat("Samplesheet rows:", nrow(ss), "\n")
cat("Condition counts:\n")
print(table(ss$Condition))
cat("Condition x batch table:\n")
print(table(ss$Condition, ss$batch))
cat("Condition x patient_id check: paired donors should usually have one NORMAL and one TUMOR.\n")
print(summary(table(ss$patient_id, ss$Condition)))

resolve_bam <- function(bam_path) {
  real <- normalizePath(bam_path, mustWork = FALSE)
  if (!file.exists(real)) real <- bam_path

  bai1 <- paste0(real, ".bai")
  bai2 <- sub("\\.bam$", ".bai", real)
  if (!file.exists(bai1) && !file.exists(bai2)) {
    message("Indexing BAM: ", real)
    system2("samtools", c("index", real))
  }
  real
}

ss$bamReads <- vapply(ss$bamReads, resolve_bam, character(1))

for (i in seq_len(nrow(ss))) {
  if (!file.exists(ss$bamReads[i])) stop("BAM not found: ", ss$bamReads[i])
  if (!file.exists(ss$Peaks[i])) stop("Peak file not found: ", ss$Peaks[i])

  bai1 <- paste0(ss$bamReads[i], ".bai")
  bai2 <- sub("\\.bam$", ".bai", ss$bamReads[i])
  if (!file.exists(bai1) && !file.exists(bai2)) {
    stop("BAM index not found for: ", ss$bamReads[i])
  }
}

tab <- table(ss$Condition)
if (length(tab) != 2 || any(tab < 2)) {
  stop(sprintf(
    "DiffBind requires exactly 2 conditions and >=2 replicates per condition. Got: %s",
    paste(names(tab), tab, sep = ":", collapse = ", ")
  ))
}

cat("Building DBA object...\n")
dba_obj <- dba(sampleSheet = ss)

cat("Counting reads over consensus BED with minOverlap=1...\n")
cat("Consensus BED: ", consensus_bed, "\n", sep = "")
cat("Summits: ", as.character(summits), "\n", sep = "")

dba_obj <- dba.count(
  dba_obj,
  peaks = consensus_bed,
  minOverlap = 1,
  summits = summits,
  bParallel = FALSE
)

bm_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
if ("seqnames" %in% names(bm_df)) names(bm_df)[names(bm_df) == "seqnames"] <- "chr"
write.table(
  bm_df,
  sprintf("%s.DiffBind_bindingMatrix.tsv", mark),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("Using paired donor blocking: block = patient_id\n")
dba_meta <- dba.show(dba_obj)
id_col <- if ("SampleID" %in% colnames(dba_meta)) "SampleID" else if ("ID" %in% colnames(dba_meta)) "ID" else NA
if (is.na(id_col)) {
  stop("Could not find SampleID/ID column in dba.show output. Columns: ", paste(colnames(dba_meta), collapse = ", "))
}
patient_order <- ss$patient_id[match(dba_meta[[id_col]], ss$SampleID)]
if (any(is.na(patient_order))) {
  stop("Could not match all DiffBind samples to patient_id. Missing: ",
       paste(dba_meta[[id_col]][is.na(patient_order)], collapse = ", "))
}
dba_obj <- dba.contrast(
  dba_obj,
  categories = DBA_CONDITION,
  minMembers = 2,
  block = patient_order
)

cat("Running DESeq2...\n")
dba_obj <- dba.analyze(dba_obj, method = DBA_DESEQ2)

all_gr <- dba.report(dba_obj, method = DBA_DESEQ2, th = 1, bUsePval = FALSE)
all_df <- as.data.frame(all_gr)

if ("seqnames" %in% names(all_df)) names(all_df)[names(all_df) == "seqnames"] <- "chr"
if (!("logFC" %in% names(all_df)) && "Fold" %in% names(all_df)) all_df$logFC <- all_df$Fold

# DiffBind reports Fold/logFC in the contrast direction returned by dba.report.
# In this analysis that direction is NORMAL - TUMOR. Standardize for interpretation:
# logFC below is TUMOR - NORMAL.
all_df$DiffBind_logFC_raw <- all_df$logFC
all_df$logFC <- -all_df$DiffBind_logFC_raw
all_df$tumor_logFC <- all_df$logFC
all_df$direction <- ifelse(all_df$tumor_logFC > 0, "UP_in_TUMOR", "DOWN_in_TUMOR")

keep <- c("chr", "start", "end", "Conc", "DiffBind_logFC_raw", "logFC", "tumor_logFC", "direction", "p.value", "FDR")
keep <- keep[keep %in% colnames(all_df)]
all_df <- all_df[, keep, drop = FALSE]

sig_df <- subset(all_df, FDR <= fdr_cut & abs(tumor_logFC) >= lfc_cut)

write.table(all_df, sprintf("%s.DiffBind_DESeq2_ALL.tsv", mark), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sig_df, sprintf("%s.DiffBind_DESeq2_FDR.tsv", mark), sep = "\t", quote = FALSE, row.names = FALSE)

summary_lines <- c(
  paste0("mark\t", mark),
  paste0("samples\t", nrow(ss)),
  paste0("design\tpaired_condition_blocked_by_patient_id"),
  paste0("n_patients\t", length(unique(ss$patient_id))),
  paste0("batches\t", paste(levels(ss$batch), collapse = ",")),
  paste0("consensus_bed\t", consensus_bed),
  paste0("minOverlap\t1"),
  paste0("summits\t", as.character(summits)),
  paste0("fdr_cut\t", fdr_cut),
  paste0("lfc_cut\t", lfc_cut),
  paste0("n_all\t", nrow(all_df)),
  paste0("n_sig\t", nrow(sig_df)),
  paste0("logFC_direction\tTUMOR_minus_NORMAL_standardized"),
  paste0("conditions\t", paste(levels(ss$Condition), collapse = ","))
)
writeLines(summary_lines, sprintf("%s.DiffBind_summary.txt", mark))

cat("Done.\n")
