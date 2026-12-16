#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx[1] == length(args)) stop("Missing value for ", flag)
  args[idx[1] + 1]
}

mark       <- get_arg("--mark", "mark")
matrix_tsv <- get_arg("--matrix")
samples_csv <- get_arg("--samples")
fdr_cut    <- as.numeric(get_arg("--fdr", "0.05"))
lfc_cut    <- as.numeric(get_arg("--lfc", "1.0"))

if (is.null(matrix_tsv)) stop("--matrix is required")
if (is.null(samples_csv)) stop("--samples is required")

mat_raw <- read.delim(matrix_tsv, check.names = FALSE, stringsAsFactors = FALSE)
samples <- read.csv(samples_csv, stringsAsFactors = FALSE)

clean_name <- function(x) {
  x <- gsub("^#\\s*", "", x)
  x <- gsub("^'|'$", "", x)
  x <- gsub('^"|"$', "", x)
  x
}

names(mat_raw) <- clean_name(names(mat_raw))
names(samples) <- clean_name(names(samples))

coord_candidates <- list(
  c("chr", "start", "end"),
  c("chrom", "start", "end"),
  c("chromosome", "start", "end")
)

coord_cols <- NULL
for (cand in coord_candidates) {
  if (all(cand %in% names(mat_raw))) {
    coord_cols <- cand
    break
  }
}
if (is.null(coord_cols)) {
  coord_cols <- names(mat_raw)[1:3]
}

regions <- mat_raw[, coord_cols, drop = FALSE]
names(regions) <- c("chr", "start", "end")

sample_cols <- setdiff(names(mat_raw), coord_cols)
if (!("sample_id" %in% names(samples))) stop("samples file needs sample_id")
if (!("condition" %in% names(samples))) stop("samples file needs condition")
if (!("batch" %in% names(samples))) samples$batch <- "batch1"

sample_cols <- intersect(sample_cols, samples$sample_id)
if (length(sample_cols) < 4) stop("Too few sample columns found in matrix after matching samples")

samples <- samples[match(sample_cols, samples$sample_id), , drop = FALSE]
samples$condition <- factor(samples$condition)
if ("NORMAL" %in% levels(samples$condition)) {
  samples$condition <- relevel(samples$condition, ref = "NORMAL")
}
samples$batch <- factor(samples$batch)

mat <- as.matrix(mat_raw[, sample_cols, drop = FALSE])
mode(mat) <- "numeric"

mat_log <- log2(mat + 1)
mat_qn <- normalizeQuantiles(mat_log)
colnames(mat_qn) <- sample_cols
rownames(mat_qn) <- paste(regions$chr, regions$start, regions$end, sep = ":")

# Save the paired signal matrix for clinical analysis and classification.
signal <- data.frame(region_id = rownames(mat_qn), regions, mat_qn, check.names = FALSE)
write.table(signal, sprintf("%s.log2QN_matrix.tsv", mark), sep = "\t", quote = FALSE, row.names = FALSE)

if ("patient_id" %in% names(samples)) {
  samples$patient_id <- factor(samples$patient_id)
  design <- model.matrix(~ patient_id + condition, data = samples)
  model_label <- "~ patient_id + condition"
} else if (length(unique(samples$batch)) > 1) {
  design <- model.matrix(~ batch + condition, data = samples)
  model_label <- "~ batch + condition"
} else {
  design <- model.matrix(~ condition, data = samples)
  model_label <- "~ condition"
}

coef_name <- "conditionTUMOR"
if (!(coef_name %in% colnames(design))) {
  stop("Could not find conditionTUMOR coefficient. Design columns: ", paste(colnames(design), collapse = ", "))
}

fit <- lmFit(mat_qn, design)
fit <- eBayes(fit)

res <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
out_df <- cbind(regions, res)
out_df <- out_df[order(out_df$adj.P.Val), , drop = FALSE]

sig_df <- subset(out_df, adj.P.Val <= fdr_cut & abs(logFC) >= lfc_cut)

write.table(out_df, sprintf("%s.limma_QN_ALL.tsv", mark), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sig_df, sprintf("%s.limma_QN_FDR.tsv", mark), sep = "\t", quote = FALSE, row.names = FALSE)

summary_lines <- c(
  paste0("mark\t", mark),
  paste0("samples\t", ncol(mat_qn)),
  paste0("regions\t", nrow(mat_qn)),
  paste0("model\t", model_label),
  paste0("coefficient\t", coef_name),
  paste0("normal_samples\t", sum(samples$condition == "NORMAL")),
  paste0("tumor_samples\t", sum(samples$condition == "TUMOR")),
  paste0("n_all\t", nrow(out_df)),
  paste0("n_sig_fdr_lfc\t", nrow(sig_df))
)
writeLines(summary_lines, sprintf("%s.limma_QN_summary.txt", mark))
