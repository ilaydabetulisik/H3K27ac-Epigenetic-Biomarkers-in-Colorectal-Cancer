#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
})

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
mark <- Sys.getenv("MARK", "H3K27AC")
validation_dir <- Sys.getenv(
  "VALIDATION_DIR",
  file.path(base_dir, "external", "GSE166254", "classifier_validation", mark)
)
pred_dir <- Sys.getenv(
  "PRED_DIR",
  file.path(validation_dir, "external_predictions_primary_reference_qn")
)
feature_sets <- strsplit(
  Sys.getenv("FEATURE_SETS", "limma_FDR005_LFC05_UP_DOWN,DiffBind_FDR_UP_DOWN"),
  ",",
  fixed = TRUE
)[[1]]

out_dir <- file.path(validation_dir, "external_paired_limma_primary_reference_qn")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("BASE: ", base_dir)
message("Validation dir: ", validation_dir)
message("Prediction/matrix dir: ", pred_dir)
message("Output: ", out_dir)
message("Feature sets: ", paste(feature_sets, collapse = ", "))

sample_patient <- function(x) {
  as.character(sub("^([0-9]+)_[NT]_.*$", "\\1", x))
}

sample_condition <- function(x) {
  ifelse(grepl("^[0-9]+_T_", x), "TUMOR",
    ifelse(grepl("^[0-9]+_N_", x), "NORMAL", NA_character_)
  )
}

make_sample_table <- function(samples) {
  data.frame(
    sample = samples,
    patient = sample_patient(samples),
    condition = sample_condition(samples),
    stringsAsFactors = FALSE
  )
}

read_matrix <- function(feature_set) {
  path <- file.path(
    pred_dir,
    paste0(mark, "_", feature_set, "_external_signal_primary_reference_qn_matrix.tsv")
  )
  if (!file.exists(path)) {
    stop("Missing external QN matrix for ", feature_set, ": ", path)
  }

  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!"sample" %in% colnames(x)) {
    colnames(x)[1] <- "sample"
  }
  rownames(x) <- x$sample
  mat <- as.matrix(x[, setdiff(colnames(x), "sample"), drop = FALSE])
  storage.mode(mat) <- "numeric"

  list(path = path, mat = mat)
}

run_limma <- function(feature_set) {
  mx <- read_matrix(feature_set)
  sample_table <- make_sample_table(rownames(mx$mat))
  sample_table <- sample_table[!is.na(sample_table$condition), , drop = FALSE]

  counts <- table(sample_table$patient, sample_table$condition)
  keep_patients <- rownames(counts)[counts[, "NORMAL"] == 1 & counts[, "TUMOR"] == 1]
  sample_table <- sample_table[sample_table$patient %in% keep_patients, , drop = FALSE]
  sample_table <- sample_table[order(sample_table$patient, sample_table$condition), , drop = FALSE]

  signal <- mx$mat[sample_table$sample, , drop = FALSE]
  y <- t(signal)
  colnames(y) <- sample_table$sample

  sample_table$patient <- factor(sample_table$patient)
  sample_table$condition <- factor(sample_table$condition, levels = c("NORMAL", "TUMOR"))
  design <- model.matrix(~ patient + condition, data = sample_table)

  fit <- lmFit(y, design)
  fit <- eBayes(fit)
  tab <- topTable(fit, coef = "conditionTUMOR", number = Inf, sort.by = "P")
  tab$region_id <- rownames(tab)
  tab <- tab[, c("region_id", setdiff(colnames(tab), "region_id")), drop = FALSE]
  tab$direction <- ifelse(tab$logFC > 0, "UP_in_TUMOR", "DOWN_in_TUMOR")
  tab$nominal_p005 <- tab$P.Value < 0.05
  tab$fdr005 <- tab$adj.P.Val < 0.05
  tab$fdr010 <- tab$adj.P.Val < 0.10

  out_tsv <- file.path(out_dir, paste0(mark, "_", feature_set, "_external_paired_limma.tsv"))
  write.table(tab, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

  summary <- data.frame(
    feature_set = feature_set,
    n_regions_tested = nrow(tab),
    n_patients = length(keep_patients),
    n_samples = nrow(sample_table),
    n_nominal_p005 = sum(tab$nominal_p005, na.rm = TRUE),
    n_nominal_p005_up = sum(tab$nominal_p005 & tab$direction == "UP_in_TUMOR", na.rm = TRUE),
    n_nominal_p005_down = sum(tab$nominal_p005 & tab$direction == "DOWN_in_TUMOR", na.rm = TRUE),
    n_fdr005 = sum(tab$fdr005, na.rm = TRUE),
    n_fdr005_up = sum(tab$fdr005 & tab$direction == "UP_in_TUMOR", na.rm = TRUE),
    n_fdr005_down = sum(tab$fdr005 & tab$direction == "DOWN_in_TUMOR", na.rm = TRUE),
    n_fdr010 = sum(tab$fdr010, na.rm = TRUE),
    n_fdr010_up = sum(tab$fdr010 & tab$direction == "UP_in_TUMOR", na.rm = TRUE),
    n_fdr010_down = sum(tab$fdr010 & tab$direction == "DOWN_in_TUMOR", na.rm = TRUE),
    matrix_file = mx$path,
    result_file = out_tsv,
    stringsAsFactors = FALSE
  )

  message("Wrote: ", out_tsv)
  summary
}

summaries <- do.call(rbind, lapply(feature_sets, run_limma))
summary_file <- file.path(out_dir, paste0(mark, "_external_paired_limma_summary.tsv"))
write.table(summaries, summary_file, sep = "\t", quote = FALSE, row.names = FALSE)

message("Main summary: ", summary_file)
