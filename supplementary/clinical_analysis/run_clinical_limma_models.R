#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
})

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
metadata_file <- file.path(base_dir, "metadata", "crc_clinical_metadata_clean.tsv")
out_root <- file.path(base_dir, "results", "clinical_limma")

matrix_files <- c(
  H3K27AC = file.path(base_dir, "results", "limma", "H3K27AC", "H3K27AC.log2QN_matrix.tsv")
)

clinical_tests <- list(
  T4_vs_T2_T3 = list(
    column = "T_group",
    levels = c("T2_T3", "T4"),
    numerator = "T4",
    denominator = "T2_T3"
  )
)

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

message("Reading metadata: ", metadata_file)
clinical <- read.delim(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
clinical$patient_id <- as.integer(clinical$patient_id)

read_signal_matrix <- function(path) {
  message("Reading matrix: ", path)
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("region_id", "chr", "start", "end")
  missing <- setdiff(required, colnames(x))
  if (length(missing) > 0) {
    stop("Matrix is missing required columns: ", paste(missing, collapse = ", "))
  }

  sample_cols <- grep("^[NT][0-9]+_", colnames(x), value = TRUE)
  if (length(sample_cols) == 0) {
    stop("No sample columns found in matrix: ", path)
  }

  coords <- x[, required, drop = FALSE]
  mat <- as.matrix(x[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- x$region_id

  list(coords = coords, mat = mat)
}

sample_patient <- function(sample_id) {
  as.integer(sub("^[NT]([0-9]+)_.*$", "\\1", sample_id))
}

sample_condition <- function(sample_id) {
  ifelse(grepl("^T", sample_id), "TUMOR", "NORMAL")
}

make_sample_info <- function(sample_ids) {
  info <- data.frame(
    sample_id = sample_ids,
    patient_id = sample_patient(sample_ids),
    condition = sample_condition(sample_ids),
    stringsAsFactors = FALSE
  )
  merge(info, clinical, by = "patient_id", all.x = TRUE, sort = FALSE)
}

clean_label <- function(x) {
  gsub("[^A-Za-z0-9_.-]+", "_", x)
}

write_beds <- function(result_df, coords, out_prefix, numerator) {
  merged <- cbind(coords, result_df)
  write_one <- function(df, suffix) {
    bed <- data.frame(
      chr = df$chr,
      start = df$start,
      end = df$end,
      region_id = df$region_id,
      logFC = df$logFC,
      P.Value = df$P.Value,
      adj.P.Val = df$adj.P.Val
    )
    write.table(
      bed,
      paste0(out_prefix, ".", suffix, ".bed"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = FALSE
    )
  }

  gain <- subset(merged, adj.P.Val <= 0.05 & logFC >= 0.25)
  write_one(gain, paste0("FDR005_LFC025.UP_in_", numerator))
  c(FDR005_LFC025_UP_numerator = nrow(gain))
}

run_two_group_limma <- function(mat, coords, meta, test, out_dir, mark, analysis_type) {
  col <- test$column
  keep <- !is.na(meta[[col]]) & meta[[col]] %in% test$levels
  meta2 <- meta[keep, , drop = FALSE]

  if (nrow(meta2) < 4) {
    warning("Skipping ", mark, " ", analysis_type, " ", col, ": fewer than 4 samples")
    return(NULL)
  }

  observed_counts <- table(meta2[[col]])
  counts <- setNames(integer(length(test$levels)), test$levels)
  counts[names(observed_counts)] <- as.integer(observed_counts)
  if (any(counts[test$levels] < 3)) {
    warning(
      "Running small-group model for ", mark, " ", analysis_type, " ", col,
      " with counts: ", paste(names(counts), counts, sep = "=", collapse = ", ")
    )
  }

  meta2[[col]] <- factor(meta2[[col]], levels = test$levels)
  mat2 <- mat[, meta2$sample_id, drop = FALSE]
  design <- model.matrix(reformulate(col), data = meta2)
  coef_name <- paste0(col, test$numerator)

  if (!(coef_name %in% colnames(design))) {
    stop("Could not find coefficient ", coef_name, ". Design columns: ", paste(colnames(design), collapse = ", "))
  }

  fit <- lmFit(mat2, design)
  fit <- eBayes(fit)
  res <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  out_df <- cbind(coords, res)
  out_df <- out_df[order(out_df$adj.P.Val, out_df$P.Value), , drop = FALSE]

  test_name <- paste0(test$numerator, "_vs_", test$denominator)
  prefix <- file.path(out_dir, paste(mark, analysis_type, test_name, sep = "."))

  write.table(
    out_df,
    paste0(prefix, ".ALL.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  sig_counts <- write_beds(res, coords, prefix, test$numerator)

  data.frame(
    mark = mark,
    analysis_type = analysis_type,
    test = test_name,
    variable = col,
    numerator = test$numerator,
    denominator = test$denominator,
    n_numerator = unname(counts[test$numerator]),
    n_denominator = unname(counts[test$denominator]),
    t(sig_counts),
    stringsAsFactors = FALSE
  )
}

make_delta <- function(mat, sample_info, mark) {
  normal_ids <- sample_info$sample_id[sample_info$condition == "NORMAL"]
  tumor_ids <- sample_info$sample_id[sample_info$condition == "TUMOR"]
  normal_patients <- sample_patient(normal_ids)
  tumor_patients <- sample_patient(tumor_ids)
  patients <- sort(intersect(normal_patients, tumor_patients))

  delta_cols <- list()
  delta_meta <- list()

  for (patient in patients) {
    n_id <- paste0("N", patient, "_", mark)
    t_id <- paste0("T", patient, "_", mark)
    if (!(n_id %in% colnames(mat)) || !(t_id %in% colnames(mat))) {
      next
    }
    delta_name <- paste0("D", patient, "_", mark, "_TminusN")
    delta_cols[[delta_name]] <- mat[, t_id] - mat[, n_id]
    row <- clinical[clinical$patient_id == patient, , drop = FALSE]
    row$sample_id <- delta_name
    row$condition <- "DELTA_TminusN"
    delta_meta[[delta_name]] <- row
  }

  if (length(delta_cols) == 0) {
    stop("No paired delta columns could be created for ", mark)
  }

  delta_mat <- do.call(cbind, delta_cols)
  delta_meta <- do.call(rbind, delta_meta)
  rownames(delta_meta) <- delta_meta$sample_id
  list(mat = delta_mat, meta = delta_meta)
}

all_summaries <- list()

for (mark in names(matrix_files)) {
  obj <- read_signal_matrix(matrix_files[[mark]])
  sample_info <- make_sample_info(colnames(obj$mat))

  mark_dir <- file.path(out_root, mark)
  delta_dir <- file.path(mark_dir, "delta_TminusN")
  dir.create(delta_dir, recursive = TRUE, showWarnings = FALSE)

  write.table(
    sample_info,
    file.path(mark_dir, paste0(mark, ".sample_info_with_clinical_metadata.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  delta <- make_delta(obj$mat, sample_info, mark)

  for (test_name in names(clinical_tests)) {
    test <- clinical_tests[[test_name]]

    result <- run_two_group_limma(
      mat = delta$mat,
      coords = obj$coords,
      meta = delta$meta,
      test = test,
      out_dir = delta_dir,
      mark = mark,
      analysis_type = "delta_TminusN"
    )
    if (!is.null(result)) {
      all_summaries[[length(all_summaries) + 1]] <- result
    }
  }
}

summary_df <- do.call(rbind, all_summaries)
summary_path <- file.path(out_root, "clinical_limma_model_summary.tsv")
write.table(
  summary_df,
  summary_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Wrote summary: ", summary_path)
