#!/usr/bin/env Rscript

if (!requireNamespace("glmnet", quietly = TRUE)) {
  stop("The R package 'glmnet' is required.")
}

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
mark <- Sys.getenv("MARK", "H3K27AC")
external_dir <- Sys.getenv("EXTERNAL_DIR", file.path(base_dir, "external", "GSE166254"))
validation_dir <- Sys.getenv("VALIDATION_DIR", file.path(external_dir, "classifier_validation", mark))

alpha <- as.numeric(Sys.getenv("ALPHA", "0.50"))
lambda_choice <- Sys.getenv("LAMBDA_CHOICE", "lambda.1se")
seed <- as.integer(Sys.getenv("SEED", "20260622"))
external_signal_transform <- Sys.getenv("EXTERNAL_SIGNAL_TRANSFORM", "log2cpm")
feature_sets <- strsplit(
  Sys.getenv("FEATURE_SETS", "limma_FDR005_LFC05_UP_DOWN,DiffBind_FDR_UP_DOWN"),
  ",",
  fixed = TRUE
)[[1]]

if (!lambda_choice %in% c("lambda.1se", "lambda.min")) {
  stop("LAMBDA_CHOICE must be lambda.1se or lambda.min.")
}
if (!external_signal_transform %in% c("log2cpm", "primary_reference_qn")) {
  stop("EXTERNAL_SIGNAL_TRANSFORM must be log2cpm or primary_reference_qn.")
}
set.seed(seed)

out_dir <- if (external_signal_transform == "log2cpm") {
  file.path(validation_dir, "external_predictions")
} else {
  file.path(validation_dir, paste0("external_predictions_", external_signal_transform))
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("BASE: ", base_dir)
message("External validation dir: ", validation_dir)
message("Output: ", out_dir)
message("External signal transform: ", external_signal_transform)
message("Feature sets: ", paste(feature_sets, collapse = ", "))

matrix_file <- file.path(
  base_dir,
  "results", "limma", mark,
  paste0(mark, ".log2QN_matrix.tsv")
)
sample_table_file <- file.path(validation_dir, paste0(mark, "_external_matched_bigwigs.tsv"))
feature_summary_file <- file.path(validation_dir, paste0(mark, "_external_classifier_feature_beds.tsv"))

stop_if_missing <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
}
invisible(lapply(c(matrix_file, sample_table_file, feature_summary_file), stop_if_missing))

sample_patient <- function(x) as.integer(sub("^[NT]([0-9]+)_.*$", "\\1", x))
sample_condition <- function(x) ifelse(grepl("^T", x), "TUMOR", "NORMAL")

read_primary_matrix <- function(path) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  sample_cols <- grep("^[NT][0-9]+_", colnames(x), value = TRUE)
  if (length(sample_cols) == 0) stop("No primary sample columns found.")
  mat <- as.matrix(x[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- x$region_id
  list(mat = mat, feature_info = x[, intersect(c("region_id", "chr", "start", "end"), colnames(x)), drop = FALSE])
}

read_external_raw <- function(path) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "")
  colnames(x)[1] <- sub("^#", "", colnames(x)[1])
  chr_col <- colnames(x)[1]
  start_col <- colnames(x)[2]
  end_col <- colnames(x)[3]
  x$region_id <- paste(x[[chr_col]], x[[start_col]], x[[end_col]], sep = ":")
  signal_cols <- setdiff(colnames(x), c(chr_col, start_col, end_col, "region_id"))
  list(data = x, signal_cols = signal_cols)
}

normalise_bw_label <- function(x) {
  x <- basename(x)
  x <- sub("\\.bw$", "", x, ignore.case = TRUE)
  x <- sub("\\.bigwig$", "", x, ignore.case = TRUE)
  x <- sub("\\.CPM$", "", x)
  x <- gsub("['\"]", "", x)
  x
}

map_external_sample_columns <- function(ext_colnames, sample_ids) {
  norm_cols <- normalise_bw_label(ext_colnames)
  mapped <- setNames(rep(NA_character_, length(sample_ids)), sample_ids)

  for (sid in sample_ids) {
    exact <- which(ext_colnames == sid)
    norm_exact <- which(norm_cols == sid)
    contains <- grep(paste0("(^|[/_])", sid, "(\\.CPM)?(\\.bw|\\.bigWig)?$"), ext_colnames, ignore.case = TRUE)
    norm_contains <- grep(paste0("^", sid, "$"), norm_cols, ignore.case = TRUE)

    hit <- unique(c(exact, norm_exact, contains, norm_contains))
    if (length(hit) >= 1) mapped[sid] <- ext_colnames[hit[1]]
  }

  mapped
}

auc_manual <- function(labels, scores) {
  labels <- as.integer(labels)
  ok <- is.finite(scores) & !is.na(labels)
  labels <- labels[ok]
  scores <- scores[ok]
  if (length(unique(labels)) != 2) return(NA_real_)
  n_pos <- sum(labels == 1)
  n_neg <- sum(labels == 0)
  ranks <- rank(scores, ties.method = "average")
  (sum(ranks[labels == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

classification_metrics <- function(truth, prob, threshold = 0.5) {
  truth <- as.integer(truth)
  pred <- as.integer(prob >= threshold)
  tp <- sum(pred == 1 & truth == 1)
  tn <- sum(pred == 0 & truth == 0)
  fp <- sum(pred == 1 & truth == 0)
  fn <- sum(pred == 0 & truth == 1)
  data.frame(
    auc = auc_manual(truth, prob),
    accuracy = (tp + tn) / length(truth),
    sensitivity = ifelse(tp + fn > 0, tp / (tp + fn), NA_real_),
    specificity = ifelse(tn + fp > 0, tn / (tn + fp), NA_real_),
    tp = tp,
    tn = tn,
    fp = fp,
    fn = fn,
    stringsAsFactors = FALSE
  )
}

scale_with_primary <- function(primary_features_by_sample, external_features_by_sample) {
  mu <- colMeans(primary_features_by_sample, na.rm = TRUE)
  sig <- apply(primary_features_by_sample, 2, sd, na.rm = TRUE)
  sig[!is.finite(sig) | sig == 0] <- 1
  primary_scaled <- sweep(sweep(primary_features_by_sample, 2, mu, "-"), 2, sig, "/")
  external_scaled <- sweep(sweep(external_features_by_sample, 2, mu, "-"), 2, sig, "/")
  list(primary = primary_scaled, external = external_scaled, mean = mu, sd = sig)
}

reference_quantile_normalize <- function(external_features_by_sample, primary_features_by_sample) {
  if (!identical(colnames(external_features_by_sample), colnames(primary_features_by_sample))) {
    stop("Feature columns must be in the same order before reference quantile normalization.")
  }

  reference <- rowMeans(apply(primary_features_by_sample, 1, sort, na.last = NA), na.rm = TRUE)
  n_features <- ncol(external_features_by_sample)
  if (length(reference) != n_features) {
    stop("Reference distribution length does not match feature count.")
  }

  out <- external_features_by_sample
  for (i in seq_len(nrow(external_features_by_sample))) {
    values <- external_features_by_sample[i, ]
    ord <- order(values, na.last = NA)
    ranked <- numeric(length(values))
    ranked[ord] <- reference[seq_along(ord)]
    out[i, ] <- ranked
  }
  out
}

primary <- read_primary_matrix(matrix_file)
mat <- primary$mat
primary_samples <- colnames(mat)
primary_info <- data.frame(
  sample_id = primary_samples,
  patient_id = sample_patient(primary_samples),
  condition = sample_condition(primary_samples),
  stringsAsFactors = FALSE
)
pair_counts <- table(primary_info$patient_id)
paired_patients <- as.integer(names(pair_counts)[pair_counts >= 2])
primary_info <- primary_info[primary_info$patient_id %in% paired_patients, , drop = FALSE]
primary_info <- primary_info[order(primary_info$patient_id, primary_info$condition), , drop = FALSE]

external_info <- read.delim(sample_table_file, check.names = FALSE, stringsAsFactors = FALSE)
external_info$truth_binary <- ifelse(external_info$condition == "TUMOR", 1L, 0L)
feature_summary <- read.delim(feature_summary_file, check.names = FALSE, stringsAsFactors = FALSE)

message("Primary paired patients: ", length(unique(primary_info$patient_id)))
message("Primary samples: ", nrow(primary_info), " (", paste(table(primary_info$condition), collapse = ", "), ")")
message("External matched patients: ", length(unique(external_info$patient_id)))
message("External samples: ", nrow(external_info), " (", paste(table(external_info$condition), collapse = ", "), ")")

all_predictions <- list()
all_metrics <- list()

for (feature_set in feature_sets) {
  message("Training/applying feature set: ", feature_set)
  raw_path <- file.path(
    validation_dir, "matrices",
    paste0(mark, "_", feature_set, ".external_multiBigwigSummary.tsv")
  )
  stop_if_missing(raw_path)

  ext_raw <- read_external_raw(raw_path)
  ext <- ext_raw$data
  sample_col_map <- map_external_sample_columns(colnames(ext), external_info$sample_id)
  if (anyNA(sample_col_map)) {
    missing <- names(sample_col_map)[is.na(sample_col_map)]
    diagnostic <- paste(head(colnames(ext), 12), collapse = ", ")
    stop(
      "External matrix missing sample columns for ", feature_set, ": ",
      paste(missing, collapse = ", "),
      "\nFirst matrix columns are: ", diagnostic
    )
  }
  sample_cols <- unname(sample_col_map[external_info$sample_id])

  feature_ids <- intersect(ext$region_id, rownames(mat))
  if (length(feature_ids) < 2) stop("Too few shared features for ", feature_set)

  primary_x_raw <- t(mat[feature_ids, primary_info$sample_id, drop = FALSE])
  external_mat_raw <- as.matrix(ext[match(feature_ids, ext$region_id), sample_cols, drop = FALSE])
  storage.mode(external_mat_raw) <- "numeric"
  rownames(external_mat_raw) <- feature_ids
  external_x_raw <- t(log2(external_mat_raw + 1))
  rownames(external_x_raw) <- external_info$sample_id

  shared_features <- intersect(colnames(primary_x_raw), colnames(external_x_raw))
  primary_x_raw <- primary_x_raw[, shared_features, drop = FALSE]
  external_x_raw <- external_x_raw[, shared_features, drop = FALSE]

  keep <- colSums(!is.finite(primary_x_raw)) == 0 &
    colSums(!is.finite(external_x_raw)) == 0 &
    apply(primary_x_raw, 2, sd, na.rm = TRUE) > 0
  primary_x_raw <- primary_x_raw[, keep, drop = FALSE]
  external_x_raw <- external_x_raw[, keep, drop = FALSE]
  if (ncol(primary_x_raw) < 2) stop("Too few usable features after filtering for ", feature_set)

  if (external_signal_transform == "primary_reference_qn") {
    external_x_raw <- reference_quantile_normalize(external_x_raw, primary_x_raw)
  }

  scaled <- scale_with_primary(primary_x_raw, external_x_raw)
  write.table(
    data.frame(sample_id = rownames(external_x_raw), external_x_raw, check.names = FALSE),
    file.path(out_dir, paste0(mark, "_", feature_set, "_external_signal_", external_signal_transform, "_matrix.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  y <- ifelse(primary_info$condition == "TUMOR", 1, 0)
  fold_patients <- unique(primary_info$patient_id)
  nfolds <- min(10, max(3, floor(length(fold_patients) / 4)))
  fold_by_patient <- sample(rep(seq_len(nfolds), length.out = length(fold_patients)))
  names(fold_by_patient) <- fold_patients
  foldid <- unname(fold_by_patient[as.character(primary_info$patient_id)])

  cvfit <- glmnet::cv.glmnet(
    x = scaled$primary,
    y = y,
    family = "binomial",
    alpha = alpha,
    type.measure = "auc",
    foldid = foldid,
    standardize = FALSE
  )

  prob <- as.numeric(predict(cvfit, newx = scaled$external, s = lambda_choice, type = "response"))
  pred <- data.frame(
    feature_set = feature_set,
    sample_id = rownames(scaled$external),
    patient_id = external_info$patient_id[match(rownames(scaled$external), external_info$sample_id)],
    truth = external_info$condition[match(rownames(scaled$external), external_info$sample_id)],
    tumor_probability = prob,
    predicted = ifelse(prob >= 0.5, "TUMOR", "NORMAL"),
    n_features_used = ncol(scaled$primary),
    stringsAsFactors = FALSE
  )
  metric <- classification_metrics(ifelse(pred$truth == "TUMOR", 1, 0), pred$tumor_probability)
  metric$feature_set <- feature_set
  metric$n_features_used <- ncol(scaled$primary)
  metric$n_external_patients <- length(unique(pred$patient_id))
  metric$n_external_samples <- nrow(pred)

  saveRDS(
    list(
      cvfit = cvfit,
      feature_set = feature_set,
      feature_ids = colnames(scaled$primary),
      primary_feature_mean = scaled$mean[colnames(scaled$primary)],
      primary_feature_sd = scaled$sd[colnames(scaled$primary)],
      alpha = alpha,
      lambda_choice = lambda_choice
    ),
    file.path(out_dir, paste0(mark, "_", feature_set, "_primary_trained_model_for_external.rds"))
  )

  all_predictions[[feature_set]] <- pred
  all_metrics[[feature_set]] <- metric
}

predictions <- do.call(rbind, all_predictions)
metrics <- do.call(rbind, all_metrics)
metrics <- metrics[, c("feature_set", setdiff(colnames(metrics), "feature_set")), drop = FALSE]

write.table(
  predictions,
  file.path(out_dir, paste0(mark, "_GSE166254_external_classifier_predictions.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  metrics,
  file.path(out_dir, paste0(mark, "_GSE166254_external_classifier_metrics.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0(mark, "_GSE166254_external_classifier_sessionInfo.txt")))
message("Wrote external predictions to: ", out_dir)
