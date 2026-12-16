#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
})

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
metadata_file <- file.path(base_dir, "metadata", "crc_clinical_metadata_clean.tsv")
out_root <- file.path(base_dir, "results", "clinical_limma_candidate_universe")
mark <- "H3K27AC"

matrix_file <- file.path(
  base_dir,
  "results", "limma", mark,
  paste0(mark, ".log2QN_matrix.tsv")
)

limma_up_anno <- file.path(
  base_dir,
  "results", "annotation_gencode_v47", "chipseeker_limma_FDR005_LFC05",
  "H3K27AC.limma_QN_FDR005_LFC05.UP_in_TUMOR.GENCODEv47.ChIPseeker_annotation.tsv"
)

diffbind_up_anno <- file.path(
  base_dir,
  "results", "annotation_gencode_v47", "chipseeker_diffbind_FDR005_LFC1",
  "H3K27AC.DiffBind_DESeq2_FDR.UP_in_TUMOR.GENCODEv47.ChIPseeker_annotation.tsv"
)

universe_mode <- Sys.getenv("CLINICAL_UNIVERSE_MODE", "LIMMA_UP")
out_dir <- file.path(out_root, mark, universe_mode)

clinical_tests <- list(
  T4_vs_T2_T3 = list(
    column = "T_group",
    levels = c("T2_T3", "T4"),
    numerator = "T4",
    denominator = "T2_T3"
  )
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(metadata_file, matrix_file)
if (universe_mode == "LIMMA_UP") {
  required_files <- c(required_files, limma_up_anno)
}
if (universe_mode == "DIFFBIND_UP") {
  required_files <- c(required_files, diffbind_up_anno)
}
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required file(s):\n", paste(missing_files, collapse = "\n"))
}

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
  coords$key <- paste(coords$chr, coords$start, coords$end, sep = ":")
  mat <- as.matrix(x[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- x$region_id

  list(coords = coords, mat = mat)
}

read_anno_as_bed <- function(path) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (all(c("V4", "seqnames", "start", "end") %in% colnames(x))) {
    parsed <- sub("\\|.*$", "", x$V4)
    has_region_id <- grepl("^chr[^:]+:[0-9]+-[0-9]+$", parsed)
    if (any(has_region_id)) {
      coords <- do.call(rbind, strsplit(parsed[has_region_id], "[:-]"))
      out <- data.frame(
        chr = coords[, 1],
        start = as.integer(coords[, 2]),
        end = as.integer(coords[, 3]),
        stringsAsFactors = FALSE
      )
      out$key <- paste(out$chr, out$start, out$end, sep = ":")
      return(unique(out))
    }
  }

  required <- c("seqnames", "start", "end")
  missing <- setdiff(required, colnames(x))
  if (length(missing) > 0) {
    stop("Annotation is missing required columns: ", paste(missing, collapse = ", "), " in ", path)
  }

  out <- data.frame(
    chr = x$seqnames,
    start = as.integer(x$start) - 1L,
    end = as.integer(x$end),
    stringsAsFactors = FALSE
  )
  out$key <- paste(out$chr, out$start, out$end, sep = ":")
  unique(out)
}

make_universe <- function(mode) {
  if (mode == "LIMMA_UP") {
    limma_up <- read_anno_as_bed(limma_up_anno)
    return(unique(limma_up$key))
  }
  if (mode == "DIFFBIND_UP") {
    diffbind_up <- read_anno_as_bed(diffbind_up_anno)
    return(unique(diffbind_up$key))
  }
  stop("Unknown CLINICAL_UNIVERSE_MODE: ", mode)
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

write_beds <- function(result_df, coords, out_prefix, numerator) {
  merged <- cbind(coords[, c("region_id", "chr", "start", "end"), drop = FALSE], result_df)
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

run_two_group_limma <- function(mat, coords, meta, test, out_dir, analysis_type) {
  col <- test$column
  keep <- !is.na(meta[[col]]) & meta[[col]] %in% test$levels
  meta2 <- meta[keep, , drop = FALSE]
  observed_counts <- table(meta2[[col]])
  counts <- setNames(integer(length(test$levels)), test$levels)
  counts[names(observed_counts)] <- as.integer(observed_counts)

  if (any(counts[test$levels] < 3)) {
    warning(
      "Skipping ", analysis_type, " ", col,
      " because a group has fewer than 3 samples: ",
      paste(names(counts), counts, sep = "=", collapse = ", ")
    )
    return(NULL)
  }

  meta2[[col]] <- factor(meta2[[col]], levels = test$levels)
  mat2 <- mat[, meta2$sample_id, drop = FALSE]
  design <- model.matrix(reformulate(col), data = meta2)
  coef_name <- paste0(col, test$numerator)

  fit <- lmFit(mat2, design)
  fit <- eBayes(fit)
  res <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  out_df <- cbind(coords[, c("region_id", "chr", "start", "end"), drop = FALSE], res)
  out_df <- out_df[order(out_df$adj.P.Val, out_df$P.Value), , drop = FALSE]

  test_name <- paste0(test$numerator, "_vs_", test$denominator)
  prefix <- file.path(out_dir, paste(mark, universe_mode, analysis_type, test_name, sep = "."))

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
    universe_mode = universe_mode,
    universe_n_regions = nrow(coords),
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

make_delta <- function(mat, sample_info) {
  normal_ids <- sample_info$sample_id[sample_info$condition == "NORMAL"]
  tumor_ids <- sample_info$sample_id[sample_info$condition == "TUMOR"]
  patients <- sort(intersect(sample_patient(normal_ids), sample_patient(tumor_ids)))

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

  delta_mat <- do.call(cbind, delta_cols)
  delta_meta <- do.call(rbind, delta_meta)
  rownames(delta_meta) <- delta_meta$sample_id
  list(mat = delta_mat, meta = delta_meta)
}

obj <- read_signal_matrix(matrix_file)
universe_keys <- make_universe(universe_mode)
keep_regions <- obj$coords$key %in% universe_keys

message("Universe mode: ", universe_mode)
message("Universe regions in annotation: ", length(universe_keys))
message("Universe regions matched in matrix: ", sum(keep_regions))
if (sum(keep_regions) < 20) {
  stop("Too few universe regions matched the signal matrix. Check coordinate conventions and input annotations.")
}

obj$coords <- obj$coords[keep_regions, , drop = FALSE]
obj$mat <- obj$mat[keep_regions, , drop = FALSE]

write.table(
  obj$coords[, c("chr", "start", "end", "region_id"), drop = FALSE],
  file.path(out_dir, paste0(mark, ".", universe_mode, ".universe_regions.bed")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

sample_info <- make_sample_info(colnames(obj$mat))
write.table(
  sample_info,
  file.path(out_dir, paste0(mark, ".", universe_mode, ".sample_info_with_clinical_metadata.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

delta_dir <- file.path(out_dir, "delta_TminusN")
dir.create(delta_dir, recursive = TRUE, showWarnings = FALSE)

delta <- make_delta(obj$mat, sample_info)
summaries <- list()

for (test_name in names(clinical_tests)) {
  test <- clinical_tests[[test_name]]
  result <- run_two_group_limma(
    mat = delta$mat,
    coords = obj$coords,
    meta = delta$meta,
    test = test,
    out_dir = delta_dir,
    analysis_type = "delta_TminusN"
  )
  if (!is.null(result)) {
    summaries[[length(summaries) + 1]] <- result
  }
}

summary_df <- do.call(rbind, summaries)
summary_path <- file.path(out_dir, paste0(mark, ".", universe_mode, ".clinical_limma_candidate_universe_summary.tsv"))
write.table(
  summary_df,
  summary_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Wrote summary: ", summary_path)
