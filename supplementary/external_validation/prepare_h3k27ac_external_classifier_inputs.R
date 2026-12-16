#!/usr/bin/env Rscript

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
mark <- Sys.getenv("MARK", "H3K27AC")
external_dir <- Sys.getenv(
  "EXTERNAL_DIR",
  file.path(base_dir, "external", "GSE166254")
)
bigwig_dir <- Sys.getenv(
  "BIGWIG_DIR",
  file.path(external_dir, "results_bigwig_classifier", "bigwig", mark)
)
out_dir <- Sys.getenv(
  "OUT_DIR",
  file.path(external_dir, "classifier_validation", mark)
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
feature_dir <- file.path(out_dir, "features")
dir.create(feature_dir, recursive = TRUE, showWarnings = FALSE)

message("BASE: ", base_dir)
message("MARK: ", mark)
message("External bigWigs: ", bigwig_dir)
message("Output: ", out_dir)

matrix_file <- file.path(
  base_dir,
  "results", "limma", mark,
  paste0(mark, ".log2QN_matrix.tsv")
)
diffbind_up_bed <- file.path(
  base_dir, "results", "annotation", "input_beds_diffbind",
  paste0(mark, ".DiffBind_DESeq2_FDR.UP_in_TUMOR.bed")
)
diffbind_down_bed <- file.path(
  base_dir, "results", "annotation", "input_beds_diffbind",
  paste0(mark, ".DiffBind_DESeq2_FDR.DOWN_in_TUMOR.bed")
)
limma_up_bed <- file.path(
  base_dir, "results", "annotation", "input_beds",
  paste0(mark, ".limma_QN_FDR005_LFC05.UP_in_TUMOR.bed")
)
limma_down_bed <- file.path(
  base_dir, "results", "annotation", "input_beds",
  paste0(mark, ".limma_QN_FDR005_LFC05.DOWN_in_TUMOR.bed")
)
stop_if_missing <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
}
invisible(lapply(
  c(matrix_file, diffbind_up_bed, diffbind_down_bed, limma_up_bed, limma_down_bed),
  stop_if_missing
))

read_signal_feature_info <- function(path) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("region_id", "chr", "start", "end")
  if (!all(required %in% colnames(x))) {
    stop("Primary matrix lacks required columns: ", paste(setdiff(required, colnames(x)), collapse = ", "))
  }
  x[, required, drop = FALSE]
}

read_bed_region_ids <- function(path) {
  bed <- read.delim(path, header = FALSE, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(bed) < 3) stop("BED has fewer than 3 columns: ", path)
  chr <- as.character(bed[[1]])
  start0 <- as.integer(bed[[2]])
  end <- as.integer(bed[[3]])
  name <- if (ncol(bed) >= 4) as.character(bed[[4]]) else paste0(chr, ":", start0, ":", end)
  name[is.na(name) | !nzchar(name)] <- paste0(chr, ":", start0, ":", end)[is.na(name) | !nzchar(name)]
  data.frame(
    bed_region_id = name,
    coord_0based_id = paste0(chr, ":", start0, ":", end),
    coord_1based_id = paste0(chr, ":", start0 + 1L, ":", end),
    coord_minus1_id = paste0(chr, ":", start0 - 1L, ":", end),
    stringsAsFactors = FALSE
  )
}

match_region_ids <- function(region_df, matrix_region_ids) {
  candidates <- c("bed_region_id", "coord_0based_id", "coord_1based_id", "coord_minus1_id")
  matched <- rep(NA_character_, nrow(region_df))
  for (col in candidates) {
    idx <- is.na(matched) & region_df[[col]] %in% matrix_region_ids
    matched[idx] <- region_df[[col]][idx]
  }
  unique(matched[!is.na(matched)])
}

write_feature_bed <- function(feature_info, ids, name) {
  ids <- unique(ids)
  df <- feature_info[match(ids, feature_info$region_id), , drop = FALSE]
  df <- df[!is.na(df$region_id), , drop = FALSE]
  out <- file.path(feature_dir, paste0(mark, "_", name, ".bed"))
  bed <- data.frame(
    chr = df$chr,
    start = as.integer(df$start),
    end = as.integer(df$end),
    name = df$region_id
  )
  write.table(bed, out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  data.frame(feature_set = name, bed = out, n_regions = nrow(bed), stringsAsFactors = FALSE)
}

feature_info <- read_signal_feature_info(matrix_file)
matrix_region_ids <- feature_info$region_id

diffbind_ids <- match_region_ids(
  do.call(rbind, lapply(c(diffbind_up_bed, diffbind_down_bed), read_bed_region_ids)),
  matrix_region_ids
)
limma_ids <- match_region_ids(
  do.call(rbind, lapply(c(limma_up_bed, limma_down_bed), read_bed_region_ids)),
  matrix_region_ids
)

feature_summary <- do.call(rbind, list(
  write_feature_bed(feature_info, diffbind_ids, "DiffBind_FDR_UP_DOWN"),
  write_feature_bed(feature_info, limma_ids, "limma_FDR005_LFC05_UP_DOWN")
))
write.table(
  feature_summary,
  file.path(out_dir, paste0(mark, "_external_classifier_feature_beds.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

bw <- list.files(bigwig_dir, pattern = paste0("_", mark, "\\.CPM\\.bw$"), full.names = TRUE)
if (length(bw) == 0) stop("No CPM bigWigs found in: ", bigwig_dir)
bw_base <- basename(bw)
parsed <- do.call(rbind, lapply(seq_along(bw), function(i) {
  m <- regexec(paste0("^([0-9]+)_([NT])_", mark, "\\.CPM\\.bw$"), bw_base[i])
  hit <- regmatches(bw_base[i], m)[[1]]
  if (length(hit) == 0) return(NULL)
  data.frame(
    sample_id = sub(paste0("\\.CPM\\.bw$"), "", bw_base[i]),
    patient_id = hit[2],
    condition = ifelse(hit[3] == "T", "TUMOR", "NORMAL"),
    bigwig = bw[i],
    stringsAsFactors = FALSE
  )
}))
if (is.null(parsed) || nrow(parsed) == 0) stop("Could not parse external bigWig filenames.")

pair_tab <- table(parsed$patient_id, parsed$condition)
matched_patients <- rownames(pair_tab)[pair_tab[, "NORMAL"] >= 1 & pair_tab[, "TUMOR"] >= 1]
matched <- parsed[parsed$patient_id %in% matched_patients, , drop = FALSE]
matched$condition <- factor(matched$condition, levels = c("NORMAL", "TUMOR"))
matched <- matched[order(as.integer(matched$patient_id), matched$condition), , drop = FALSE]
matched$condition <- as.character(matched$condition)

write.table(
  matched,
  file.path(out_dir, paste0(mark, "_external_matched_bigwigs.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
writeLines(matched$bigwig, file.path(out_dir, paste0(mark, "_external_matched_bigwigs.list")))
writeLines(matched$sample_id, file.path(out_dir, paste0(mark, "_external_matched_bigwig_labels.list")))

message("Matched external patients: ", length(unique(matched$patient_id)))
message("Matched external samples: ", nrow(matched), " (", paste(table(matched$condition), collapse = ", "), ")")
message("Feature BED summary:")
print(feature_summary)
