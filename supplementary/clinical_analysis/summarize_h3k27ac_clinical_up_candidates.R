#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
clinical_root <- file.path(base_dir, "results", "clinical_limma", "H3K27AC")
out_dir <- file.path(base_dir, "results", "clinical_limma", "H3K27AC", "candidate_annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

candidates <- readLines(file.path(Sys.getenv("CRC_INPUTS"), "clinical_genes.txt"))

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

read_bed <- function(path) {
  if (!file.exists(path) || file.info(path)$size == 0) {
    return(NULL)
  }
  x <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  if (nrow(x) == 0) {
    return(NULL)
  }
  colnames(x)[seq_len(min(ncol(x), 7))] <- c(
    "chr", "start", "end", "region_id", "logFC", "P.Value", "adj.P.Val"
  )[seq_len(min(ncol(x), 7))]
  x
}

parse_file_info <- function(path) {
  name <- basename(path)
  parts <- strsplit(name, "\\.")[[1]]
  threshold_idx <- grep("^(FDR|P)[0-9]", parts)
  threshold <- if (length(threshold_idx) > 0) parts[threshold_idx[1]] else NA_character_
  direction_idx <- grep("^UP_in_", parts)
  direction <- if (length(direction_idx) > 0) parts[direction_idx[1]] else NA_character_
  data.frame(
    file = path,
    basename = name,
    analysis_type = parts[2],
    test = parts[3],
    threshold = threshold,
    up_group = sub("^UP_in_", "", direction),
    stringsAsFactors = FALSE
  )
}

annotate_bed <- function(bed, path) {
  peak_gr <- makeGRangesFromDataFrame(
    bed,
    seqnames.field = "chr",
    start.field = "start",
    end.field = "end",
    starts.in.df.are.0based = TRUE,
    keep.extra.columns = TRUE
  )
  anno <- annotatePeak(
    peak_gr,
    TxDb = txdb,
    tssRegion = c(-3000, 3000),
    annoDb = "org.Hs.eg.db"
  )
  anno_df <- as.data.frame(anno)
  out_path <- file.path(out_dir, sub("\\.bed$", ".ChIPseeker_annotation.tsv", basename(path)))
  write.table(anno_df, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  anno_df
}

summarize_candidates <- function(anno_df, info) {
  if (!("SYMBOL" %in% colnames(anno_df))) {
    return(NULL)
  }
  anno_df <- anno_df[!is.na(anno_df$SYMBOL) & anno_df$SYMBOL != "", , drop = FALSE]
  anno_df <- anno_df[anno_df$SYMBOL %in% candidates, , drop = FALSE]
  if (nrow(anno_df) == 0) {
    return(NULL)
  }

  rows <- lapply(split(anno_df, anno_df$SYMBOL), function(df) {
    best_idx <- order(df$adj.P.Val, df$P.Value, -abs(df$logFC))[1]
    data.frame(
      gene = df$SYMBOL[best_idx],
      n_peaks = nrow(df),
      best_logFC = df$logFC[best_idx],
      best_P.Value = df$P.Value[best_idx],
      best_adj.P.Val = df$adj.P.Val[best_idx],
      annotation_classes = paste(sort(unique(gsub(" \\(.*$", "", df$annotation))), collapse = ";"),
      region_ids = paste(df$region_id, collapse = ";"),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  cbind(info[rep(1, nrow(out)), , drop = FALSE], out)
}

bed_files <- list.files(
  file.path(clinical_root, "delta_TminusN"),
  pattern = "T4_vs_T2_T3\\.FDR005_LFC025\\.UP_in_T4\\.bed$",
  full.names = TRUE
)

message("Found H3K27ac clinical UP BED files: ", length(bed_files))

all_rows <- list()
file_summary <- list()

for (path in sort(bed_files)) {
  info <- parse_file_info(path)
  bed <- read_bed(path)
  n_regions <- if (is.null(bed)) 0L else nrow(bed)
  file_summary[[length(file_summary) + 1]] <- cbind(info, n_regions = n_regions)

  if (is.null(bed)) {
    next
  }

  anno_df <- annotate_bed(bed, path)
  candidate_rows <- summarize_candidates(anno_df, info)
  if (!is.null(candidate_rows)) {
    all_rows[[length(all_rows) + 1]] <- candidate_rows
  }
}

file_summary_df <- do.call(rbind, file_summary)
write.table(
  file_summary_df,
  file.path(out_dir, "H3K27AC.clinical_UP_file_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (length(all_rows) > 0) {
  candidate_df <- do.call(rbind, all_rows)
  candidate_df <- candidate_df[order(
    candidate_df$threshold,
    candidate_df$analysis_type,
    candidate_df$test,
    candidate_df$best_adj.P.Val,
    candidate_df$best_P.Value
  ), , drop = FALSE]
} else {
  candidate_df <- data.frame()
}

write.table(
  candidate_df,
  file.path(out_dir, "H3K27AC.clinical_UP_candidate_gene_hits.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Wrote: ", file.path(out_dir, "H3K27AC.clinical_UP_file_summary.tsv"))
message("Wrote: ", file.path(out_dir, "H3K27AC.clinical_UP_candidate_gene_hits.tsv"))
