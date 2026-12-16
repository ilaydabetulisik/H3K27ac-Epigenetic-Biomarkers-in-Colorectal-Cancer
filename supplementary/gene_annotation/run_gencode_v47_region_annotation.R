#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(rtracklayer)
})

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
gtf_file <- Sys.getenv(
  "GENCODE_GTF",
  file.path(base_dir, "annotations", "gencode_v47", "gencode.v47.annotation.gtf.gz")
)
out_root <- Sys.getenv(
  "OUT_ROOT",
  file.path(base_dir, "results", "annotation_gencode_v47")
)

cache_dir <- file.path(out_root, "cache")
nearest_dir <- file.path(out_root, "nearest_gene_tables")
diffbind_dir <- file.path(out_root, "chipseeker_diffbind_FDR005_LFC1")
limma_dir <- file.path(out_root, "chipseeker_limma_FDR005_LFC05")
t4_dir <- file.path(out_root, "t4_candidate_regions")

for (d in c(cache_dir, nearest_dir, diffbind_dir, limma_dir, t4_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

message("BASE: ", base_dir)
message("GENCODE GTF: ", gtf_file)
message("Output: ", out_root)

if (!file.exists(gtf_file)) {
  stop(
    "GENCODE v47 GTF not found: ", gtf_file, "\n",
    "Set GENCODE_GTF to the local gencode.v47.annotation.gtf.gz file."
  )
}

txdb_rds <- file.path(cache_dir, "gencode.v47.TxDb.rds")
gene_table_rds <- file.path(cache_dir, "gencode.v47.gene_table.rds")

strip_version <- function(x) sub("\\.[0-9]+$", "", as.character(x))

if (file.exists(txdb_rds)) {
  message("Reading cached TxDb: ", txdb_rds)
  txdb <- readRDS(txdb_rds)
} else {
  message("Building TxDb from GENCODE v47 GTF. This is the slowest step and will be cached.")
  txdb <- makeTxDbFromGFF(gtf_file, format = "gtf")
  saveRDS(txdb, txdb_rds)
}

if (file.exists(gene_table_rds)) {
  message("Reading cached GENCODE gene table: ", gene_table_rds)
  gene_table <- readRDS(gene_table_rds)
} else {
  message("Importing GENCODE gene records.")
  gtf <- rtracklayer::import(gtf_file)
  genes <- gtf[gtf$type == "gene"]
  gene_table <- data.frame(
    gene_id = as.character(mcols(genes)$gene_id),
    gene_id_clean = strip_version(mcols(genes)$gene_id),
    gene_name = as.character(mcols(genes)$gene_name),
    gene_type = as.character(mcols(genes)$gene_type),
    gene_chr = as.character(seqnames(genes)),
    gene_start = start(genes),
    gene_end = end(genes),
    gene_strand = as.character(strand(genes)),
    stringsAsFactors = FALSE
  )
  gene_table <- gene_table[!duplicated(gene_table$gene_id_clean), , drop = FALSE]
  saveRDS(gene_table, gene_table_rds)
}

classify_annotation <- function(x) {
  x <- as.character(x)
  out <- rep("Other", length(x))
  out[grepl("Promoter", x, ignore.case = TRUE)] <- "Promoter"
  out[grepl("^Exon| exon ", x, ignore.case = TRUE)] <- "Exon"
  out[grepl("^Intron| intron ", x, ignore.case = TRUE)] <- "Intron"
  out[grepl("Downstream", x, ignore.case = TRUE)] <- "Downstream"
  out[grepl("Intergenic|Distal", x, ignore.case = TRUE)] <- "Distal intergenic"
  out[is.na(x) | !nzchar(x)] <- "Unannotated"
  out
}

read_bed <- function(path) {
  if (!file.exists(path)) {
    warning("Missing BED: ", path)
    return(NULL)
  }
  if (file.info(path)$size == 0) {
    warning("Empty BED: ", path)
    return(NULL)
  }
  x <- read.delim(path, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(x) == 0 || ncol(x) < 3) return(NULL)
  base_names <- c("chr", "start", "end", "region_id", "logFC", "P.Value", "adj.P.Val")
  colnames(x)[seq_len(min(ncol(x), length(base_names)))] <- base_names[seq_len(min(ncol(x), length(base_names)))]
  if (!"region_id" %in% names(x)) {
    x$region_id <- paste0(x$chr, ":", x$start, ":", x$end)
  }
  x$region_id[is.na(x$region_id) | !nzchar(x$region_id)] <- paste0(
    x$chr[is.na(x$region_id) | !nzchar(x$region_id)], ":",
    x$start[is.na(x$region_id) | !nzchar(x$region_id)], ":",
    x$end[is.na(x$region_id) | !nzchar(x$region_id)]
  )
  x
}

bed_to_gr <- function(bed) {
  makeGRangesFromDataFrame(
    bed,
    seqnames.field = "chr",
    start.field = "start",
    end.field = "end",
    starts.in.df.are.0based = TRUE,
    keep.extra.columns = TRUE
  )
}

add_gencode_gene_names <- function(anno_df) {
  gene_col <- NULL
  for (candidate in c("geneId", "gene_id", "gene")) {
    if (candidate %in% names(anno_df)) {
      gene_col <- candidate
      break
    }
  }

  if (is.null(gene_col)) {
    anno_df$gene_id_clean <- NA_character_
    anno_df$gene_name <- NA_character_
    anno_df$gene_type <- NA_character_
    return(anno_df)
  }

  anno_df$gene_id_clean <- strip_version(anno_df[[gene_col]])
  out <- merge(anno_df, gene_table, by = "gene_id_clean", all.x = TRUE, sort = FALSE)
  out
}

annotate_peak_bed <- function(path, out_dir, label, mark, method, direction) {
  bed <- read_bed(path)
  if (is.null(bed)) return(NULL)

  peak_gr <- bed_to_gr(bed)
  anno <- annotatePeak(
    peak_gr,
    TxDb = txdb,
    tssRegion = c(-3000, 3000),
    verbose = FALSE
  )

  anno_df <- as.data.frame(anno)
  anno_df <- add_gencode_gene_names(anno_df)
  anno_df$mark <- mark
  anno_df$method <- method
  anno_df$direction <- direction
  anno_df$source_bed <- path
  anno_df$annotation_class <- classify_annotation(anno_df$annotation)

  out_file <- file.path(out_dir, paste0(label, ".GENCODEv47.ChIPseeker_annotation.tsv"))
  write.table(anno_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)

  nearest_cols <- intersect(
    c(
      "mark", "method", "direction", "seqnames", "start", "end", "region_id",
      "logFC", "P.Value", "adj.P.Val", "annotation", "annotation_class",
      "distanceToTSS", "gene_id", "gene_id_clean", "gene_name", "gene_type",
      "gene_chr", "gene_start", "gene_end", "gene_strand", "source_bed"
    ),
    names(anno_df)
  )
  nearest_file <- file.path(nearest_dir, paste0(label, ".GENCODEv47.nearest_gene_TSS.tsv"))
  write.table(anno_df[, nearest_cols, drop = FALSE], nearest_file, sep = "\t", quote = FALSE, row.names = FALSE)

  message("Wrote annotation: ", out_file)
  anno_df
}

annotation_inputs <- data.frame(
  mark = rep(c("H3K27AC", "H3K4ME3"), each = 4),
  method = rep(c("DiffBind", "DiffBind", "limma-QN", "limma-QN"), times = 2),
  direction = rep(c("UP in tumor", "DOWN in tumor", "UP in tumor", "DOWN in tumor"), times = 2),
  out_dir = rep(c(diffbind_dir, diffbind_dir, limma_dir, limma_dir), times = 2),
  path = c(
    file.path(base_dir, "results", "annotation", "input_beds_diffbind", "H3K27AC.DiffBind_DESeq2_FDR.UP_in_TUMOR.bed"),
    file.path(base_dir, "results", "annotation", "input_beds_diffbind", "H3K27AC.DiffBind_DESeq2_FDR.DOWN_in_TUMOR.bed"),
    file.path(base_dir, "results", "annotation", "input_beds", "H3K27AC.limma_QN_FDR005_LFC05.UP_in_TUMOR.bed"),
    file.path(base_dir, "results", "annotation", "input_beds", "H3K27AC.limma_QN_FDR005_LFC05.DOWN_in_TUMOR.bed"),
    file.path(base_dir, "results", "annotation", "input_beds_diffbind", "H3K4ME3.DiffBind_DESeq2_FDR.UP_in_TUMOR.bed"),
    file.path(base_dir, "results", "annotation", "input_beds_diffbind", "H3K4ME3.DiffBind_DESeq2_FDR.DOWN_in_TUMOR.bed"),
    file.path(base_dir, "results", "annotation", "input_beds", "H3K4ME3.limma_QN_FDR005_LFC05.UP_in_TUMOR.bed"),
    file.path(base_dir, "results", "annotation", "input_beds", "H3K4ME3.limma_QN_FDR005_LFC05.DOWN_in_TUMOR.bed")
  ),
  stringsAsFactors = FALSE
)
annotation_inputs$label <- sub("\\.bed$", "", basename(annotation_inputs$path))

write.table(
  annotation_inputs,
  file.path(out_root, "GENCODEv47_annotation_input_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

for (i in seq_len(nrow(annotation_inputs))) {
  row <- annotation_inputs[i, , drop = FALSE]
  annotate_peak_bed(
    path = row$path,
    out_dir = row$out_dir,
    label = row$label,
    mark = row$mark,
    method = row$method,
    direction = row$direction
  )
}

t4_bed <- file.path(Sys.getenv("CRC_INPUTS"), "t4_regions.bed")
if (file.exists(t4_bed)) {
  annotate_peak_bed(t4_bed, t4_dir, "T4_candidates", "H3K27AC", "T4 candidate", "T4-associated")
}

message("All GENCODE v47 annotation outputs written to: ", out_root)
