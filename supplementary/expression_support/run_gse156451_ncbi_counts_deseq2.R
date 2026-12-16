.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))

suppressPackageStartupMessages({
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("The R package 'DESeq2' is required. Please install/load DESeq2 in R_LIBS_USER.")
  }
  library(DESeq2)
})

base_dir <- Sys.getenv("BASE")
if (!nzchar(base_dir)) stop("Set BASE to your project directory.")
rna_base <- Sys.getenv("RNA_BASE", file.path(base_dir, "rna-seq"))
data_dir <- Sys.getenv("DATA_DIR", file.path(rna_base, "data"))
out_dir <- Sys.getenv("OUT_DIR", file.path(rna_base, "results", "GSE156451_NCBI_GRCh38_DESeq2"))
original_rna_dir <- Sys.getenv(
  "ORIGINAL_RNA_DIR",
  file.path(base_dir, "results", "original_paper_rnaseq")
)
metadata_path <- Sys.getenv(
  "METADATA",
  file.path(base_dir, "metadata", "crc_clinical_metadata_clean.tsv")
)
t_stage_path <- Sys.getenv(
  "T_STAGE_MAPPING",
  file.path(original_rna_dir, "T_stage_mapping.tsv")
)

raw_counts_path <- Sys.getenv(
  "RAW_COUNTS",
  file.path(data_dir, "GSE156451_raw_counts_GRCh38.p13_NCBI.tsv.gz")
)
annot_path <- Sys.getenv(
  "ANNOT",
  file.path(data_dir, "Human.GRCh38.p13.annot.tsv.gz")
)

min_count <- as.numeric(Sys.getenv("MIN_COUNT", "10"))
min_samples <- as.integer(Sys.getenv("MIN_SAMPLES", "10"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("RNA_BASE: ", rna_base)
message("Raw counts: ", raw_counts_path)
message("Annotation: ", annot_path)
message("Original RNA dir for GSM sample map: ", original_rna_dir)
message("T-stage mapping: ", t_stage_path)
message("Output: ", out_dir)

if (!file.exists(raw_counts_path)) stop("Could not find raw counts: ", raw_counts_path)

read_table <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
}

write_tsv <- function(x, path, row.names = FALSE) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = row.names)
}

find_col <- function(nms, patterns) {
  for (pat in patterns) {
    idx <- grep(pat, nms, ignore.case = TRUE)
    if (length(idx) > 0) return(nms[idx[1]])
  }
  NA_character_
}

clean_gene_id <- function(x) {
  x <- as.character(x)
  sub("\\..*$", "", x)
}

clean_t_stage <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("\\s+", "", x)
  x <- gsub("^STAGE", "T", x)
  x[x %in% c("", "NA", "NAN", "UNKNOWN")] <- NA_character_
  x[!x %in% c("T1", "T2", "T3", "T4")] <- NA_character_
  x
}

parse_sample_label <- function(x) {
  y <- basename(as.character(x))
  y <- sub("\\.txt\\.gz$", "", y)
  y <- sub("-RNA$", "", y)
  y <- sub("_RNA$", "", y)
  y <- sub("-RNA.*$", "", y)
  y <- sub("_RNA.*$", "", y)
  y <- sub("^.*_(T[0-9]+|N[0-9]+)$", "\\1", y)
  y <- sub("^.*_(T[0-9]+|N[0-9]+)-RNA$", "\\1", y)
  ifelse(grepl("^[TN][0-9]+$", y), y, NA_character_)
}

build_sample_map <- function(count_sample_names) {
  gsm <- sub("^.*(GSM[0-9]+).*$", "\\1", count_sample_names)
  label <- parse_sample_label(count_sample_names)
  sample_map <- data.frame(
    count_col = count_sample_names,
    gsm = ifelse(grepl("^GSM[0-9]+$", gsm), gsm, NA_character_),
    sample = label,
    stringsAsFactors = FALSE
  )

  if (any(is.na(sample_map$sample)) && dir.exists(original_rna_dir)) {
    f <- list.files(original_rna_dir, pattern = "^GSM[0-9]+_[TN][0-9]+-RNA\\.txt\\.gz$", full.names = FALSE)
    if (length(f) > 0) {
      from_files <- data.frame(
        gsm = sub("^(GSM[0-9]+)_.*$", "\\1", f),
        sample = sub("^GSM[0-9]+_([TN][0-9]+)-RNA\\.txt\\.gz$", "\\1", f),
        stringsAsFactors = FALSE
      )
      hit <- match(sample_map$gsm, from_files$gsm)
      sample_map$sample[is.na(sample_map$sample) & !is.na(hit)] <- from_files$sample[hit[is.na(sample_map$sample) & !is.na(hit)]]
    }
  }

  if (any(is.na(sample_map$sample))) {
    missing <- sample_map$count_col[is.na(sample_map$sample)]
    stop(
      "Could not map these count matrix columns to T/N sample labels: ",
      paste(head(missing, 20), collapse = ", "),
      if (length(missing) > 20) " ..." else ""
    )
  }

  sample_map$condition <- ifelse(grepl("^T", sample_map$sample), "Tumor", "Normal")
  sample_map$patient <- sub("^[TN]", "", sample_map$sample)
  sample_map
}

load_stage_table <- function() {
  stage_df <- data.frame(patient = character(), T_stage_clean = character())

  if (file.exists(t_stage_path)) {
    st <- read_table(t_stage_path)
    patient_col <- find_col(names(st), c("^patient$", "patient_id", "^sample$", "sample_id"))
    stage_col <- find_col(names(st), c("T_stage_clean", "T_stage", "T_group", "^stage$", "^T$"))
    if (!is.na(patient_col) && !is.na(stage_col)) {
      patient <- sub("^[TN]", "", as.character(st[[patient_col]]))
      stage_df <- data.frame(
        patient = patient,
        T_stage_clean = clean_t_stage(st[[stage_col]]),
        stringsAsFactors = FALSE
      )
    }
  }

  if (nrow(stage_df) == 0 && file.exists(metadata_path)) {
    meta <- read_table(metadata_path)
    patient_col <- find_col(names(meta), c("^patient_id$", "^patient$", "sample_id"))
    stage_col <- find_col(names(meta), c("T_stage_clean", "T_stage", "T_group", "^stage$", "^T$"))
    if (!is.na(patient_col) && !is.na(stage_col)) {
      patient <- sub("^[TN]", "", as.character(meta[[patient_col]]))
      stage_df <- data.frame(
        patient = patient,
        T_stage_clean = clean_t_stage(meta[[stage_col]]),
        stringsAsFactors = FALSE
      )
    }
  }

  if (nrow(stage_df) == 0) {
    warning("No T-stage mapping found; T4 vs T2/T3 analysis will be skipped.")
    return(stage_df)
  }

  stage_df <- stage_df[!is.na(stage_df$patient) & !is.na(stage_df$T_stage_clean), ]
  stage_df[!duplicated(stage_df$patient), ]
}

annotate_results <- function(res, annot) {
  out <- as.data.frame(res)
  out$gene_id <- rownames(out)
  out$gene_id_clean <- clean_gene_id(out$gene_id)
  out <- merge(out, annot, by = "gene_id_clean", all.x = TRUE, sort = FALSE)
  front <- intersect(c("gene_id", "gene_id_clean", "symbol", "description", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"), names(out))
  out[, c(front, setdiff(names(out), front)), drop = FALSE]
}

load_annotation <- function() {
  if (!file.exists(annot_path)) {
    warning("Annotation file not found; output will contain gene IDs only.")
    return(data.frame(gene_id_clean = character(), symbol = character(), description = character()))
  }

  a <- read_table(annot_path)
  gene_col <- find_col(names(a), c("^GeneID$", "^gene_id$", "geneid", "ensembl", "^ID$"))
  symbol_col <- find_col(names(a), c("^Symbol$", "^gene_symbol$", "symbol", "^Name$"))
  desc_col <- find_col(names(a), c("^Description$", "description", "GeneType", "gene_name"))
  if (is.na(gene_col)) gene_col <- names(a)[1]
  if (is.na(symbol_col)) symbol_col <- gene_col

  out <- data.frame(
    gene_id_clean = clean_gene_id(a[[gene_col]]),
    symbol = as.character(a[[symbol_col]]),
    description = if (!is.na(desc_col)) as.character(a[[desc_col]]) else NA_character_,
    stringsAsFactors = FALSE
  )
  out <- out[!duplicated(out$gene_id_clean), ]
  out
}

counts_df <- read_table(raw_counts_path)
annot <- load_annotation()

gene_col <- names(counts_df)[1]
gene_ids <- as.character(counts_df[[gene_col]])
count_cols <- setdiff(names(counts_df), gene_col)
sample_map <- build_sample_map(count_cols)

counts <- as.matrix(counts_df[, sample_map$count_col, drop = FALSE])
mode(counts) <- "numeric"
counts[is.na(counts)] <- 0
counts <- round(counts)
storage.mode(counts) <- "integer"
rownames(counts) <- clean_gene_id(gene_ids)
colnames(counts) <- sample_map$sample

sample_table <- sample_map
sample_table$count_col <- NULL
sample_table$gsm <- NULL
sample_table <- sample_table[match(colnames(counts), sample_table$sample), ]
sample_table$condition <- factor(sample_table$condition, levels = c("Normal", "Tumor"))

paired_patients <- Reduce(intersect, list(
  sample_table$patient[sample_table$condition == "Tumor"],
  sample_table$patient[sample_table$condition == "Normal"]
))
sample_table <- sample_table[sample_table$patient %in% paired_patients, ]
sample_table <- sample_table[order(sample_table$patient, sample_table$condition), ]
counts <- counts[, sample_table$sample, drop = FALSE]

keep <- rowSums(counts >= min_count) >= min_samples
counts_filt <- counts[keep, , drop = FALSE]

message("Raw genes: ", nrow(counts))
message("Genes after filter: ", nrow(counts_filt), " (count >= ", min_count, " in >= ", min_samples, " samples)")
message("Paired patients used: ", length(unique(sample_table$patient)))
message("Samples used: ", ncol(counts_filt), " (", sum(sample_table$condition == "Tumor"), " tumor, ", sum(sample_table$condition == "Normal"), " normal)")

write_tsv(sample_table, file.path(out_dir, "GSE156451_NCBI_GRCh38_sample_table_used.tsv"))

dds <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData = sample_table,
  design = ~ patient + condition
)
dds <- DESeq(dds)
res_tn <- results(dds, contrast = c("condition", "Tumor", "Normal"), alpha = 0.05)
res_tn_annot <- annotate_results(res_tn, annot)
res_tn_annot <- res_tn_annot[order(res_tn_annot$padj, res_tn_annot$pvalue), ]
write_tsv(res_tn_annot, file.path(out_dir, "GSE156451_NCBI_GRCh38_DESeq2_paired_tumor_vs_normal.tsv"))

stage_df <- load_stage_table()
if (nrow(stage_df) > 0) {
  sample_table_stage <- merge(sample_table, stage_df, by = "patient", all.x = TRUE)
  sample_table_stage$T_group <- ifelse(sample_table_stage$T_stage_clean == "T4", "T4",
    ifelse(sample_table_stage$T_stage_clean %in% c("T2", "T3"), "T2_T3", NA_character_)
  )
  sample_table_stage$T_group <- factor(sample_table_stage$T_group, levels = c("T2_T3", "T4"))
  tumor_stage <- sample_table_stage[sample_table_stage$condition == "Tumor" & !is.na(sample_table_stage$T_group), ]
  tumor_stage <- tumor_stage[order(tumor_stage$sample), ]

  if (nrow(tumor_stage) > 0 && length(unique(tumor_stage$T_group)) == 2) {
    t4_counts <- counts_filt[, tumor_stage$sample, drop = FALSE]
    dds_t4 <- DESeqDataSetFromMatrix(
      countData = t4_counts,
      colData = tumor_stage,
      design = ~ T_group
    )
    dds_t4 <- DESeq(dds_t4)
    res_t4 <- results(dds_t4, contrast = c("T_group", "T4", "T2_T3"), alpha = 0.05)
    res_t4_annot <- annotate_results(res_t4, annot)
    res_t4_annot <- res_t4_annot[order(res_t4_annot$padj, res_t4_annot$pvalue), ]
    write_tsv(res_t4_annot, file.path(out_dir, "GSE156451_NCBI_GRCh38_DESeq2_tumor_T4_vs_T2T3.tsv"))
  } else {
    warning("Skipping T4 vs T2/T3: could not identify both groups among tumor RNA samples.")
  }
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Wrote outputs to: ", out_dir)
