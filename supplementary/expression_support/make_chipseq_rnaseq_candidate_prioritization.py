#!/usr/bin/env python3
"""
Build a ChIP-seq-first candidate prioritization table with RNA-seq support.

The candidate universe is intentionally seeded from ChIP-seq outputs
(H3K27ac GREAT/ChIPseeker/clinical hits), then RNA-seq DESeq2 results are
added as orthogonal expression support. H3K4me3 is treated as promoter support.
"""

from __future__ import annotations

import csv
import json
import glob
import math
import os
import re
from pathlib import Path


BASE = Path(os.environ["BASE"])
RNA_OUT = BASE / "rna-seq/results/GSE156451_NCBI_GRCh38_DESeq2"
OUT_DIR = Path(os.environ.get("OUT_DIR", RNA_OUT / "candidate_prioritization"))

PAIRED_RNA = RNA_OUT / "GSE156451_NCBI_GRCh38_DESeq2_paired_tumor_vs_normal.tsv"
T4_RNA = RNA_OUT / "GSE156451_NCBI_GRCh38_DESeq2_tumor_T4_vs_T2T3.tsv"

GREAT_H3K27AC_UP = BASE / "results/annotation/GREAT_K27ac_diffbind_up/Ensembl_genes_named_regions.clean.tsv"
CLINICAL_H3K27AC = BASE / "results/clinical_limma/H3K27AC/candidate_annotation/H3K27AC.clinical_UP_candidate_gene_hits.tsv"


CURATED_PROGRAMS = json.loads((Path(os.environ["CRC_INPUTS"]) / "curated_programs.json").read_text())

T4_LOCI_GENES = json.loads((Path(os.environ["CRC_INPUTS"]) / "t4_loci_genes.json").read_text())


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def as_float(value: object) -> float:
    try:
        if value in ("", None, "NA", "NaN", "nan"):
            return math.nan
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def clean_symbol(symbol: object) -> str:
    if symbol is None:
        return ""
    out = str(symbol).strip()
    if not out or out.upper() in {"NA", "NAN", "NONE"}:
        return ""
    return out.upper()


def first_existing_field(row: dict[str, str], names: list[str]) -> str:
    lower_map = {k.lower(): k for k in row}
    for name in names:
        key = lower_map.get(name.lower())
        if key is not None:
            return row.get(key, "")
    return ""


def split_gene_field(value: str) -> list[str]:
    genes = []
    for item in re.split(r"[;,/| ]+", value.strip()):
        gene = clean_symbol(item)
        if re.match(r"^[A-Z][A-Z0-9.-]{1,15}$", gene):
            genes.append(gene)
    return genes


def load_rna(path: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for row in read_tsv(path):
        symbol = clean_symbol(first_existing_field(row, ["symbol", "SYMBOL", "gene", "Gene"]))
        if symbol:
            out[symbol] = row
    return out


def find_chipseeker_files(mark: str, direction: str = "UP_in_TUMOR") -> list[Path]:
    pattern = str(BASE / "results/annotation_gencode_v47/**/*.GENCODEv47.ChIPseeker_annotation.tsv")
    files = []
    for path in glob.glob(pattern, recursive=True):
        name = os.path.basename(path)
        if mark in name and direction in name:
            files.append(Path(path))
    return sorted(files)


def collect_chipseeker_support(mark: str) -> dict[str, dict[str, object]]:
    support: dict[str, dict[str, object]] = {}
    for path in find_chipseeker_files(mark):
        method = "DiffBind" if "DiffBind" in path.name else "limma" if "limma" in path.name else "unknown"
        for row in read_tsv(path):
            gene = clean_symbol(first_existing_field(row, ["SYMBOL", "gene_name", "symbol", "gene", "Gene"]))
            if not gene:
                continue
            ann = first_existing_field(row, ["annotation", "Annotation"])
            entry = support.setdefault(
                gene,
                {
                    f"{mark}_up_peak_count": 0,
                    f"{mark}_up_promoter_count": 0,
                    f"{mark}_support_methods": set(),
                    f"{mark}_annotation_classes": set(),
                },
            )
            entry[f"{mark}_up_peak_count"] += 1
            if "promoter" in ann.lower():
                entry[f"{mark}_up_promoter_count"] += 1
            entry[f"{mark}_support_methods"].add(method)
            if ann:
                entry[f"{mark}_annotation_classes"].add(ann.split()[0].replace("(", ""))
    return support


def collect_great_genes(path: Path) -> set[str]:
    genes: set[str] = set()
    for row in read_tsv(path):
        value = first_existing_field(
            row,
            [
                "SYMBOL",
                "symbol",
                "gene",
                "Gene",
                "gene_name",
                "Gene Name",
                "Desc",
                "FgGeneNames",
                "name",
                "Name",
                "associated_gene",
            ],
        )
        genes.update(split_gene_field(value))
    return genes


def collect_clinical_genes(path: Path) -> set[str]:
    genes = set()
    for row in read_tsv(path):
        genes.add(clean_symbol(first_existing_field(row, ["gene", "SYMBOL", "symbol"])))
    return {g for g in genes if g}


def programs_for_gene(gene: str) -> list[str]:
    return [program for program, genes in CURATED_PROGRAMS.items() if gene in genes]


def fmt(value: float, digits: int = 4) -> str:
    if math.isnan(value):
        return "NA"
    return f"{value:.{digits}g}"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    rna_paired = load_rna(PAIRED_RNA)
    rna_t4 = load_rna(T4_RNA)
    h3k27ac = collect_chipseeker_support("H3K27AC")
    h3k4me3 = collect_chipseeker_support("H3K4ME3")
    great_genes = collect_great_genes(GREAT_H3K27AC_UP)
    clinical_genes = collect_clinical_genes(CLINICAL_H3K27AC)

    curated_seed = set(T4_LOCI_GENES)
    for genes in CURATED_PROGRAMS.values():
        curated_seed.update(genes)

    genes = set(curated_seed) | set(h3k27ac) | great_genes | clinical_genes

    rows: list[dict[str, object]] = []
    for gene in sorted(g for g in genes if g):
        paired = rna_paired.get(gene, {})
        t4 = rna_t4.get(gene, {})
        h27 = h3k27ac.get(gene, {})
        h4 = h3k4me3.get(gene, {})

        paired_lfc = as_float(first_existing_field(paired, ["log2FoldChange", "logFC"]))
        paired_padj = as_float(first_existing_field(paired, ["padj", "FDR", "adj.P.Val"]))
        t4_lfc = as_float(first_existing_field(t4, ["log2FoldChange", "logFC"]))
        t4_pvalue = as_float(first_existing_field(t4, ["pvalue", "P.Value"]))
        t4_padj = as_float(first_existing_field(t4, ["padj", "FDR", "adj.P.Val"]))

        h27_peak_count = int(h27.get("H3K27AC_up_peak_count", 0) or 0)
        h27_promoter_count = int(h27.get("H3K27AC_up_promoter_count", 0) or 0)
        h4_peak_count = int(h4.get("H3K4ME3_up_peak_count", 0) or 0)
        h4_promoter_count = int(h4.get("H3K4ME3_up_promoter_count", 0) or 0)

        rna_tumor_up_fdr05 = paired_lfc > 0 and paired_padj < 0.05
        rna_tumor_up_lfc1_fdr05 = paired_lfc >= 1 and paired_padj < 0.05
        rna_t4_nominal_up = t4_lfc > 0 and t4_pvalue < 0.05
        rna_t4_fdr_up = t4_lfc > 0 and t4_padj < 0.05

        score = 0
        if gene in great_genes or h27_peak_count > 0:
            score += 2
        if gene in clinical_genes:
            score += 1
        if h4_promoter_count > 0:
            score += 1
        if rna_tumor_up_lfc1_fdr05:
            score += 2
        elif rna_tumor_up_fdr05:
            score += 1
        if rna_t4_nominal_up:
            score += 1
        if programs_for_gene(gene):
            score += 1

        if (gene in great_genes or h27_peak_count > 0) and rna_tumor_up_fdr05 and (h4_promoter_count > 0 or rna_t4_nominal_up or gene in clinical_genes):
            tier = "Tier_1"
        elif (gene in great_genes or h27_peak_count > 0) and (rna_tumor_up_fdr05 or h4_promoter_count > 0):
            tier = "Tier_2"
        elif gene in curated_seed or gene in great_genes or h27_peak_count > 0:
            tier = "Tier_3"
        else:
            tier = "Unranked"

        rows.append(
            {
                "gene": gene,
                "priority_tier": tier,
                "priority_score": score,
                "programs": ";".join(programs_for_gene(gene)) or "NA",
                "in_curated_program_seed": int(gene in curated_seed),
                "in_H3K27ac_GREAT_DiffBind_UP": int(gene in great_genes),
                "in_H3K27ac_clinical_candidate_hits": int(gene in clinical_genes),
                "H3K27ac_UP_peak_count": h27_peak_count,
                "H3K27ac_UP_promoter_count": h27_promoter_count,
                "H3K27ac_support_methods": ";".join(sorted(h27.get("H3K27AC_support_methods", []))) or "NA",
                "H3K27ac_annotation_classes": ";".join(sorted(h27.get("H3K27AC_annotation_classes", []))) or "NA",
                "H3K4me3_UP_peak_count": h4_peak_count,
                "H3K4me3_UP_promoter_count": h4_promoter_count,
                "H3K4me3_promoter_support": int(h4_promoter_count > 0),
                "H3K4me3_support_methods": ";".join(sorted(h4.get("H3K4ME3_support_methods", []))) or "NA",
                "RNA_paired_tumor_vs_normal_log2FC": fmt(paired_lfc),
                "RNA_paired_tumor_vs_normal_padj": fmt(paired_padj),
                "RNA_tumor_up_FDR05": int(rna_tumor_up_fdr05),
                "RNA_tumor_up_log2FC1_FDR05": int(rna_tumor_up_lfc1_fdr05),
                "RNA_T4_vs_T2T3_log2FC": fmt(t4_lfc),
                "RNA_T4_vs_T2T3_pvalue": fmt(t4_pvalue),
                "RNA_T4_vs_T2T3_padj": fmt(t4_padj),
                "RNA_T4_nominal_up": int(rna_t4_nominal_up),
                "RNA_T4_FDR05_up": int(rna_t4_fdr_up),
            }
        )

    rows.sort(
        key=lambda r: (
            str(r["priority_tier"]),
            -int(r["priority_score"]),
            -as_float(r["RNA_paired_tumor_vs_normal_log2FC"]),
            str(r["gene"]),
        )
    )

    fields = [
        "gene",
        "priority_tier",
        "priority_score",
        "programs",
        "in_curated_program_seed",
        "in_H3K27ac_GREAT_DiffBind_UP",
        "in_H3K27ac_clinical_candidate_hits",
        "H3K27ac_UP_peak_count",
        "H3K27ac_UP_promoter_count",
        "H3K27ac_support_methods",
        "H3K27ac_annotation_classes",
        "H3K4me3_UP_peak_count",
        "H3K4me3_UP_promoter_count",
        "H3K4me3_promoter_support",
        "H3K4me3_support_methods",
        "RNA_paired_tumor_vs_normal_log2FC",
        "RNA_paired_tumor_vs_normal_padj",
        "RNA_tumor_up_FDR05",
        "RNA_tumor_up_log2FC1_FDR05",
        "RNA_T4_vs_T2T3_log2FC",
        "RNA_T4_vs_T2T3_pvalue",
        "RNA_T4_vs_T2T3_padj",
        "RNA_T4_nominal_up",
        "RNA_T4_FDR05_up",
    ]
    write_tsv(OUT_DIR / "chipseq_rnaseq_candidate_prioritization_all_chip_genes.tsv", rows, fields)


if __name__ == "__main__":
    main()
