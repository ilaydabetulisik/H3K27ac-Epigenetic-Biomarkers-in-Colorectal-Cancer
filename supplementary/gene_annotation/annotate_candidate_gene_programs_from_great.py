#!/usr/bin/env python3
"""
Annotate candidate genes with CRC-relevant biological programs from GREAT output.

Input is a GREAT TSV, preferably GO Biological Process, with columns like:
Ontology, Desc, HyperFdrQ, FgGeneNames.

The script maps GREAT term descriptions to broad programs by keyword and records
which terms support each candidate gene. It also adds a small gene-symbol prior
for transcription-factor/regulatory candidates, because TF identity is not always
captured by GO Biological Process enrichment.
"""

from __future__ import annotations

import argparse
import os
import math
import re
from collections import defaultdict
from pathlib import Path


PROGRAM_RULES = {
    "WNT/stemness": [
        r"\bwnt\b", r"beta-catenin", r"stem cell", r"stemness",
        r"intestinal stem", r"crypt",
    ],
    "Epithelial morphogenesis": [
        r"epithelial", r"epithelium", r"morphogenesis", r"tube morphogenesis",
        r"differentiation", r"cell fate",
    ],
    "Proliferation/growth": [
        r"proliferation", r"cell cycle", r"growth factor", r"egfr",
        r"mapk", r"erk", r"mitogenic",
    ],
    "Migration/invasion": [
        r"migration", r"motility", r"locomotion", r"invasion", r"emt",
        r"epithelial to mesenchymal", r"extracellular matrix", r"basement membrane",
    ],
    "Angiogenesis/stress": [
        r"angiogenesis", r"vasculature", r"blood vessel", r"hypoxia",
        r"response to oxygen", r"stress",
    ],
    "Inflammation/immune": [
        r"inflammatory", r"cytokine", r"leukocyte", r"immune",
        r"nf-kappa", r"interleukin",
    ],
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--great-tsv", required=True, help="GREAT enrichment TSV.")
    p.add_argument(
        "--candidates",
        default=None,
        help="Comma-separated candidate gene symbols.",
    )
    p.add_argument("--out-prefix", required=True, help="Output prefix.")
    p.add_argument(
        "--fdr-cutoff",
        type=float,
        default=0.05,
        help="Only use GREAT terms with HyperFdrQ <= cutoff when available.",
    )
    return p.parse_args()


def split_genes(s: str) -> set[str]:
    if not s:
        return set()
    return {g.strip() for g in re.split(r"[,;/|]\s*", s) if g.strip()}


def clean_float(x: str) -> float:
    try:
        return float(x)
    except Exception:
        return float("nan")


def term_programs(desc: str) -> list[str]:
    d = desc.lower()
    hits = []
    for program, patterns in PROGRAM_RULES.items():
        if any(re.search(pat, d) for pat in patterns):
            hits.append(program)
    return hits


def read_great(path: Path) -> list[dict[str, str]]:
    rows = []
    header = None
    with path.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                if line.startswith("# Ontology\t"):
                    header = line[2:].split("\t")
                continue
            if header is None:
                header = line.split("\t")
                continue
            parts = line.split("\t")
            if len(parts) < len(header):
                parts += [""] * (len(header) - len(parts))
            rows.append(dict(zip(header, parts)))
    return rows


def main() -> None:
    args = parse_args()
    inputs = Path(os.environ["CRC_INPUTS"])
    tf_prior = set((inputs / "tf_prior.txt").read_text().split())
    if args.candidates is None:
        args.candidates = ",".join((inputs / "default_candidates.txt").read_text().split())
    candidates = [g.strip() for g in args.candidates.split(",") if g.strip()]
    candidate_set = set(candidates)

    rows = read_great(Path(args.great_tsv))
    evidence = defaultdict(lambda: defaultdict(list))

    for row in rows:
        ontology = row.get("Ontology", "")
        if ontology and "biological process" not in ontology.lower() and ontology.lower() != "go biological process":
            continue

        desc = row.get("Desc", "")
        fdr = clean_float(row.get("HyperFdrQ", "nan"))
        if math.isfinite(fdr) and fdr > args.fdr_cutoff:
            continue

        programs = term_programs(desc)
        if not programs:
            continue

        genes = split_genes(row.get("FgGeneNames", ""))
        genes &= candidate_set
        if not genes:
            continue

        score = -math.log10(max(fdr, 1e-300)) if math.isfinite(fdr) else float("nan")
        for gene in genes:
            for program in programs:
                evidence[gene][program].append((desc, fdr, score))

    for gene in candidates:
        if gene in tf_prior:
            evidence[gene]["TF/regulatory"].append(("Gene symbol is a transcription-factor/regulatory candidate", float("nan"), float("nan")))

    detail_path = Path(args.out_prefix + ".program_detail.tsv")
    matrix_path = Path(args.out_prefix + ".program_matrix.tsv")

    programs = list(PROGRAM_RULES) + ["TF/regulatory"]

    with detail_path.open("w") as out:
        out.write("gene\tprogram\tn_terms\tbest_fdr\tbest_minus_log10_fdr\texample_terms\n")
        for gene in candidates:
            for program in programs:
                vals = evidence[gene].get(program, [])
                if not vals:
                    continue
                finite = [v for v in vals if math.isfinite(v[1])]
                best_fdr = min((v[1] for v in finite), default=float("nan"))
                best_score = max((v[2] for v in finite), default=float("nan"))
                terms = []
                seen = set()
                for desc, _fdr, _score in vals:
                    if desc not in seen:
                        seen.add(desc)
                        terms.append(desc)
                out.write(
                    f"{gene}\t{program}\t{len(vals)}\t"
                    f"{best_fdr if math.isfinite(best_fdr) else 'NA'}\t"
                    f"{best_score if math.isfinite(best_score) else 'NA'}\t"
                    f"{' | '.join(terms[:5])}\n"
                )

    with matrix_path.open("w") as out:
        out.write("gene\t" + "\t".join(programs) + "\tprimary_program\n")
        for gene in candidates:
            values = []
            best_program = ""
            best_score = -1.0
            for program in programs:
                vals = evidence[gene].get(program, [])
                values.append("1" if vals else "0")
                finite_scores = [v[2] for v in vals if math.isfinite(v[2])]
                score = max(finite_scores, default=0.0)
                if score > best_score:
                    best_score = score
                    best_program = program
            if best_program == "" and gene in tf_prior:
                best_program = "TF/regulatory"
            out.write(f"{gene}\t" + "\t".join(values) + f"\t{best_program}\n")

    print(f"Wrote: {detail_path}")
    print(f"Wrote: {matrix_path}")


if __name__ == "__main__":
    main()
