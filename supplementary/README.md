# Supplementary analyses

I used these analyses to follow up on the regions identified by the [ChIP-seq workflow](../README.md). They run independently of Nextflow. Choose the folder that matches your question.

| Folder | Question |
| --- | --- |
| [Clinical analysis](clinical_analysis/) | Which H3K27ac changes are greater in T4 than in T2/T3? |
| [External validation](external_validation/) | How do the selected regions and classifier perform in GSE166254? |
| [Gene annotation](gene_annotation/) | Which genes and biological programs are linked to the regions? |
| [Expression support](expression_support/) | How do candidate genes differ in expression between paired samples in GSE156451? |

## Inputs and analysis order

Set `BASE` to your analysis directory and `CRC_INPUTS` to a separate directory containing your study inputs. Set `CLINICAL_WORKBOOK` to the clinical workbook path. Supply the clinical workbook, reference annotations and external data separately. Run R scripts with `Rscript`, Python scripts with `python3` and shell scripts with `bash`.

- **Clinical stage.** Prepare the clinical metadata and compare paired H3K27ac changes (tumor minus normal) between T4 and T2/T3 with [limma](clinical_analysis/run_clinical_limma_models.R). The [annotation script](clinical_analysis/summarize_h3k27ac_clinical_up_candidates.R) uses regions with higher signal changes in T4 (FDR ≤ 0.05 and logFC ≥ 0.25) for gene prioritization. For the [candidate analysis](clinical_analysis/run_clinical_limma_candidate_universe.R), set `CLINICAL_UNIVERSE_MODE` to `LIMMA_UP` or `DIFFBIND_UP` to select the corresponding annotated tumor-gain regions.
- **External cohort.** Prepare the external sample sheet from the SRA run table, GSM labels and local FASTQs, then generate BigWig tracks with the [signal settings](../params.gse166254_classifier_bigwig.yaml). For peak-level comparisons, call peaks separately with the [MACS3 settings](../params.gse166254_peaks.yaml). Configure the partition, logs, paths and containers in the [matrix job](external_validation/run_h3k27ac_external_multibigwigsummary.sbatch) and submit it from the repository root. It prepares the feature sets and runs deepTools on the tracks. The [elastic net script](external_validation/train_primary_predict_gse166254_external_classifier.R) trains on the primary cohort using limma and DiffBind regions separately and predicts on GSE166254. For paired limma, run the classifier with `EXTERNAL_SIGNAL_TRANSFORM=primary_reference_qn` to generate the expected quantile-normalized matrix. Then run [paired limma](external_validation/run_h3k27ac_external_paired_limma_on_qn_matrix.R).
- **Annotation.** Supply the GENCODE v47 GTF for region annotation and GREAT exports for functional enrichment.
- **RNA-seq.** Start with the published GSE156451 gene count matrix, matching gene annotation and sample identities. Run [DESeq2](expression_support/run_gse156451_ncbi_counts_deseq2.R) before [candidate prioritization](expression_support/make_chipseq_rnaseq_candidate_prioritization.py). The stage comparison requires T-stage metadata.

## Study inputs

Keep these files outside the repository. Use one identifier per line for text lists.

- Clinical metadata uses `excluded_donors.txt` (integer IDs). The exclusion list flags records in the metadata. Clinical annotation uses `clinical_genes.txt`.
- The GENCODE script accepts an optional `t4_regions.bed`. Provide differential BEDs under `$BASE/results/annotation/input_beds` (limma) and `input_beds_diffbind` (DiffBind). The candidate analysis and expression scripts read the GENCODE output under `$BASE/results/annotation_gencode_v47`.
- GREAT annotation uses `default_candidates.txt` (or `--candidates`) and `tf_prior.txt`. Gene prioritization reads `curated_programs.json` (a mapping of program names to gene lists) and `t4_loci_genes.json` (an array of gene symbols).
