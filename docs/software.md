# Software

## Core workflow

Nextflow DSL2 coordinates FastQC, fastp, Bowtie2, samtools, BEDTools, MACS3, deepTools, MultiQC, limma, and DiffBind/DESeq2. The cluster launcher references Nextflow 25.04.x.

`nextflow.config` selects local Apptainer images through `singularity_cache_dir`:

| Configured image filename |
| --- |
| `bedtools_2.31.1--hf5e1c6e_2.sif` |
| `bioconductor-diffbind_3.16.0--r44h77050f0_1.sif` |
| `bioconductor-limma_3.66.0--r45h01b2380_0.sif` |
| `bowtie2_2.5.4--he96a11b_7.sif` |
| `deeptools_3.5.6--pyhdfd78af_0.sif` |
| `fastp_1.1.0--heea3180_0.sif` |
| `fastqc_0.12.1--hdfd78af_0.sif` |
| `macs3_3.0.3--py39h0699b22_0.sif` |
| `multiqc_1.33--pyhdfd78af_0.sif` |
| `samtools_1.23--h96c455f_0.sif` |

## Downstream analyses

The R scripts use packages including limma, DiffBind, DESeq2, glmnet, ChIPseeker, GenomicFeatures, GenomicRanges, rtracklayer and AnnotationDbi. Selected scripts also use human annotation packages.

Python tools include pandas for metadata preparation. Spreadsheet inputs require the appropriate Excel reader, such as openpyxl.

The package imports and container settings in each script specify the environment for that step.

## Method documentation

- [Nextflow](https://www.nextflow.io/docs/latest/)
- [Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)
- [samtools](https://www.htslib.org/doc/samtools.html)
- [BEDTools](https://bedtools.readthedocs.io/)
- [MACS3](https://macs3-project.github.io/MACS/)
- [deepTools](https://deeptools.readthedocs.io/)
- [DiffBind](https://bioconductor.org/packages/DiffBind/)
- [DESeq2](https://bioconductor.org/packages/DESeq2/)
- [limma](https://bioconductor.org/packages/limma/)
