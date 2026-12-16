# Identification and External Validation of H3K27ac-Based Epigenetic Biomarker Candidates in Colorectal Cancer

**Master’s thesis · [Ilayda Betul Isik](https://github.com/ilaydabetulisik)**

I studied how H3K27ac and H3K4me3 signals differ between colorectal tumors and matched normal tissue. I used two measurements to examine these differences across consensus regions. DiffBind and DESeq2 model read counts, while limma compares log-transformed, quantile-normalized BigWig signal.

The [Nextflow workflow](main.nf) takes ChIP-seq reads and matched input controls through differential analysis. In [separate analyses](supplementary/README.md), I examined clinical associations, compared candidate regions with an external ChIP-seq cohort and checked candidate gene expression using the published gene count matrix from [GSE156451](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156451).

## Nextflow workflow

```mermaid
flowchart TD
    A[ChIP-seq reads and matched input controls] --> B[Read QC and alignment]
    B --> C[BAM processing and filtering]
    C --> D[MACS3 peak calling]
    C --> E[CPM BigWig tracks]
    D --> F[Consensus regions]
    F --> G[DiffBind / DESeq2]
    C --> G
    F --> H[Signal matrices and limma]
    E --> H
```

## Repository guide

| Location | Contents |
| --- | --- |
| [`main.nf`](main.nf), [`modules/local/`](modules/local/) | Nextflow workflow and analysis processes |
| [`bin/`](bin/) | Core limma and DiffBind R scripts |
| [`nextflow.config`](nextflow.config), [`conf/`](conf/) | Process resources, container paths, and SLURM configuration |
| `params.*.yaml` | Primary and external-cohort parameter sets |
| [`supplementary/`](supplementary/README.md) | Clinical models, external comparisons, annotation and expression support |

The [running guide](docs/running.md) covers sample pairing, parameter files and restarting from existing outputs.

## Running the ChIP-seq workflow

The workflow uses Nextflow DSL2, hg38 reference files, and Apptainer containers. The optional [SLURM launcher](run_nextflow.sbatch) submits the workflow to a cluster. Software and configured image names are listed in [software](docs/software.md).

1. Create a local `assets/samplesheet.csv` using the [sample sheet columns](docs/running.md#chip-seq-sample-sheet).
2. Copy `params.balanced.yaml` to `params.local.yaml`; set the reference, container, sample-sheet, and output paths.
3. Set the partition and account in `conf/slurm.config` for your cluster.
4. For FRiP, set `frip_container` in your local YAML to a SIF image with both BEDTools and samtools. Set `run_frip: false` to skip that optional QC metric.

```bash
nextflow run main.nf \
  -profile slurm \
  -params-file params.local.yaml \
  --samplesheet assets/samplesheet.csv \
  --outdir /path/to/results \
  -resume
```

The `/path/to/...`, `YOUR_ACCOUNT`, and `YOUR_PARTITION` values are installation-specific placeholders. Set these before using the submission scripts. Downstream analyses have their own input tables and entry points, documented in the supplementary guide.

## Data and parameters

The code includes preparation and analysis scripts for the primary CRC project, the GSE166254 external ChIP-seq cohort, and GSE156451 RNA-seq support. Reference genomes, sequencing files, clinical metadata tables, container images, and generated results are supplied separately.

The primary ChIP-seq settings include MAPQ filtering at 30, MACS3 narrow-peak calling with matched input controls, CPM signal tracks at 10 bp resolution, and consensus support of 15% for H3K27ac and 20% for H3K4me3 within each condition. Parameter files retain the settings for their respective analysis branches.
