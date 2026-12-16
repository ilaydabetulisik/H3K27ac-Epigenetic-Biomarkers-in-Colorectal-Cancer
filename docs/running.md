# Running the analyses

## Environment

The scripts are designed around a Linux/HPC environment. Configure Nextflow and Java, Apptainer, and the tools or R libraries needed by the selected analysis. The submission files use SLURM.

Personal workstation and cluster paths are represented by placeholders:

| Placeholder | Set to |
| --- | --- |
| `/path/to/project` | Project data/analysis directory |
| `/path/to/reference_project` | Directory containing reference genome and annotation files |
| `/path/to/cluster_home` | Cluster home containing containers, software, or R libraries |
| `YOUR_PARTITION`, `YOUR_ACCOUNT` | SLURM partition and account |

Many downstream scripts expose `BASE`, `OUT_DIR`, `SIF`, or related environment variables. Scripts with a fixed path near the top require that setting to be edited. Container bind paths and SLURM log paths should point to the same installation.

## ChIP-seq sample sheet

Create the local `assets/` directory and save a CSV with this header.

```text
sample_id,patient_id,sample_type,mark,condition,replicate,batch,control_id,fastq_1,fastq_2
```

| Field | Meaning |
| --- | --- |
| `sample_id` | Library identifier used in output filenames |
| `patient_id` | Donor/pair identifier |
| `sample_type` | `chip` or `input` |
| `mark` | Histone mark, for example `H3K27AC` or `H3K4ME3` |
| `condition` | Biological condition; primary comparisons use `TUMOR` and `NORMAL` |
| `replicate` | Replicate identifier |
| `batch` | Batch metadata |
| `control_id` | Matching input-control sample ID for a ChIP sample |
| `fastq_1`, `fastq_2` | FASTQ paths; single-end inputs leave `fastq_2` empty |

The example sheet shows one donor pair per mark. Supply biological replicates for differential testing. Downstream primary-cohort scripts commonly use `N<donor>_<mark>` and `T<donor>_<mark>` identifiers; preserve the naming expected by the script you are using.

## Parameter sets

| File | Role |
| --- | --- |
| `params.balanced.yaml` | Primary paired ChIP-seq analysis settings |
| `params.gse166254_classifier_bigwig.yaml` | External single-end reads to CPM tracks; stops at `bamcoverage` |
| `params.gse166254_peaks.yaml` | External H3K27ac peaks with matched input controls (MACS3, p < 1e-10) |

Run the two GSE166254 parameter files separately with the external sample sheet. Use an output directory separate from the primary cohort. The peak run stops at `macs3`. The track run stops at `bamcoverage`.

Set cohort-specific read layout, sample/control relationships, reference locations, and output paths in the selected parameter file. The workflow's peak-calling module uses narrow peaks.

## Cluster submission

Set the partition in `run_nextflow.sbatch` and configure the cluster paths and SLURM profile. The launcher uses the step in the parameter file by default (`all` for the primary cohort).

```bash
sbatch --export=ALL,BASE=/path/to/project,WORKFLOW_DIR="$PWD",PARAMS_FILE=params.local.yaml,SAMPLESHEET="$PWD/assets/samplesheet.csv" run_nextflow.sbatch
```

For consensus alone, set `peaks_dir` in the local YAML and add `,STEP=consensus_from_macs3` to the export list. The primary settings use a 10% fallback, overridden by 15% for H3K27ac and 20% for H3K4me3. Within each condition, support is rounded up with a minimum of three libraries, capped at the number available.

## Intermediate-file entry points

| `--step` | Existing inputs |
| --- | --- |
| `bam_qc_from_bam` | Sorted BAMs and indexes under `outdir/alignment/bam_files` |
| `bigwig_from_filtered_bam` | Filtered BAMs and indexes under `outdir/alignment/filtered` |
| `macs3_from_filtered_bam` | Filtered ChIP and input BAMs |
| `consensus_from_macs3` | Peak BED files under `peaks_dir/MARK` |
| `diffbind_from_existing` | BAMs, peak BEDs, and mark-level consensus BEDs |

The primary workflow reads existing peaks from `outdir/peaks` and consensus BEDs from `outdir/consensus`. Override `peaks_dir` or `consensus_dir` to use another run. `-resume` uses Nextflow's work/cache state; these entry points consume existing published files.

## Main output directories

| Directory | Contents |
| --- | --- |
| `qc/` | Read QC, MultiQC, and enabled additional QC |
| `alignment/` | BAM processing outputs and metrics |
| `peaks/` | Peak files by histone mark |
| `bigwig/` | Normalized signal tracks |
| `consensus/` | Condition-level and mark-level regions |
| `pca/` | multiBigwigSummary matrices |
| `limma/` | Differential signal tables and the normalized region-by-sample matrix |
| `diffbind/` | Differential binding tables and binding matrix |
| `pipeline_info/` | Nextflow run reports |

FRiP uses both BEDTools and samtools in the same task environment. For example, set `frip_container: file:///path/to/bedtools-samtools.sif` in your local YAML. Reference index directories, input data, and the repository must be accessible inside the configured containers.
