process BAMCOVERAGE {
  tag "${meta.sample_id}"
  publishDir { "${params.outdir}/bigwig/${meta.mark}" }, mode: 'copy'
  container 'quay.io/biocontainers/deeptools:3.5.6--pyhdfd78af_0'

  input:
    tuple val(meta), path(bam), path(bai)

  output:
    tuple val(meta), path("${meta.sample_id}.${params.bw_normalize}.bw"), emit: bw

  script:
  def rpgc_extra = params.bw_normalize == 'RPGC' ? "--effectiveGenomeSize ${params.effective_genome_size}" : ""

  def extend_extra = params.bw_extend_reads ?
    "--extendReads${params.bw_extend_length ? " ${params.bw_extend_length}" : ""}" : ""

  """
  set -euo pipefail

  bamCoverage \\
    -b ${bam} \\
    -o ${meta.sample_id}.${params.bw_normalize}.bw \\
    --normalizeUsing ${params.bw_normalize} \\
    --binSize ${params.bw_bin_size} \\
    ${extend_extra} \\
    ${rpgc_extra} \\
    -p ${task.cpus}
  """
}
