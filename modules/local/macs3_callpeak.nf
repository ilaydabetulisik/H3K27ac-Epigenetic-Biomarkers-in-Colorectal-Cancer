process MACS3_CALLPEAK {
  tag "${meta.sample_id}"
  publishDir { "${params.outdir}/peaks/${meta.mark}" }, mode: 'copy'
  container 'quay.io/biocontainers/macs3:3.0.3--py39h0699b22_0'

  input:
    tuple val(meta), path(chip_bam), path(input_bam)

  output:
    tuple val(meta), path("${meta.sample_id}.peaks.bed"), emit: peaks

  script:
  def genome_size = params.macs_genome_size ?: params.effective_genome_size ?: 'hs'
  def macs_format = params.macs_format ?: 'BAMPE'

  """
  set -euo pipefail

  macs3 callpeak \\
    -t ${chip_bam} \\
    -c ${input_bam} \\
    -f ${macs_format} \\
    -g ${genome_size} \\
    -n ${meta.sample_id} \\
    --outdir . \\
    -p ${params.macs_pvalue}

  peak_src="${meta.sample_id}_peaks.narrowPeak"

  test -s "\${peak_src}"

  cp "\${peak_src}" "${meta.sample_id}.peaks.bed"
  """
}
