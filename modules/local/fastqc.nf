process FASTQC {
  tag "${meta.sample_id}_${meta.qc_stage ?: 'fastqc'}"
  publishDir "${params.outdir}/qc/fastqc", mode: 'copy'

  input:
    tuple val(meta), path(reads)

  output:
    tuple val(meta), path("*_fastqc.zip"), emit: zip
    tuple val(meta), path("*_fastqc.html"), emit: html

  script:
  def read_files = (reads instanceof List) ? reads.join(' ') : reads
  """
  fastqc ${read_files}
  """
}
