process TRIM_FASTP {
  tag "${meta.sample_id}"
  publishDir "${params.outdir}/trim", mode: 'copy'

  input:
    tuple val(meta), path(reads)

  output:
    tuple val(meta), path("${meta.sample_id}.trimmed_*.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.sample_id}.fastp.json"), emit: json
    tuple val(meta), path("${meta.sample_id}.fastp.html"), emit: html

  script:
  def r = reads instanceof List ? reads : [reads]
  def paired = r.size() > 1
  def cmd = paired
      ? "fastp -i ${r[0]} -I ${r[1]} -o ${meta.sample_id}.trimmed_1.fastq.gz -O ${meta.sample_id}.trimmed_2.fastq.gz"
      : "fastp -i ${r[0]} -o ${meta.sample_id}.trimmed_1.fastq.gz"
  """
  ${cmd} \\
    --length_required ${params.fastp_min_length} \\
    --thread ${task.cpus} \\
    --json ${meta.sample_id}.fastp.json \\
    --html ${meta.sample_id}.fastp.html
  """
}
