process BOWTIE2_ALIGN {
  tag "${meta.sample_id}"
  publishDir "${params.outdir}/alignment/sam", mode: 'copy'

  input:
    tuple val(meta), path(reads)

  output:
    tuple val(meta), path("${meta.sample_id}.aligned.sam"), emit: sam
    tuple val(meta), path("${meta.sample_id}.bowtie2.log"), emit: log

  script:
  def r = reads instanceof List ? reads : [reads]
  def paired = r.size() > 1
  def opts = params.bowtie2_extra_opts ?: ''
  """
  bowtie2 ${params.bowtie2_preset ?: '--very-sensitive'} ${opts} -x ${params.bowtie2_index} \\
    ${paired ? "-1 ${r[0]} -2 ${r[1]}" : "-U ${r[0]}"} \\
    -p ${task.cpus} \\
    -S ${meta.sample_id}.aligned.sam \\
    2> ${meta.sample_id}.bowtie2.log
  """
}
