process MARK_DUPLICATES {
  tag "${meta.sample_id}"
  publishDir "${params.outdir}/alignment/markduplicates", mode: 'copy'

  input:
    tuple val(meta), path(bam)

  output:
    tuple val(meta), path("${meta.sample_id}.markdup.bam"), path("${meta.sample_id}.markdup.bam.bai"), emit: bam
    tuple val(meta), path("${meta.sample_id}.markdup.metrics.txt"), emit: metrics

  script:
  """
  samtools markdup -@ ${task.cpus} -s ${bam} ${meta.sample_id}.markdup.bam 2> ${meta.sample_id}.markdup.metrics.txt
  samtools index -@ ${task.cpus} ${meta.sample_id}.markdup.bam
  """
}
