process FILTER_BAM {
  tag "${meta.sample_id}"
  publishDir "${params.outdir}/alignment/filtered", mode: 'copy'

  input:
    tuple val(meta), path(bam)

  output:
    tuple val(meta), path("${meta.sample_id}.filtered.bam"), path("${meta.sample_id}.filtered.bam.bai"), emit: bam
    tuple val(meta), path("${meta.sample_id}.filtered.flagstat.txt"), emit: flagstat

  script:
  """
  samtools view -@ ${task.cpus} -b -q ${params.mapq} -F ${params.remove_flags} ${bam} > ${meta.sample_id}.filtered.bam
  samtools index -@ ${task.cpus} ${meta.sample_id}.filtered.bam
  samtools flagstat -@ ${task.cpus} ${meta.sample_id}.filtered.bam > ${meta.sample_id}.filtered.flagstat.txt
  """
}
