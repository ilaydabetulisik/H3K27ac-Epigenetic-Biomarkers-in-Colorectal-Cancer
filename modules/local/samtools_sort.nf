process SAMTOOLS_SORT {
  tag "${meta.sample_id}"
  publishDir "${params.outdir}/alignment/bam_files", mode: 'copy'

  input:
    tuple val(meta), path(sam)

  output:
    tuple val(meta), path("${meta.sample_id}.sorted.bam"), path("${meta.sample_id}.sorted.bam.bai"), emit: bam
    tuple val(meta), path("${meta.sample_id}.sorted.flagstat.txt"), emit: flagstat

  script:
  """
  mkdir -p ${meta.sample_id}.samtools_tmp

  samtools sort \\
    -@ ${task.cpus} \\
    -T ${meta.sample_id}.samtools_tmp/${meta.sample_id} \\
    -o ${meta.sample_id}.sorted.bam \\
    ${sam}

  samtools index -@ ${task.cpus} ${meta.sample_id}.sorted.bam
  samtools flagstat -@ ${task.cpus} ${meta.sample_id}.sorted.bam > ${meta.sample_id}.sorted.flagstat.txt
  """
}
