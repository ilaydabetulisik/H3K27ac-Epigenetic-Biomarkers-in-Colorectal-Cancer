process BLACKLIST_FILTER {
  tag "${meta.sample_id}"
  publishDir "${params.outdir}/alignment/blacklist_filtered", mode: 'copy'

  input:
    tuple val(meta), path(bam), path(blacklist)

  output:
    tuple val(meta), path("${meta.sample_id}.blacklist_filtered.bam"), emit: bam
    tuple val(meta), path("${meta.sample_id}.blacklist_filter.summary.txt"), emit: summary

  script:
  """
  bedtools intersect -v -abam ${bam} -b ${blacklist} > ${meta.sample_id}.blacklist_filtered.bam
  echo "${meta.sample_id}" > ${meta.sample_id}.blacklist_filter.summary.txt
  """
}
