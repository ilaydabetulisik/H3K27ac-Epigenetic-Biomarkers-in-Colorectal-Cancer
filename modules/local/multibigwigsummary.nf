process MULTIBIGWIGSUMMARY {
  tag "${mark}"
  publishDir { "${params.outdir}/pca/${mark}" }, mode: 'copy'

  input:
    tuple val(mark), path(consensus_bed), path(bw_list)

  output:
    tuple val(mark), path("${mark}.multiBigwigSummary.tsv"), path("${mark}.multiBigwigSummary.npz"), emit: matrix

  script:
  def files = (bw_list instanceof List ? bw_list : [bw_list]).join(' ')
  """
  multiBigwigSummary BED-file \\
    --BED ${consensus_bed} \\
    --bwfiles ${files} \\
    --outRawCounts ${mark}.multiBigwigSummary.tsv \\
    --outFileName ${mark}.multiBigwigSummary.npz \\
    --numberOfProcessors ${task.cpus}
  """
}
