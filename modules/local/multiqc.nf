process MULTIQC {
  publishDir "${params.outdir}/qc/multiqc", mode: 'copy'

  input:
    path(qc_files)

  output:
    path "multiqc_report.html", emit: html

  script:
  """
  multiqc . -o .
  """
}
