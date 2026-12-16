process LIMMA_QUANTILE {
  tag "${mark}"
  publishDir { "${params.outdir}/limma/${mark}" }, mode: 'copy'

  input:
    tuple val(mark), path(matrix_tsv), val(samples)

  output:
    path "${mark}.log2QN_matrix.tsv", emit: signal
    path "${mark}.limma_QN_ALL.tsv", emit: all
    path "${mark}.limma_QN_FDR.tsv", emit: fdr
    path "${mark}.limma_QN_summary.txt", emit: summary

  script:
  def sample_lines = (samples ?: []).collect { s ->
    "${s.sample_id},${s.condition},${s.batch ?: 'batch1'},${s.patient_id ?: s.pair_id ?: s.sample_id}"
  }.join('\n')

  """
cat > samples.csv << 'CSV'
sample_id,condition,batch,patient_id
${sample_lines}
CSV

Rscript ${projectDir}/bin/run_limma_quantile.R \\
  --mark ${mark} \\
  --matrix ${matrix_tsv} \\
  --samples samples.csv \\
  --fdr ${params.limma_fdr} \\
  --lfc ${params.limma_lfc}
  """
}
