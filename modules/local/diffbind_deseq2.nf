process DIFFBIND_DESEQ2 {
  tag "${mark}"
  publishDir { "${params.outdir}/diffbind/${mark}" }, mode: 'copy'
  container "${params.singularity_cache_dir}/bioconductor-diffbind_3.16.0--r44h77050f0_1.sif"

  input:
    tuple val(mark), val(samples), path(bams), path(bais), path(peaks), path(consensus_bed)

  output:
    path "${mark}.DiffBind_DESeq2_ALL.tsv"
    path "${mark}.DiffBind_DESeq2_FDR.tsv"
    path "${mark}.DiffBind_bindingMatrix.tsv"
    path "${mark}.DiffBind_summary.txt"

  script:
  def cleanSamples = (samples ?: []).findAll { s ->
    s && s.sample_id && s.patient_id && s.condition && s.replicate && s.bam && s.peak
  }

  if (!mark) error "DiffBind got null mark. Upstream channel produced an invalid group."
  if (cleanSamples.isEmpty()) error "DiffBind got empty/invalid sample list for mark=${mark}"

  def condCounts = cleanSamples.groupBy { it.condition }.collectEntries { k, v -> [k, v.size()] }
  if (condCounts.size() != 2 || condCounts.values().any { it < 2 }) {
    error "DiffBind design invalid for ${mark}. Need exactly 2 conditions and >=2 replicates per condition. Got: ${condCounts}"
  }

  def sample_csv = cleanSamples.withIndex().collect { s, i ->
    "${s.sample_id},${s.condition},${s.replicate},${bams[i]},${peaks[i]},${s.peak_caller ?: 'narrow'},${s.batch ?: 'batch1'},${s.patient_id}"
  }.join('\n')

  """
cat > samplesheet.csv << 'CSV'
SampleID,Condition,Replicate,bamReads,Peaks,PeakCaller,batch,patient_id
${sample_csv}
CSV

Rscript ${projectDir}/bin/run_diffbind_deseq2.R \\
    --mark ${mark} \\
    --samplesheet samplesheet.csv \\
    --summits ${params.diffbind_summits} \\
    --fdr ${params.diffbind_fdr} \\
    --lfc ${params.diffbind_lfc} \\
    --consensus ${consensus_bed}
  """.stripIndent()
}
