process CONSENSUS_WITHIN_CONDITION {
  tag "${mark}_${condition}"
  publishDir "${params.outdir}/consensus/by_condition", mode: 'copy'

  input:
    tuple val(mark), val(condition), path(peaks)

  output:
    tuple val(mark), val(condition), path("${mark}.${condition}.consensus.bed"), emit: consensus

  script:
  def peak_list = (peaks instanceof List) ? peaks : [peaks]
  def files = peak_list.collect { it.getName() }.join(' ')
  def nfiles = peak_list.size()

  def minAbs = (params.consensus_min_support ?: 3) as int
  def defaultFrac = (params.consensus_min_fraction ?: 0.05) as double
  def markKey = mark.toString().toUpperCase()

  def frac = markKey == 'H3K27AC'
    ? ((params.consensus_min_fraction_h3k27ac ?: defaultFrac) as double)
    : markKey == 'H3K4ME3'
      ? ((params.consensus_min_fraction_h3k4me3 ?: defaultFrac) as double)
      : defaultFrac

  def fracSupport = Math.ceil(nfiles * frac) as int
  def minSupport = Math.min(nfiles, Math.max(minAbs, fracSupport))
  def bedtools = "bedtools"

  """
  echo "mark=${mark} condition=${condition} nfiles=${nfiles} fraction=${frac} min_support=${minSupport}"

  if [[ ${nfiles} -eq 1 ]]; then
    cut -f1-3 ${files} \\
      | awk 'BEGIN{OFS="\\t"} \$1 ~ /^chr([0-9]+|X|Y)\$/ {print \$1,\$2,\$3}' \\
      | sort -k1,1 -k2,2n \\
      | ${bedtools} merge -i - > ${mark}.${condition}.consensus.bed
  else
    ${bedtools} multiinter -i ${files} \\
      | awk 'BEGIN{OFS="\\t"} \$1 ~ /^chr([0-9]+|X|Y)\$/ && \$4 >= ${minSupport} {print \$1,\$2,\$3}' \\
      | sort -k1,1 -k2,2n \\
      | ${bedtools} merge -i - > ${mark}.${condition}.consensus.bed
  fi

  wc -l ${mark}.${condition}.consensus.bed
  """
}

process CONSENSUS_UNION_BY_MARK {
  tag "${mark}"
  publishDir "${params.outdir}/consensus", mode: 'copy'

  input:
    tuple val(mark), path(condition_consensus_beds)

  output:
    tuple val(mark), path("${mark}.consensus.bed"), emit: consensus

  script:
  def bed_list = (condition_consensus_beds instanceof List) ? condition_consensus_beds : [condition_consensus_beds]
  def files = bed_list.collect { it.getName() }.join(' ')
  def bedtools = "bedtools"

  """
  cat ${files} \\
    | sort -k1,1 -k2,2n \\
    | ${bedtools} merge -i - > ${mark}.consensus.bed

  wc -l ${mark}.consensus.bed
  """
}
