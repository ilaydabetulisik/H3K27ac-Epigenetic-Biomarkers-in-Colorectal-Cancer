process FRIP_QC {
  tag "${meta.sample_id}"
  publishDir "${params.outdir}/qc/frip", mode: 'copy'

  input:
    tuple val(meta), path(bam), path(peak)

  output:
    tuple val(meta), path("${meta.sample_id}.frip.tsv"), emit: frip

  script:
  """
  total=\$(samtools view -c ${bam})
  inpeaks=\$(bedtools intersect -u -abam ${bam} -b ${peak} | samtools view -c -)
  awk -v s="${meta.sample_id}" -v t="\$total" -v p="\$inpeaks" 'BEGIN{OFS="\\t"; print "sample_id","total_filtered_reads","reads_in_peaks","FRiP"; print s,t,p,(t>0?p/t:0)}' > ${meta.sample_id}.frip.tsv
  """
}
