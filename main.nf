nextflow.enable.dsl=2

include { FASTQC as FASTQC_RAW } from './modules/local/fastqc'
include { FASTQC as FASTQC_TRIM } from './modules/local/fastqc'
include { MULTIQC } from './modules/local/multiqc'
include { TRIM_FASTP } from './modules/local/trim_fastp'
include { BOWTIE2_ALIGN } from './modules/local/bowtie2_align'
include { SAMTOOLS_SORT } from './modules/local/samtools_sort'
include { MARK_DUPLICATES } from './modules/local/mark_duplicates'
include { BLACKLIST_FILTER } from './modules/local/blacklist_filter'
include { FILTER_BAM } from './modules/local/filter_bam'
include { MACS3_CALLPEAK } from './modules/local/macs3_callpeak'
include { BAMCOVERAGE } from './modules/local/bamcoverage'
include { CONSENSUS_WITHIN_CONDITION } from './modules/local/consensus_peaks'
include { CONSENSUS_UNION_BY_MARK } from './modules/local/consensus_peaks'
include { MULTIBIGWIGSUMMARY } from './modules/local/multibigwigsummary'
include { FRIP_QC } from './modules/local/frip_qc'
include { LIMMA_QUANTILE } from './modules/local/limma_quantile'
include { DIFFBIND_DESEQ2 } from './modules/local/diffbind_deseq2'

params.samplesheet = params.samplesheet ?: 'assets/samplesheet.csv'
params.outdir = params.outdir ?: 'results'
params.consensus_dir = params.consensus_dir ?: "${params.outdir}/consensus"
params.peaks_dir = params.peaks_dir ?: "${params.outdir}/peaks"
params.exclude_samples = params.exclude_samples ?: null
params.consensus_min_support = params.consensus_min_support ?: 3
params.consensus_min_fraction = params.consensus_min_fraction ?: 0.05

def normId(v) {
    return v == null ? null : v.toString().trim().replace('\r', '')
}

workflow {
    def exclude_samples = [] as Set

    if (params.exclude_samples) {
        if (!file(params.exclude_samples).exists()) {
            error "Exclude sample list not found: ${params.exclude_samples}"
        }

        exclude_samples = file(params.exclude_samples)
            .readLines()
            .collect { it.trim().replace('\r', '') }
            .findAll { it && !it.startsWith('#') }
            .toSet()

        log.info "Exclude sample count: ${exclude_samples.size()}"
        log.info "Exclude samples: ${exclude_samples.toList().sort().join(', ')}"
    }

    if (!params.blacklist_bed) {
        log.warn "No blacklist BED configured (params.blacklist_bed is empty). False positives can increase."
    } else if (!file(params.blacklist_bed).exists()) {
        error "Blacklist BED not found: ${params.blacklist_bed}"
    } else {
        log.info "Blacklist BED configured: ${params.blacklist_bed}"
    }

    samples_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def r1 = row.fastq_1?.toString()?.trim()
            def r2 = row.fastq_2?.toString()?.trim()
            def reads = r2 ? [file(r1), file(r2)] : [file(r1)]

            def meta = [
                sample_id  : normId(row.sample_id),
                patient_id : normId(row.patient_id ?: row.pair_id),
                mark       : row.mark?.toString()?.trim()?.toUpperCase(),
                condition  : row.condition?.toString()?.trim()?.toUpperCase(),
                replicate  : row.replicate?.toString()?.trim(),
                batch      : (row.batch?.toString()?.trim() ?: 'batch1'),
                sample_type: row.sample_type?.toString()?.trim()?.toLowerCase(),
                control_id : normId(row.control_id)
            ]
            tuple(meta, reads)
        }
    if ((params.step ?: 'all').toString().toLowerCase() == 'bam_qc_from_bam') {

        log.info "Starting BAM QC directly from existing sorted BAM files because params.step='bam_qc_from_bam'"

        sorted_bam_ch = Channel
            .fromPath(params.samplesheet)
            .splitCsv(header: true)
            .map { row ->
                def meta = [
                    sample_id  : row.sample_id?.toString(),
                    sample_type: row.sample_type?.toString(),
                    condition  : row.condition?.toString(),
                    mark       : row.mark?.toString(),
                    replicate  : row.replicate?.toString(),
                    control_id : row.control_id?.toString()
                ]

                def bam = file("${params.outdir}/alignment/bam_files/${meta.sample_id}.sorted.bam", checkIfExists: true)
                def bai = file("${params.outdir}/alignment/bam_files/${meta.sample_id}.sorted.bam.bai", checkIfExists: true)

                tuple(meta, bam, bai)
            }

        MARK_DUPLICATES(
            sorted_bam_ch.map { meta, bam, bai -> tuple(meta, bam) }
        )

        markdup_bam_ch = MARK_DUPLICATES.out.bam
            .map { meta, bam, bai -> tuple(meta, bam) }

        qc_files_ch = MARK_DUPLICATES.out.metrics
            .map { meta, metrics -> metrics }

        bam_for_filter_ch = markdup_bam_ch

        if (params.blacklist_bed) {
            blacklist_input_ch = markdup_bam_ch
                .map { meta, bam -> tuple(meta, bam, file(params.blacklist_bed, checkIfExists: true)) }

            BLACKLIST_FILTER(blacklist_input_ch)

            bam_for_filter_ch = BLACKLIST_FILTER.out.bam
            qc_files_ch = qc_files_ch.mix(BLACKLIST_FILTER.out.summary)
        }

        FILTER_BAM(bam_for_filter_ch)

        qc_files_ch = qc_files_ch.mix(FILTER_BAM.out.flagstat)

        MULTIQC(qc_files_ch.collect())

} else if ((params.step ?: 'all').toString().toLowerCase() == 'bigwig_from_filtered_bam') {

    log.info "Starting BAMCOVERAGE directly from existing filtered BAM files because params.step='bigwig_from_filtered_bam'"

    filtered_bam_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def meta = [
                sample_id   : row.sample_id?.toString()?.trim(),
                condition   : row.condition?.toString()?.trim()?.toUpperCase(),
                mark        : row.mark?.toString()?.trim()?.toUpperCase(),
                replicate   : row.replicate?.toString()?.trim(),
                batch       : (row.batch?.toString()?.trim() ?: 'batch1'),
                sample_type : row.sample_type?.toString()?.trim()?.toLowerCase(),
                control_id  : row.control_id?.toString()?.trim()
            ]

            def bam = file("${params.outdir}/alignment/filtered/${meta.sample_id}.filtered.bam", checkIfExists: true)
            def bai = file("${params.outdir}/alignment/filtered/${meta.sample_id}.filtered.bam.bai", checkIfExists: true)

            tuple(meta, bam, bai)
        }
        .filter { meta, bam, bai -> meta.sample_type == 'chip' }

    BAMCOVERAGE(filtered_bam_ch)

} else if ((params.step ?: 'all').toString().toLowerCase() == 'macs3_from_filtered_bam') {

    log.info "Starting MACS3 directly from existing filtered BAM files"

    macs_input_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .filter { row -> row.sample_type?.toString()?.trim()?.toLowerCase() == 'chip' }
        .map { row ->
            def meta = [
                sample_id  : row.sample_id?.toString()?.trim(),
                patient_id : row.patient_id?.toString()?.trim() ?: row.pair_id?.toString()?.trim(),
                condition  : row.condition?.toString()?.trim()?.toUpperCase(),
                mark       : row.mark?.toString()?.trim()?.toUpperCase(),
                replicate  : row.replicate?.toString()?.trim(),
                batch      : (row.batch?.toString()?.trim() ?: 'batch1'),
                sample_type: row.sample_type?.toString()?.trim()?.toLowerCase(),
                control_id : row.control_id?.toString()?.trim()
            ]

            if (!meta.sample_id) error "Missing sample_id in samplesheet"
            if (!meta.control_id) error "Missing control_id for sample_id=${meta.sample_id}"

            def chip_bam = file("${params.outdir}/alignment/filtered/${meta.sample_id}.filtered.bam", checkIfExists: true)
            def input_bam = file("${params.outdir}/alignment/filtered/${meta.control_id}.filtered.bam", checkIfExists: true)

            tuple(meta, chip_bam, input_bam)
        }

    MACS3_CALLPEAK(macs_input_ch)

} else if ((params.step ?: 'all').toString().toLowerCase() == 'consensus_from_macs3') {

    log.info "Starting consensus directly from existing peak BED files because params.step='consensus_from_macs3'"

    peaks_for_consensus_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .filter { row ->
            row.sample_type?.toString()?.trim()?.toLowerCase() == 'chip'
        }
        .map { row ->
            def meta = [
                sample_id  : normId(row.sample_id),
                condition  : row.condition?.toString()?.trim()?.toUpperCase(),
                mark       : row.mark?.toString()?.trim()?.toUpperCase(),
                replicate  : row.replicate?.toString()?.trim(),
                batch      : (row.batch?.toString()?.trim() ?: 'batch1'),
                sample_type: row.sample_type?.toString()?.trim()?.toLowerCase(),
                control_id : normId(row.control_id)
            ]

            if (!meta.sample_id) error "Missing sample_id in samplesheet"
            if (!meta.mark) error "Missing mark for sample_id=${meta.sample_id}"
            if (!meta.condition) error "Missing condition for sample_id=${meta.sample_id}"

            def peak = file("${params.peaks_dir}/${meta.mark}/${meta.sample_id}.peaks.bed", checkIfExists: true)

            tuple(meta, peak)
        }
        .filter { meta, peak ->
            !exclude_samples.contains(meta.sample_id.toString())
        }

    peaks_for_consensus_ch
        .map { meta, peak -> tuple([meta.mark, meta.condition], meta.sample_id) }
        .groupTuple()
        .view { key, sample_ids ->
            "CONSENSUS INPUT after exclude: mark=${key[0]} condition=${key[1]} n=${sample_ids.size()}"
        }

    peaks_by_mark_condition_ch = peaks_for_consensus_ch
        .map { meta, peak -> tuple([meta.mark, meta.condition], peak) }
        .groupTuple()
        .map { key, peaks -> tuple(key[0] as String, key[1] as String, peaks) }

    CONSENSUS_WITHIN_CONDITION(peaks_by_mark_condition_ch)

    consensus_union_input_ch = CONSENSUS_WITHIN_CONDITION.out.consensus
        .map { mark, condition, bed -> tuple(mark, bed) }
        .groupTuple()

    CONSENSUS_UNION_BY_MARK(consensus_union_input_ch)

} else if ((params.step ?: 'all').toString().toLowerCase() == 'diffbind_from_existing') {

    log.info "Starting DiffBind directly from existing filtered BAM, peak BED, and consensus BED files"

    diffbind_samples_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .filter { row ->
            row.sample_type?.toString()?.trim()?.toLowerCase() == 'chip'
        }
        .map { row ->
            def sample_id = normId(row.sample_id)
            def mark = row.mark?.toString()?.trim()?.toUpperCase()
            def patient_id = normId(row.patient_id ?: row.pair_id)

            def s = [
                sample_id  : sample_id,
                patient_id : patient_id,
                condition  : row.condition?.toString()?.trim()?.toUpperCase(),
                replicate  : row.replicate?.toString()?.trim(),
                batch      : (row.batch?.toString()?.trim() ?: 'batch1'),
                bam        : "${params.outdir}/alignment/filtered/${sample_id}.filtered.bam",
                bai        : "${params.outdir}/alignment/filtered/${sample_id}.filtered.bam.bai",
                peak       : "${params.peaks_dir}/${mark}/${sample_id}.peaks.bed",
                peak_caller: ((params.peak_mode ?: 'narrow').toString().toLowerCase() == 'broad' ? 'broad' : 'narrow')
            ]

            tuple(mark, s)
        }
        .filter { mark, s ->
            mark && s && s.sample_id && s.patient_id && s.condition && s.replicate && s.bam && s.bai && s.peak &&
            !exclude_samples.contains(s.sample_id.toString())
        }

    consensus_bed_by_mark_ch = Channel
        .fromPath("${params.consensus_dir}/*.consensus.bed", checkIfExists: true)
        .map { bed ->
            def mark = bed.getBaseName().replace('.consensus', '').toUpperCase()
            tuple(mark, bed)
        }

    diffbind_input_ch = diffbind_samples_ch
        .groupTuple()
        .map { mark, samples ->
            def clean = (samples ?: []).findAll { it && it.sample_id && it.patient_id && it.condition && it.replicate && it.bam && it.bai && it.peak }
            tuple(
                mark,
                clean,
                clean.collect { file(it.bam, checkIfExists: true) },
                clean.collect { file(it.bai, checkIfExists: true) },
                clean.collect { file(it.peak, checkIfExists: true) }
            )
        }
        .filter { mark, samples, bams, bais, peaks -> mark && samples && samples.size() > 0 }
        .join(consensus_bed_by_mark_ch)
        .map { mark, samples, bams, bais, peaks, consensus_bed -> tuple(mark, samples, bams, bais, peaks, consensus_bed) }

    DIFFBIND_DESEQ2(diffbind_input_ch)

} else {


    // ── QC & Trimming ────────────────────────────────────────────────────────
    raw_fastqc_ch = samples_ch.map { meta, reads ->
        def m = meta.clone()
        m.qc_stage = 'raw'
        tuple(m, reads)
    }

    FASTQC_RAW(raw_fastqc_ch)
    fastqc_zip_ch = FASTQC_RAW.out.zip
    fastqc_html_ch = FASTQC_RAW.out.html
    qc_files_ch = fastqc_zip_ch.mix(fastqc_html_ch)

    analysis_reads_ch = samples_ch

    if (params.run_trimming) {
        TRIM_FASTP(samples_ch)

        trimmed_reads_ch = TRIM_FASTP.out.reads
            .map { meta, reads ->
                def norm_reads = (reads instanceof List ? reads : [reads]).sort { it.getName() }
                tuple(meta, norm_reads)
            }

        trimmed_fastqc_ch = trimmed_reads_ch.map { meta, reads ->
            def m = meta.clone()
            m.qc_stage = 'trimmed'
            tuple(m, reads)
        }

        FASTQC_TRIM(trimmed_fastqc_ch)
        fastqc_zip_ch  = fastqc_zip_ch.mix(FASTQC_TRIM.out.zip)
        fastqc_html_ch = fastqc_html_ch.mix(FASTQC_TRIM.out.html)
        qc_files_ch = qc_files_ch.mix(TRIM_FASTP.out.json).mix(TRIM_FASTP.out.html)

        analysis_reads_ch = trimmed_reads_ch
    }

    // ── Alignment & BAM processing ───────────────────────────────────────────
    BOWTIE2_ALIGN(analysis_reads_ch)
    SAMTOOLS_SORT(BOWTIE2_ALIGN.out.sam)

    qc_files_ch = qc_files_ch
        .mix(BOWTIE2_ALIGN.out.log.map { meta, log -> log })
        .mix(SAMTOOLS_SORT.out.flagstat.map { meta, flagstat -> flagstat })

    if ((params.step ?: 'all').toString().toLowerCase() == 'alignment') {
        log.info "Stopping after Bowtie2 alignment + samtools sort because params.step='alignment'"
        MULTIQC(qc_files_ch.collect())
    } else {

    MARK_DUPLICATES(SAMTOOLS_SORT.out.bam.map { meta, bam, bai -> tuple(meta, bam) })
    markdup_bam_ch = MARK_DUPLICATES.out.bam.map { meta, bam, bai -> tuple(meta, bam) }

    bam_for_filter_ch = markdup_bam_ch
    if (params.blacklist_bed) {
        blacklist_input_ch = markdup_bam_ch.map { meta, bam -> tuple(meta, bam, file(params.blacklist_bed)) }
        BLACKLIST_FILTER(blacklist_input_ch)
        bam_for_filter_ch = BLACKLIST_FILTER.out.bam
        qc_files_ch = qc_files_ch.mix(BLACKLIST_FILTER.out.summary)
    }


FILTER_BAM(bam_for_filter_ch)
qc_files_ch = qc_files_ch.mix(MARK_DUPLICATES.out.metrics.map { meta, metrics -> metrics }).mix(FILTER_BAM.out.flagstat)

if ((params.step ?: 'all').toString().toLowerCase() == 'bam_qc') {
    log.info "Stopping after mark duplicates + BAM filtering because params.step='bam_qc'"
    MULTIQC(qc_files_ch.collect())
} else {

bam_split_ch = FILTER_BAM.out.bam.branch { meta, bam, bai ->
    chip : meta.sample_type == 'chip'
    input: meta.sample_type == 'input'
}

chip_bam_ch = bam_split_ch.chip
    .map { meta, bam, bai -> tuple(meta, bam, bai) }

input_bam_ch = bam_split_ch.input
    .map { meta, bam, bai -> tuple(meta.sample_id.toString(), bam, bai) }

if ((params.step ?: 'all').toString().toLowerCase() == 'bamcoverage') {
    log.info "Stopping after CPM bigWig generation because params.step='bamcoverage'"
    BAMCOVERAGE(chip_bam_ch)
    return
}

chip_has_ctrl_ch = chip_bam_ch
    .map { meta, chip_bam, chip_bai ->
        def ctrl_id = (meta.control_id ?: '').toString().trim()
        if (!ctrl_id) error "Missing control_id for sample_id=${meta.sample_id}"
        tuple(ctrl_id, meta, chip_bam, chip_bai)
    }
    .join(input_bam_ch, by: 0)
    .map { ctrl_id, meta, chip_bam, chip_bai, input_bam, input_bai ->
        tuple(meta, chip_bam, chip_bai, input_bam, input_bai)
    }
macs_input_ch = chip_has_ctrl_ch
    .map { meta, chip_bam, chip_bai, input_bam, input_bai -> tuple(meta, chip_bam, input_bam) }

MACS3_CALLPEAK(macs_input_ch)

if ((params.step ?: 'all').toString().toLowerCase() == 'macs3') {
    log.info "Stopping after MACS3 peak calling because params.step='macs3'"
    return
}

BAMCOVERAGE(chip_bam_ch)

    // ── Consensus peaks ──────────────────────────────────────────────────────
    peaks_for_consensus_ch = MACS3_CALLPEAK.out.peaks
        .filter { meta, peak ->
            !exclude_samples.contains(meta.sample_id.toString())
        }

    peaks_for_consensus_ch
        .map { meta, peak -> tuple([meta.mark, meta.condition], meta.sample_id) }
        .groupTuple()
        .view { key, sample_ids ->
            "CONSENSUS INPUT after exclude: mark=${key[0]} condition=${key[1]} n=${sample_ids.size()}"
        }

    peaks_by_mark_condition_ch = peaks_for_consensus_ch
        .map { meta, peak -> tuple([meta.mark, meta.condition], peak) }
        .groupTuple()
        .map { key, peaks -> tuple(key[0] as String, key[1] as String, peaks) }

    CONSENSUS_WITHIN_CONDITION(peaks_by_mark_condition_ch)

        consensus_union_input_ch = CONSENSUS_WITHIN_CONDITION.out.consensus
        .map { mark, condition, bed -> tuple(mark, bed) }
        .groupTuple()

    CONSENSUS_UNION_BY_MARK(consensus_union_input_ch)

    // ── BigWig matrix ────────────────────────────────────────────────────────
    bws_by_mark_ch = BAMCOVERAGE.out.bw
        .map { meta, bw -> tuple(meta.mark, bw) }
        .groupTuple()

    matrix_input_ch = CONSENSUS_UNION_BY_MARK.out.consensus
        .join(bws_by_mark_ch)
        .map { mark, consensus_bed, bw_list -> tuple(mark, consensus_bed, bw_list) }

    MULTIBIGWIGSUMMARY(matrix_input_ch)

    // ── FRiP QC ──────────────────────────────────────────────────────────────
    chip_peak_bam_ch = chip_bam_ch
        .map { meta, bam, bai -> tuple(meta.sample_id, meta, bam) }
        .join(MACS3_CALLPEAK.out.peaks.map { meta, peak -> tuple(meta.sample_id, peak) })
        .map { sid, meta, bam, peak -> tuple(meta, bam, peak) }
    if (params.run_frip) {
        FRIP_QC(chip_peak_bam_ch)
        qc_files_ch = qc_files_ch.mix(FRIP_QC.out.frip)
    }

    // ── LIMMA quantile normalisation ─────────────────────────────────────────
    bam_with_peak_ch = chip_bam_ch
        .map { meta, bam, bai -> tuple(meta.sample_id, meta, bam, bai) }
        .join(MACS3_CALLPEAK.out.peaks.map { meta, peak -> tuple(meta.sample_id, peak) })
        .map { sid, meta, bam, bai, peak ->
            tuple(meta.mark, [
                sample_id  : meta.sample_id,
                patient_id : meta.patient_id,
                condition  : meta.condition,
                replicate  : meta.replicate,
                batch      : meta.batch,
                bam        : bam.toString(),
                bai        : bai.toString(),
                peak       : peak.toString(),
                peak_caller: ((params.peak_mode ?: 'narrow').toString().toLowerCase() == 'broad' ? 'broad' : 'narrow')
            ])
        }
        .filter { mark, s ->
            mark && s && s.sample_id && s.patient_id && s.condition && s.replicate && s.bam && s.bai && s.peak &&
            !exclude_samples.contains(s.sample_id.toString())
        }

    limma_samples_ch = chip_bam_ch
        .map { meta, bam, bai ->
            tuple(meta.mark, [
                sample_id : meta.sample_id,
                condition : meta.condition,
                batch     : meta.batch,
                patient_id: meta.patient_id
            ])
        }
        .groupTuple()
        .map { mark, samples -> tuple(mark, samples) }

    limma_input_ch = MULTIBIGWIGSUMMARY.out.matrix
        .join(limma_samples_ch)
        .map { mark, matrix_tsv, matrix_npz, samples -> tuple(mark, matrix_tsv, samples) }

    LIMMA_QUANTILE(limma_input_ch)

    // ── DiffBind / DESeq2 ────────────────────────────────────────────────────
    chip_ids_by_mark_ch = chip_bam_ch
        .map { meta, bam, bai -> tuple(meta.mark, meta.sample_id) }
        .groupTuple()
        .map { mark, sample_ids -> tuple(mark, (sample_ids as List).unique().sort()) }

    peak_ids_by_mark_ch = MACS3_CALLPEAK.out.peaks
        .map { meta, peak -> tuple(meta.mark, meta.sample_id) }
        .groupTuple()
        .map { mark, sample_ids -> tuple(mark, (sample_ids as List).unique().sort()) }

    diffbind_coverage_check_ch = chip_ids_by_mark_ch
        .join(peak_ids_by_mark_ch)
        .map { mark, chip_ids, peak_ids ->
            def missing = chip_ids - peak_ids
            if (missing) {
                error "DiffBind input missing peak files for mark=${mark}. Missing sample_id(s): ${missing.join(', ')}"
            }
            tuple(mark, peak_ids)
        }

    consensus_bed_by_mark_ch = CONSENSUS_UNION_BY_MARK.out.consensus
        .map { mark, consensus_bed -> tuple(mark, consensus_bed) }

    diffbind_input_ch = bam_with_peak_ch
        .groupTuple()
        .map { mark, samples ->
            def clean = (samples ?: []).findAll { it && it.sample_id && it.patient_id && it.condition && it.replicate && it.bam && it.bai && it.peak }
            tuple(
                mark,
                clean,
                clean.collect { file(it.bam) },
                clean.collect { file(it.bai) },
                clean.collect { file(it.peak) }
            )
        }
        .filter { mark, samples, bams, bais, peaks -> mark && samples && samples.size() > 0 }
        .join(diffbind_coverage_check_ch)
        .map { mark, samples, bams, bais, peaks, peak_ids -> tuple(mark, samples, bams, bais, peaks) }
        .join(consensus_bed_by_mark_ch)
        .map { mark, samples, bams, bais, peaks, consensus_bed -> tuple(mark, samples, bams, bais, peaks, consensus_bed) }

    if (params.run_diffbind) {
        DIFFBIND_DESEQ2(diffbind_input_ch)
    } else {
        log.info "Skipping DiffBind (params.run_diffbind=false)"
    }

    // ── MultiQC ──────────────────────────────────────────────────────────────
    MULTIQC(qc_files_ch.collect())

    }
    }
    }
}
