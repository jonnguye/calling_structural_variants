#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Structural Variant Calling Pipeline
    ────────────────────────────────────
    1. Align paired-end reads with BWA-MEM
    2. Sort, mark duplicates, and index the BAM
    3. Call SVs twice:
          • default    – standard DELLY parameters
          • permissive – relaxed thresholds suited for low-coverage / sparse data
    4. Compare the two call-sets with SURVIVOR
    5. Score congruency (Jaccard, sensitivity, precision, F1 by SV type)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl=2

include { BWA_INDEX        } from './modules/bwa_index'
include { BWA_MEM          } from './modules/bwa_mem'
include { SAMTOOLS_SORT    } from './modules/samtools_sort'
include { SAMTOOLS_MARKDUP } from './modules/samtools_markdup'
include { SAMTOOLS_INDEX   } from './modules/samtools_index'
include { DELLY_CALL       } from './modules/delly_call'
include { BCFTOOLS_SORT    } from './modules/bcftools_sort'
include { SURVIVOR_MERGE   } from './modules/survivor_merge'
include { SCORE_SVS        } from './modules/score_svs'

// ─── Parameter validation ────────────────────────────────────────────────────

def validateParams() {
    def errors = []
    if (!params.input && !params.reads) {
        errors << "Please provide either --input <samplesheet.csv> or --reads '<glob>'"
    }
    if (!params.genome) {
        errors << "Please provide --genome <reference.fa>"
    }
    if (errors) {
        errors.each { log.error it }
        exit 1
    }
}

// ─── Main workflow ────────────────────────────────────────────────────────────

workflow {

    validateParams()

    //
    // Build input channel from samplesheet (sample,fastq_1,fastq_2) or
    // from a glob pattern passed via --reads.
    //
    if (params.input) {
        reads_ch = Channel
            .fromPath(params.input, checkIfExists: true)
            .splitCsv(header: true, strip: true)
            .map { row ->
                def meta = [id: row.sample]
                def reads = [
                    file(row.fastq_1, checkIfExists: true),
                    file(row.fastq_2, checkIfExists: true)
                ]
                [meta, reads]
            }
    } else {
        reads_ch = Channel
            .fromFilePairs(params.reads, checkIfExists: true)
            .map { id, reads -> [[id: id], reads] }
    }

    genome = file(params.genome, checkIfExists: true)

    // ── Step 1: Index reference genome ──────────────────────────────────────
    BWA_INDEX(genome)

    // ── Step 2: Align reads ─────────────────────────────────────────────────
    BWA_MEM(reads_ch, genome, BWA_INDEX.out.index)

    // ── Step 3: Sort → mark duplicates → index BAM ───────────────────────────
    SAMTOOLS_SORT(BWA_MEM.out.bam)
    SAMTOOLS_MARKDUP(SAMTOOLS_SORT.out.bam)
    SAMTOOLS_INDEX(SAMTOOLS_MARKDUP.out.bam)

    // Combine BAM + BAI into a single channel keyed by sample meta
    bam_bai_ch = SAMTOOLS_MARKDUP.out.bam
        .join(SAMTOOLS_INDEX.out.bai, by: 0)

    // ── Step 4a: SV calling – DEFAULT settings ──────────────────────────────
    //   Emit channels as (meta, mode, bam, bai) tuples so both modes can
    //   flow through the same DELLY_CALL process definition.
    default_input_ch    = bam_bai_ch.map { meta, bam, bai -> [meta, 'default',    bam, bai] }
    permissive_input_ch = bam_bai_ch.map { meta, bam, bai -> [meta, 'permissive', bam, bai] }

    // ── Step 4b: SV calling – PERMISSIVE settings ───────────────────────────
    //   Both modes share the same module; the 'mode' value selects the
    //   parameter set used inside the process script.
    DELLY_CALL(default_input_ch.mix(permissive_input_ch), genome)

    // Convert BCF → sorted, compressed VCF.gz
    BCFTOOLS_SORT(DELLY_CALL.out.bcf)

    // ── Step 5: Compare the two call-sets with SURVIVOR ──────────────────────
    //   Re-join by sample ID so each (default_vcf, permissive_vcf) pair is
    //   processed together.
    default_vcf_ch    = BCFTOOLS_SORT.out.vcf.filter { meta, vcf, tbi -> meta.mode == 'default'    }
    permissive_vcf_ch = BCFTOOLS_SORT.out.vcf.filter { meta, vcf, tbi -> meta.mode == 'permissive' }

    // Normalise the meta map back to sample-only key for joining
    default_keyed    = default_vcf_ch   .map { meta, vcf, tbi -> [[id: meta.id], vcf, tbi] }
    permissive_keyed = permissive_vcf_ch.map { meta, vcf, tbi -> [[id: meta.id], vcf, tbi] }

    compare_ch = default_keyed
        .join(permissive_keyed, by: 0)
        .map { meta, d_vcf, d_tbi, p_vcf, p_tbi -> [meta, d_vcf, d_tbi, p_vcf, p_tbi] }

    SURVIVOR_MERGE(compare_ch)

    // ── Step 6: Score SV congruency ──────────────────────────────────────────
    SCORE_SVS(SURVIVOR_MERGE.out.merged_vcf)
}

workflow.onComplete {
    log.info """
    ═══════════════════════════════════════════════════════
    SV Calling Pipeline  ·  Completed: ${workflow.success ? 'OK' : 'FAILED'}
    Outdir : ${params.outdir}
    ═══════════════════════════════════════════════════════
    """.stripIndent()
}
