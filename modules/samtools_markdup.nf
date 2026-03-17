/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Module: SAMTOOLS_MARKDUP
    Purpose: Mark (and optionally remove) PCR/optical duplicates in a sorted BAM.
             Duplicates are marked rather than removed so all reads are retained
             for SV callers that may use duplicate-flagged reads differently.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process SAMTOOLS_MARKDUP {

    tag { meta.id }

    publishDir "${params.outdir}/${meta.id}/alignment", mode: 'copy'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.markdup.bam"), emit: bam
    path  "${meta.id}.markdup.stats",                emit: stats

    script:
    """
    samtools markdup \\
        -@ ${task.cpus} \\
        -s \\
        ${bam} \\
        ${meta.id}.markdup.bam \\
        2> ${meta.id}.markdup.stats
    """
}
