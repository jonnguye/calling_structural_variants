/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Module: DELLY_CALL
    Purpose: Call structural variants with DELLY in one of two modes:

      default     – Standard DELLY thresholds.
                    Best for ≥20× coverage, high-quality short-read libraries.

      permissive  – Relaxed evidence thresholds intended for low-coverage
                    (≤10×) or otherwise data-sparse samples:
                      • min mapping quality  : 0  (default 1)
                      • min paired-end pairs  : 1  (default 5)
                      • min clique size       : 1  (default 2)
                    These settings increase sensitivity at the cost of a
                    higher false-positive rate.

    The 'mode' value is encoded in meta.mode so downstream channels can
    separate and route the two call-sets correctly.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process DELLY_CALL {

    tag "${meta.id} [${mode}]"

    publishDir "${params.outdir}/${meta.id}/sv_calls/${mode}", mode: 'copy'

    input:
    tuple val(meta), val(mode), path(bam), path(bai)
    path  genome

    output:
    tuple val(meta + [mode: mode]), path("${meta.id}.${mode}.bcf"), emit: bcf

    script:
    // Build mode-specific extra flags
    def extra = ''
    if (mode == 'permissive') {
        extra = [
            "--qual-tra ${params.delly_permissive_min_mapq}",
            "--min-clique-size ${params.delly_permissive_min_clique}",
        ].join(' \\\n        ')
    }

    """
    # Ensure genome index is present
    samtools faidx ${genome}

    delly call \\
        --genome    ${genome} \\
        --outfile   ${meta.id}.${mode}.bcf \\
        ${extra} \\
        ${bam}
    """
}
