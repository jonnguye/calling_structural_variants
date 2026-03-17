/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Module: SURVIVOR_MERGE
    Purpose: Use SURVIVOR to merge the two VCF call-sets (default + permissive)
             for a single sample into one merged VCF.

             SURVIVOR annotates every record with:
               SUPP      – total number of supporting call-sets
               SUPP_VEC  – bit vector (position 0 = default, 1 = permissive)

             So:
               SUPP=2, SUPP_VEC=11  → called by BOTH  (concordant)
               SUPP=1, SUPP_VEC=10  → default-only
               SUPP=1, SUPP_VEC=01  → permissive-only

             Key SURVIVOR merge parameters:
               ${params.survivor_dist}    – maximum breakpoint distance (bp) to
                                            consider two calls the same event
               1                          – minimum number of callers (include all)
               1                          – require same SV type for merging
               0                          – do NOT require matching strand
               0                          – do NOT estimate distances from SV size
               ${params.survivor_minsize} – minimum SV size to retain (bp)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process SURVIVOR_MERGE {

    tag { meta.id }

    publishDir "${params.outdir}/${meta.id}/comparison", mode: 'copy'

    input:
    tuple val(meta), path(default_vcf), path(default_tbi),
                     path(permissive_vcf), path(permissive_tbi)

    output:
    tuple val(meta), path("${meta.id}.survivor_merged.vcf"), emit: merged_vcf

    script:
    """
    # SURVIVOR expects a plain-text file listing VCF paths (one per line)
    # Order: default first (SUPP_VEC position 0), permissive second (position 1)
    printf '%s\\n' ${default_vcf} ${permissive_vcf} > vcf_list.txt

    SURVIVOR merge \\
        vcf_list.txt \\
        ${params.survivor_dist} \\
        1 \\
        1 \\
        0 \\
        0 \\
        ${params.survivor_minsize} \\
        ${meta.id}.survivor_merged.vcf
    """
}
