/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Module: SCORE_SVS
    Purpose: Run the score_svs.py Python script on the SURVIVOR merged VCF to
             compute SV congruency metrics between the default and permissive
             call-sets.  Results are written to a TSV report.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process SCORE_SVS {

    tag { meta.id }

    publishDir "${params.outdir}/${meta.id}/comparison", mode: 'copy'

    input:
    tuple val(meta), path(merged_vcf)

    output:
    tuple val(meta), path("${meta.id}.sv_congruency.tsv"), emit: scores
    tuple val(meta), path("${meta.id}.sv_congruency.json"), emit: scores_json

    script:
    """
    score_svs.py \\
        --vcf    ${merged_vcf} \\
        --sample ${meta.id} \\
        --tsv    ${meta.id}.sv_congruency.tsv \\
        --json   ${meta.id}.sv_congruency.json
    """
}
