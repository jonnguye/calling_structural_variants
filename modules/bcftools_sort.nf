/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Module: BCFTOOLS_SORT
    Purpose: Convert a DELLY BCF output to a coordinate-sorted, bgzipped VCF.gz
             and create a tabix index.  Both files are emitted together so
             downstream processes always receive a matched (vcf, tbi) pair.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process BCFTOOLS_SORT {

    tag "${meta.id} [${meta.mode}]"

    publishDir "${params.outdir}/${meta.id}/sv_calls/${meta.mode}", mode: 'copy'

    input:
    tuple val(meta), path(bcf)

    output:
    tuple val(meta), path("${meta.id}.${meta.mode}.vcf.gz"), path("${meta.id}.${meta.mode}.vcf.gz.tbi"), emit: vcf

    script:
    """
    bcftools sort \\
        --output-type z \\
        --output ${meta.id}.${meta.mode}.vcf.gz \\
        ${bcf}

    tabix -p vcf ${meta.id}.${meta.mode}.vcf.gz
    """
}
