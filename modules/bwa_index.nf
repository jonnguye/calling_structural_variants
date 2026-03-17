/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Module: BWA_INDEX
    Purpose: Build a BWA genome index from a reference FASTA.
             The index is emitted as a tuple (fasta, index_dir) so downstream
             BWA_MEM knows where to find the prefix files.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process BWA_INDEX {

    tag { genome.name }

    publishDir "${params.outdir}/reference", mode: 'copy', saveAs: { f -> "bwa_index/${f}" }

    input:
    path genome

    output:
    tuple path(genome), path("bwa_index/"), emit: index

    script:
    """
    mkdir -p bwa_index
    cp ${genome} bwa_index/${genome.name}
    bwa index bwa_index/${genome.name}
    """
}
