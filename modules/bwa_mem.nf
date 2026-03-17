/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Module: BWA_MEM
    Purpose: Align paired-end reads to the reference using BWA-MEM.
             The output is an unsorted BAM file.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process BWA_MEM {

    tag { meta.id }

    publishDir "${params.outdir}/${meta.id}/alignment", mode: 'copy', pattern: '*.bam'

    input:
    tuple val(meta), path(reads)
    path  genome
    tuple path(genome_copy), path(index_dir)

    output:
    tuple val(meta), path("${meta.id}.bam"), emit: bam

    script:
    def read_group = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA\\tLB:lib1\\tPU:unit1"
    """
    bwa mem \\
        -t ${task.cpus} \\
        -R "${read_group}" \\
        ${index_dir}/${genome.name} \\
        ${reads[0]} ${reads[1]} \\
    | samtools view -bS -o ${meta.id}.bam -
    """
}
