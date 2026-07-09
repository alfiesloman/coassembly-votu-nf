process BOWTIE2_MAP {
    tag "$sample_id"
    label 'process_medium'
    module 'Bowtie2/2.5.4-GCC-14.2.0:SAMtools/1.22.1-GCC-14.2.0'

    publishDir "${params.outdir}/bam_files/stringent_bam_files", mode: params.publish_dir_mode

    input:
    // index dir + prefix, combined with each sample's subsampled reads
    tuple path(index_dir), val(index_prefix), val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id),
          path("${sample_id}_bt2_sorted.bam"),
          path("${sample_id}_bt2_sorted.bam.bai"), emit: bam

    script:
    """
    bowtie2 \\
        -x ${index_dir}/${index_prefix} \\
        -1 ${r1} \\
        -2 ${r2} \\
        --sensitive \\
        --no-unal \\
        -p ${task.cpus} \\
        | samtools sort -@ ${task.cpus} -o ${sample_id}_bt2_sorted.bam

    samtools index ${sample_id}_bt2_sorted.bam
    """

    stub:
    """
    touch ${sample_id}_bt2_sorted.bam ${sample_id}_bt2_sorted.bam.bai
    """
}
