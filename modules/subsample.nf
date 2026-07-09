process SUBSAMPLE {
    tag "$sample_id"
    label 'process_low'
    module 'seqtk/1.3-GCC-11.3.0'

    publishDir "${params.outdir}/trimmed_subsampled", mode: params.publish_dir_mode

    input:
    // raw reads for this sample
    tuple val(sample_id), path(raw_r1), path(raw_r2)

    output:
    tuple val(sample_id),
          path("${sample_id}_R1_subsampled.fastq.gz"),
          path("${sample_id}_R2_subsampled.fastq.gz"), emit: reads

    script:
    """
    # Subsample to a fixed depth (shallowest sample) with a fixed seed (-s100)
    # so the result is byte-reproducible. MIN_READS is dataset-specific:
    # recompute the minimum read-pair count if reusing on a new dataset.
    seqtk sample -s100 ${raw_r1} ${params.min_reads} | gzip > ${sample_id}_R1_subsampled.fastq.gz
    seqtk sample -s100 ${raw_r2} ${params.min_reads} | gzip > ${sample_id}_R2_subsampled.fastq.gz
    """

    stub:
    """
    echo stub | gzip > ${sample_id}_R1_subsampled.fastq.gz
    echo stub | gzip > ${sample_id}_R2_subsampled.fastq.gz
    """
}
