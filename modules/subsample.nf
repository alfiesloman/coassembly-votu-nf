process SUBSAMPLE {
    tag "$sample_id"
    label 'process_low'
    module 'seqtk/1.3-GCC-11.3.0'

    publishDir "${params.outdir}/trimmed_subsampled", mode: params.publish_dir_mode

    input:
    // trimmed reads for this sample + the (shared) subsample depth
    tuple val(sample_id), path(r1), path(r2), val(min_reads)

    output:
    tuple val(sample_id),
          path("${sample_id}_R1_subsampled.fastq.gz"),
          path("${sample_id}_R2_subsampled.fastq.gz"), emit: reads

    script:
    """
    # Subsample to a fixed depth (shallowest sample) with a fixed seed (-s100)
    # so the result is byte-reproducible. Depth comes from COMPUTE_MIN_DEPTH
    # (or --min_reads override). Reads are TRIMMED (same quality as assembly input).
    seqtk sample -s100 ${r1} ${min_reads} | gzip > ${sample_id}_R1_subsampled.fastq.gz
    seqtk sample -s100 ${r2} ${min_reads} | gzip > ${sample_id}_R2_subsampled.fastq.gz
    """

    stub:
    """
    echo stub | gzip > ${sample_id}_R1_subsampled.fastq.gz
    echo stub | gzip > ${sample_id}_R2_subsampled.fastq.gz
    """
}
