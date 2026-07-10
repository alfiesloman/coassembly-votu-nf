process FASTP {
    tag "$sample_id"
    label 'process_low'
    module 'fastp/0.23.4-GCC-13.2.0'

    publishDir "${params.outdir}/fastp_reports", mode: params.publish_dir_mode, pattern: "*.{json,html}"

    input:
    tuple val(sample_id), path(raw_r1), path(raw_r2)

    output:
    tuple val(sample_id),
          path("${sample_id}_R1_trimmed.fastq.gz"),
          path("${sample_id}_R2_trimmed.fastq.gz"), emit: reads
    path "${sample_id}_fastp.json", emit: json
    path "${sample_id}_fastp.html", emit: html

    script:
    // Glucose-run defaults: adapter trimming only, no quality filtering
    // (reads were already Q35+), poly-G off, min length 50. Exposed as params
    // so a future run with lower-quality reads can re-enable filtering.
    def qual_flag   = params.fastp_disable_quality  ? '--disable_quality_filtering' : ''
    def polyg_flag  = params.fastp_disable_polyg     ? '--disable_trim_poly_g'       : ''
    """
    fastp \\
        --in1 ${raw_r1} \\
        --in2 ${raw_r2} \\
        --out1 ${sample_id}_R1_trimmed.fastq.gz \\
        --out2 ${sample_id}_R2_trimmed.fastq.gz \\
        --detect_adapter_for_pe \\
        ${qual_flag} \\
        ${polyg_flag} \\
        --length_required ${params.fastp_min_length} \\
        --thread ${task.cpus} \\
        --json ${sample_id}_fastp.json \\
        --html ${sample_id}_fastp.html \\
        --report_title "${sample_id}"
    """

    stub:
    """
    echo stub | gzip > ${sample_id}_R1_trimmed.fastq.gz
    echo stub | gzip > ${sample_id}_R2_trimmed.fastq.gz
    echo '{}' > ${sample_id}_fastp.json
    echo '<html></html>' > ${sample_id}_fastp.html
    """
}
