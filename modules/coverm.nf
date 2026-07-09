process COVERM {
    tag "stringent"
    label 'process_medium'
    conda 'coverm'
    module 'SAMtools/1.20-GCC-13.2.0'

    publishDir "${params.outdir}/coverm", mode: params.publish_dir_mode

    input:
    path bams   // all sorted BAMs, collected
    path bais   // matching .bai indexes

    output:
    path "coverm_stringent_vOTU_table.tsv", emit: table

    script:
    """
    # ensure every BAM is indexed (they are from mapping, but belt-and-braces)
    for b in *.bam; do
        [ -f "\${b}.bai" ] || samtools index "\$b"
    done

    coverm contig \\
        --bam-files *.bam \\
        --methods mean count reads_per_base length covered_fraction \\
        --min-read-percent-identity ${params.coverm_min_id} \\
        --min-read-aligned-percent ${params.coverm_min_aln} \\
        --threads ${task.cpus} \\
        --output-file coverm_stringent_vOTU_table.tsv
    """

    stub:
    """
    printf "Contig\\tmean\\n" > coverm_stringent_vOTU_table.tsv
    """
}
