process GENOMAD {
    tag "coassembly"
    label 'process_genomad'
    conda 'genomad'

    publishDir "${params.outdir}/genomad_coassembly", mode: params.publish_dir_mode

    input:
    path assembly   // coassembly contigs.fasta

    output:
    path "genomad_out/${assembly.baseName}_summary/${assembly.baseName}_virus_summary.tsv", emit: summary
    path "genomad_out", emit: genomad_dir

    script:
    """
    genomad end-to-end \\
        --cleanup \\
        --threads ${task.cpus} \\
        --min-score ${params.genomad_min_score} \\
        --min-number-genes ${params.genomad_min_genes} \\
        ${assembly} \\
        genomad_out \\
        ${params.genomad_db}

    SUMMARY="genomad_out/${assembly.baseName}_summary/${assembly.baseName}_virus_summary.tsv"
    if [ -f "\$SUMMARY" ]; then
        NVIRAL=\$(tail -n +2 "\$SUMMARY" | wc -l)
        echo "[\$(date)] Viral sequences identified: \${NVIRAL}"
    fi
    """

    stub:
    """
    mkdir -p genomad_out/${assembly.baseName}_summary
    printf "seq_name\\tlength\\tvirus_score\\tn_hallmarks\\tmarker_enrichment\\n" > genomad_out/${assembly.baseName}_summary/${assembly.baseName}_virus_summary.tsv
    printf "NODE_1\\t12000\\t0.95\\t2\\t3\\n" >> genomad_out/${assembly.baseName}_summary/${assembly.baseName}_virus_summary.tsv
    """
}
