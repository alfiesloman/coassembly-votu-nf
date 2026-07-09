process FILTER_VIRAL {
    tag "coassembly"
    label 'process_low'
    module 'R/4.5.2-gfbf-2025b:R-bundle-CRAN/2025.11-foss-2025b'

    publishDir "${params.outdir}/viral_filtering", mode: params.publish_dir_mode

    input:
    path summary   // geNomad *_virus_summary.tsv

    output:
    path "stringent_virus_list.txt", emit: list
    path "genomad_qc_plots.pdf",     optional: true, emit: plots

    script:
    """
    filter_viral.R ${summary} stringent_virus_list.txt genomad_qc_plots.pdf
    """

    stub:
    """
    echo NODE_1 > stringent_virus_list.txt
    touch genomad_qc_plots.pdf
    """
}
