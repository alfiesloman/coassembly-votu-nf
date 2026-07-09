process EXTRACT {
    tag "coassembly"
    label 'process_low'
    module 'seqtk/1.3-GCC-11.3.0'

    publishDir "${params.outdir}/viral_filtering", mode: params.publish_dir_mode

    input:
    path assembly   // coassembly contigs.fasta
    path list       // stringent_virus_list.txt

    output:
    path "stringent_virus.fna", emit: fna

    script:
    """
    seqtk subseq ${assembly} ${list} > stringent_virus.fna
    COUNT=\$(grep -c '>' stringent_virus.fna || true)
    echo "[\$(date)] Extracted \${COUNT} stringent viral contigs"
    """

    stub:
    """
    printf ">NODE_1\\nACGTACGT\\n" > stringent_virus.fna
    """
}
