process DEREPLICATE {
    tag "coassembly"
    label 'process_medium'
    module 'Biopython/1.84-gfbf-2024a:BLAST+/2.14.1-gompi-2023a'

    publishDir "${params.outdir}/viral_clustering", mode: params.publish_dir_mode

    input:
    path viral_fna   // stringent_virus.fna

    output:
    path "stringent_representative_viral_sequences.fna", emit: reps
    path "stringent_viral_clusters.tsv",                 emit: clusters
    path "stringent_representative_viral_sequences_list.txt", emit: rep_ids

    script:
    """
    # 3a: BLAST database
    makeblastdb -in ${viral_fna} -out stringent_viral_blastdb -dbtype nucl

    # 3b: All-vs-all BLASTn (90% pre-filter, MGV outfmt)
    blastn \\
        -query ${viral_fna} \\
        -db stringent_viral_blastdb \\
        -out stringent_viral_blast.tsv \\
        -outfmt '6 std qlen slen' \\
        -max_target_seqs 60000 \\
        -perc_identity 90 \\
        -num_threads ${task.cpus}

    # 3c: Compute ANI
    blastani.py -i stringent_viral_blast.tsv -o stringent_viral_ani.tsv

    # 3d: Cluster at 95% ANI / 85% tcov (MIUViG standard)
    cluster.py \\
        --fna ${viral_fna} \\
        --ani stringent_viral_ani.tsv \\
        --out stringent_viral_clusters.tsv \\
        --min_ani ${params.cluster_min_ani} \\
        --min_qcov ${params.cluster_min_qcov} \\
        --min_tcov ${params.cluster_min_tcov}

    # 3e: Extract representative (vOTU) sequences
    cut -f1 stringent_viral_clusters.tsv > stringent_representative_viral_sequences_list.txt
    extract_seqs.py ${viral_fna} stringent_representative_viral_sequences_list.txt \\
        > stringent_representative_viral_sequences.fna

    VOTUS=\$(grep -c '>' stringent_representative_viral_sequences.fna || true)
    echo "[\$(date)] vOTUs extracted: \${VOTUS}"
    """

    stub:
    """
    printf ">NODE_1\\nACGTACGT\\n" > stringent_representative_viral_sequences.fna
    printf "NODE_1\\tNODE_1\\n" > stringent_viral_clusters.tsv
    echo NODE_1 > stringent_representative_viral_sequences_list.txt
    """
}
