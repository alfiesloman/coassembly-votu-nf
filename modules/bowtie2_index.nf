process BOWTIE2_INDEX {
    tag "vOTU_reps"
    label 'process_low'
    module 'Bowtie2/2.5.4-GCC-14.2.0:SAMtools/1.22.1-GCC-14.2.0'

    input:
    path reps   // stringent_representative_viral_sequences.fna

    output:
    // stage the whole index dir so all .bt2 files travel together
    tuple path("bt2_index"), val("stringent_rep_viral_sequences"), emit: index

    script:
    """
    mkdir -p bt2_index
    bowtie2-build --threads ${task.cpus} ${reps} bt2_index/stringent_rep_viral_sequences
    """

    stub:
    """
    mkdir -p bt2_index
    touch bt2_index/stringent_rep_viral_sequences.1.bt2
    """
}
