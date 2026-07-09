process COASSEMBLY {
    tag "coassembly_${r1s.size()}_samples"
    label 'process_coassembly'
    module 'SPAdes/3.15.2-GCC-10.2.0-Python-2.7.18'

    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
    // all trimmed R1s and all trimmed R2s, collected across every sample
    path r1s
    path r2s

    output:
    path "coassembly/contigs.fasta", emit: assembly
    path "coassembly/spades.log",    emit: log

    script:
    // Build one -1 / -2 flag per file, R1s and R2s in matching sorted order.
    // Sorting both lists identically keeps pairs aligned (names share the stem).
    def r1_sorted = r1s.collect { it.toString() }.sort()
    def r2_sorted = r2s.collect { it.toString() }.sort()
    def r1_args = r1_sorted.collect { "-1 ${it}" }.join(' ')
    def r2_args = r2_sorted.collect { "-2 ${it}" }.join(' ')
    // SPAdes memory (GB) handed to the tool. Kept BELOW the SLURM --mem request
    // (see process_coassembly label) so SPAdes hitting its ceiling doesn't trip
    // the SLURM OOM killer. Default 240 under a 256 GB request = 16 GB headroom.
    def spades_mem = params.spades_mem_gb
    // Persistent SPAdes state dir, OUTSIDE the ephemeral Nextflow work dir, so
    // SPAdes' own checkpoints survive across task retries and -resume. Keyed on
    // the run's session id -> stable within a run, unique between runs.
    def state_dir = "${params.spades_workdir}/${workflow.sessionId}"
    """
    set -euo pipefail

    SPADES_DIR="${state_dir}"
    mkdir -p "\$SPADES_DIR"

    # --- Resume-aware launch ---------------------------------------------------
    # If SPAdes has already written state here (params.txt present), a previous
    # attempt got part-way; resume from the last completed stage instead of
    # starting over. Mirrors the manual 'resubmit -> --restart-from last' recovery.
    #
    # Caveat: --restart-from last needs the last stage intact. A hard OOM/timeout
    # mid-write can corrupt it; SPAdes then errors or falls back to an earlier
    # clean stage. Robust against node death / preemption / cancellation.
    if [ -f "\$SPADES_DIR/params.txt" ]; then
        echo "[\$(date)] Existing SPAdes state found in \$SPADES_DIR - resuming (--restart-from last)"
        spades.py \\
            --restart-from last \\
            -o "\$SPADES_DIR" \\
            --threads ${task.cpus} \\
            --memory ${spades_mem}
    else
        echo "[\$(date)] No prior state - starting fresh co-assembly"
        spades.py \\
            --metaviral \\
            --only-assembler \\
            ${r1_args} \\
            ${r2_args} \\
            -o "\$SPADES_DIR" \\
            --threads ${task.cpus} \\
            --memory ${spades_mem} \\
            -k ${params.spades_kmers}
    fi
    echo "[\$(date)] Co-assembly finished"

    # --- Stage real outputs back into the Nextflow work dir --------------------
    mkdir -p coassembly
    cp "\$SPADES_DIR/contigs.fasta" coassembly/contigs.fasta
    cp "\$SPADES_DIR/spades.log"    coassembly/spades.log

    # Quick stats
    if [ -s coassembly/contigs.fasta ]; then
        NCONTIGS=\$(grep -c '^>' coassembly/contigs.fasta || true)
        echo "[\$(date)] Co-assembly contigs: \${NCONTIGS}"
    else
        echo "[\$(date)] WARNING: contigs.fasta missing/empty - check \$SPADES_DIR/spades.log" >&2
        exit 1
    fi
    """

    stub:
    def state_dir = "${params.spades_workdir}/${workflow.sessionId}"
    """
    mkdir -p ${state_dir}
    printf ">NODE_1\\nACGTACGT\\n" > ${state_dir}/contigs.fasta
    echo "stub spades log" > ${state_dir}/spades.log
    touch ${state_dir}/params.txt
    mkdir -p coassembly
    cp ${state_dir}/contigs.fasta coassembly/contigs.fasta
    cp ${state_dir}/spades.log coassembly/spades.log
    """
}
