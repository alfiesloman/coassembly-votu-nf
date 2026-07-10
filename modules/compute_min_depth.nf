process COMPUTE_MIN_DEPTH {
    tag "min_depth"
    label 'process_low'

    input:
    path r1s   // all trimmed R1s, collected

    output:
    path "min_depth.txt", emit: depth

    script:
    """
    # Count read pairs in each trimmed R1, emit the minimum across all samples.
    min=""
    for f in ${r1s}; do
        n=\$(( \$(zcat "\$f" | wc -l) / 4 ))
        echo "\$n  \$f" >&2
        if [ -z "\$min" ] || [ "\$n" -lt "\$min" ]; then min=\$n; fi
    done
    echo "\$min" > min_depth.txt
    echo "[\$(date)] Minimum read-pair depth: \$min" >&2
    """

    stub:
    """
    echo 100000 > min_depth.txt
    """
}
