#!/usr/bin/env python3
"""
extract_seqs.py - Extract sequences from a FASTA file by ID list

Usage:
    extract_seqs.py input.fna ids.txt > output.fna

Arguments:
    input.fna  - Input FASTA file
    ids.txt    - Text file with one sequence ID per line
"""

import sys

def extract_seqs(fasta_path, ids_path):
    # Load IDs to keep
    with open(ids_path) as f:
        keep = set(line.strip() for line in f if line.strip())

    # Parse FASTA and print matching sequences
    found = set()
    write = False
    with open(fasta_path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                seq_id = line[1:].split()[0]  # take ID up to first whitespace
                write = seq_id in keep
                if write:
                    found.add(seq_id)
            if write:
                print(line)

    # Report to stderr so it doesn't pollute stdout/FASTA output
    missing = keep - found
    print(f"Extracted: {len(found)} sequences", file=sys.stderr)
    if missing:
        print(f"Warning: {len(missing)} IDs not found in FASTA:", file=sys.stderr)
        for m in sorted(missing):
            print(f"  {m}", file=sys.stderr)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    extract_seqs(sys.argv[1], sys.argv[2])
