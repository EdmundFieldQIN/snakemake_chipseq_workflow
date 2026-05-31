#!/usr/bin/env python3
"""Calculate effective genome size (sum of A, T, C, G bases, excluding N)."""
import sys
from collections import Counter

def calc_effective_genome_size(fasta_file):
    total = 0
    seq = ""
    with open(fasta_file) as f:
        for line in f:
            if line.startswith(">"):
                if seq:
                    c = Counter(seq.upper())
                    total += c["A"] + c["T"] + c["C"] + c["G"]
                seq = ""
            else:
                seq += line.strip()
        if seq:
            c = Counter(seq.upper())
            total += c["A"] + c["T"] + c["C"] + c["G"]
    return total

if __name__ == "__main__":
    fasta_file = sys.argv[1]
    effective_size = calc_effective_genome_size(fasta_file)
    print(effective_size)
