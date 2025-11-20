#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
from Bio import SeqIO

def find_gaps(sequence):
    gaps = []
    in_gap = False
    gap_start = 0
    for i, base in enumerate(sequence):
        if base == 'N':
            if not in_gap:
                in_gap = True
                gap_start = i
        else:
            if in_gap:
                in_gap = False
                gap_end = i
                gaps.append((gap_start, gap_end))
    if in_gap:
        gaps.append((gap_start, len(sequence)))
    return gaps

def main():
    parser = argparse.ArgumentParser(description="Identify gaps in genome and output in specific format")
    parser.add_argument("-f", "--fasta", required=True, help="Input FASTA file")
    parser.add_argument("-o", "--output", required=True, help="Output file")
    
    args = parser.parse_args()
    fasta_file = args.fasta
    output_file = args.output

    with open(output_file, 'w') as out_f:
        for record in SeqIO.parse(fasta_file, "fasta"):
            chrom = record.id
            sequence = str(record.seq)
            gaps = find_gaps(sequence)
            for i, (gap_start, gap_end) in enumerate(gaps, start=1):
                gap_size = gap_end - gap_start
                out_f.write(f"{chrom}\t.\tgap\t{gap_start + 1}\t{gap_end}\t.\t.\t.\tName=gap{i};size={gap_size}\n")

if __name__ == "__main__":
    main()
