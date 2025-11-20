#!/bin/bash
# Usage: bash gene_density.sh genome.gff window_100kb.bed output.txt

gff=$1
window=$2
output=$3

awk '$3=="gene" {print $1"\t"($4-1)"\t"$5}' $gff > gene.bed
bedtools intersect -c -a $window -b gene.bed | \
  awk 'BEGIN{print "chr\tstart\tend\tgene_count"}{print $0}' > $output
rm gene.bed

