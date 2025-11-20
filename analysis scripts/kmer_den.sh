#!/bin/bash
# Usage: bash kmer_density.sh all_kmer.bed window_100kb.bed output.txt

kmer_bed=$1
window_bed=$2
output=$3

# 提取所有kmer类型
kmer_list=$(cut -f1 $kmer_bed | sort | uniq)

# 输出表头
echo "chr\tstart\tend\tclass\tcount" > $output

# 对每种kmer单独统计
for kmer in $kmer_list
do
  awk -v k="$kmer" '$1==k' $kmer_bed | awk '{OFS="\t"; print $2,$3,$4}' > tmp_${kmer}.bed
  bedtools intersect -c -a $window_bed -b tmp_${kmer}.bed | \
    awk -v k="$kmer" '{OFS="\t"; print $1, $2, $3, k, $4}' >> $output
  rm tmp_${kmer}.bed
done

