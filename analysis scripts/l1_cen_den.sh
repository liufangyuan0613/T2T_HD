#!/bin/bash

if [ $# -ne 3 ]; then
  echo "Usage: $0 LINE_L1.bed donkey_cenregion.bed output.txt"
  exit 1
fi

L1BED="$1"
CENBED="$2"
OUTFILE="$3"

awk -v OFS="\t" '{print $1, $2, $3}' "$L1BED" > tmp_l1_simple.bed

echo -e "chr\tL1_density" > "$OUTFILE"

while IFS=$'\t' read -r chr start end; do
  # 去除所有字段中的回车符
  chr=$(echo "$chr" | tr -d '\r')
  start=$(echo "$start" | tr -d '\r')
  end=$(echo "$end" | tr -d '\r')
  [ -z "$chr" ] && continue
  region_len=$((end - start))
  echo -e "$chr\t$start\t$end" > tmp_cen_region.bed
  count=$(bedtools intersect -a tmp_l1_simple.bed -b tmp_cen_region.bed -u | wc -l)
  if [ "$region_len" -eq 0 ]; then
    density="NA"
  else
    density=$(awk -v c="$count" -v l="$region_len" 'BEGIN{printf "%.4f", c/(l/1000)}')
  fi
  echo -e "$chr\t$density" >> "$OUTFILE"
done < "$CENBED"

rm tmp_l1_simple.bed tmp_cen_region.bed

