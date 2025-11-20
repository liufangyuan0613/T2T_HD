#!/bin/bash
# 用法: bash perchr_cen_gc.sh gc_win.bed donkey_cenregion.bed

awk '$4=="gc_ratio"' "$1" > gc_ratio_win.bed
bedtools intersect -a gc_ratio_win.bed -b "$2" -wa | \
awk '{chr=$1; gc=$5; sum[chr]+=gc; n[chr]++} END{for(c in sum) printf "%s\t%.4f\n", c, sum[c]/n[c]}'

