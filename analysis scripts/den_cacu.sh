#!/bin/bash

# 用法: ./te_window_density.sh window.bed te.bed output.bed

window_bed="$1"
te_bed="$2"
output_bed="$3"

# 1. 计算overlap
bedtools intersect -a "$window_bed" -b "$te_bed" -wa -wb |
# 2. 统计每窗口每类型总覆盖长度，筛选>20kb，输出密度
awk '
{
    # window: $1 $2 $3; te: $5 $6 $7
    os = ($2 > $5 ? $2 : $5)
    oe = ($3 < $6 ? $3 : $6)
    len = oe - os
    if (len > 0)
        cov[$1"\t"$2"\t"$3"\t"$7] += len
}
END {
    for (key in cov) {
        if (cov[key] > 1) {
            print key, cov[key]/1000
        }
    }
}
' OFS="\t" > "$output_bed"
