#!/bin/bash
# 用法: sh filter_sv_by_type_and_length.sh <MIN_LENGTH> <SVTYPE> <input.bed> <output.bed>
# 例子: sh filter_sv_by_type_and_length.sh 100 DEL input.bed output.bed

if [ $# -ne 4 ]; then
  echo "Usage: sh $0 <MIN_LENGTH> <SVTYPE> <input.bed> <output.bed>"
  exit 1
fi

MINLEN=$1
SVTYPE=$2
INFILE=$3
OUTFILE=$4

echo "chr\tstart\tend\tlength" > "$OUTFILE"
awk -v N="$MINLEN" -v SV="$SVTYPE" '$5==SV && ($3-$2)>N {print $1"\t"$2"\t"$3"\t"($3-$2)}' "$INFILE" >> "$OUTFILE"
