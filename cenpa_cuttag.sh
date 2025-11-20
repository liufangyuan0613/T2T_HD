WORK=cuttag
GENOME=path/to/species_T2T.fa         
BOWTIE2_IDX=${WORK}/ref/bt2/index     
THREADS=16


SAMPLES=("CENPA_rep1" "CENPA_rep2")   
CONTROLS=("IgG_rep1" "IgG_rep2")      
RAW=raw_fastq
TRIM=${WORK}/01_trim
MAP=${WORK}/02_map
BW=${WORK}/03_bigwig
PEAK=${WORK}/04_peak
QC=${WORK}/00_qc


mkdir -p ${WORK}/ref ${TRIM} ${MAP} ${BW} ${PEAK} ${QC} logs


bowtie2-build ${GENOME} ${BOWTIE2_IDX} 

for i in "${!SAMPLES[@]}"; do
  for NAME in "${SAMPLES[$i]}" "${CONTROLS[$i]}"; do
    R1=${RAW}/${NAME}_R1.fastq.gz
    R2=${RAW}/${NAME}_R2.fastq.gz
    fastp -i ${R1} -I ${R2} \
          -o ${TRIM}/${NAME}_R1.fq.gz \
          -O ${TRIM}/${NAME}_R2.fq.gz \
          -w ${THREADS} -q 20 -u 30 -l 30 \
          -h ${QC}/${NAME}.fastp.html -j ${QC}/${NAME}.fastp.json \
          > logs/${NAME}.fastp.log 2>&1
  done
done

for i in "${!SAMPLES[@]}"; do
  for NAME in "${SAMPLES[$i]}" "${CONTROLS[$i]}"; do
    bowtie2 -x ${BOWTIE2_IDX} \
      -1 ${TRIM}/${NAME}_R1.fq.gz -2 ${TRIM}/${NAME}_R2.fq.gz \
      --very-sensitive-local --no-mixed --no-discordant -X 700 \
      -p ${THREADS} \
    | samtools view -@ ${THREADS} -bS - \
    | samtools sort -@ ${THREADS} -n -o ${MAP}/${NAME}.namesort.bam -
    samtools fixmate -@ ${THREADS} -m ${MAP}/${NAME}.namesort.bam ${MAP}/${NAME}.fixmate.bam
    samtools sort    -@ ${THREADS} -o ${MAP}/${NAME}.coordsort.bam ${MAP}/${NAME}.fixmate.bam
    samtools markdup -@ ${THREADS} -r ${MAP}/${NAME}.coordsort.bam ${MAP}/${NAME}.dedup.bam
    samtools index   -@ ${THREADS} ${MAP}/${NAME}.dedup.bam
    samtools view -@ ${THREADS} -b \
      -f 2 -q 10 -F 256 -F 2048 -F 512 \
      ${MAP}/${NAME}.dedup.bam > ${MAP}/${NAME}.filtered.bam
    samtools index -@ ${THREADS} ${MAP}/${NAME}.filtered.bam
  done
done


for i in "${!SAMPLES[@]}"; do
  NAME=${SAMPLES[$i]}
  CTRL=${CONTROLS[$i]}

  bamCoverage -b ${MAP}/${NAME}.filtered.bam \
    -o ${BW}/${NAME}.CPM.bw \
    --normalizeUsing CPM --binSize 25 \
    --centerReads --extendReads \
    -p ${THREADS} > logs/${NAME}.bamCoverage.log 2>&1

  bamCoverage -b ${MAP}/${CTRL}.filtered.bam \
    -o ${BW}/${CTRL}.CPM.bw \
    --normalizeUsing CPM --binSize 25 \
    --centerReads --extendReads \
    -p ${THREADS} > logs/${CTRL}.bamCoverage.log 2>&1
  bigwigCompare -b1 ${BW}/${NAME}.CPM.bw -b2 ${BW}/${CTRL}.CPM.bw \
    --operation log2 --skipNonCoveredRegions \
    -o ${BW}/${NAME}_vs_${CTRL}.log2.bw \
    -p ${THREADS} > logs/${NAME}_vs_${CTRL}.bigwigCompare.log 2>&1
done


GEFF=2.6e9  

for i in "${!SAMPLES[@]}"; do
  NAME=${SAMPLES[$i]}
  CTRL=${CONTROLS[$i]}
  macs2 callpeak -t ${MAP}/${NAME}.filtered.bam \
                 -c ${MAP}/${CTRL}.filtered.bam \
                 -f BAMPE -g ${GEFF} \
                 --nomodel --keep-dup all --extsize 200 \
                 -q 0.01 \
                 -n ${NAME}_vs_${CTRL} \
                 --outdir ${PEAK}/${NAME} \
                 > logs/${NAME}.macs2.narrow.log 2>&1
  macs2 callpeak -t ${MAP}/${CTRL}.filtered.bam \
                 -f BAMPE -g ${GEFF} \
                 --nomodel --keep-dup all --extsize 200 \
                 -q 0.01 \
                 -n ${CTRL}_only \
                 --outdir ${PEAK}/${NAME} \
                 > logs/${CTRL}.macs2.narrow.log 2>&1
  bedtools intersect -v \
    -a ${PEAK}/${NAME}/${NAME}_vs_${CTRL}_peaks.narrowPeak \
    -b ${PEAK}/${NAME}/${CTRL}_only_peaks.narrowPeak \
    > ${PEAK}/${NAME}/${NAME}_vs_${CTRL}.IgGfiltered.narrowPeak
  macs2 callpeak -t ${MAP}/${NAME}.filtered.bam \
                 -c ${MAP}/${CTRL}.filtered.bam \
                 -f BAMPE -g ${GEFF} \
                 --broad --broad-cutoff 0.1 \
                 --nomodel --keep-dup all --extsize 200 \
                 -n ${NAME}_vs_${CTRL}_broad \
                 --outdir ${PEAK}/${NAME} \
                 > logs/${NAME}.macs2.broad.log 2>&1
done


for i in "${!SAMPLES[@]}"; do
  NAME=${SAMPLES[$i]}
  CTRL=${CONTROLS[$i]}
  LOG2BW=${BW}/${NAME}_vs_${CTRL}.log2.bw
  PEAK_IN=${PEAK}/${NAME}/${NAME}_vs_${CTRL}.IgGfiltered.narrowPeak
  OUTNPZ=${PEAK}/${NAME}/${NAME}_vs_${CTRL}.log2_over_peaks.npz
  OUTTSV=${PEAK}/${NAME}/${NAME}_vs_${CTRL}.log2_over_peaks.tsv
  multiBigwigSummary BED-file \
    --bwfiles ${LOG2BW} \
    --BED ${PEAK_IN} \
    --outRawCounts ${OUTTSV} \
    -out ${OUTNPZ} -p ${THREADS} > logs/${NAME}.mbs.log 2>&1
  awk 'BEGIN{OFS="\t"} NR>1 && $NF>0 {print $2,$3,$4,$1,$NF,"."}' ${OUTTSV} \
    > ${PEAK}/${NAME}/${NAME}_final_positiveLog2_peaks.bed
done

