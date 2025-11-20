GENOME=/path/to/genome.fa
OUT=repeat_annot
THREADS=32
mkdir -p ${OUT}/{01_trf,02_edta,03_lib,04_mask,05_tracks,06_stats,logs}

#########TRF
# 1.1 RUN TRF
trf ${GENOME} 2 7 7 80 10 50 500 -h -ngs > ${OUT}/logs/trf.log 2>&1

# 1.2 TRF .dat
TRFDAT=$(dirname ${GENOME})/$(basename ${GENOME}).2.7.7.80.10.50.500.dat
cp -f ${TRFDAT} ${OUT}/01_trf/trf.dat

# 1.3 .dat to BED
awk '
  BEGIN{OFS="\t"}
  /^Sequence:/ {seq=$2; next}
  /^[0-9]/ {start=$1; end=$2; period=$3; copy=$4;
    print seq, start-1, end, "TRF_period="period";copy="copy, 0, "+"}
' ${OUT}/01_trf/trf.dat > ${OUT}/01_trf/trf.raw.bed

# 1.4 merge TR
bedtools sort -i ${OUT}/01_trf/trf.raw.bed \
| bedtools merge -i - -s -c 4,5,6 -o collapse,mean,distinct > ${OUT}/01_trf/trf.merged.bed

# 1.5 export TR FASTA
awk '
  BEGIN{OFS="\t"}
  /^Sequence:/ {seq=$2; next}
  /^[0-9]/ {start=$1; end=$2; period=$3; copy=$4; motif=$14;
    id=seq":"start"-"end"|"period"bp|copy"x"copy;
    print ">"id"\n"motif}
' ${OUT}/01_trf/trf.dat > ${OUT}/01_trf/trf_motifs.fa

#########EDTA
EDTA.pl --genome ${GENOME} \
        --step all \
        --sensitive 1 \
        --anno 0 \
        --threads ${THREADS} \
        --species others \
        1> ${OUT}/logs/edta.log 2>&1

# copy TE library of EDTA
cp -f $(ls *.mod.EDTA.TElib.fa | head -n1) ${OUT}/02_edta/EDTA.lib.fa

##########repeat library
cat ${OUT}/01_trf/trf_motifs.fa ${OUT}/02_edta/EDTA.lib.fa > ${OUT}/03_lib/merged.raw.fa

# 3.1 Deduplication (95%)​
cd-hit-est -i ${OUT}/03_lib/merged.raw.fa \
           -o ${OUT}/03_lib/merged.cdhit95.fa \
           -c 0.95 -n 8 -T ${THREADS} -M 0 > ${OUT}/logs/cdhit_est.log 2>&1

# 3.2 merge Repbase/Dfam
cp -f ${OUT}/03_lib/merged.cdhit95.fa ${OUT}/03_lib/species_repeat_lib.pre.fa

#########RepeatMasker
mkdir -p ${OUT}/04_mask
cp -f ${GENOME} ${OUT}/04_mask/genome.fa
cp -f ${OUT}/03_lib/species_repeat_lib.fa ${OUT}/04_mask/custom.lib.fa

RepeatMasker -pa ${THREADS} -e rmblast \
  -s -nolow -no_is -norna -xsmall \
  -lib ${OUT}/04_mask/custom.lib.fa \
  ${OUT}/04_mask/genome.fa \
  > ${OUT}/logs/repeatmasker.log 2>&1

#########merge gff
mkdir -p ${OUT}/05_tracks

# 6.1 TR 轨道
bedtools sort -i ${OUT}/01_trf/trf.merged.bed > ${OUT}/05_tracks/TRF.bed

# 6.2 RepeatMasker .out to BED
awk '
  BEGIN{OFS="\t"}
  NR>3 && $5!="" {
    q=$5; s=$6; e=$7; strand=$9; fam=$10;
    gsub(/\(/,"",s); gsub(/\)/,"",e);
    if (strand=="C"){ strand="-"} else {strand="+"}
    print q, s-1, e, fam, 0, strand
  }' ${OUT}/04_mask/genome.fa.out \
| bedtools sort -i - > ${OUT}/05_tracks/TE.bed

# 6.3 merge TE
bedtools merge -i ${OUT}/05_tracks/TE.bed -s -c 4,5,6 -o distinct,mean,distinct \
  > ${OUT}/05_tracks/TE.merged.bed



#########stats
mkdir -p ${OUT}/06_stats

# 7.1 RepeatMasker
if command -v buildSummary.pl >/dev/null 2>&1; then
  buildSummary.pl ${OUT}/04_mask/genome.fa.out > ${OUT}/06_stats/RepeatMasker.summary.txt
fi

# 7.2 TE calss
awk '
  BEGIN{FS=OFS="\t"}
  {split($4,a,"/"); cls=a[1]; if(cls=="") cls="UNK"; len=$3-$2; sum[cls]+=len; tot+=len}
  END{for(c in sum){printf "%s\t%.3f\n", c, (sum[c]/tot)*100}}
' ${OUT}/05_tracks/TE.bed | sort -k2,2nr > ${OUT}/06_stats/TE_class_proportion.tsv

# 7.3 coverage
GEN_SIZE=$(awk '/^>/{if (NR>1) print len; len=0; next} {len+=length($0)} END{print len}' ${OUT}/04_mask/genome.fa)
TR_COV=$(awk '{sum+=$3-$2} END{print sum}' ${OUT}/05_tracks/TRF.bed)
TE_COV=$(awk '{sum+=$3-$2} END{print sum}' ${OUT}/05_tracks/TE.bed)
python3 - <<EOF > ${OUT}/06_stats/coverage_summary.tsv
gen=${GEN_SIZE}; tr=${TR_COV}; te=${TE_COV}
print(f"Total_genome_bp\t{gen}")
print(f"TR_covered_bp\t{tr}")
print(f"TE_covered_bp\t{te}")
print(f"TR_coverage(%)\t{tr*100/gen:.3f}")
print(f"TE_coverage(%)\t{te*100/gen:.3f}")
EOF

