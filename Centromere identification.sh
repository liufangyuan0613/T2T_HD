GENOME=path/to/T2T_genome.fa                
CENPA_BED=path/to/CENPA_CUTTag_peaks.bed     
OUT=centromere_annot
THREADS=32
mkdir -p ${OUT}/{01_predict,02_sat_blast,03_anchor,04_trf,05_bsl,06_sfc,07_dotplot,logs}


cat 37cen_221bp.fa 2PI_23bp.fa > ${OUT}/02_sat_blast/satellites.fa 

# 1.1 quarTeT 
quarTeT CentroMiner \
  -i ${GENOME}.mod \
  -r 2 \
  -t 16 \
  --TE ${GENOME}.mod.EDTA.TEanno.gff3  \


# 1.2 TRASH 
TRASH_run.sh \
  ${GENOME} \
  --o ${OUT}/01_predict/trash \

####

cat quartet_predicted_centromeres.bed \
    TRASH_predicted_centromeres.bed \
  | bedtools sort -i - \
  | bedtools merge -i - > ${OUT}/01_predict/cen_pred.union.bed


makeblastdb -in ${GENOME} -dbtype nucl -out ${OUT}/02_sat_blast/genome_db

# 2.1 221 bp  blastn 
blastn -task blastn \
  -query ${OUT}/02_sat_blast/satellites.fa \
  -db ${OUT}/02_sat_blast/genome_db \
  -evalue 1e-10 -word_size 11 -perc_identity 80 \
  -outfmt '6 qseqid sseqid sstart send pident length bitscore evalue' \
  -num_threads ${THREADS} \
  > ${OUT}/02_sat_blast/monomer_hits.tsv

# 2.2  BED
awk 'BEGIN{OFS="\t"}
{
  chr=$2; s=$3; e=$4; if(s>e){t=s;s=e;e=t; strand="-"}else{strand="+"}
  print chr, s-1, e, $1"|pid=" $5"|len=" $6, 0, strand
}' ${OUT}/02_sat_blast/monomer_hits.tsv \
| bedtools sort -i - \
> ${OUT}/02_sat_blast/monomer_hits.bed

# 2.3 merge
bedtools merge -i ${OUT}/02_sat_blast/monomer_hits.bed -s -c 4,5,6 -o collapse,mean,distinct \
  > ${OUT}/02_sat_blast/monomer_hits.merged.bed

# 3.1 
bedtools intersect -a ${OUT}/01_predict/cen_pred.union.bed \
                   -b ${OUT}/02_sat_blast/monomer_hits.merged.bed \
                   -wa -u \
  > ${OUT}/03_anchor/candidates_pred_x_sat.bed

# 3.2 CENP-A
bedtools intersect -a ${OUT}/03_anchor/candidates_pred_x_sat.bed \
                   -b ${CENPA_BED} \
                   -wa -u \
  > ${OUT}/03_anchor/anchored_centromeres.bed

# 3.3  SFC
bedtools intersect -a ${CENPA_BED} \
                   -b ${OUT}/02_sat_blast/monomer_hits.merged.bed \
                   -v \
  > ${OUT}/03_anchor/SFC_candidates_from_CENPA.bed

# 4.1 expand 
awk 'BEGIN{OFS="\t"} {s=$2-50000; if(s<0)s=0; e=$3+50000; print $1,s,e}' \
  ${OUT}/03_anchor/anchored_centromeres.bed \
  > ${OUT}/04_trf/anchored_centromeres.pad50k.bed

# 4.2 seq
bedtools getfasta -fi ${GENOME} -bed ${OUT}/04_trf/anchored_centromeres.pad50k.bed \
  -fo ${OUT}/04_trf/anchored_centromeres.pad50k.fa

# 4.3 run TRF
trf ${OUT}/04_trf/anchored_centromeres.pad50k.fa 2 7 7 80 10 50 500 -h -ngs \
  > ${OUT}/logs/trf_centromere.log 2>&1

# 4.4 TRF .dat
TRF_DAT=${OUT}/04_trf/anchored_centromeres.pad50k.fa.2.7.7.80.10.50.500.dat
awk '
  BEGIN{OFS="\t"}
  /^Sequence:/ {seq=$2; next}
  /^[0-9]/ {start=$1; end=$2; period=$3; copy=$4; motif=$14;
    print seq, start, end, period, copy, motif
  }' ${TRF_DAT} > ${OUT}/04_trf/trf_hits.tsv

# 4.5  motif
awk 'BEGIN{OFS="\t"} {print ">"$1":"$2"-"$3"|period=" $4 "|copy=" $5 "\n" $6}' \
  ${OUT}/04_trf/trf_hits.tsv > ${OUT}/04_trf/trf_motifs.fa

# 5.1 BSLtool 
buildSatelliteLibrary.py \
  -i ${OUT}/05_bsl/trf_motifs.fa.bed \
  -g ${GENOME} \
  -o ${OUT}/05_bsl/cluster_out \
  -th 4 


# 6.1 
awk 'BEGIN{OFS="\t"} {s=$2-50000; if(s<0)s=0; e=$3+50000; print $1,s,e}' \
  ${OUT}/03_anchor/SFC_candidates_from_CENPA.bed \
  > ${OUT}/06_sfc/SFC.pad50k.bed

bedtools getfasta -fi ${GENOME} -bed ${OUT}/06_sfc/SFC.pad50k.bed \
  -fo ${OUT}/06_sfc/SFC.pad50k.fa

# 6.2 TRF
trf ${OUT}/06_sfc/SFC.pad50k.fa 2 7 7 80 10 50 500 -h -ngs \
  > ${OUT}/logs/trf_sfc.log 2>&1

TRF_DAT_SFC=${OUT}/06_sfc/SFC.pad50k.fa.2.7.7.80.10.50.500.dat
# 6.3 copy number > 10 
awk '
  BEGIN{OFS="\t"}
  /^Sequence:/ {seq=$2; next}
  /^[0-9]/ && $4>10 {start=$1; end=$2; period=$3; copy=$4; motif=$14;
    print seq, start, end, period, copy, motif
  }' ${TRF_DAT_SFC} > ${OUT}/06_sfc/SFC_TRF.copygt10.tsv
