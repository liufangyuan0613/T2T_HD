WORK=sv_pav
THREADS=12
mkdir -p ${WORK}/{ref,query,logs,results}

cp /path/to/donkey_T2T.fa  ${WORK}/ref/donkey_T2T.fa     
cp /path/to/horse_T2T.fa   ${WORK}/query/horse_T2T.fa     

samtools faidx ${WORK}/ref/donkey_T2T.fa
samtools faidx ${WORK}/query/horse_T2T.fa

PAV_IMG="library://becklab/pav/pav:latest"

export SINGULARITY_CACHEDIR=${WORK}/.singularity_cache
mkdir -p "${SINGULARITY_CACHEDIR}"


singularity run --bind "$(pwd):$(pwd)" ${PAV_IMG} \
  --ref ${WORK}/ref/donkey_v3.fa \
  --query ${WORK}/query/horse_v3.fa \
  --out ${WORK}/results/pav_run \
  -c ${THREADS} --nt \
  --filter 'nr::exact:ro(0.5):szro(0.5,200):match' \
  >  ${WORK}/logs/pav.stdout.log 2> ${WORK}/logs/pav.stderr.log

SV_BEDPE=${WORK}/results/pav_run/variants.bedpe
awk 'BEGIN{OFS="\t"} $10=="INS" || $10=="DEL" || $10=="INV"{print}' \
  ${SV_BEDPE} > ${WORK}/results/pav_run/variants.INS_DEL_INV.bedpe

singularity exec --bind "$(pwd):$(pwd)" ${PAV_IMG} \
  pav convert \
  --in ${WORK}/results/pav_run/variants.INS_DEL_INV.bedpe \
  --to vcf \
  --ref ${WORK}/ref/donkey_v3.fa \
  --out ${WORK}/results/pav_run/variants.INS_DEL_INV.vcf \
  > ${WORK}/logs/pav.convert.log 2>&1 || true

bgzip -f ${WORK}/results/pav_run/variants.INS_DEL_INV.vcf
tabix -f ${WORK}/results/pav_run/variants.INS_DEL_INV.vcf.gz

awk '{cnt[$10]++} END{for(k in cnt) print k,cnt[k]}' \
  ${WORK}/results/pav_run/variants.INS_DEL_INV.bedpe \
  | sort -k2,2nr > ${WORK}/results/pav_run/type_counts.txt


awk 'BEGIN{OFS="\t"} {len=$3-$2; print $10,len}' \
  ${WORK}/results/pav_run/variants.INS_DEL_INV.bedpe \
  > ${WORK}/results/pav_run/type_length.tsv
