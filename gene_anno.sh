#!/usr/bin/env bash
set -euo pipefail

# ========= workdir =========
GENOME=/path/to/genome.fa                
REF_FA=/path/to/TB-T2T.fa                 
REF_GFF=/path/to/TB-T2T.gff3                 
TX_FA=/path/to/transcripts.fa             
LINEAGE=mammalia_odb10                   
THREADS=32
OUT=annot_work
mkdir -p ${OUT}/{00_data,01_annevo,02_liftoff,03_gmap,04_busco,05_merge,logs}
ln -sf $(readlink -f ${GENOME}) ${OUT}/00_data/genome.fa

# ========= 1) run ANNEVO（v2.0）=========
echo "[STEP 1] ANNEVO ..."
annevo \
  --genome ${OUT}/00_data/genome.fa \
  --outdir ${OUT}/01_annevo \
  --threads ${THREADS} \
  > ${OUT}/logs/annevo.log 2>&1
cp ${OUT}/01_annevo/*.gff3 ${OUT}/01_annevo/annevo.gff3

# ========= 2) run Liftoff（v1.6.3）=========
echo "[STEP 2] Liftoff ..."
liftoff \
  -g ${REF_GFF} \
  -o ${OUT}/02_liftoff/liftoff.gff3 \
  -p ${THREADS} \
  ${OUT}/00_data/genome.fa \
  ${REF_FA} \
  > ${OUT}/logs/liftoff.log 2>&1

# ========= 3) run GMAP=========
echo "[STEP 3] GMAP ..."
GMAPDB=${OUT}/03_gmap/gmapdb
mkdir -p ${GMAPDB}
gmap_build -D ${GMAPDB} -d targetDB ${OUT}/00_data/genome.fa \
  > ${OUT}/logs/gmap_build.log 2>&1

# -f gff3_gene 
gmap -D ${GMAPDB} -d targetDB \
     -f gff3_gene \
     -t ${THREADS} \
     ${TX_FA} > ${OUT}/03_gmap/gmap_raw.gff3 2> ${OUT}/logs/gmap.log

awk 'BEGIN{FS=OFS="\t"} $3=="mRNA" || $3=="exon" || $3=="CDS" || $1 ~ /^#/ {print}' \
  ${OUT}/03_gmap/gmap_raw.gff3 > ${OUT}/03_gmap/gmap.gff3

# ========= 4) BUSCO =========
echo "[STEP 4] BUSCO evaluation ..."

for SRC in annevo liftoff gmap; do
  GFF=${OUT}/01_annevo/annevo.gff3
  [[ $SRC == "liftoff" ]] && GFF=${OUT}/02_liftoff/liftoff.gff3
  [[ $SRC == "gmap"    ]] && GFF=${OUT}/03_gmap/gmap.gff3

  mkdir -p ${OUT}/04_busco/${SRC}
  gffread ${GFF} -g ${OUT}/00_data/genome.fa -y ${OUT}/04_busco/${SRC}/${SRC}.pep.fa -x ${OUT}/04_busco/${SRC}/${SRC}.cds.fa \
    > ${OUT}/logs/gffread_${SRC}.log 2>&1 || true

  busco -i ${OUT}/04_busco/${SRC}/${SRC}.pep.fa \
        -l ${LINEAGE} \
        -m proteins \
        -o ${SRC}_busco \
        -c ${THREADS} \
        --out_path ${OUT}/04_busco/${SRC} \
        > ${OUT}/logs/busco_${SRC}.log 2>&1 || true
done

echo "[INFO] BUSCO short summaries:"
grep -H "C:" ${OUT}/04_busco/*/short_summary*.txt || true

# ========= 5) merge ANNEVO Liftoff and GMAP =========
echo "[STEP 5] Coordinate-based merge (ANNEVO primary) ..."

# 5.1 trans GFF3 to “gene-level BED” 
python3 - <<'PY'
import sys,re
from collections import defaultdict
def to_gene_records(gff, bed):
    genes = {}                  # gene_id -> (chr, strand, start, end)
    mrna2gene = {}
    exons = defaultdict(list)   # model_id -> list of (start,end)
    strands = {}
    with open(gff) as fh:
        for line in fh:
            if line.startswith('#'): continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9: continue
            chrom,src,typ,start,end,score,strand,phase,attr = f
            start,end = int(start),int(end)
            # 解析 ID/Parent
            m_id = re.search(r'ID=([^;]+)', attr)
            m_pa = re.search(r'Parent=([^;]+)', attr)
            _id = m_id.group(1) if m_id else None
            parent = m_pa.group(1) if m_pa else None
            if typ == 'gene' and _id:
                genes[_id] = [chrom,strand,start,end]
            elif typ in ('mRNA','transcript') and _id:
                mrna2gene[_id] = parent if parent else _id
                strands[_id] = strand
                exons[_id].append((start,end))
            elif typ in ('exon','CDS') and parent:
                strands[parent] = strand
                exons[parent].append((start,end))
    # 将 mRNA 聚合为 gene 级别（若 gene 缺失则以 mRNA 聚合）
    out=[]
    if genes:
        # 若有 gene 特征，直接输出 gene；否则用 mRNA 外包围
        # 但仍需确保 gene 缺失时用 mRNA 聚合
        pass
    # 优先输出 gene；对缺 gene 的，用 mRNA 作 gene
    have_gene_ids=set(genes.keys())
    for gid,(chrom,strand,start,end) in genes.items():
        out.append((chrom,start-1,end,gid,strand))
    for mid,exs in exons.items():
        gid = mrna2gene.get(mid, mid)
        if gid in have_gene_ids: 
            continue
        s = min(s for s,_ in exs); e = max(e for _,e in exs)
        chrom = genes.get(gid,[None,None,None,None])[0] or chrom
        strand = strands.get(mid,'+')
        out.append((chrom,s-1,e,gid,strand))
    with open(bed,'w') as fo:
        for chrom,s,e,gid,strand in out:
            if chrom is None: continue
            fo.write(f"{chrom}\t{s}\t{e}\t{gid}\t0\t{strand}\n")

to_gene_records(sys.argv[1], sys.argv[2])
PY
#  BED
python3 - "$OUT/01_annevo/annevo.gff3" "$OUT/05_merge/annevo.genes.bed"
python3 - "$OUT/02_liftoff/liftoff.gff3" "$OUT/05_merge/liftoff.genes.bed"
python3 - "$OUT/03_gmap/gmap.gff3"      "$OUT/05_merge/gmap.genes.bed"

# 5.2  Liftoff/GMAP and ANNEVO  “≥50% 
bedtools intersect -s -r -f 0.5 -wa -wb \
  -a ${OUT}/02_liftoff/liftoff.genes.bed \
  -b ${OUT}/05_merge/annevo.genes.bed \
  > ${OUT}/05_merge/liftoff.overlaps.tsv || true

bedtools intersect -s -r -f 0.5 -wa -wb \
  -a ${OUT}/03_gmap/gmap.genes.bed \
  -b ${OUT}/05_merge/annevo.genes.bed \
  > ${OUT}/05_merge/gmap.overlaps.tsv || true

# 5.3  novle gene frpm Liftoff/GMAP 
cut -f4 ${OUT}/02_liftoff/liftoff.genes.bed | sort -u > ${OUT}/05_merge/liftoff.all.ids
cut -f4 ${OUT}/03_gmap/gmap.genes.bed    | sort -u > ${OUT}/05_merge/gmap.all.ids
awk '{print $4}' ${OUT}/05_merge/liftoff.overlaps.tsv | sort -u > ${OUT}/05_merge/liftoff.hit.ids
awk '{print $4}' ${OUT}/05_merge/gmap.overlaps.tsv   | sort -u > ${OUT}/05_merge/gmap.hit.ids
comm -23 ${OUT}/05_merge/liftoff.all.ids ${OUT}/05_merge/liftoff.hit.ids > ${OUT}/05_merge/liftoff.unique.ids
comm -23 ${OUT}/05_merge/gmap.all.ids    ${OUT}/05_merge/gmap.hit.ids    > ${OUT}/05_merge/gmap.unique.ids

# 5.4 merge ANNEVO 
awk -v OFS="\t" 'BEGIN{while((getline<"'${OUT}/05_merge/liftoff.unique.ids'")>0) keep[$1]=1}
  /^#/ {print; next}
  $9~/(^|;)ID=/ {
    match($9,/ID=([^;]+)/,m); id=m[1];
    if(keep[id]){ gsub(/ID=[^;]+/,"ID=LIFT_"id,$9); print}
    else{
      # 关联子层级（Parent）也要重命名；简单处理：仅在 keep 集中才输出
      match($9,/Parent=([^;]+)/,p)
      if(p[1] && keep[p[1]]){ gsub(/Parent=[^;]+/,"Parent=LIFT_"p[1],$9); print}
    }
  }' ${OUT}/02_liftoff/liftoff.gff3 > ${OUT}/05_merge/liftoff.unique.gff3

awk -v OFS="\t" 'BEGIN{while((getline<"'${OUT}/05_merge/gmap.unique.ids'")>0) keep[$1]=1}
  /^#/ {print; next}
  $9~/(^|;)ID=/ {
    match($9,/ID=([^;]+)/,m); id=m[1];
    if(keep[id]){ gsub(/ID=[^;]+/,"ID=GMAP_"id,$9); print}
    else{
      match($9,/Parent=([^;]+)/,p)
      if(p[1] && keep[p[1]]){ gsub(/Parent=[^;]+/,"Parent=GMAP_"p[1],$9); print}
    }
  }' ${OUT}/03_gmap/gmap.gff3 > ${OUT}/05_merge/gmap.unique.gff3

# 5.5 finally merge
cat ${OUT}/01_annevo/annevo.gff3 \
    ${OUT}/05_merge/liftoff.unique.gff3 \
    ${OUT}/05_merge/gmap.unique.gff3 \
    > ${OUT}/05_merge/final_merged.raw.gff3

#####sort
awk 'BEGIN{FS=OFS="\t"} /^#/ {print; next} {print | "sort -k1,1 -k4,4n"}' \
  ${OUT}/05_merge/final_merged.raw.gff3 > ${OUT}/05_merge/final_merged.gff3

echo "[DONE] Final annotation: ${OUT}/05_merge/final_merged.gff3"
