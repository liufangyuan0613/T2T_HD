1 Genome assembly
#hifiasm assembles HiFi PacBio
01.hifisam.sh
hifiasm -o donkey -t 30 --ul donkey_ont_100k_sup.pass.fastq.gz --h1 01.donkey_genome/03.hic/donkey_hic_R1.fastq.gz --h2 donkey_hic_R2.fastq.gz donkey_PB_hifi.fasta.gz 2> out.log

#Obtained two haplotypes
cat 02.gfatofa_hap.sh
awk '/^S/{print ">"$2;print $3}' donkey.hic.hap1.p_ctg.gfa > donkey.hap1.fa
awk '/^S/{print ">"$2;print $3}' donkey.hic.hap2.p_ctg.gfa > donkey.hap2.fa

#Evaluate the genome
cat 03.state.sh
python3 StatGenome.py -i donkey.denovo.fa -o donkey.denovo.fa.stat

2 Hi-C data analysis pipelines 
# Chromap 

 01.index.sh
chromap -i -r  donkey.denovo.fa -o donkey.denovo.index

cat 02.chromap.alignment.hic.reads.sh
chromap --preset hic \
	-r donkey.denovo.fa \
	-x donkey.denovo.index \
	--remove-pcr-duplicates \
	-1 donkey_hic_clean_1P.fastq.gz \
	-2 donkey_hic_clean_2P.fastq.gz \
	--SAM \
	-o aligned.sam \
	-t 28

cat 03.sam2bam.sort.sh
samtools view --threads 14 -bh aligned.sam | samtools sort -@ 14 -n > aligned.bam


#YaHS
Generate HiC contact maps
cat 01.index.sh
samtools faidx donkey.denovo.fa

cat 02.yahs.sh
yahs -e GATC --no-contig-ec donkey.denovo.fa aligned.bam


Manual curation with Juicebox (JBAT)

cat 03.juicer.tools.sh
juicer pre -a -o out_JBAT_review yahs.out.bin out_JBAT.FINAL.agp donkey.denovo.fa.fai


cat 04.gap_statistics.sh
python FindGaps.py yahs.out_scaffolds_final.fa >> yahs.out_scaffolds_final.fa.gap.gff3

cat 05.juicer.tools.hic.sh
java -Xmx100G  -jar juicer_tools.1.9.9_jcuda.0.8.jar pre out_JBAT.txt out_JBAT.hic <(echo "assembly 1426796923")

cat 06.juicer.post.sh
juicer post -o out_JBAT out_JBAT.review.assembly out_JBAT.liftover.agp donkey.denovo.fa


cat 06.juicer.post.sh
juicer post -o out_JBAT_review out_JBAT_review1.assembly out_JBAT.liftover.agp donkey.denovo.fa


3.busco 评估
busco -i donkey.denovo.fa -o donkey.denovo.fa_prefix2  -l software/database/eutheria_odb10 -m genome  -f --offline


4.gapcloser
 tgs-gapcloser.sh
source ~/.bashrc
tgsgapcloser \
	--scaff out_JBAT.FINAL.fa \
	--reads donkey_PB_hifi.fasta.gz \
	--output hifi_gapcloser_result2 \
	--ne \
	--tgstype pb \
	--thread 20 \
	--pilon pilon-1.23.jar \
	--java java \
	--samtools samtools \
	 --pilon_mem 500G \
	 --p_round 3 \
	>pipe.log \
	2>pipe.err

