####1.BWA INDEX
cd ../genome_files
nohup bwa index -a is genome.fasta > bwa_index.log &
cd -

####2.BWA MEM
for file in `ls -d ../clean_data/Ss_*`; do out_file=${file%DP*}; out_file=${out_file#../clean_data/}; export a; export b;for file in `ls ../clean_data/$out_file/*_1.clean.fq.gz`;do a=$file; done;for file in `ls ../clean_data/$out_file/*_2.clean.fq.gz`;do b=$file;done;echo "nohup bwa mem -t 4 -M -R \"@RG\tID:$x\tPU:$x\tSM:$x\tPL:ILLUMINA\tLB:$x\"   ../genome_files/genome.fasta $a $b -o "${out_file}.sam" >"${out_file}.sam.log; done >sam.sh   ##>sam.sh指将循环中echo的内容重定向至sam.sh脚本文件中

awk '{print "ls -l  "$10}' sam.sh >z  # $10 
sh z
awk '{print "ls -l  "$11}' sam.sh >z  # $11
sh z
rm z

awk '{if(num==19){num=0;print} else{num++;print $0"\t&"}}' sam.sh >t
mv t sam.sh
echo >> sam.sh
echo "wait" >> sam.sh
echo "echo \"sam.sh for 6 is done\"" >>sam.sh

sh sam.sh >sam.sh.log &
mkdir sam_log
mv *.sam.log sam_log/
cd sam_log
for file in `ls *.sam.log`; do echo "$file"; tail -1 $file; done >sam_check ###Ss_085 reads data error exists
cd ../../cleandata
cp clean_data.md5 clean_data.md5_path
vim clean_data.md5_path ##change path
md5sum -c clean_data.md5_path > clean_data.md5_path_checklog & ##took for one and half hours,all OK
cd -
################################attention: Ss_085.sam is not complete because of the error mentioned before#########################

###3. sam file validate
for file in `ls *.sam`; do x=${file/.sam/}; echo "nohup gatk  ValidateSamFile --INPUT "$file" >"$x".validate.log &"; done >validate.sh
sh validate.sh >validate.sh.log &
mkdir validate_log
mv *.validate.log validate_log/
cd validate_log/
for file in `ls *.validate.log`; do echo "$file"; tail -1 $file; done >validate_check ##normal
cd ..


####4. sam file sort
for file in `ls *.sam`; do x=${file/.sam/}; echo "nohup gatk SortSam -I "$file" -O "$x"_sorted.bam --TMP_DIR "$x".tmp -SO coordinate >"$x"_sorted.bam.log 2>"$x"_sorted.bam.log.2 "; done >sort_sam.sh
awk '{c=$0"\n"c}END{print c}' sort_sam.sh >t ### latter part of thhose sam files are larger than others
awk '{if(num==29){num=0;print} else{num++;print $0"\t&"}}' t > sort_sam.sh 
vim sort_sam.sh ##add lines at the end of this file
	wait
	echo "sort_sam.sh done\n"
sh sort_sam.sh >>sort_sam.sh.log 2>>sort_sam.sh.log &
mkdir sort_bam_log
mv *_sorted.bam.log sort_bam_log/
mv *_sorted.bam.log.2 sort_bam_log/
cd sort_bam_log
for file in `ls *.bam.log`; do more $file; done >check
cd ..

####5. markDuplicates   
for file in `ls *_sorted.bam`; do echo "nohup gatk MarkDuplicates -I "$file" -O "$file".deduplicated -M "$file".deduplicated.metrics >"$file".dedu
plicated.log 2>"$file".deduplicated.log.2 "; done >markDuplicates.sh
awk '{if(num==29){num=0;print} else{num++;print $0"\t&"}}' markDuplicates.sh >t
mv t markDuplicates.sh
vim markDuplicates.sh ##add lines at the end of this file
	wait
	echo "markDuplicates.sh done"
sh markDuplicates.sh >markDuplicates.sh.log  &
mkdir deduplicated_log
mv *.bam.deduplicated.log* deduplicated_log/
mv *.bam.deduplicated.metrics deduplicated_log/
cd deduplicated_log/
for file in `ls *.deduplicated.log`; do echo $file; more $file; done >check

####6. index 
for file in `ls *_sorted.bam.deduplicated`; do echo "nohup samtools index "$file" > "$file".index.log " ; done >index.sh
awk '{if(num==29){num=0;print} else{num++;print $0"\t&"}}' index.sh >t
mv t index.sh
vim index.sh
	wait
	echo "index.sh done"
sh index.sh >index.sh.log &
samtools faidx ../genome_files/genome.fasta &
gatk CreateSequenceDictionary -R ../genome_files/genome.fasta &

####gvcf file generate../genome_files/genome.fasta
for file in `ls *_sorted.bam.deduplicated`; do x=${file/_sorted.bam.deduplicated/}; echo "nohup gatk HaplotypeCaller --genotyping-mode DISCOVERY --pcr-indel-model CONSERVATIVE -ERC GVCF -R  -I "$file" -O "$x".vcf >"$x".vcf.log 2>"$x".vcf.log.2"; done >vcf.sh
awk '{if(num==29){num=0;print} else{num++;print $0"\t&"}}' vcf.sh >t
mv t vcf.sh
sh vcf.sh >vcf.sh.log 2>>vcf.sh.log &
mkdir vcf_log
mv *.vcf.idx vcf_log/
mv *.vcf.log  vcf_log/
mv *.vcf.log.2 vcf_log/
cd vcf_log/
for file in `ls *.vcf.log.2`; do tail -2 $file; done >check 
cd ..
for file in `ls *.vcf`; do x=${file/vcf/}gvcf; mv $file $x; done

####gvcf to vcf 
ls *.gvcf >t
awk '{c=c" -V "$0}END{print "nohup gatk CombineGVCFs  -R ../genome_files/genome.fasta"c" -O Ssc_combined.gvcf &"}' t >tt
more tt
	##nohup gatk CombineGVCFs  -R ../genome_files/genome.fasta -V Ss_002.gvcf -V Ss_003.gvcf -V Ss_004.gvcf -V Ss_005.gvcf -V Ss_006.gvcf -V Ss_007.gvcf  -V Ss_009.gvcf -V Ss_010.gvcf -V Ss_011.gvcf -V Ss_012.gvcf -V Ss_013.gvcf -V Ss_014.gvcf -V Ss_015.gvcf -V Ss_016.gvcf -V Ss_017.gvcf -V Ss_018.gvcf -V Ss_019.gvcf -V Ss_020.gvcf -V Ss_021.gvcf -V Ss_023.gvcf -V Ss_024.gvcf -V Ss_025.gvcf -V Ss_026.gvcf -V Ss_027.gvcf -V Ss_028.gvcf -V Ss_029.gvcf -V Ss_030.gvcf -V Ss_031.gvcf -V Ss_032.gvcf -V Ss_033.gvcf -V Ss_034.gvcf -V Ss_035.gvcf -V Ss_036.gvcf -V Ss_038.gvcf -V Ss_039.gvcf -V Ss_040.gvcf -V Ss_042.gvcf -V Ss_043.gvcf -V Ss_044.gvcf -V Ss_046.gvcf -V Ss_047.gvcf -V Ss_048.gvcf -V Ss_051.gvcf -V Ss_052.gvcf -V Ss_053.gvcf -V Ss_055.gvcf -V Ss_056.gvcf -V Ss_057.gvcf -V Ss_058.gvcf -V Ss_059.gvcf -V Ss_060.gvcf -V Ss_062.gvcf -V Ss_063.gvcf -V Ss_064.gvcf -V Ss_065.gvcf -V Ss_066.gvcf -V Ss_067.gvcf -V Ss_068.gvcf -V Ss_069.gvcf -V Ss_070.gvcf -V Ss_072.gvcf -V Ss_073.gvcf -V Ss_074.gvcf -V Ss_077.gvcf -V Ss_078.gvcf -V Ss_079.gvcf -V Ss_080.gvcf -V Ss_081.gvcf -V Ss_083.gvcf -V Ss_085.gvcf -V Ss_086.gvcf -V Ss_088.gvcf -V Ss_090.gvcf -V Ss_093.gvcf -V Ss_094.gvcf -V Ss_096.gvcf -V Ss_097.gvcf -V Ss_114.gvcf -V Ss_116.gvcf -O Ssc_combined.gvcf &
sh tt 

####SNP and INDEL calling
#nohup gatk GenotypeGVCFs -R ../genome_files/genome.fasta -V Ssc_combined.gvcf -O Ssc_raw.vcf >Ssc_raw.vcf.log 2>&1 



#snp vcf
gatk SelectVariants -select-type SNP -V ./combined.vcf -O ./combined.snp.vcf 

#vcf
gatk VariantFiltration --filter-expression 'QD < 2.0 || MQ < 40.0 || FS > 60.0 || SOR > 3.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0' --filter-name "Filter" -V combined.snp.vcf -O combined.snp.filtered.vcf
