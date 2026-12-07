#ls `pwd`/*.bam |awk '{print "./cfdna_500k_nortcott_slurm.sh "$0}'|awk '{if(NR%7==0) {print $0} else {print $0" &"}}' > run_all
FILE=$1
NAME=`echo ${FILE} | awk -F'/' '{print $NF}' |awk -F'.bam|-dragen' '{print $1}'`
RES="/path/to/home/.conda/envs/r4/lib/R/library/ichorCNA/extdata"
SCRIPT="/path/to/home/local/scripts"
REF="/path/to/home/local/resources/hg38.fa"
CUR=`pwd`
BIN="/path/to/home/.conda/envs/r4/bin"
ICHOR_DIR="/path/to/home/local/downloads/ichorCNA/scripts"
echo ${NAME}

mkdir -p logs
mkdir -p ${NAME}_500k
mkdir -p ${NAME}_500k/coverage
mkdir -p ${NAME}_500k/MT
mkdir -p ${NAME}_500k/logs


cd ${NAME}_500k
CUR=`pwd`

sbatch --wait -o logs/picard.log --mem=16000 --cpus-per-task 8 --ntasks 1 --ntasks-per-node 1 --wrap="java -Xmx12g -jar /path/to/home/local/downloads/picard.jar SamToFastq -I ${FILE} -F ${NAME}_1.fastq.gz -F2 ${NAME}_2.fastq.gz -FU ${NAME}_unmapped.fastq --VALIDATION_STRINGENCY LENIENT"

sbatch --wait -o logs/fastp.log --cpus-per-task 16 --ntasks 1 --ntasks-per-node 1 --wrap="fastp -w 8 -i ${NAME}_1.fastq.gz -I ${NAME}_2.fastq.gz -o out.R1.fq.gz -O out.R2.fq.gz"
sbatch --wait -o logs/samtools_short.log --mem=24000 --cpus-per-task 64 --ntasks 1 --ntasks-per-node 1 --wrap="bwa mem -t 16 ~/local/resources/hg38.fa out.R1.fq.gz out.R2.fq.gz | samtools view -b | samtools sort -@8 -m 3G -O BAM -o ${NAME}.bam"


#sbatch --wait -o logs/samtools_short.log --wrap="samtools index ${NAME}.bam; samtools view -h ${NAME}.bam | awk 'substr(\$0,1,1)==\"@\" || (\$9>=80 && \$9<=200) || (\$9<=-80 && \$9>=-200)' |  samtools view -b > ${NAME}_short.bam"
sbatch --wait -o logs/samtools_short.log --wrap="samtools index ${NAME}.bam"
#bsub -K -oo logs/samtools_short.log "samtools view -h ${NAME}.bam | awk 'substr(\$0,1,1)==\"@\" || (\$9>=80 && \$9<=200) || (\$9<=-80 && \$9>=-200)' |  samtools view -b > ${NAME}_short.bam"

#sbatch --wait -o logs/samtools_short1.log --mem=6000 --cpus-per-task 2 --ntasks 1 --ntasks-per-node 1 --wrap="samtools sort -m 4G -O BAM -o ${NAME}_short_sort.bam ${NAME}_short.bam"
#sbatch --wait -o logs/samtools_short2.log --wrap="samtools index ${NAME}_short_sort.bam"



sbatch --mem=12000 -o logs/${NAME}_coverage.log --wrap="java -Xmx10g -jar ~/local/downloads/picard.jar CollectRawWgsMetrics -R ~/local/resources/hg38.fa -I ${NAME}.bam -O coverage/${NAME}.txt"

sbatch --wait -o logs/readcount_Y.log --wrap="/path/to/home/local/bin/readCounter --window 500000 --quality 20 --chromosome \"chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY\" ${NAME}.bam > ${NAME}.wig"
#sbatch --wait -o logs/readcount_Y.log "readCounter --window 500 --quality 20 --chromosome \"chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX,chrY\" ${NAME}.bam > ${NAME}_500.wig"

${BIN}/Rscript /path/to/home/local/downloads/ichorCNA/scripts/runIchorCNA.R --id ${NAME}_Y --WIG ./${NAME}.wig  --ploidy "c(2,3)" --normal "c(0.5,0.6,0.7,0.8,0.9,0.95)" --maxCN 5 \
  --gcWig ${RES}/gc_hg38_500kb.wig \
  --mapWig ${RES}/map_hg38_500kb.wig \
  --centromere ${RES}/GRCh38.GCA_000001405.2_centromere_acen.txt \
  --includeHOMD False --chrs "c(1:22, \"X\", \"Y\")" --chrTrain "c(1:22)" \
  --estimateNormal True --estimatePloidy True --estimateScPrevalence True \
  --scStates "c(1,3)" --txnE 0.99999 --txnStrength 100000 --outDir ./


#${BIN}/Rscript /path/to/home/local/downloads/ichorCNA/scripts/runIchorCNA.R --id ${NAME}_500_Y --WIG ./${NAME}_500.wig  --ploidy "c(2,3)" --normal "c(0.5,0.6,0.7,0.8,0.9)" --maxCN 5 \
#  --gcWig ${RES}/gc_hg38_500kb.wig \
#  --mapWig ${RES}/map_hg38_500kb.wig \
#  --centromere ${RES}/GRCh38.GCA_000001405.2_centromere_acen.txt \
#  --includeHOMD False --chrs "c(1:22, \"X\", \"Y\")" --chrTrain "c(1:22)" \
#  --estimateNormal True --estimatePloidy True --estimateScPrevalence True \
#  --scStates "c(1,3)" --txnE 0.99999 --txnStrength 100000 --outDir ./


#${BIN}/Rscript /path/to/home/local/downloads/ichorCNA/scripts/runIchorCNA.R --id ${NAME}_500 --WIG ./${NAME}_500.wig  --ploidy "c(2,3)" --normal "c(0.5,0.6,0.7,0.8,0.9)" --maxCN 5 \
#  --gcWig ${RES}/gc_hg38_500kb.wig \
#  --mapWig ${RES}/map_hg38_500kb.wig \
#  --centromere ${RES}/GRCh38.GCA_000001405.2_centromere_acen.txt \
#  --normalPanel ${RES}/HD_ULP_PoN_hg38_500kb_median_normAutosome_median.rds \
#  --includeHOMD False --chrs "c(1:22, \"X\")" --chrTrain "c(1:22)" \
#  --estimateNormal True --estimatePloidy True --estimateScPrevalence True \
#  --scStates "c(1,3)" --txnE 0.99999 --txnStrength 100000 --outDir ./



#${BIN}/Rscript /path/to/home/local/downloads/ichorCNA/scripts/runIchorCNA.R --id ${NAME}_pon --WIG ./${NAME}.wig  --ploidy "c(2,3)" --normal "c(0.5, 0.6, 0.7, 0.8,0.9,0.95)" --maxCN 5 \
#  --gcWig ${RES}/gc_hg38_500kb.wig \
 # --mapWig ${RES}/map_hg38_500kb.wig \
#  --centromere ${RES}/GRCh38.GCA_000001405.2_centromere_acen.txt \
#  --normalPanel ${RES}/HD_ULP_PoN_hg38_500kb_median_normAutosome_median.rds \
#  --includeHOMD False --chrs "c(1:22, \"X\")" --chrTrain "c(1:22)" \
#  --estimateNormal True --estimatePloidy True --estimateScPrevalence True \
#  --scStates "c(1,3)" --txnE 0.99999 --txnStrength 100000 --outDir ./



rm *.fastq.gz *.fq.gz *.RData
rm CPM*/*p2.pdf CPM*/*p3.pdf
cd ../
