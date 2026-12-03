Project: Exome_Practical
Conda environment: ngs_pipeline
Accession: SRR40796666
Organism: Canis lupus familiaris (Dog)
Reference genome: CanFam3.1 (GCF_000002285.3)
Platform: Illumina NextSeq 500, paired-end sequencing

Activate environment and project directory:-
conda activate ngs_pipeline
cd ~/Exome_Practical

Create project directories:
mkdir -p data/raw
mkdir -p data/trimmed
mkdir -p data/reference
mkdir -p results/fastqc
mkdir -p results/fastp
mkdir -p results/alignment
mkdir -p results/variants

Download accession:
prefetch SRR40796666

Convert SRA to paired-end FASTQ (first 100,000 spots):
fastq-dump \
  --split-files \
  --skip-technical \
  --readids \
  --dumpbase \
  --clip \
  -X 100000 \
  -O ~/Exome_Practical/data/raw/fastq \
  ~/Exome_Practical/data/raw/SRR40796666/SRR40796666.sra

  Run FastQC on raw FASTQ files:
fastqc \
  data/raw/fastq/SRR40796666_1.fastq \
  data/raw/fastq/SRR40796666_2.fastq \
  -o results/fastqc

  Check reports:
ls results/fastqc

Paired-end quality trimming:
fastp \
  -i data/raw/fastq/SRR40796666_1.fastq \
  -I data/raw/fastq/SRR40796666_2.fastq \
  -o data/trimmed/SRR40796666_1_trimmed.fastq \
  -O data/trimmed/SRR40796666_2_trimmed.fastq \
  -q 20 -l 36 -w 4 \
  -h results/fastp/SRR40796666_fastp.html \
  -j results/fastp/SRR40796666_fastp.json

  Post-trimming quality control :-
fastqc \
  data/trimmed/SRR40796666_1_trimmed.fastq \
  data/trimmed/SRR40796666_2_trimmed.fastq \
  -o results/fastqc

  Download reference genome:
I used NCBI genome Datasets to download CanFam3.1. :-
datasets download genome accession GCF_000002285.3 \
  --include genome,gtf \
  --filename data/reference/CanFam3.1.zip

  Extract:
unzip data/reference/CanFam3.1.zip \
  -d data/reference/CanFam3.1

  Define reference variable:
REF=~/Exome_Practical/data/reference/CanFam3.1/ncbi_dataset/data/GCF_000002285.3/GCF_000002285.3_CanFam3.1_genomic.fna

Check reference:
ls -lh "$REF"

Index reference genome using BWA:-
bwa index "$REF"

Generate FASTA index using SAMtools:
samtools faidx "$REF"

Generate sequence dictionary using GATK:
gatk CreateSequenceDictionary \
  -R "$REF" \
  -O "${REF%.fna}.dict"


Prepare paired-end FASTQ headers for BWA for R1:-
  perl -pe 'if ($. % 4 == 1) { s/^(\@\S+)\.[12](?=\s|$)/$1/ }' \
data/trimmed/SRR40796666_1_trimmed.fastq \
> data/trimmed/SRR40796666_1_bwa.fastq

Create corrected R2:
perl -pe 'if ($. % 4 == 1) { s/^(\@\S+)\.[12](?=\s|$)/$1/ }' \
data/trimmed/SRR40796666_2_trimmed.fastq \
> data/trimmed/SRR40796666_2_bwa.fastq

Check first headers:
head -1 data/trimmed/SRR40796666_1_bwa.fastq
head -1 data/trimmed/SRR40796666_2_bwa.fastq

Verify matching read pairs:
paste \
<(awk 'NR%4==1 {sub(/\/[12]$/, "", $1); sub(/\.[12]$/, "", $1); print $1}' data/trimmed/SRR40796666_1_bwa.fastq) \
<(awk 'NR%4==1 {sub(/\/[12]$/, "", $1); sub(/\.[12]$/, "", $1); print $1}' data/trimmed/SRR40796666_2_bwa.fastq) \
| awk '$1 != $2 {errors++} END {print "Mismatched pairs:", errors+0}'

Alignment using BWA-MEM
bwa mem -t 4 "$REF" \
  data/trimmed/SRR40796666_1_bwa.fastq \
  data/trimmed/SRR40796666_2_bwa.fastq \
  > results/alignment/SRR40796666.sam \
  2> results/alignment/SRR40796666_bwa.log

convert SAM to BAM
samtools sort -@ 4 \
  -o results/alignment/SRR40796666_sorted.bam \
  results/alignment/SRR40796666.sam

  Index sorted BAM:
samtools index results/alignment/SRR40796666_sorted.bam

Alignment statistics using SAMtools:
samtools flagstat results/alignment/SRR40796666_sorted.bam

Count all alignment records:
samtools view -c results/alignment/SRR40796666_sorted.bam


Count mapped records:
samtools view -c -F 4 results/alignment/SRR40796666_sorted.bam


Count unmapped records:
samtools view -c -f 4 results/alignment/SRR40796666_sorted.bam


View BAM header:
samtools view -H results/alignment/SRR40796666_sorted.bam

Add read groups using GATK:
gatk AddOrReplaceReadGroups \
  -I results/alignment/SRR40796666_sorted.bam \
  -O results/alignment/SRR40796666_rg.bam \
  -RGID SRR40796666 \
  -RGLB ExomeLib1 \
  -RGPL ILLUMINA \
  -RGPU SRR40796666 \
  -RGSM SRR40796666

  Check read group:
samtools view -H results/alignment/SRR40796666_rg.bam \
| grep '^@RG'

Mark duplicates using GATK:
gatk MarkDuplicates \
  -I results/alignment/SRR40796666_rg.bam \
  -O results/alignment/SRR40796666_markdup.bam \
  -M results/alignment/SRR40796666_dupmetrics.txt \
  --READ_NAME_REGEX null

  Check duplicate metrics:
cat results/alignment/SRR40796666_dupmetrics.txt


Index the duplicate-marked BAM:
samtools index results/alignment/SRR40796666_markdup.bam

Check:
samtools flagstat results/alignment/SRR40796666_markdup.bam
