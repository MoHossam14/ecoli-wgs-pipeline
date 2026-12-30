#!/usr/bin/env bash
set -euo pipefail

fastqc --outdir qc/before data/raw/SRR2584863_1.fastq.gz data/raw/SRR2584863_2.fastq.gz
fastp -i data/raw/SRR2584863_1.fastq.gz -I data/raw/SRR2584863_2.fastq.gz \
  -o data/clean/SRR2584863_1.clean.fastq.gz -O data/clean/SRR2584863_2.clean.fastq.gz \
  --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 35 --thread 4 \
  --html qc/fastp_report.html --json qc/fastp_report.json
fastqc --outdir qc/after data/clean/SRR2584863_1.clean.fastq.gz data/clean/SRR2584863_2.clean.fastq.gz

bwa index data/ref/ecoli_rel606.fasta
samtools faidx data/ref/ecoli_rel606.fasta
bwa mem -t 4 data/ref/ecoli_rel606.fasta \
  data/clean/SRR2584863_1.clean.fastq.gz data/clean/SRR2584863_2.clean.fastq.gz \
  | samtools sort -@ 4 -o results/bam/SRR2584863.sorted.bam
samtools index results/bam/SRR2584863.sorted.bam
samtools flagstat results/bam/SRR2584863.sorted.bam > results/flagstat.txt
samtools depth -a results/bam/SRR2584863.sorted.bam > results/depth.tsv

bcftools mpileup -Ou -f data/ref/ecoli_rel606.fasta results/bam/SRR2584863.sorted.bam \
  -a FORMAT/DP,FORMAT/AD --threads 4 \
  | bcftools call -mv --ploidy 1 --threads 4 -Ov -o results/variants/SRR2584863.raw.vcf
bcftools filter -s LowQual -e 'QUAL < 30 || INFO/DP < 10' \
  results/variants/SRR2584863.raw.vcf -Ov -o results/variants/SRR2584863.filtered.vcf

echo -e "POS\tREF\tALT\tQUAL\tDP\tTYPE" > results/variants/pass_variants.tsv
bcftools query -f '%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\t%TYPE\n' \
  -i 'FILTER="PASS"' results/variants/SRR2584863.filtered.vcf \
  >> results/variants/pass_variants.tsv
