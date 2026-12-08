#!/usr/bin/env bash
# =====================================================================
# OncoPipe-NHS: germline variant calling on GIAB HG002, chromosome 20
#
# Runs every step from data download to annotation, exactly as run on
# 5-8 December 2026 on a laptop (WSL2 Ubuntu 22.04, 11 GB RAM, 12 cores).
#
# Usage (from the repo root, inside the "oncopipe" conda environment):
#   bash run_pipeline.sh
#
# Research and educational use only. Not a clinical tool.
# =====================================================================
set -euo pipefail          # stop on any error, unset variable or failed pipe
source config.sh           # BAM, TRUTH and THREADS settings

REF=data/reference/chr20.fa
R1=data/reads/HG002_chr20_R1.fastq.gz
R2=data/reads/HG002_chr20_R2.fastq.gz

mkdir -p data/reference data/reads data/truth data/annotation results/qc tmp logs

# ---------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------
# 1.1 Reference: GRCh38 chr20 (UCSC naming, "chr20")
wget -qO data/reference/chr20.fa.gz \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz
gunzip -f data/reference/chr20.fa.gz
samtools faidx "$REF"

# 1.2 Header check: the remote BAM must use chr20 with length 64,444,167
samtools view -H "$BAM" | grep '^@SQ' | grep -w chr20

# 1.3 Stream chr20 reads from the 60x GIAB BAM, keep 50% of pairs (~30x)
samtools view -@ 4 -b --subsample 0.5 --subsample-seed 42 \
  -o data/reads/HG002_chr20_sub.bam "$BAM" chr20 2> logs/extract.log
samtools quickcheck data/reads/HG002_chr20_sub.bam

# 1.4 Back to paired FASTQ (mates grouped by collate; singletons dropped)
samtools collate -@ 4 -u -O -T tmp/collate data/reads/HG002_chr20_sub.bam \
  | samtools fastq -@ 4 -n -1 "$R1" -2 "$R2" -0 /dev/null -s /dev/null
rm data/reads/HG002_chr20_sub.bam

# 1.5 GIAB v4.2.1 truth set and confident regions, chr20 only
bcftools view -r chr20 -Oz -o data/truth/HG002_truth_chr20.vcf.gz \
  "$TRUTH/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
tabix -p vcf data/truth/HG002_truth_chr20.vcf.gz
wget -qO- "$TRUTH/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" \
  | awk '$1 == "chr20"' > data/truth/HG002_confident_chr20.bed

# 1.7 Read QC
fastqc -t 2 --outdir results/qc "$R1" "$R2"

# ---------------------------------------------------------------------
# 2. Alignment
# ---------------------------------------------------------------------
bwa index "$REF"
samtools dict "$REF" -o data/reference/chr20.dict

# Read group added here: the source BAM had none (GATK requires it)
bwa mem -t "$THREADS" \
  -R '@RG\tID:HG002_chr20\tSM:HG002\tPL:ILLUMINA\tLB:lib1' \
  "$REF" "$R1" "$R2" 2> logs/bwa.log \
  | samtools sort -@ 4 -m 768M -o results/HG002_chr20.sorted.bam -
samtools index results/HG002_chr20.sorted.bam
samtools flagstat results/HG002_chr20.sorted.bam > results/flagstat.txt

# ---------------------------------------------------------------------
# 3. Duplicates and variant calling
# ---------------------------------------------------------------------
gatk --java-options "-Xmx4g" MarkDuplicates \
  -I results/HG002_chr20.sorted.bam -O results/HG002_chr20.dedup.bam \
  -M results/dup_metrics.txt --CREATE_INDEX true 2> logs/markdup.log

gatk --java-options "-Xmx6g" HaplotypeCaller \
  -R "$REF" -I results/HG002_chr20.dedup.bam -O results/HG002_chr20.vcf.gz \
  -L chr20 --native-pair-hmm-threads "$THREADS" 2> logs/haplotypecaller.log

# ---------------------------------------------------------------------
# 4. Benchmark against GIAB with rtg vcfeval (confident regions only)
# ---------------------------------------------------------------------
rtg format -o data/reference/chr20.sdf "$REF"
rtg vcfeval -b data/truth/HG002_truth_chr20.vcf.gz -c results/HG002_chr20.vcf.gz \
  -e data/truth/HG002_confident_chr20.bed -t data/reference/chr20.sdf \
  -o results/vcfeval --threads "$THREADS"

for t in snps indels; do
  bcftools view -v "$t" -Oz -o "results/calls_$t.vcf.gz" results/HG002_chr20.vcf.gz
  tabix -p vcf "results/calls_$t.vcf.gz"
  bcftools view -v "$t" -Oz -o "data/truth/truth_$t.vcf.gz" data/truth/HG002_truth_chr20.vcf.gz
  tabix -p vcf "data/truth/truth_$t.vcf.gz"
  rtg vcfeval -b "data/truth/truth_$t.vcf.gz" -c "results/calls_$t.vcf.gz" \
    -e data/truth/HG002_confident_chr20.bed -t data/reference/chr20.sdf \
    -o "results/vcfeval_$t" --threads "$THREADS" > /dev/null
done

bcftools stats results/HG002_chr20.vcf.gz > results/bcftools_stats_all.txt
bcftools stats -R data/truth/HG002_confident_chr20.bed results/HG002_chr20.vcf.gz \
  > results/bcftools_stats_confident.txt

# ---------------------------------------------------------------------
# 5. Annotation: consequences (bcftools csq) and ClinVar
# ---------------------------------------------------------------------
GFF=$(curl -s https://ftp.ensembl.org/pub/current_gff3/homo_sapiens/ \
  | grep -o 'Homo_sapiens.GRCh38.[0-9]*.chromosome.20.gff3.gz' | head -1)
wget -qO- "https://ftp.ensembl.org/pub/current_gff3/homo_sapiens/$GFF" \
  | gunzip | sed -E 's/^20\t/chr20\t/' | gzip > data/annotation/chr20.gff3.gz

echo "20 chr20" > data/annotation/rename.txt
bcftools view -r 20 https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz \
  | bcftools annotate --rename-chrs data/annotation/rename.txt \
      -Oz -o data/annotation/clinvar_chr20.vcf.gz
tabix -p vcf data/annotation/clinvar_chr20.vcf.gz

bcftools csq -f "$REF" -g data/annotation/chr20.gff3.gz --phase a \
  -Oz -o results/HG002_chr20.csq.vcf.gz results/HG002_chr20.vcf.gz 2> logs/csq.log
tabix -p vcf results/HG002_chr20.csq.vcf.gz
bcftools annotate -a data/annotation/clinvar_chr20.vcf.gz -c INFO/CLNSIG,INFO/CLNDN \
  -Oz -o results/HG002_chr20.annotated.vcf.gz results/HG002_chr20.csq.vcf.gz
tabix -p vcf results/HG002_chr20.annotated.vcf.gz

echo "Pipeline finished."
