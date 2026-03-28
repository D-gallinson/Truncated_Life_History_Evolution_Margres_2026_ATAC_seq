#!/bin/bash
#SBATCH --job-name=8-2_VCF_filter_control
#SBATCH --partition=margres_2020
#SBATCH --qos=margres20
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/8-2_VCF_filter_control.out
#SBATCH --error=logs/8-2_VCF_filter_control.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=25G
#SBATCH --time=1-00:00:00

set -euo pipefail

# Constants
GATK=/home/d/dgallinson/tools/gatk-4.2.0.0/./gatk
BGZIP=/home/d/dgallinson/tools/htslib-1.12/./bgzip
BCFTOOLS=/home/d/dgallinson/tools/bcftools-1.12/./bcftools
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/SNPs/VCFs
REF=/shares_bgfs/margres_lab/Snakes/Genomes/Cadam/DRR0105/Cadamanteus_3dDNAHiC_1.2.fasta

# Raw VCF input
vcf_input=$BASE_DIR/output-control.vcf

# SNP outputs
snp=$BASE_DIR/snps-control.vcf
snp_filter=$BASE_DIR/snps-control.filter.vcf
snp_final=$BASE_DIR/FINAL_SNPs-control.vcf

# Indel outputs
indel=$BASE_DIR/indels-control.vcf
indel_filter=$BASE_DIR/indels-control.filter.vcf
indel_final=$BASE_DIR/FINAL_INDELs-control.vcf


# Extract/filter SNPs
$GATK SelectVariants \
    -R $REF \
    -V $vcf_input \
    --select-type-to-include SNP \
    -O $snp

$GATK VariantFiltration \
    -R $REF \
    -V $snp \
    --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0" \
    --filter-name "FILTER" \
    -O $snp_filter

grep -E '^#|PASS' $snp_filter > $snp_final

# Extract/filter indels
$GATK SelectVariants \
    -R $REF \
    -V $vcf_input \
    --select-type-to-include INDEL \
    -O $indel

$GATK VariantFiltration \
    -R $REF \
    -V $indel \
    --filter-expression "QD < 2.0 || FS > 200.0 || ReadPosRankSum < -20.0" \
    --filter-name "FILTER" \
    -O $indel_filter

grep -E '^#|PASS' $indel_filter > $indel_final

# bgzip all vcf files
files=($vcf_input $snp $snp_filter $snp_final $indel $indel_filter $indel_final)
for file in ${files[@]}
do
    $BGZIP -@ 4 $file
    $BCFTOOLS index --threads 4 $file.gz
done
