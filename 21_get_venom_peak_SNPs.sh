#!/bin/bash
#SBATCH --job-name=21_get_venom_peak_SNPs
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --error=logs/21_get_venom_peak_SNPs.err
#SBATCH --output=logs/21_get_venom_peak_SNPs.out
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00

module add apps/vcftools/0.1.14

# NOTE: There are 9 total samples as follows:
# Mainland (n = 7)
#   Juvenile (n = 4)
#   Adult (n = 3)
# Island (n = 2)
#   Juvenile (n = 0)
#   Adult (n = 2)
# All samples are used in the following analysis

BCFTOOLS=/home/d/dgallinson/tools/bcftools-1.12/./bcftools


# 1. Get venom peak regions
vcftools \
    --gzvcf ../SNPs/VCFs/FINAL_SNPs-VG.vcf.gz \
    --bed ../Annotations/toxin_genes.categories.bed \
    --recode \
    --recode-INFO-all \
    --stdout | 
    bgzip -@ 2 -c > ../SNPs/venom_peak_SNPs/all_samples.venom_peaks.vcf.gz


# 2. Split samples
# Split into mainland
vcftools \
    --gzvcf ../SNPs/venom_peak_SNPs/all_samples.venom_peaks.vcf.gz \
    --keep utility/mainland.keep \
    --recode \
    --recode-INFO-all \
    --stdout | 
    bgzip -@ 2 -c > ../SNPs/venom_peak_SNPs/tmp.mainland.vcf.gz

# Split into island
vcftools \
    --gzvcf ../SNPs/venom_peak_SNPs/all_samples.venom_peaks.vcf.gz \
    --keep utility/island.keep \
    --recode \
    --recode-INFO-all \
    --stdout | 
    bgzip -@ 2 -c > ../SNPs/venom_peak_SNPs/tmp.island.vcf.gz


# 3. Filter
# Filter mainland
# The minGQ filter is a relaxed filter preventing the inclusion of very low confidence genotypes
# The max-missing-count filter removes SNPs where <2 samples have genotype data to match the 2 island samples
# MAC 1 removes invariant sites (i.e., SNPs where all alleles are equivalent)
vcftools \
    --gzvcf ../SNPs/venom_peak_SNPs/tmp.mainland.vcf.gz \
    --minGQ 5 \
    --max-missing 0.25 \
    --recode \
    --recode-INFO-all \
    --stdout | 
    bgzip -@ 2 -c > ../SNPs/venom_peak_SNPs/tmp.mainland.filter.vcf.gz

$BCFTOOLS index ../SNPs/venom_peak_SNPs/tmp.mainland.filter.vcf.gz

# Filter island
# The minGQ filter is a relaxed filter preventing the inclusion of very low confidence genotypes
# The max-missing filter forces genotype data to be present for all samples (there are only 2)
vcftools \
    --gzvcf ../SNPs/venom_peak_SNPs/tmp.island.vcf.gz \
    --minGQ 5 \
    --max-missing 1 \
    --recode \
    --recode-INFO-all \
    --stdout | 
    bgzip -@ 2 -c > ../SNPs/venom_peak_SNPs/tmp.island.filter.vcf.gz

$BCFTOOLS index ../SNPs/venom_peak_SNPs/tmp.island.filter.vcf.gz


# 4. Merge mainland and island VCFs
# First, get the intersection SNPs from mainland and island after filtering
$BCFTOOLS isec \
    --threads 2 \
    --prefix ../SNPs/venom_peak_SNPs/tmp \
    --output-type z \
    ../SNPs/venom_peak_SNPs/tmp.mainland.filter.vcf.gz \
    ../SNPs/venom_peak_SNPs/tmp.island.filter.vcf.gz

# Files 0002.vcf.gz and 0003.vcf.gz represent the intersection between mainland and island SNPs (respectively
# These are thus merged
$BCFTOOLS merge \
    --threads 2 \
    ../SNPs/venom_peak_SNPs/tmp/0002.vcf.gz \
    ../SNPs/venom_peak_SNPs/tmp/0003.vcf.gz |
    bgzip -@ 2 -c > ../SNPs/venom_peak_SNPs/tmp.all_samples.filter.vcf.gz


# 6. Filter out invariant sites and non-biallelic sites
# NOTE: I checked all multiallelic sites (there were 13) and all had low Fst values (see ../SNPs/venom_peak_SNPs/README.txt)
vcftools \
    --gzvcf ../SNPs/venom_peak_SNPs/tmp.all_samples.filter.vcf.gz \
    --mac 1 \
    --max-alleles 2 \
    --min-alleles 2 \
    --recode \
    --recode-INFO-all \
    --stdout | 
    bgzip -@ 2 -c > ../SNPs/venom_peak_SNPs/all_samples.venom_peaks.biallelic_minGQ_5_mac_1.mainland_max_missing_0.25.island_max_missing_1.vcf.gz



# 5. Delete tmps
rm -r ../SNPs/venom_peak_SNPs/tmp*