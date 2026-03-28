#!/bin/bash
#SBATCH --job-name=6-1_genomicsDB_VG
#SBATCH --partition=margres_2020
#SBATCH --qos=margres20
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/6-1_genomicsDB_VG.out
#SBATCH --error=logs/6-1_genomicsDB_VG.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH --time=21-00:00:00

# Constants
GATK=/home/d/dgallinson/tools/gatk-4.2.0.0/./gatk
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/SNPs

# VG file list
files=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372_VG TJC1661 TJC1665)

$GATK --java-options "-Xmx80G" GenomicsDBImport \
    $(for sample in ${files[@]}; do echo -n "-V $BASE_DIR/gvcf/${sample}.g.vcf "; done) \
    --genomicsdb-workspace-path $BASE_DIR/genomicsDB_VG \
    --intervals Cadam_chromosomes.interval_list \
    --genomicsdb-shared-posixfs-optimizations true