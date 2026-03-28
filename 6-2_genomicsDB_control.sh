#!/bin/bash
#SBATCH --job-name=6-2_genomicsDB_control
#SBATCH --partition=margres_2020
#SBATCH --qos=margres20
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/6-2_genomicsDB_control.out
#SBATCH --error=logs/6-2_genomicsDB_control.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=50G
#SBATCH --time=21-00:00:00

# Constants
GATK=/home/d/dgallinson/tools/gatk-4.2.0.0/./gatk
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/SNPs

# Controls file list
files=(MM0372_Liver MM0372_Muscle MM0372_Spleen)

$GATK --java-options "-Xmx40G" GenomicsDBImport \
    $(for sample in $files; do echo -n "-V $BASE_DIR/gvcf/${sample}.g.vcf "; done) \
    --genomicsdb-workspace-path $BASE_DIR/genomicsDB_control \
    --intervals Cadam_chromosomes.interval_list \
    --genomicsdb-shared-posixfs-optimizations true