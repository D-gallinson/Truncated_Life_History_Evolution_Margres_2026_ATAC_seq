#!/bin/bash
#SBATCH --job-name=7-2_genotypeGVCFs_control
#SBATCH --partition=margres_2020
#SBATCH --qos=margres20
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/7-2_genotypeGVCFs_control.out
#SBATCH --error=logs/7-2_genotypeGVCFs_control.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --time=21-00:00:00

# Constants
GATK=/home/d/dgallinson/tools/gatk-4.2.0.0/./gatk
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/SNPs
REF=/shares_bgfs/margres_lab/Snakes/Genomes/Cadam/DRR0105/Cadamanteus_3dDNAHiC_1.2.fasta

# Call SNPs from the genomicsDB
$GATK --java-options "-Xmx50G -Xms50G -XX:ParallelGCThreads=4" GenotypeGVCFs \
    -V gendb://$BASE_DIR/genomicsDB_control \
    -R $REF \
    -O $BASE_DIR/VCFs/output-control.vcf \
    --genomicsdb-shared-posixfs-optimizations true