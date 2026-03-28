#!/bin/bash
#SBATCH --job-name=5_gvcf
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/5_gvcf/%a.out
#SBATCH --error=logs/5_gvcf/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=4-0:00:00
#SBATCH --array=0-11


# Constants
GATK=/home/d/dgallinson/tools/gatk-4.2.0.0/./gatk
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam
REF=/shares_bgfs/margres_lab/Snakes/Genomes/Cadam/DRR0105/Cadamanteus_3dDNAHiC_1.2.fasta

# Define input and output
files=($(find $BASE_DIR/Alignments_clean/Mito/*RG.bam -printf "%f\n"))
current_file=${files[$SLURM_ARRAY_TASK_ID]}
input=$BASE_DIR/Alignments_clean/Mito/$current_file
ID=$(echo $current_file | grep -P -o ".*(?=_Dups)") # Get the snake ID (including _VG, _Liver, _Muscle, and _Spleen)
output=$BASE_DIR/SNPs/gvcf/$ID.g.vcf

$GATK HaplotypeCaller \
    -R $REF \
    -I $input \
    -O $output \
    -ERC GVCF \
    --do-not-run-physical-phasing