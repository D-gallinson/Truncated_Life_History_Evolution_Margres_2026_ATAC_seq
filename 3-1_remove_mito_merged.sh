#!/bin/bash
#SBATCH --job-name=3-1_remove_mito_merged
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/3-1_remove_mito_merged/%a.out
#SBATCH --error=logs/3-1_remove_mito_merged/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=1-0:00:00
#SBATCH --array=0-11

module add apps/samtools/1.3.1
module add apps/python/3.8.5
set -euo pipefail

# Dir path
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/Alignments_clean

# Get current file
files=($(find $BASE_DIR/Merged/*Sorted.bam -printf "%f\n"))

# Inputs and outputs
input_bam=${files[$SLURM_ARRAY_TASK_ID]}
input_sam=$BASE_DIR/Mito/${input_bam/.bam/.sam}
output_sam=${input_sam/_Sorted/_Mito}
output_bam=${output_sam/.sam/.bam}
output_final=${output_bam/_Mito/_Mito_Sorted}

# Convert from BAM to SAM (necessary for removeChrom.py)
samtools view -@ 4 -h -o $input_sam $BASE_DIR/Merged/$input_bam

# Remove mito sequences
python utility/removeChrom.py $input_sam $output_sam Mitochondrial

# Convert back to a BAM
samtools view -@ 4 -b $output_sam > $output_bam

# Re-sort the BAM (removeChrom.py unsorts them)
samtools sort -@ 4 -o $output_final $output_bam

# Generate .bai index
samtools index $output_final

# Clean up excess SAM files
rm $input_sam $output_sam $output_bam