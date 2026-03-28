#!/bin/bash
#SBATCH --job-name=3-3_remove_mito_unmerged
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/3-3_remove_mito_unmerged/%a.out
#SBATCH --error=logs/3-3_remove_mito_unmerged/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=1-0:00:00
#SBATCH --array=0-24

module add apps/samtools/1.3.1
module add apps/python/3.8.5
set -euo pipefail

# Dir path
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/Alignments_clean

# Get current file
files=($(find $BASE_DIR/Dups/*.bam -printf "%f\n"))

# Inputs and outputs
input_bam=${files[$SLURM_ARRAY_TASK_ID]}
input_sam=$BASE_DIR/Mito_unmerged/${input_bam/.bam/.sam}
output_sam=${input_sam/_Sorted/}
output_sam=${output_sam/_Dups/_Dups_Mito}
output_bam=${output_sam/.sam/.bam}
output_final=${output_bam/_Mito/_Mito_Sorted}

# Convert from BAM to SAM (necessary for removeChrom.py)
samtools view -@ 2 -h -o $input_sam $BASE_DIR/Dups/$input_bam

# Remove mito sequences
python utility/removeChrom.py $input_sam $output_sam Mitochondrial

# Immediately remove the large input SAM file after it's no longer needed
rm $input_sam

# Convert back to a BAM
samtools view -@ 2 -b $output_sam > $output_bam

# Immediately remove the large input SAM file after it's no longer needed
rm $output_sam

# Re-sort the BAM (removeChrom.py unsorts them)
samtools sort -@ 2 -o $output_final $output_bam

# Remove the unsorted BAM
rm $output_bam

# Generate .bai index
samtools index $output_final