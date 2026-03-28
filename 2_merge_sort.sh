#!/bin/bash
#SBATCH --job-name=2_merge_sort
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/2_merge_sort/%a.out
#SBATCH --error=logs/2_merge_sort/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=05:00:00
#SBATCH --array=0-11

module add apps/samtools/1.3.1
set -euo pipefail

# Dir path
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/Alignments_clean

# Array of sample IDs
sample_id=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372 MM0372_Liver MM0372_Muscle MM0372_Spleen TJC1661 TJC1665)

# Parallel processing of files based on sample IDs. Merge left venom gland (LVG) BAM with right venom gland (RVG) BAM and sort
# (samtools merge sorts the merged files implicitly)
# NOTE: TJC1661 and TJC1556 have multple LVG and RVG BAMs. All of these are merged
# EXCEPTIONS: the Liver, Muscle, and Spleen BAMs are controls. They are only sorted
sample=${sample_id[$SLURM_ARRAY_TASK_ID]}

if [[ $sample != *"_"* ]]
then
	dup_in=$(ls $BASE_DIR/Dups/*$sample*VG*.bam)
	if [[ $sample == "MM0372" ]]
	then
		output=$BASE_DIR/Merged/${sample}_VG_Dups_Merged_Sorted.bam
	else
		output=$BASE_DIR/Merged/${sample}_Dups_Merged_Sorted.bam
	fi
	samtools merge -@ 2 $output $dup_in
else
	input=$BASE_DIR/Dups/${sample}_ATAC_Sorted_Dups.bam
	output=$BASE_DIR/Merged/${sample}_Dups_Sorted.bam
	samtools sort -@ 2 -o $output $input
fi