#!/bin/bash
#SBATCH --job-name=1_remove_dups
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/1_remove_dups/%a.out
#SBATCH --error=logs/1_remove_dups/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=3-00:00:00
#SBATCH --array=0-24

# Constants
# Picard MarkDuplicates version: 2.25.4-2-g69e63f1-SNAPSHOT
PICARD=${HOME}/tools/picard/build/libs/picard.jar
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Get the sorted BAM file names and save to an array
# These are used to generate the file names for the input, output, and metric files
sorted_bam_arr=($(find $BASE_DIR/Alignments/*Sorted.bam -printf "%f\n"))
current_file=${sorted_bam_arr[$SLURM_ARRAY_TASK_ID]}
input=$BASE_DIR/Alignments/$current_file
output=$BASE_DIR/Alignments_clean/Dups/${current_file/.bam/_Dups.bam}
metric=$BASE_DIR/Alignments_clean/Dups/${current_file/.bam/_Dups_Stats.txt}

java -jar $PICARD MarkDuplicates \
    INPUT=$input \
    OUTPUT=$output \
    METRICS_FILE=$metric \
	REMOVE_DUPLICATES=true