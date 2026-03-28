#!/bin/bash
#SBATCH --job-name=15-1_count_peaks.nonunique_all.MAPQ_10
#SBATCH --partition=margres_2020
#SBATCH --qos=margres20
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/15-1_count_peaks.nonunique_all.MAPQ_10/%a.out
#SBATCH --error=logs/15-1_count_peaks.nonunique_all.MAPQ_10/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --array=0-8


# Using HTSeq version 2.0.3
source $HOME/.start_conda
conda activate RNA-seq

# Base dir
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Get current sample for input, as well as output paths
samples=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372_VG TJC1661 TJC1665)
bam_in=$BASE_DIR/Alignments_clean/Mito/${samples[$SLURM_ARRAY_TASK_ID]}_Dups_Merged_Mito_Sorted_RG.bam
gtf_in=$BASE_DIR/Annotations/toxin_genes.TFs.categories.22-Jun-2024.gff
output=$BASE_DIR/HTSeq_counts/ATAC_counts.nonunique_all.MAPQ_10/${samples[$SLURM_ARRAY_TASK_ID]}_htseq-count

# Count reads within venom regions using HTSeq-count
htseq-count \
    --nprocesses=2 \
    --type=gene \
    --idattr=Name \
    --stranded=no \
    --order=pos \
    --nonunique=all \
    --minaqual 10 \
    --counts_output=$output.tsv \
    $bam_in \
    $gtf_in
