#!/bin/bash
#SBATCH --job-name=17-3_count_RNA_reads.nonunique_all.MAPQ_20
#SBATCH --partition=margres_2020
#SBATCH --qos=margres20
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/17-3_count_RNA_reads.nonunique_all.MAPQ_20/%a.out
#SBATCH --error=logs/17-3_count_RNA_reads.nonunique_all.MAPQ_20/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=3-00:00:00
#SBATCH --array=0-3


# Using HTSeq version 2.0.3
source $HOME/.start_conda
conda activate RNA-seq

# Base dir
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Get current sample for input, as well as output paths
# samples=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372 TJC1661 TJC1665 KW1264 KW2161)
samples=(DRR0105 DRR0106 KW1727 MM0372)
bam_in=/shares_bgfs/margres_lab/Snakes/Transcriptomes/Cadam/Analyses/hisat2/${samples[$SLURM_ARRAY_TASK_ID]}_CVG_Sorted.bam
gtf_in=$BASE_DIR/Annotations/toxin_genes.TFs.22-Jun-2024.gff
output=$BASE_DIR/HTSeq_counts/RNA_counts.nonunique_all.MAPQ_20/${samples[$SLURM_ARRAY_TASK_ID]}_htseq-count

# Count reads within venom gene expression using HTSeq-count
htseq-count \
    --nprocesses=2 \
    --type=gene \
    --idattr=Name \
    --stranded=no \
    --order=pos \
    --nonunique=all \
    --minaqual 20 \
    --counts_output=$output.tsv \
    $bam_in \
    $gtf_in