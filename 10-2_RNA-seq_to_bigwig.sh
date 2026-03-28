#!/bin/bash
#SBATCH --job-name=10-2_RNA-seq_to_bigwig
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/10-2_RNA-seq_to_bigwig/%a.out
#SBATCH --error=logs/10-2_RNA-seq_to_bigwig/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --array=0-8

# Using bamCoverage version 3.5.5
source $HOME/.bashrc
conda activate python-r

# Dir paths
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam
RNA_SEQ_DIR=/shares_bgfs/margres_lab/Snakes/Transcriptomes/Cadam/Analyses/hisat2

# Get current sample for parallel processing
VG=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372 TJC1661 TJC1665)
current_sample=${VG[$SLURM_ARRAY_TASK_ID]}
input=$RNA_SEQ_DIR/${current_sample}_CVG_Sorted.bam
output=$BASE_DIR/IGV/$current_sample/${current_sample}_CVG_Sorted.bw

# BAM to bigwig with 2 cores per job and verbose output
bamCoverage \
    -b $input \
    -o $output \
    -p 2 \
    -v