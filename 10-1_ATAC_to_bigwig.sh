#!/bin/bash
#SBATCH --job-name=10-1_ATAC_to_bigwig
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/10-1_ATAC_to_bigwig/%a.out
#SBATCH --error=logs/10-1_ATAC_to_bigwig/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --array=0-8

# Using bamCoverage version 3.5.5
source $HOME/.bashrc
conda activate python-r

# Dir path
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Get current sample for parallel processing
VG=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372_VG TJC1661 TJC1665)
current_sample=${VG[$SLURM_ARRAY_TASK_ID]}
input=$BASE_DIR/Alignments_clean/Mito/${current_sample}_Dups_Merged_Mito_Sorted_RG.bam
output=$BASE_DIR/IGV/$current_sample/${current_sample}_ATAC_CVG_Dups_Merged_Mito_Sorted.bw

# BAM to bigwig with 2 cores per job and verbose output
bamCoverage \
    -b $input \
    -o $output \
    -p 2 \
    -v