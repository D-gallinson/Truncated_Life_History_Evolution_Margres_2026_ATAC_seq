#!/bin/bash
#SBATCH --job-name=1-2_dup_stats
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/1-2_dup_stats.out
#SBATCH --error=logs/1-2_dup_stats.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=186G
#SBATCH --time=20:00

module add apps/python/3.8.5
base=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/Alignments_clean

multiqc \
    -n dup_stats \
    -o $base \
    $base/Dups \