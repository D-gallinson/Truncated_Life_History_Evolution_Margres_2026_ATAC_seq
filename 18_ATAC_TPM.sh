#!/bin/bash
#SBATCH --job-name=18_ATAC_TPM
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/18_ATAC_TPM/%a.out
#SBATCH --error=logs/18_ATAC_TPM/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --array=0-8

module add apps/stringtie

# Base dir
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Get input, output paths, and annotation
samples=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372_VG TJC1661 TJC1665)
current_sample=${samples[$SLURM_ARRAY_TASK_ID]}
bam=$BASE_DIR/Alignments_clean/Mito/${current_sample}_Dups_Merged_Mito_Sorted_RG.bam
annotation=$BASE_DIR/Annotations/toxin_genes.categories.stringtie.gff
abundance_out=$BASE_DIR/DA_analysis/venom_ATAC_TPM/${current_sample}.venom_genes.ATAC.TPM.txt
gtf_out=${abundance_out/.TPM.txt/.gtf}


stringtie \
    $bam \
    -p 2 \
    -G $annotation \
    -e \
    -A $abundance_out \
    -o $gtf_out