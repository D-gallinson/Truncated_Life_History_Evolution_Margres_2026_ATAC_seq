#!/bin/bash
#SBATCH --job-name=3-2_add_read_group
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/3-2_add_read_group/%a.out
#SBATCH --error=logs/3-2_add_read_group/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=1-0:00:00
#SBATCH --array=0-11

# set -euo pipefail

# Constants
GATK=/home/d/dgallinson/tools/gatk-4.2.0.0/./gatk
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam
FASTQ=$BASE_DIR/Raw

# Manually specify an array of fastq file paths (used to generate the RGID)
# NOTE: I'm just grabbing the first fastq file listed
fastq=($FASTQ/ATAC_01_DRR0105-L/Cadam-ATAC_01_DRR0105-L_S142_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_05_DRR0106-L/Cadam-ATAC_05_DRR0106-L_S146_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_09_DRR0107-L/Cadam-ATAC_09_DRR0107-L_S150_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_DRR0108-L/Cadam-ATAC_3_2_DRR0108-L_VG_S2_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_KW1727-L/KW1727-L_S106_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_MM0114-L/Cadam-MM0114-L_gland_CTGAAGCT-GTACTGAC_L002_R1_001.fastq.gz \
       $FASTQ/ATAC_MM0372-L/MM0372LVG_S102_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_MM0372-Liver/MM0372Liver_S28_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_MM0372-Muscle/MM0372Muscle_S29_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_MM0372-Spleen/MM0372Spleen_S30_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_TJC1661-L/Cadam-ATAC_7_2_TJC1661-L_gland_S12_L001_R1_001.fastq.gz \
       $FASTQ/ATAC_TJC1665-L/Cadam-ATAC_8_2_TJC1665-L_gland_S17_L001_R1_001.fastq.gz)



# Input, output, and sample ID
files=($(find $BASE_DIR/Alignments_clean/Mito/*.bam -printf "%f\n"))
current_file=${files[$SLURM_ARRAY_TASK_ID]}
input=$BASE_DIR/Alignments_clean/Mito/$current_file
output=${input/_Sorted/_Sorted_RG}

# Get read group data
sample_ID=$(echo $current_file | grep -P -o ".*(?=_Dups)") # Get the snake ID (including _VG, _Liver, _Muscle, and _Spleen)
current_fastq=${fastq[$SLURM_ARRAY_TASK_ID]}
header=$(zcat $current_fastq | head -n 1 | cut -f 1-4 -d":" | sed 's/@//' | sed 's/:/_/g')
rg=$(echo $header | cut -f 1,2 -d _)
pu=$(echo $header | cut -f 3,4 -d _)

$GATK AddOrReplaceReadGroups \
    I=$input \
    O=$output \
    SORT_ORDER=coordinate \
    RGID=$rg \
    RGLB=${sample_ID}_1 \
    RGPL=illumina \
    RGSM=$sample_ID \
    RGPU=$pu \
    CREATE_INDEX=True