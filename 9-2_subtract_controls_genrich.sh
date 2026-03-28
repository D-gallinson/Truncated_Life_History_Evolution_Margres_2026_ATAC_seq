#!/bin/bash
#SBATCH --job-name=9-2_subtract_controls_genrich
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/9-2_subtract_controls_genrich/%a.out
#SBATCH --error=logs/9-2_subtract_controls_genrich/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --array=0-8

module add apps/bedtools/2.25.0
set -euo pipefail

# Dir path
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Array of venom gland samples
VG=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372 TJC1661 TJC1665)
input=$BASE_DIR/Genrich/${VG[SLURM_ARRAY_TASK_ID]}_Combined.narrowPeak
output=$BASE_DIR/Genrich_filtered/${VG[SLURM_ARRAY_TASK_ID]}_Combined.control_removed.narrowPeak

# MM0372 (the VG, not the controls) is named weirdly, so an exception must be made for this sample
if [[ ${VG[$SLURM_ARRAY_TASK_ID]} == "MM0372" ]]
then
    input=$BASE_DIR/Genrich/MM0372_Combined_Control.narrowPeak
fi

# Remove peaks from venom glands with reciprocal overlap to peaks in the control files
bedtools subtract \
    -a $input \
    -b $BASE_DIR/Genrich/MM0372_Liver.narrowPeak $BASE_DIR/Genrich/MM0372_Muscle.narrowPeak $BASE_DIR/Genrich/MM0372_Spleen.narrowPeak \
    -f 0.50 \
    -r \
    -A > $output

# Report basic stats
before=$(wc -l $input | cut -f1 -d" ")
after=$(wc -l $output | cut -f1 -d" ")
let removed=$before-$after

echo "===== ${VG[SLURM_ARRAY_TASK_ID]} ====="
echo "Peaks before control filtering = $before"
echo "Peaks after control filtering = $after"
echo "Peaks removed = $removed"