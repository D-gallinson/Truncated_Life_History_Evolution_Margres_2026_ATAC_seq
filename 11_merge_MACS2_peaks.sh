#!/bin/bash
#SBATCH --job-name=11-1_merge_MACS2_peaks
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/11-1_merge_MACS2_peaks/%a.out
#SBATCH --error=logs/11-1_merge_MACS2_peaks/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --array=0-8

# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! READ ME !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
# THIS SCRIPT ACTUALLY DOES NOTHING!
# For the MACS2 output, none of the peaks actually overlap! To verify this, run "cat logs/11-1_merge_MACS2_peaks/*"
# while in the scripts_DGG dir, which shows 0 peaks were removed for every file. In fact, bedtools removes all
# columns other than chrom, start, and end. For these reasons, I have chosen to delete the output from this script
# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module add apps/bedtools/2.25.0

# Dir path
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/MACS2_filtered

# Array of venom gland samples
VG=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372_VG TJC1661 TJC1665)
input=$BASE_DIR/remove_control/${VG[SLURM_ARRAY_TASK_ID]}_peaks.control_removed.narrowPeak
output=$BASE_DIR/merge_peaks/${VG[SLURM_ARRAY_TASK_ID]}_peaks.control_removed.merged_peaks.narrowPeak

# Merge peaks in each individual file
# NOTE: this merges peaks WITHIN a single file, not between multiple files
#       e.g., chr1:100-250 and chr1:200-500 become chr1:100-500
bedtools merge \
    -i $input \
     > $output

# Report basic stats
before=$(wc -l $input | cut -f1 -d" ")
after=$(wc -l $output | cut -f1 -d" ")
let removed=$before-$after

echo "===== ${VG[SLURM_ARRAY_TASK_ID]} ====="
echo "Peaks before control filtering = $before"
echo "Peaks after control filtering = $after"
echo "Peaks removed = $removed"