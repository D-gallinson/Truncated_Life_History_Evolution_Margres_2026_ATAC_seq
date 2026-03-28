#!/bin/bash
#SBATCH --job-name=13_categorize_peaks
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/13_categorize_peaks/%a.out
#SBATCH --error=logs/13_categorize_peaks/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --array=0-8

# NOTE: bedtools closest has been crashing with a segmentation fault when run on any work node. I have no idea why.
#       I ended up appropriating the script here and running it in the head node as a loop. SEE COMMENT AT THE BOTTOM
#       OF THIS FILE FOR COPY/PASTE SCRIPT

# Using R version 4.3.1
source $HOME/.bashrc
conda activate python-r
module add apps/bedtools/2.25.0

# Base dir
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Get current sample for input, as well as output paths
samples=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372_VG TJC1661 TJC1665)
ANNOTATION=$BASE_DIR/Annotations/toxin_genes.TFs.22-Jun-2024.gff
input=$BASE_DIR/MACS2_filtered/1_control_removed/${samples[$SLURM_ARRAY_TASK_ID]}_peaks.control_removed.narrowPeak
distance_out=$BASE_DIR/MACS2_filtered/2_venom_category/raw_distance/${samples[$SLURM_ARRAY_TASK_ID]}_peaks.control_removed.raw_distance.narrowPeak
output_peak=$BASE_DIR/MACS2_filtered/2_venom_category/${samples[$SLURM_ARRAY_TASK_ID]}_peaks.control_removed.venom_category.narrowPeak
output_final=$BASE_DIR/MACS2_filtered/2_venom_category/${samples[$SLURM_ARRAY_TASK_ID]}_peaks.control_removed.venom_category.gtf

# Find the closest venom gene for each peak
# NOTE: the flag "-D b" outputs distances of peaks relative to toxin genes,
#       where a negative number indicates a peak is upstream from a toxin gene,
#       and a positive number indicates a peak is downstream from a toxin gene
bedtools closest -a $input -b $ANNOTATION -D b > $distance_out

# Run my Rscript to clean up the bedtools closest files, outputting the five following categories:
# 10kb upstream toxin gene
# 1kb upstream toxin gene
# within toxin gene
# 10kb downstream toxin gene
# 10kb downstream toxin gene
# NOTE: the above says "toxin gene" but no includes the ~1600 TFs as well
Rscript utility/categorize_peaks.R -o $output_peak $distance_out

# Convert the peak category file to a GTF (thus making it compatible with HTseq)
Rscript utility/peak_to_GTF.R -c gene_name distance category -o $output_final $output_peak

# Add unique identifiers to genes with the same gene_name
Rscript utility/unique_GTF_attribute.R $output_final

# Delete the narrowPeak category files (the GTF category files are equivalent but compatible with HTseq)
rm $output_peak




# UNCOMMENT AND COPY PASTE THE BELOW CODE TO RUN IN HEAD NODE
# conda activate python-r
# module add apps/bedtools

# BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam
# ANNOTATION=$BASE_DIR/Annotations/toxin_genes.TFs.22-Jun-2024.gff
# samples=(DRR0105 DRR0106 DRR0107 DRR0108 KW1727 MM0114 MM0372_VG TJC1661 TJC1665)
# log=$BASE_DIR/scripts_DGG/logs/13_categorize_peaks/13_categorize_peaks.log
# echo -n "" > $log
# for i in {0..8}
# do 
#     input=$BASE_DIR/MACS2_filtered/1_control_removed/${samples[$i]}_peaks.control_removed.narrowPeak
#     distance_out=$BASE_DIR/MACS2_filtered/2_venom_category/raw_distance/${samples[$i]}_peaks.control_removed.raw_distance.narrowPeak
#     output_peak=$BASE_DIR/MACS2_filtered/2_venom_category/${samples[$i]}_peaks.control_removed.venom_category.narrowPeak
#     output_final=$BASE_DIR/MACS2_filtered/2_venom_category/${samples[$i]}_peaks.control_removed.venom_category.gtf
#     bedtools closest -a $input -b $ANNOTATION -D b > $distance_out
#     Rscript utility/categorize_peaks.R -o $output_peak $distance_out &>> $log
#     Rscript utility/peak_to_GTF.R -c gene_name distance category -o $output_final $output_peak
#     Rscript utility/unique_GTF_attribute.R $output_final
#     rm $output_peak
# done

# sed -i "s/\[1\] //g" $log
# sed -i "s/\"//g" $log
# sed -i "s/\/shares_bgfs\/margres_lab\/Snakes\/ATAC\/Cadam\/MACS2_filtered\/2_venom_category\///g" $log
# sed -i "s/_peaks.control_removed.raw_distance.narrowPeak//g" $log