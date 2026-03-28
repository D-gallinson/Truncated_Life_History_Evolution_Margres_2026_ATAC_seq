#!/bin/bash
#SBATCH --job-name=4_MACS2
#SBATCH --partition=muma_2021
#SBATCH --qos=preempt_short
#SBATCH --mail-user=dgallinson@usf.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/4_MACS2/%a.out
#SBATCH --error=logs/4_MACS2/%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=1-0:00:00
#SBATCH --array=0-11


# NOTE: There are 2 ways to call peaks with MACS2 (see https://informatics.fas.harvard.edu/atac-seq-guidelines-old-version.html#peak):
# 1) Call peaks directly on the BAM file (as was done here)
# 2) Generate a BED file and call peaks on the BED
# Option 1) was done because, as per the above article, this option is sufficient when singletons are rare. Looking at
# Alignments_clean/Mito/stats shows that singletons are rarely above 1%, thus justifying this approach

# Activate my conda env with MACS2 installed
source activate macs2

# Dir path
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam

# Get current file
files=($BASE_DIR/Alignments_clean/Mito/*.bam)
input=${files[$SLURM_ARRAY_TASK_ID]}
ID_name=$(echo $input | grep -P -o "(?<=Mito/).*(?=_Dups)")

# Call peaks with MACS2
# NOTE: the p minimum cutoff is based off Genrich defaults
macs2 callpeak \
    -t $input \
    -f BAMPE  \
    -n $ID_name \
    -B \
    -p 0.01 \
    --outdir $BASE_DIR/MACS2_BAM

# Compress the very large .bdg outputs
gzip ${ID_name}_control_lambda.bdg
gzip ${ID_name}_treat_pileup.bdg
