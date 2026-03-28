# NOTE: make sure the following is active before running this script!
# conda activate python-r

# Base dir
BASE_DIR=/shares_bgfs/margres_lab/Snakes/ATAC/Cadam
region_file=$BASE_DIR/pyGenomeTracks_plots/regions.txt

# Create ini file for bigwigs
# ONLY RUN ONCE
# make_tracks_file --trackFiles \
#     $BASE_DIR/pyGenomeTracks_plots/MASTER_Cadam_genes_cds_mRNA_30Jun21.gtf \
#     $BASE_DIR/IGV/DRR0105/DRR0105_ATAC_CVG_Dups_Merged_Mito_Sorted.bw \
#     $BASE_DIR/IGV/DRR0106/DRR0106_ATAC_CVG_Dups_Merged_Mito_Sorted.bw \
#     $BASE_DIR/IGV/MM0114/MM0372_ATAC_CVG_Dups_Merged_Mito_Sorted.bw \
#     $BASE_DIR/IGV/KW1727/KW1727_ATAC_CVG_Dups_Merged_Mito_Sorted.bw \
#     -o $BASE_DIR/pyGenomeTracks_plots/tracks.ini

# Create ini file for bedGraphs
# make_tracks_file --trackFiles \
#     $BASE_DIR/pyGenomeTracks_plots/MASTER_Cadam_genes_cds_mRNA_30Jun21.gtf \
#     $BASE_DIR/DA_analysis/venom_bedGraph/DRR0105.venom_RNA.TPM.bedgraph \
#     $BASE_DIR/DA_analysis/venom_bedGraph/DRR0106.venom_RNA.TPM.bedgraph \
#     $BASE_DIR/DA_analysis/venom_bedGraph/MM0372.venom_RNA.TPM.bedgraph \
#     $BASE_DIR/DA_analysis/venom_bedGraph/KW1727.venom_RNA.TPM.bedgraph \
#     $BASE_DIR/DA_analysis/venom_bedGraph/DRR0105.venom_ATAC.TPM.bedgraph \
#     $BASE_DIR/DA_analysis/venom_bedGraph/DRR0106.venom_ATAC.TPM.bedgraph \
#     $BASE_DIR/DA_analysis/venom_bedGraph/MM0372.venom_ATAC.TPM.bedgraph \
#     $BASE_DIR/DA_analysis/venom_bedGraph/KW1727.venom_ATAC.TPM.bedgraph \
#     -o $BASE_DIR/pyGenomeTracks_plots/bedGraph.tracks.ini

# Run pyGenomeTracks
# Read in regions file (format: fname \t chr:start-end)
while read line; do
    echo $line
    if [[ ${line:0:1} == '#' ]]; then continue; fi
    fname=$(echo $line | cut -f1 -d' ')
    region=$(echo $line | cut -f2 -d' ')
    ini_file=$(echo $line | cut -f3 -d' ')
    pyGenomeTracks \
        --tracks $BASE_DIR/pyGenomeTracks_plots/$ini_file \
        --region $region \
		--plotWidth 45 \
        --outFileName $BASE_DIR/pyGenomeTracks_plots/${fname}.TPM.overlap.pdf
done <$region_file