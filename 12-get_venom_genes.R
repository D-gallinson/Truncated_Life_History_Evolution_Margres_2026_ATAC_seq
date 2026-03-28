library(stringr)
library(dplyr)


BASE_DIR <- "/shares_bgfs/margres_lab/Snakes/ATAC/Cadam/Annotations/"

# Read venom annotation
cadam <- read.table(paste0(BASE_DIR, "MASTER_Cadam_genes_cds_mRNA_30Jun21.gff3"), sep = "\t", quote = "")

# Filter to just genes
cadam_genes <- cadam[which(cadam$V3 == "gene"),]

# Get gene names and IDs (necessary to extract the above TFs)
cadam_genes$gene_symbol <- str_extract(cadam_genes$V9, "(?<=Name=).*(?=;gene=)")
cadam_genes$ID <- str_extract(cadam_genes$V9, "(?<=ID=).*(?=;Name=)")

# Filter to genes with "VENOM" in their name
# NOTE: this is the filter Sam applied to subset to his genes (but he used
# "mRNA" above instead of "gene", which shouldn't change much)
venom_genes <- cadam_genes[grep("VENOM", cadam_genes$V9),]

# Get TFs
cadam_TF <- read.table(paste0(BASE_DIR, "MASTER_Cadam_annos_used_for_qMS-REF_18Aug23.gff3"), sep = "\t", quote = "")
cadam_TF <- cadam_TF[which(cadam_TF$V3 == "gene"),]
cadam_TF <- cadam_TF[which(grepl("TF_", cadam_TF$V9)),]

# The TF GFF attribute column (col 9) differs from the venom gene GFF attributes. I am forcing consistency with the venom gene
# GFF attributes as my downstream scripts all anticipate this formatting. Further note that there are 111 duplicate TFs, so I am
# making the "Name" attribute equivalent to "ID" to ensure each gene is treated as unique. 
cadam_TF$ID <- str_extract(cadam_TF$V9, "(?<=ID=).*(?=;locus_tag=)")
cadam_TF$gene_symbol <- str_split(cadam_TF$ID, "_gene.*", simplify = T)[, 1]
cadam_TF$tag <- str_extract(cadam_TF$V9, "(?<=locus_tag=).*")
cadam_TF$V9 <- paste0("ID=", cadam_TF$ID, ";Name=", cadam_TF$ID, ";gene=", cadam_TF$gene, ";product=locus_tag=", cadam_TF$tag)
cadam_TF <- cadam_TF[, colnames(cadam_TF)[colnames(cadam_TF) != "tag"]]

# Combine venom genes and TFs
venom_genes <- rbind(venom_genes, cadam_TF)

# Remove the final 2 cols I added previously
venom_genes <- venom_genes[, !(colnames(venom_genes) %in% c("gene_symbol", "ID"))]

# Sort the DF by chromosome number then start locus
venom_genes <- venom_genes[order(venom_genes$V1, venom_genes$V4),]

# Write to file
write.table(venom_genes, paste0(BASE_DIR, "toxin_genes.TFs.22-Jun-2024.gff"), sep = "\t", row.names = F, col.names = F, quote = F)



# Below is (in my opinion) a more thorough way to capture venom genes.
# Although we're not currently doing this, it may be useful in the future
# and is thus maintained here
# not_venom <- cadam_genes[cadam_genes$V2 != "venom_manual_annos_MPH",]
# venom_grep <- not_venom[grep("venom|toxin", not_venom$V9, ignore.case = T),]
# nrow(rbind(venom_genes, venom_grep))
# 
# cadam_genes <- cadam[which(cadam$V3 == "gene"),]
# venom_genes <- cadam_genes[grep("VENOM", cadam_genes$V9),]