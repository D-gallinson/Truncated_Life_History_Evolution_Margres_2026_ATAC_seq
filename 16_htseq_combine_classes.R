library(stringr)
library(dplyr)

# This script does 2 basic things:
# 1) Remove the bottom HTSeq count stats (these start with __)
# 2) Combine adult samples (omitting MM0114)

# Path to HTSeq count dir
htseq_dir <- "../HTSeq_counts"

# ------------> CHANGE PARAMETER <-----------------
# Either "RNA" or "ATAC", depending on what needs combining
seq_data_type <- "RNA"


# Vector of dirs containing ATAC or RNA HTSeq counts output
if(seq_data_type == "ATAC"){
  dirs <- c("ATAC_counts.nonunique_all.MAPQ_0", "ATAC_counts.nonunique_all.MAPQ_10", "ATAC_counts.nonunique_all.MAPQ_20")
  mm0372 <- "MM0372_VG_htseq-count.tsv"
} else{
  dirs <- c("RNA_counts.nonunique_all.MAPQ_0", "RNA_counts.nonunique_all.MAPQ_10", "RNA_counts.nonunique_all.MAPQ_20")
  mm0372 <- "MM0372_htseq-count.tsv"
}

# Vector of adult count files
samples <- c("DRR0105_htseq-count.tsv", "DRR0106_htseq-count.tsv", "KW1727_htseq-count.tsv", mm0372)

# Iterate through each dir to do steps 1-2
for(dir in paste0(htseq_dir, "/", dirs)){
  # Get HTseq file paths
  paths <- paste0(dir, "/", samples)
  
  # List to store processed DFs and combine after the inner loop
  count_dfs <- list()
  i <- 1
  
  # Process each adult count file
  for(path in paths){
    # Get sample name
    sample <- str_extract(basename(path), ".*(?=_)")
    sample <- str_replace(sample, "_VG", "") # get rid of "VG" in MM0372
    
    # Read in count file and remove HTseq stats
    df <- read.table(path, sep = "\t")
    df <- df[substr(df$V1, 1, 2) != "__",]

    # Add the DF to a list for combining samples. If the DF is the first one to be processed, add the gene name col
    if(i == 1){
      df_final <- data.frame(gene = df$V1)
      df_final[sample] <- df$V2
    } else{
      df_final <- data.frame(V2 = df$V2)
      colnames(df_final) <- sample
    }
    
    count_dfs[[i]] <- df_final
    i <- i + 1

    # Remove unique "_gene01234" IDs
    # NOTE: this is currently not done because paralogs are present. There are thus multiple genes with the same name; these unique
    #       IDs ensure that the name is not truly the same. Note that some of these "paralogs" seem to be paralogs (e.g., venomA_gene1
    #       is on chr1, venomA_gene2 is on chr2), whereas others seem to be alternate CDS's (e.g., venomA_gene1 is on chr1, venomA_gene2 
    #       is also on chr1 and is also basically at the same locus as venomA_gene1).
    # DOUBLE NOTE: uncomment below (along with the print) to see that removing unique IDs results in dups. If I decide I want these dups
    #              to be combined, I can appropriate the str_replace to do so
    # df$test <- str_replace(df$V1, "_gene[0-9]+", "")
    # print(sum(duplicated(df$test)))
  }
  
  # Combine samples
  full_df <- bind_cols(count_dfs)
  
  # Get "nonunique" and "MAPQ" filters from path name to generate output name
  nonunique <- str_extract(dir, "(?<=nonunique_).*(?=.MAPQ)")
  mapq <- str_extract(dir, "(?<=MAPQ_)[0-9]+")
  output <- paste0(dir, "/", seq_data_type, "_adults_no_MM0114.all_TFs.nonunique_", nonunique, ".MAPQ_", mapq, ".htseq-count.tsv")
  
  # Write to file
  write.table(full_df, output, sep = "\t", row.names = F, quote = F)
}