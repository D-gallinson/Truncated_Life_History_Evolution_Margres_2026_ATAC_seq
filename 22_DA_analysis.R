library(DESeq2)
library(ggplot2)
library(cowplot)
library(ggrepel)
library(ggpubr)
library(RColorBrewer)
library(stringr)
library(dplyr)
library(tidyverse)
library(EnhancedVolcano)




# NOTE ON FOLD CHANGES
# negative log2FoldChange = up in island relative to mainland
# positive log2FoldChange = up in mainland relative to island

# MM0114 IS OMITTED FROM ALL ATAC ANALYSES!
# This sample (which was single-end instead of paired-end) has ~10x more coverage than all other samples.
# However, the sample is fine for RNA-seq (but is omitted typically as most RNA-seq stuff I do here is
# solely for sample-by-sample comparisons)



# FUNCTIONS ----
# Definition: 
#             Load a HTSeq ATAC count matrix with name formats as venom-gene-name_flanking_region
# Parameters: 
#             path = path to count matrix
# Returns:
#          Count matrix with names split to a gene and region col
load_atac <- function(path){
  df <- read.table(path, sep = "\t", header = T)
  df <- make_region_splittable(df)
  df <- split_name(df)
  return(df)
}


# Definition: 
#             Big surprise that an underscore is a poor delimiter. Now that I'm using a ton of TFs,
#             turns out a lot of gene names have underscores in them, breaking my split_name() function.
#             This function thus specifically targets the pattern all of the flanking regions I use to 
#             convert the "_" to a "|".
# Parameters: 
#             df = df in which the first col has gene names and regions
# Returns:
#          Input DF with the first col replaced with "gene" and "region" cols
make_region_splittable <- function(df){
  df[, 1] <- str_replace(df[, 1], "_1kb_downstream", "|1kb_downstream")
  df[, 1] <- str_replace(df[, 1], "_1kb_upstream", "|1kb_upstream")
  df[, 1] <- str_replace(df[, 1], "_10kb_downstream", "|10kb_downstream")
  df[, 1] <- str_replace(df[, 1], "_10kb_upstream", "|10kb_upstream")
  return(df)
}


# Definition: 
#             Convenience function to split the first col (assumed to have name 
#             format "gene_name|region"
# Parameters: 
#             df = df in which the first col has strings of pattern "gene_name|region"
# Returns:
#          Input DF with the first col replaced with "gene" and "region" cols
split_name <- function(df){
  split <- as.data.frame(str_split(df[, 1], "\\|", n = 2, simplify = T))
  colnames(split) <- c("gene", "region")
  split[which(split$region == ""), "region"] <- "genic"
  return(cbind(split, df[, 2:ncol(df)]))
}


# Definition: 
#             Takes a count matrix with up/downstream regions and combines equivalent
#             up/downstream regions into a single "flank" (e.g., 1kb_upstream and 
#             1kb_downstream become 1kb_flank). The count matrix must have a "gene" col
#             (containing the venom gene name) and a "region" col (containing the venom gene
#             region, e.g., 10kb_upstream)
# Parameters: 
#             df = count matrix
#             method = how to combine up/downstream regions. Either: sum, max, or mean
# Returns:
#          Count matrix DF with up/downstream converted to gene-name_flank
# Gotchas:
#          The count matrix MUST have the following adult snake samples:
#          DRR0105, DRR0106, KW1721, MM0372
to_flank <- function(df, method = "sum"){
  df <- df %>%
    mutate(region = str_replace(region, "_.*", "")) %>%
    group_by(gene, region)
  if(method == "sum"){
    df <- df %>%
      summarise(DRR0105 = sum(DRR0105), DRR0106 = sum(DRR0106),
                KW1727 = sum(KW1727), MM0372 = sum(MM0372))
  }
  else if(method == "max"){
    df <- df %>%
      summarise(DRR0105 = max(DRR0105), DRR0106 = max(DRR0106),
                KW1727 = max(KW1727), MM0372 = max(MM0372))
  } else{
    df <- df %>%
      summarise(DRR0105 = mean(DRR0105), DRR0106 = mean(DRR0106),
                KW1727 = mean(KW1727), MM0372 = mean(MM0372))
  }
  df <- df %>%
    mutate(region = paste0(region, "_flank")) %>%
    mutate(region = str_replace(region, "genic_flank", "genic")) %>%
    as.data.frame()
  
  return(df)
}


# Definition: 
#             Including ~1600 TFs (as of 28-Oct-2024) has a number of paralogs, where the gene itself is
#             identical but represents >1 entry in the BED file we got from Mike; these are delineated
#             with -gene1234. However, most TF genes are truly unique, and I find this -gene1234 cumbersome.
#             This function removes these gene IDs where they are unnecessary.
# Parameters: 
#             df = a DF loaded with load_atac(). Also accepts DFs processed with to_flank().
# Returns:
#          Input DF with the "gene" col cleaned (unique genes have gene1234 removed, dups do not).
clean_gene_IDs <- function(df, is_rna = F){
  gene_name <- str_extract(df$gene, ".*(?=_gene[0-9]+)")
  
  if(!is_rna){
    name_df <- data.frame(full_name = df$gene, gene_name = gene_name, region = df$region) %>%
      mutate(gene_name = if_else(is.na(gene_name), full_name, gene_name)) %>%
      filter(region == "genic")
  } else{
    name_df <- data.frame(full_name = df$gene, gene_name = gene_name) %>%
      mutate(gene_name = if_else(is.na(gene_name), full_name, gene_name))
  }
  
  name_df <- name_df %>%
    group_by(gene_name) %>%
    mutate(n = n()) %>%
    filter(n == 1) %>%
    select(full_name, gene_name) %>%
    ungroup() %>%
    dplyr::rename(gene = full_name) %>%
    right_join(df) %>%
    mutate(gene = if_else(!is.na(gene_name), gene_name, gene)) %>%
    select(-gene_name) %>%
    select(gene, everything())
  return(name_df)
}


# Definition: 
#             Filter out HTSeq counts based on: 
#             1) Removing rows where only a single sample has counts
#             2) Removing rows where the sum of all sample counts < 1000
# Parameters: 
#             read_df = count matrix (including any non-count cols)
#             sample_cols = vector of col names containing read counts
# Returns:
#          Filtered count matrix
filter_reads <- function(read_df, sample_cols){
  # Prep data for filtering
  read_df$sum <- rowSums(read_df[, sample_cols])
  onehot <- read_df[, sample_cols]
  onehot[onehot > 0] <- 1
  read_df$count_n <- rowSums(onehot)
  
  # Filter out singletons (i.e., only a single sample has counts)
  before <- nrow(read_df)
  read_df <- read_df[read_df$count_n > 1,]
  print(paste0("Removed ", before-nrow(read_df), " rows due to a single sample (or no sample) having reads"))
  print(summary(read_df$count_n))
  
  # Filter out where count < 1000 (summed from all samples)
  before <- nrow(read_df)
  read_df <- read_df[read_df$sum >= 1000,]
  print(paste0("Removed ", before-nrow(read_df), " rows due to the sum of reads across samples < 1000"))
  print(summary(read_df$sum))
  
  # Remove extraneous cols
  read_df <- read_df[, !(colnames(read_df) %in% c("sum", "count_n"))]
  return(read_df)
}


# Input an lm object, returns overall model p-value
# NOTE: ripped from https://stackoverflow.com/questions/5587676/pull-out-p-values-and-r-squared-from-a-linear-regression
lmp <- function (modelobject) {
  if (class(modelobject) != "lm") stop("Not an object of class 'lm' ")
  f <- summary(modelobject)$fstatistic
  p <- pf(f[1],f[2],f[3],lower.tail=F)
  attributes(p) <- NULL
  return(p)
}


# Definition: 
#             Prep a DF for plotting as a volcano plot
# Parameters: 
#             lfc_df = DESeq2 output DF
#             pval_col = col name containing pvals (either non-adjusted or adjusted)
#             lfc_col = col name containing log fold changes
#             lfc_cutoff = LFC cutoff to consider genes island or mainland biased (should be a positive number)
#             pval_cutoff = pvals above which to remove (not log transformed)
#             add_region = TRUE or FALSE if the region should be added to gene labels
#             gene_region_summed = TRUE if ATAC reads were summed across the gene/flanking regions
# Returns:
#          DF ready to be plotted as a volcano
prep_volcano <- function(lfc_df, pval_col, lfc_col, lfc_cutoff=2, pval_cutoff = 1, add_region=T, gene_region_summed=F){
  if(gene_region_summed){
    lfc_df <- lfc_df[, !(colnames(lfc_df) %in% "region")]
    lfc_df <- lfc_df[!duplicated(lfc_df),]
  }
  lfc_df$log_padj <- -log10(lfc_df[, pval_col])
  
  # Make pretty names for point labels
  lfc_df$name_pretty <- lfc_df$gene
  lfc_df$name_pretty <- str_replace(lfc_df$name_pretty, "VENOM-", "")
  if(add_region & !gene_region_summed){
    lfc_df$name_pretty <- paste0(lfc_df$name_pretty, " (", str_replace(lfc_df$region, "_", " "), ")")
  }
  
  # Color by island/mainland bias
  lfc_df$bias <- "No change"
  lfc_df[which(lfc_df[, lfc_col] >= lfc_cutoff), "bias"] <- "Mainland"
  lfc_df[which(lfc_df[, lfc_col] <= -lfc_cutoff), "bias"] <- "Island"
  
  # Label all points with LFC >= lfc_cutoff
  lfc_df$gene_label_all <- ""
  lfc_df[abs(lfc_df[, lfc_col]) >= lfc_cutoff & lfc_df[, pval_col] <= pval_cutoff, "gene_label_all"] <- lfc_df[abs(lfc_df[, lfc_col]) >= lfc_cutoff & lfc_df[, pval_col] <= pval_cutoff, "name_pretty"]
  return(lfc_df)
}


# Definition: 
#             Function to run LFC on genic, 1kb flank, and 10kb flank
# Parameters: 
#             df = combined DF containing RNA and ATAC LFCs
#             atac_cutoff = filter out rows where atac LFC > cutoff
#             rna_cutoff = filter out rows where rna LFC > cutoff
# Returns:
#          DF containing p-values and r-squared valued
regression <- function(df, atac_cutoff=NA, rna_cutoff=NA){
  # Apply filters
  if(!is.na(atac_cutoff)){
    df <- df[which(abs(df$ATAC_flank_sum_log2FoldChange) < atac_cutoff),]
  }
  if(!is.na(rna_cutoff)){
    df <- df[which(abs(df$RNA_log2FoldChange) < rna_cutoff),]
  }
  
  # Split into genic, 1kb, and 10kb regions
  genic <- df[df$region == "genic",]
  flank_1kb <- df[df$region == "1kb_flank",]
  flank_10kb <- df[df$region == "10kb_flank",]
  
  # Run three separate LMs (using flank summed ATACs)
  genic_lm <- lm(RNA_log2FoldChange ~ ATAC_flank_sum_log2FoldChange, data = genic)
  flank_1kb_lm <- lm(RNA_log2FoldChange ~ ATAC_flank_sum_log2FoldChange, data = flank_1kb)
  flank_10kb_lm <- lm(RNA_log2FoldChange ~ ATAC_flank_sum_log2FoldChange, data = flank_10kb)
  
  # Create stats DF
  stats_df <- data.frame(region = c("genic", "1kb_flank", "10kb_flank"),
                         pval = c(round(lmp(genic_lm), 3), round(lmp(flank_1kb_lm), 3), round(lmp(flank_10kb_lm), 3)),
                         rsquare = c(round(summary(genic_lm)$r.squared, 3), round(summary(flank_1kb_lm)$r.squared, 3), round(summary(flank_10kb_lm)$r.squared, 3)))
  return(stats_df)
}


# Definition: 
#             THIS FUNCTION REPRESENTS FILTER 2) IN SECTION 9 ("Determine Final Island/Mainland Bias").
#             Determine if all LFC values in a row are negative (island bias) or positive (mainland bias). NA and 0 are ignored.
#             The following examples all thus yield TRUE: 1 1 1 | 1 0 NA | -1 -1 -1 | -1 0 -1 | 1 NA 1. Note that this function
#             returns a vector of T/F with the intended use of removing FALSE rows.
# Parameters: 
#             LFC_df = a DF of only LFCs
# Returns:
#          Logical vector of T/F
bias_across_filters <- function(LFC_df){
  # Anything that has LFC = 0 I'm considering NA
  LFC_df[LFC_df == 0] <- NA
  
  # Generate a T/F mask for negative and positive values
  neg_mask <- LFC_df < 0
  pos_mask <- LFC_df > 0
  
  # Get vectors indicating when either all LFCs are negative or all are positive (NAs are omitted)
  all_neg <- apply(neg_mask, 1, (function(x) all(x, na.rm = T)))
  all_pos <- apply(pos_mask, 1, (function(x) all(x, na.rm = T)))
  
  # If either all values or positive OR all are negative, then TRUE. Return this vector so it can be used for filtering
  return(all_neg | all_pos)
}



# 1. Load and Filter Count Files ----
# For ATAC data, we need to decide what to do with equivalent up/downstream regions. For instance, is it relevant
# that the an accessible region 10kb from a venom gene happens to be upstream? Possible, but probably not. Thus,
# equivalent "flanking" genic regions (10kb up/downstream and 1kb up/downstream) can be combined (creating 10kb
# flank and 1kb flank). Most logically, the read counts can be summed between the regions, but optionally the mean
# and max can also be obtained.
# NOTE: filters are applied after conversion to "flank" regions!

samples <- c("DRR0105", "DRR0106", "KW1727", "MM0372")

# Change "flanking" to one of 3 options:
# 1) sum: sum up/downstream categories
# 2) mean: mean of up/downstream categories
# 3) max: get whichever up/downstream category has higher counts
# 4) none: don't combine up/downstream categories
flanking <- "sum"

# Path to folder and HTSeq count file to be used as input
input_folder <- "ATAC_counts/nonunique_all.MAPQ_20"
fname <- "ATAC_adults_no_MM0114.all_TFs.nonunique_all.MAPQ_20.htseq-count.tsv"

# TRUE if gene1234 IDs are in gene names (these are cleaned for unique genes)
has_gene_IDs <- T


# ATAC
# First, process based on up/downstream flanks
atac_counts <- load_atac(paste0(input_folder, "/", fname))

# OPTIONAL: clean gene IDs
if(has_gene_IDs){
  atac_counts <- clean_gene_IDs(atac_counts)
}

# OPTIONAL: combine up/downstream into flanking regions
if(flanking != "none"){
  atac_flank <- to_flank(atac_counts, method = flanking)
} else{
  atac_flank <- atac_counts
}

# Filter using the filter_reads function
atac_flank <- filter_reads(atac_flank, samples)

# Write filtered data to file
filtered_outname <- str_replace(fname, ".tsv", paste0(".flank_", flanking, ".filtered_singletons_sub_1000_counts.tsv"))
write.table(atac_flank, paste0(input_folder, "/", filtered_outname), sep = "\t", row.names = F, quote = F)


# Next, process based on summing counts across all up/downstream regions for a gene (including counts for the gene)
# Add up gene regions
atac_regions <- atac_counts %>%
  group_by(gene) %>%
  summarise(DRR0105 = sum(DRR0105), DRR0106 = sum(DRR0106),
            KW1727 = sum(KW1727), MM0372 = sum(MM0372)) %>%
  ungroup() %>%
  data.frame()

# Filter
atac_regions <- filter_reads(atac_regions, samples)

# Write filtered data to file
region_summed_outname <- str_replace(fname, ".tsv", ".all_gene_regions_summed.filtered_singletons_sub_1000_counts.tsv")
write.table(atac_regions, paste0(input_folder, "/", region_summed_outname), sep = "\t", row.names = F, quote = F)



# RNA
# Path to folder and HTSeq count file to be used as input
rna_dir <- "RNA_counts/nonunique_all.MAPQ_10"
rna_fname <- paste0("RNA_adults_no_MM0114.all_TFs.nonunique_all.MAPQ_10.htseq-count.tsv")

# Read input
rna <- read.table(paste0(rna_dir, "/", rna_fname), sep = "\t", header = T)

# OPTIONAL: clean gene IDs
if(has_gene_IDs){
  rna <- clean_gene_IDs(rna, is_rna = T)
}

# Filter
rna <- filter_reads(rna, samples)

# Write filtered data to file
rna_outname <- str_replace(rna_fname, ".tsv", ".filtered_singletons_sub_1000_counts.tsv")
write.table(rna, paste0(rna_dir, "/", rna_outname), sep = "\t", row.names = F, quote = F)




# 2. Run DESeq2 ----
# Design matrix (used for ATAC and RNA)
coldata <- data.frame(condition = factor(c("mainland", "mainland", "island", "island")))
samples <- c("DRR0105", "DRR0106", "KW1727", "MM0372")


# ATAC
# MAPQ cutoff (CHANGE)
atac_mapq <- 20

# Flanking method (CHANGE)
# Can be: sum, mean, max, or none
flank_method <- "sum"

# Paths
atac_dir <- paste0("ATAC_counts/nonunique_all.MAPQ_", atac_mapq)
atac_filtered_input <- paste0(atac_dir, "/ATAC_adults_no_MM0114.all_TFs.nonunique_all.MAPQ_", atac_mapq, ".htseq-count.flank_", flank_method,".filtered_singletons_sub_1000_counts.tsv")

# dds object to throw into DESeq2
atac_flank <- read.table(atac_filtered_input, header = T)
atac_flank_counts <- atac_flank[, samples]
rownames(atac_flank_counts) <- paste0(atac_flank$gene, "|", atac_flank$region)
atac_flank_dds <- DESeqDataSetFromMatrix(countData = atac_flank_counts,
                                         colData = coldata,
                                         design = ~condition)

# DESeq2
atac_flank_dds <- DESeq(atac_flank_dds)
atac_flank_res <- data.frame(results(atac_flank_dds))
atac_flank_res <- atac_flank_res %>%
  mutate(name = rownames(atac_flank_res)) %>%
  relocate(name, .before = 1)
rownames(atac_flank_res) <- NULL
atac_flank_res <- split_name(atac_flank_res)

# Write DESeq results to output
outdir <- paste0("DESeq_output/nonunique_all.MAPQ_", atac_mapq)
outpath <- paste0(outdir, "/ATAC.DESeq.all_TFs.nonunique_all.MAPQ_", atac_mapq, ".flank_", flank_method,".filtered_singletons_sub_1000_counts.csv")
write.csv(atac_flank_res, outpath, row.names = F)


# ATAC ACROSS GENE REGIONS (i.e., sum read counts between up/downstream and genic for each gene)
# dds object to throw into DESeq2
atac_regions_input <- paste0(atac_dir, "/ATAC_adults_no_MM0114.all_TFs.nonunique_all.MAPQ_", atac_mapq, ".htseq-count.all_gene_regions_summed.filtered_singletons_sub_1000_counts.tsv")
atac_regions <- read.table(atac_regions_input, header = T)
atac_regions_counts <- atac_regions[, samples]
rownames(atac_regions_counts) <- atac_regions$gene
atac_regions_dds <- DESeqDataSetFromMatrix(countData = atac_regions_counts,
                                   colData = coldata,
                                   design = ~condition)

# DESeq2
atac_regions_dds <- DESeq(atac_regions_dds)
atac_regions_res <- data.frame(results(atac_regions_dds))
atac_regions_res <- atac_regions_res %>%
  mutate(gene = rownames(atac_regions_res)) %>%
  relocate(gene, .before = 1)
rownames(atac_regions_res) <- NULL

# Write to file
outdir <- paste0("DESeq_output/nonunique_all.MAPQ_", atac_mapq)
outpath <- paste0(outdir, "/ATAC.DESeq.all_TFs.nonunique_all.MAPQ_", atac_mapq, ".gene_all_regions_summed.filtered_singletons_sub_1000_counts.csv")
write.csv(atac_regions_res, outpath, row.names = F)


# RNA
# MAPQ cutoff (CHANGE)
rna_mapq <- 20

# Path
rna_input <- paste0("RNA_counts/nonunique_all.MAPQ_", rna_mapq, "/RNA_adults_no_MM0114.all_TFs.nonunique_all.MAPQ_", rna_mapq,".htseq-count.filtered_singletons_sub_1000_counts.tsv")

# dds object to throw into DESeq2
rna <- read.table(rna_input, header = T)
rna_counts <- rna[, samples]
rownames(rna_counts) <- rna$gene
rna_dds <- DESeqDataSetFromMatrix(countData = rna_counts,
                                   colData = coldata,
                                   design = ~condition)

# DESeq2
rna_dds <- DESeq(rna_dds)
rna_res <- data.frame(results(rna_dds))
rna_res <- rna_res %>%
  mutate(gene = rownames(rna_res)) %>%
  relocate(gene, .before = 1)
rownames(rna_res) <- NULL

# Write to file
rna_output <- paste0("DESeq_output//nonunique_all.MAPQ_", rna_mapq, "/RNADESeq.all_TFs.nonunique_all.MAPQ_", rna_mapq,".htseq-count.filtered_singletons_sub_1000_counts.csv")
write.csv(rna_res, rna_output, row.names = F)


# Combine results and write to file
final_outpath <- paste0("DESeq_output/combined.DESeq.RNA_nonunique_all.MAPQ_", rna_mapq, ".ATAC_nonunique_all.MAPQ_", atac_mapq, ".flank_", flank_method,"_region_sum.csv")
colnames(atac_flank_res)[3:ncol(atac_flank_res)] <- paste0("ATAC_flank_sum_", colnames(atac_flank_res)[3:ncol(atac_flank_res)])
colnames(rna_res)[2:ncol(rna_res)] <- paste0("RNA_", colnames(rna_res)[2:ncol(rna_res)])
colnames(atac_regions_res)[2:ncol(atac_regions_res)] <- paste0("ATAC_region_sum_", colnames(atac_regions_res)[2:ncol(atac_regions_res)])
combined_res <- merge(atac_flank_res, rna_res, by = "gene", all.x = T, sort = F)
combined_res <- merge(combined_res, atac_regions_res, by = "gene", all.x = T, sort = F)
write.csv(combined_res, final_outpath, row.names = F)




# 3. Linear Regression - Sample Counts ----
samples <- c("DRR0105", "DRR0106", "KW1727", "MM0372")

# Load count data
atac_flank <- read.table("ATAC_counts/nonunique_all.MAPQ_10/ATAC_adults_no_MM0114.all_TFs.nonunique_all.MAPQ_10.htseq-count.flank_sum.filtered_singletons_sub_1000_counts.tsv", header = T)
colnames(atac_flank)[3:ncol(atac_flank)] <-  paste0("ATAC_", colnames(atac_flank)[3:ncol(atac_flank)])
rna <- read.table("RNA_counts/nonunique_all.MAPQ_10/RNA.ATAC_adults.counts.nonunique_all.filtered_singletons_sub_1000_counts.tsv", header = T)
colnames(rna)[2:ncol(rna)] <-  paste0("RNA_", colnames(rna)[2:ncol(rna)])

# Combine by gene
combine_count <- merge(atac_flank, rna, by = "gene", all.x = T, sort = F)

# An LM is run for each sample (4 samples) and each region within each sample (3 regions).
# Hence, 12 LMs are run. A loop is used to automate the task and a stats DF is created to
# aggregate r2 and model pvals.
lm_n <- length(samples) * length(unique(combine_count$region))
stats_df <- data.frame(sample = character(lm_n),
                       region = character(lm_n),
                       sample_n = numeric(lm_n),
                       r_squared = numeric(lm_n),
                       model_pval = numeric(lm_n))
i <- 1
for(sample in samples){
  for(region in c("genic", "1kb_flank", "10kb_flank")){
    # Run lm
    formula <- as.formula(paste0("RNA_", sample, " ~ ", "ATAC_", sample))
    data <- combine_count[combine_count$region == region,]
    current_lm <- lm(formula, data = data)
    
    # Extract relevant model pval and r-squared (non adjusted)
    rsquared <- round(summary(current_lm)$r.squared, 3)
    model_pval <- round(lmp(current_lm), 3)
    
    # Create vector and add to stats df
    stats_vec <- c(sample, region, nrow(data), rsquared, model_pval)
    stats_df[i, ] <- stats_vec
    
    # Increment
    i <- i + 1
  }
}

# Report stats
# NOTE: all genic regions are significant, all but one 1kb_flank are significant, and all 10kb are non-significant
stats_df




# 4. Linear Regression - LFC ----
# Load results from each filtering parameter
all0 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_0.ATAC_nonunique_all.MAPQ_0.flank_sum_region_sum.csv")
all10 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_all.MAPQ_10.flank_sum_region_sum.csv")
none10 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_none.MAPQ_10.flank_sum_region_sum.csv")
all20 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_20.ATAC_nonunique_all.MAPQ_20.flank_sum_region_sum.csv")

# Run regressions for each
print("nonunique=all, MAPQ=0")
regression(all0)

print("nonunique=all, MAPQ=10")
regression(all10)

print("nonunique=none, MAPQ=10")
regression(none10)

print("nonunique=all, MAPQ=20")
regression(all20)

# Run regressions with outliers removed
print("nonunique=all, MAPQ=0")
regression(all0, atac_cutoff = 4, rna_cutoff = 4)

print("nonunique=all, MAPQ=10")
regression(all10, rna_cutoff = 5)

print("nonunique=none, MAPQ=10")
regression(none10, atac_cutoff = 5, rna_cutoff = 5)

print("nonunique=all, MAPQ=20")
regression(all20, rna_cutoff = 4)




# 5. Plot - LFC Regressions ----
combined_lfc <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_none.MAPQ_10.flank_sum_region_sum.csv")
lfc_regression <- ggplot(combined_lfc, aes(x = RNA_log2FoldChange, y = ATAC_flank_sum_log2FoldChange, color = region)) +
  geom_point(aes(shape = region), size = 3) +
  geom_smooth(method = "lm", se = F) +
  scale_color_brewer(palette = "Dark2") +
  guides(colour = guide_legend(nrow = 1)) +
  # annotate("text", x = -6, y = c(2, 1.6, 1.2), label = c("R2=0.065, p=0.13", "R2=0.025, p=0.45", "R2=0.110, p=0.02"),
  #          size = 8, color = c("#1B9E77", "#D95F02", "#7570B3")) +
  theme_bw() +
  theme(text = element_text(size = 20),
        legend.position = "top")

# Filter outliers and re-plot
combined_lfc_filter <- combined_lfc[which(abs(combined_lfc$ATAC_flank_sum_log2FoldChange) < 5),]
combined_lfc_filter <- combined_lfc_filter[which(abs(combined_lfc_filter$RNA_log2FoldChange) < 5),]
lfc_regression_no_outliers <- ggplot(combined_lfc_filter, aes(x = RNA_log2FoldChange, y = ATAC_flank_sum_log2FoldChange, color = region)) +
  geom_point(aes(shape = region), size = 3) +
  geom_smooth(method = "lm", se = F) +
  scale_color_brewer(palette = "Dark2") +
  guides(colour = guide_legend(nrow = 1)) +
  # annotate("text", x = -6, y = c(2, 1.6, 1.2), label = c("R2=0.065, p=0.13", "R2=0.025, p=0.45", "R2=0.110, p=0.02"),
  #          size = 8, color = c("#1B9E77", "#D95F02", "#7570B3")) +
  theme_bw() +
  theme(text = element_text(size = 20),
        legend.position = "top")

# Combine plots and save
regression_plot <- plot_grid(lfc_regression,
                             lfc_regression_no_outliers,
                             nrow = 1)
annotate_figure(regression_plot, top = text_grob("RNA nonunique=all, MAPQ=20 | ATAC nonunique=all, MAPQ=20", 
                                            color = "black", face = "bold", size = 30))

ggsave("plots/regressions/LFC_regression.RNA_nonunique_all.MAPQ_20.ATAC_nonunique_all.MAPQ_20.no_MM0114.pdf",
       width = 18,
       height = 12)




# 6. Plot - Volcano ----
# Load combined LFC file
combined_lfc <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_all.MAPQ_10.flank_sum_region_sum.csv")

# Plot based on flank sums
atac_flank <- prep_volcano(combined_lfc[, 1:8], "ATAC_flank_sum_padj", "ATAC_flank_sum_log2FoldChange", lfc_cutoff = 1, pval_cutoff = 0.9)

# Volcano
flank_sums <- ggplot(atac_flank, aes(x = ATAC_flank_sum_log2FoldChange, y = log_padj, label = gene_label_all, color = bias)) +
  geom_point(size = 3) +
  geom_text_repel(max.overlaps = Inf, box.padding = 0.25, point.padding = 1) +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  ggtitle("Flank Regions Summed") +
  xlab("Log2 fold change") +
  ylab("-Log10 FDR") +
  scale_color_manual(values = c("firebrick", "navy", "darkgray"), name = "") +
  scale_x_continuous(breaks = -13:13, labels = -13:13) +
  theme_bw() +
  theme(text = element_text(size = 20),
        legend.position = "bottom")


# Plot based on region sums
atac_region <- prep_volcano(combined_lfc[, c(1, 2, 15:ncol(combined_lfc))], "ATAC_region_sum_padj", "ATAC_region_sum_log2FoldChange", lfc_cutoff = 1, pval_cutoff = 0.9, gene_region_summed = T)

# Volcano
combined_regions <- ggplot(atac_region, aes(x = ATAC_region_sum_log2FoldChange, y = log_padj, label = gene_label_all, color = bias)) +
  geom_point(size = 3) +
  geom_text_repel(max.overlaps = Inf, box.padding = 0.75) +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  ggtitle("Counts Summed Across Gene Peak Regions") +
  xlab("Log2 fold change") +
  ylab("-Log10 FDR") +
  scale_color_manual(values = c("firebrick", "navy", "darkgray"), name = "") +
  scale_x_continuous(breaks = -13:13, labels = -13:13) +
  theme_bw() +
  theme(text = element_text(size = 20),
        legend.position = "bottom")


# Combine into a single plot
volcano <- ggarrange(flank_sums,
                     combined_regions,
                     nrow = 1,
                     common.legend = T, legend = "bottom")
annotate_figure(volcano, top = text_grob("nonunique=all, MAPQ=10", color = "black", face = "bold", size = 30))

ggsave("plots/volcanoes/volcano.ATAC.all_TFs.mainland_vs_island.nonunique_all.MAPQ_10.no_MM0114.pdf",
       width = 18,
       height = 12)


# Plot based on RNA
rna <- combined_lfc[!is.na(combined_lfc$RNA_baseMean), c(1, 2, 9:14)]
rna <- rna[which(rna$region == "genic"),]
rna <- prep_volcano(rna, "RNA_padj", "RNA_log2FoldChange", lfc_cutoff = 1, add_region = F)

# Volcano
ggplot(rna, aes(x = RNA_log2FoldChange, y = log_padj, label = gene_label_all, color = bias)) +
  geom_point(size = 3) +
  geom_text_repel(max.overlaps = Inf, box.padding = 0.75) +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  ggtitle("RNA-seq") +
  xlab("Log2 fold change") +
  ylab("-Log10 FDR") +
  scale_color_manual(values = c("firebrick", "navy", "darkgray"), name = "") +
  scale_x_continuous(breaks = -13:13, labels = -13:13) +
  theme_bw() +
  theme(text = element_text(size = 20),
        legend.position = "bottom")

ggsave("plots/RNA.volcano.nonunique_all.pdf",
       height = 12,
       width = 18)




# 7. Write LFC Flank Sum Genes to Table ----
# nonunique_none, MAPQ=10
combined_lfc <- read.csv("DESeq_output/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_none.MAPQ_10.flank_sum_region_sum.csv")
none_10 <- prep_volcano(combined_lfc[, 1:8], "ATAC_flank_sum_padj", "ATAC_flank_sum_log2FoldChange", lfc_cutoff = 1)
none_10 <- none_10[none_10$gene_label_all != "", c("name_pretty", "bias", "ATAC_flank_sum_log2FoldChange", "ATAC_flank_sum_padj")]
colnames(none_10) <- c("name", "none_10.bias", "none_10.LFC", "none_10.padj")

# nonunique_all, MAPQ=10
combined_lfc <- read.csv("DESeq_output/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_all.MAPQ_10.flank_sum_region_sum.csv")
all_10 <- prep_volcano(combined_lfc[, 1:8], "ATAC_flank_sum_padj", "ATAC_flank_sum_log2FoldChange", lfc_cutoff = 1)
all_10 <- all_10[all_10$gene_label_all != "", c("name_pretty", "bias", "ATAC_flank_sum_log2FoldChange", "ATAC_flank_sum_padj")]
colnames(all_10) <- c("name", "all_10.bias", "all_10.LFC", "all_10.padj")

# nonunique_all, MAPQ=0
combined_lfc <- read.csv("DESeq_output/combined.DESeq.RNA_nonunique_all.MAPQ_0.ATAC_nonunique_all.MAPQ_0.flank_sum_region_sum.csv")
all_0 <- prep_volcano(combined_lfc[, 1:8], "ATAC_flank_sum_padj", "ATAC_flank_sum_log2FoldChange", lfc_cutoff = 1)
all_0 <- all_0[all_0$gene_label_all != "", c("name_pretty", "bias", "ATAC_flank_sum_log2FoldChange", "ATAC_flank_sum_padj")]
colnames(all_0) <- c("name", "all_0.bias", "all_0.LFC", "all_0.padj")

# nonunique_all, MAPQ=20
combined_lfc <- read.csv("DESeq_output/combined.DESeq.RNA_nonunique_all.MAPQ_20.ATAC_nonunique_all.MAPQ_20.flank_sum_region_sum.csv")
all_20 <- prep_volcano(combined_lfc[, 1:8], "ATAC_flank_sum_padj", "ATAC_flank_sum_log2FoldChange", lfc_cutoff = 1)
all_20 <- all_20[all_20$gene_label_all != "", c("name_pretty", "bias", "ATAC_flank_sum_log2FoldChange", "ATAC_flank_sum_padj")]
colnames(all_20) <- c("name", "all_20.bias", "all_20.LFC", "all_20.padj")

# Combine all
dfs <- list(none_10, all_10, all_0, all_20)
dfs <- dfs %>% reduce(full_join, by = "name")
dfs <- dfs[order(dfs$none_10.bias, dfs$all_10.bias, dfs$all_0.bias, dfs$all_20.bias),]

# Write to file
write.csv(dfs, "plots/volcanoes/biased_genes/ATAC.all.LFC_1.csv", row.names = F)




# 8. Write LFC Region Sum Genes to Table ----
# nonunique_none, MAPQ=10
combined_lfc <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_none.MAPQ_10.flank_sum_region_sum.csv")
none_10 <- prep_volcano(combined_lfc[, c(1, 2, 15:ncol(combined_lfc))], "ATAC_region_sum_padj", "ATAC_region_sum_log2FoldChange", lfc_cutoff = 1)
none_10 <- none_10[none_10$gene_label_all != "", c("name_pretty", "bias", "ATAC_region_sum_log2FoldChange", "ATAC_region_sum_padj")]
colnames(none_10) <- c("name", "none_10.bias", "none_10.LFC", "none_10.padj")

# nonunique_all, MAPQ=10
combined_lfc <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_all.MAPQ_10.flank_sum_region_sum.csv")
all_10 <- prep_volcano(combined_lfc[, c(1, 2, 15:ncol(combined_lfc))], "ATAC_region_sum_padj", "ATAC_region_sum_log2FoldChange", lfc_cutoff = 1)
all_10 <- all_10[all_10$gene_label_all != "", c("name_pretty", "bias", "ATAC_region_sum_log2FoldChange", "ATAC_region_sum_padj")]
colnames(all_10) <- c("name", "all_10.bias", "all_10.LFC", "all_10.padj")

# nonunique_all, MAPQ=0
combined_lfc <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_0.ATAC_nonunique_all.MAPQ_0.flank_sum_region_sum.csv")
all_0 <- prep_volcano(combined_lfc[, c(1, 2, 15:ncol(combined_lfc))], "ATAC_region_sum_padj", "ATAC_region_sum_log2FoldChange", lfc_cutoff = 1)
all_0 <- all_0[all_0$gene_label_all != "", c("name_pretty", "bias", "ATAC_region_sum_log2FoldChange", "ATAC_region_sum_padj")]
colnames(all_0) <- c("name", "all_0.bias", "all_0.LFC", "all_0.padj")

# nonunique_all, MAPQ=20
combined_lfc <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_20.ATAC_nonunique_all.MAPQ_20.flank_sum_region_sum.csv")
all_20 <- prep_volcano(combined_lfc[, c(1, 2, 15:ncol(combined_lfc))], "ATAC_region_sum_padj", "ATAC_region_sum_log2FoldChange", lfc_cutoff = 1)
all_20 <- all_20[all_20$gene_label_all != "", c("name_pretty", "bias", "ATAC_region_sum_log2FoldChange", "ATAC_region_sum_padj")]
colnames(all_20) <- c("name", "all_20.bias", "all_20.LFC", "all_20.padj")

# Combine all
dfs <- list(none_10, all_10, all_0, all_20)
dfs <- dfs %>% reduce(full_join, by = "name")
dfs <- dfs[order(dfs$none_10.bias, dfs$all_10.bias, dfs$all_0.bias, dfs$all_20.bias),]

# I'm lazy so just fixing the region sums in post. Basically, the above copy-paste code uses region labels (genic, 10kb, etc) that make no sense.
# We're summing across all regions of a gene, so "genic" is the same as "10kb". In fact, look at "dfs" in its current state, you'll see that
# all the different LAAO-1 genes have identical values for the different regions. Here, I'm stripping the "(region)" part of the gene name
# then dropping duplicate rows
dfs$name <- str_replace(dfs$name, " \\(.*\\)", "")
dfs <- dfs[!duplicated(dfs),]

# Look across all filters to see if the region is biased towards 1) only island, 2) only mainland, or 3) neither (i.e., some island bias, some mainland bias)
bias_df <- dfs[, c("none_10.bias", "all_10.bias", "all_0.bias", "all_20.bias")]
island_n <- rowSums(apply(bias_df, 2, {function(x) x == "Island"}), na.rm = T)
mainland_n <- rowSums(apply(bias_df, 2, {function(x) x == "Mainland"}), na.rm = T)
bias_df$island_n <- island_n
bias_df$mainland_n <- mainland_n
bias_df$overall_bias <- "Neither"
bias_df[bias_df$island_n == 0 & bias_df$mainland_n > 0, "overall_bias"] <- "Mainland"
bias_df[bias_df$island_n > 0 & bias_df$mainland_n == 0, "overall_bias"] <- "Island"
dfs <- cbind(dfs, bias_df[, c("island_n", "mainland_n", "overall_bias")])

# Sort by bias and write to file
dfs <- dfs[order(dfs$overall_bias),]
write.csv(dfs, "plots/volcanoes/biased_genes/region_sum//ATAC.all.region_sum.LFC_1.csv", row.names = F)




# 9. Determine Final Island/Mainland Bias ----
# 
# I am considering a gene island or mainland biased under the following 4 conditions:
# 1) Must exceed a certain LFC and pval cutoff (both are inclusive)
# 2) Across filters, the gene is consistently biased (i.e., never island under one filter but mainland under another)
# 3) There are >1 filters with consistent bias
# 4) Across regions, the gene is consistently biased (e.g., it is not the case that 10kb is island biased but 1kb is mainland)
# 
# For 1), I can use whatever cutoff I feel like for LFC (typically >|1|) and pval (typically >log(pval); FDR is too restrictive).
# NOTE: the order matters! I should apply the LFC/pval cutoff first before filter 2 (otherwise, non-significant LFCs may spuriously indicate
#       inconsistent bias). Similarly, I should remove regions with only a single filter passing the cutoffs before filter 4.


# Cutoffs - these can be changed to whatever I think is reasonable
LFC_cutoff <- 1
pval_cutoff <- 0.9


# Load combined LFC file
all_10 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_all.MAPQ_10.flank_sum_region_sum.csv")
all_0 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_0.ATAC_nonunique_all.MAPQ_0.flank_sum_region_sum.csv")
all_20 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_20.ATAC_nonunique_all.MAPQ_20.flank_sum_region_sum.csv")
none_10 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_none.MAPQ_10.flank_sum_region_sum.csv")


# Each file has different genes, so I need to create a list of all genes and serially merge
# First, rename cols so everything merges nice and APPLY FILTER 1) (second to last bit of the dplyr statements)
all_10 <- all_10 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  filter(abs(ATAC_flank_sum_log2FoldChange) >= LFC_cutoff & ATAC_flank_sum_pvalue <= pval_cutoff) %>%
  rename(all_10_LFC = ATAC_flank_sum_log2FoldChange, all_10_pval = ATAC_flank_sum_pvalue, all_10_FDR = ATAC_flank_sum_padj)

all_0 <- all_0 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  filter(abs(ATAC_flank_sum_log2FoldChange) >= LFC_cutoff & ATAC_flank_sum_pvalue <= pval_cutoff) %>%
  rename(all_0_LFC = ATAC_flank_sum_log2FoldChange, all_0_pval = ATAC_flank_sum_pvalue, all_0_FDR = ATAC_flank_sum_padj)

all_20 <- all_20 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  filter(abs(ATAC_flank_sum_log2FoldChange) >= LFC_cutoff & ATAC_flank_sum_pvalue <= pval_cutoff) %>%
  rename(all_20_LFC = ATAC_flank_sum_log2FoldChange, all_20_pval = ATAC_flank_sum_pvalue, all_20_FDR = ATAC_flank_sum_padj)

none_10 <- none_10 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  filter(abs(ATAC_flank_sum_log2FoldChange) >= LFC_cutoff & ATAC_flank_sum_pvalue <= pval_cutoff) %>%
  rename(none_10_LFC = ATAC_flank_sum_log2FoldChange, none_10_pval = ATAC_flank_sum_pvalue, none_10_FDR = ATAC_flank_sum_padj)

# Next, make a non-redundant list of all genes
genes <- c(all_10$gene_full_name, all_0$gene_full_name, all_20$gene_full_name, none_10$gene_full_name)
combined <- data.frame(gene_full_name = unique(genes))

# Serially merge everything
combined <- merge(combined, all_10, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, all_0, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, all_20, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, none_10, by = "gene_full_name", all.x = T, sort = F)


# Re-generate the gene and region cols
combined <- combined %>%
  mutate(gene = str_split(gene_full_name, "_", simplify = T)[,1]) %>%
  mutate(region = str_split(gene_full_name, "_", simplify = T)[,2]) %>%
  relocate(gene, .before = "gene_full_name") %>%
  relocate(region, .after = "gene") %>%
  select(-gene_full_name)


# APPLY FILTER 2
# RESULT: only a single region has conflicting bias
combined <- combined[bias_across_filters(combined[, c("all_10_LFC", "all_0_LFC", "all_20_LFC", "none_10_LFC")]),]


# Calculate median for each metric
median_df <- data.frame(gene = combined$gene,
                        region = combined$region,
                        median_LFC = apply(combined[, c("all_10_LFC", "all_0_LFC", "all_20_LFC", "none_10_LFC")], 1, (function (x) median(x, na.rm = T))),
                        median_pval = apply(combined[, c("all_10_pval", "all_0_pval", "all_20_pval", "none_10_pval")], 1, (function (x) median(x, na.rm = T))),
                        median_FDR = apply(combined[, c("all_10_FDR", "all_0_FDR", "all_20_FDR", "none_10_FDR")], 1, (function (x) median(x, na.rm = T))),
                        filter_n = apply(combined[, c("all_10_LFC", "all_0_LFC", "all_20_LFC", "none_10_LFC")], 1, (function (x) sum(!is.na(x)))))


# APPLY FILTER 3
median_df <- median_df[median_df$filter_n > 1,]


# APPLY FILTER 4
# RESULT: no regions are inconsistently biased for a gene
# 
# Here, I'm finding all genes with multiple regions passing the above 3 filters and determining if all such
# regions are consistently mainland or island. If there's inconsistency, the gene is removed
multi_regions <- median_df %>%
  mutate(is_pos = median_LFC > 0, is_neg = median_LFC < 0) %>%
  group_by(gene) %>%
  mutate(n = n()) %>%
  filter(n > 1) %>%
  summarize(consistent_bias = all(is_pos) | all(is_neg))

# Get inconsistently biased genes
multi_regions_inconsistent <- multi_regions[!multi_regions$consistent_bias, "gene"]

# Remove these genes
median_df <- median_df[!(median_df$gene %in% multi_regions_inconsistent$gene),]


# This represents the final candidate list of island or mainland biased genes. Write this list to file
median_df_out <- median_df %>%
  mutate(bias = if_else(median_LFC > 0, "Mainland", "Island")) %>%
  relocate(bias, .after = "region") %>%
  arrange(gene)
write.csv(median_df_out, "DESeq_output/DESeq.ATAC.all_filters_median.candidate_biased_genes.csv", row.names = F)




# 10. Plot - Final Island/Mainland Bias Volcano ----
# 
# Previously, I've been selecting one random filter and plotting it. Here, I attempt to synthesize across filters and generate
# a single plot. I do this by loading in the candidate bias list obtained in step 9 above, which will represent the biased
# genes in the plot. For all other genes, I am only removing those which are inconsistently biased across filters for a region.
# Finally, to obtain a single point per gene, I am keeping whichever region has max(|LFC|).


# Load candidate biased genes
biased_genes <- read.csv("DESeq_output/DESeq.ATAC.all_filters_median.candidate_biased_genes.csv")



# PROCESS NON-CANDIDATES FOR PLOTTING
# Shitty lazy coding, copy/paste merging from step 9 above but without LFC/pval cutoffs
all_10 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_all.MAPQ_10.flank_sum_region_sum.csv")
all_0 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_0.ATAC_nonunique_all.MAPQ_0.flank_sum_region_sum.csv")
all_20 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_20.ATAC_nonunique_all.MAPQ_20.flank_sum_region_sum.csv")
none_10 <- read.csv("DESeq_output/no_TF/combined.DESeq.RNA_nonunique_all.MAPQ_10.ATAC_nonunique_none.MAPQ_10.flank_sum_region_sum.csv")

# Each file has different genes, so I need to create a list of all genes and serially merge
# First, rename cols so everything merges nice
all_10 <- all_10 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  rename(all_10_LFC = ATAC_flank_sum_log2FoldChange, all_10_pval = ATAC_flank_sum_pvalue, all_10_FDR = ATAC_flank_sum_padj)

all_0 <- all_0 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  rename(all_0_LFC = ATAC_flank_sum_log2FoldChange, all_0_pval = ATAC_flank_sum_pvalue, all_0_FDR = ATAC_flank_sum_padj)

all_20 <- all_20 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  rename(all_20_LFC = ATAC_flank_sum_log2FoldChange, all_20_pval = ATAC_flank_sum_pvalue, all_20_FDR = ATAC_flank_sum_padj)

none_10 <- none_10 %>%
  mutate(gene_full_name = paste0(gene, "_", region)) %>%
  select(gene_full_name, ATAC_flank_sum_log2FoldChange, ATAC_flank_sum_pvalue, ATAC_flank_sum_padj) %>%
  rename(none_10_LFC = ATAC_flank_sum_log2FoldChange, none_10_pval = ATAC_flank_sum_pvalue, none_10_FDR = ATAC_flank_sum_padj)

# Next, make a non-redundant list of all genes
genes <- c(all_10$gene_full_name, all_0$gene_full_name, all_20$gene_full_name, none_10$gene_full_name)
combined <- data.frame(gene_full_name = unique(genes))

# Serially merge everything
combined <- merge(combined, all_10, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, all_0, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, all_20, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, none_10, by = "gene_full_name", all.x = T, sort = F)

# Re-generate the gene and region cols
combined <- combined %>%
  mutate(gene = str_split(gene_full_name, "_", simplify = T)[,1]) %>%
  mutate(region = str_split(gene_full_name, "_", simplify = T)[,2]) %>%
  relocate(gene, .before = "gene_full_name") %>%
  relocate(region, .after = "gene") %>%
  select(-gene_full_name)


# Remove the candidate biased genes
combined <- combined[!(combined$gene %in% biased_genes$gene),]


# Remove regions with an inconsistent bias across filters (filter 2 in step 9 above)
combined <- combined[bias_across_filters(combined[, c("all_10_LFC", "all_0_LFC", "all_20_LFC", "none_10_LFC")]),]


# Get median LFC, pval, and FDR
median_df <- data.frame(gene = combined$gene,
                        region = combined$region,
                        median_LFC = apply(combined[, c("all_10_LFC", "all_0_LFC", "all_20_LFC", "none_10_LFC")], 1, (function (x) median(x, na.rm = T))),
                        median_pval = apply(combined[, c("all_10_pval", "all_0_pval", "all_20_pval", "none_10_pval")], 1, (function (x) median(x, na.rm = T))),
                        median_FDR = apply(combined[, c("all_10_FDR", "all_0_FDR", "all_20_FDR", "none_10_FDR")], 1, (function (x) median(x, na.rm = T))))



# PREP ALL GENES FOR PLOTTING
# Create the label col for candidate biased genes
median_df_plot <- median_df
median_df_plot$gene_label <- ""
median_df_plot$bias <- "No change"


# Add the candidates back in
median_df_plot <- biased_genes %>%
  select(-filter_n) %>%
  mutate(gene_label = gene) %>%
  rbind(median_df_plot)


# For plotting purposes, I only want to show one point per gene (rather than multiple regions for a single gene).
# Hence, for genes with >1 region, I am selecting whichever region has the highest |LFC|
median_df_plot <- median_df_plot %>%
  group_by(gene) %>%
  mutate(greatest_LFC = max(abs(median_LFC))) %>%
  filter(abs(median_LFC) == greatest_LFC) %>%
  ungroup() %>%
  select(-greatest_LFC) %>%
  as.data.frame()


# Transform pval and FDR using -log10
median_df_plot$median_log_pval <- -log10(median_df_plot$median_pval)
median_df_plot$median_log_FDR <- -log10(median_df_plot$median_FDR)


# Instead of running the above, load the saved plot DF
median_df_plot <- read.csv("plots/volcanoes/biased_genes/flank_sum/ATAC.LFC_1.pval_0.9.median_filter.max_LFC.consistent_bias.13-Jan-2025.DGG.csv")


# Volcano
ggplot(median_df_plot, aes(x = median_LFC, y = median_log_FDR, label = gene_label, color = bias)) +
  geom_point(size = 3) +
  geom_text_repel(max.overlaps = Inf, box.padding = 0.25, point.padding = 1) +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  ggtitle("Flank regions summed, median across filters, max(|LFC|) across gene regions, cutoffs: LFC >= 1 & pval <= 0.9") +
  xlab("Log2 fold change") +
  ylab("-Log10 p-value") +
  scale_color_manual(values = c("firebrick", "navy", "darkgray"), name = "") +
  scale_x_continuous(breaks = -13:13, labels = -13:13) +
  theme_bw() +
  theme(text = element_text(size = 20),
        legend.position = "bottom")


# Save the plot and write the final plotting DF to file
ggsave("plots/volcanoes/volcano.ATAC.mainland_vs_island_adults.LFC_1.pval_0.9.median_filter.max_LFC.consistent_bias.13-Jan-2025.DGG.png",
       width = 24,
       height = 12)

write.csv(median_df_plot, "plots/volcanoes/biased_genes/flank_sum/ATAC.LFC_1.pval_0.9.median_filter.max_LFC.consistent_bias.13-Jan-2025.DGG.csv", row.names = F)




# 11. Raw Counts for Sam's Volcano ----
# 
# Sam is generating all final volcanos for consistency. The package he uses takes raw HTSeq counts as input,
# so I'm obtaining counts for genes/regions on the basis of my plotting DF (generated at the end of step 10 above),
# filtering counts on this list, then taking the median across my 4 HTSeq filters. Ideally, this should generate
# an equivalent plot to what I made in step 10.


# Load plotting DF from step 10
plot_df <- read.csv("plots/volcanoes/biased_genes/flank_sum/ATAC.LFC_1.pval_0.9.median_filter.max_LFC.consistent_bias.13-Jan-2025.DGG.csv")


# Load all ATAC counts
all_10_counts  <- read.table("ATAC_counts/nonunique_all.MAPQ_10/no_TF/ATAC.adults_no_MM0114.counts.nonunique_all.flank_summed.filtered_singletons_sub_1000_counts.tsv",
                             header = T, sep = "\t")
all_0_counts  <- read.table("ATAC_counts/nonunique_all.MAPQ_0/no_TF/ATAC.adults_no_MM0114.nonunique_all.MAPQ_0.htseq-count.flank_summed.filtered_singletons_sub_1000_counts.tsv",
                            header = T, sep = "\t")
all_20_counts  <- read.table("ATAC_counts/nonunique_all.MAPQ_20/no_TF/ATAC.adults_no_MM0114.nonunique_all.MAPQ_20.htseq-count.flank_summed.filtered_singletons_sub_1000_counts.tsv",
                             header = T, sep = "\t")
none_10_counts  <- read.table("ATAC_counts/nonunique_none.MAPQ_10/no_TF/ATAC.adults_no_MM0114.counts.nonunique_none.flank_summed.filtered_singletons_sub_1000_counts.tsv",
                              header = T, sep = "\t")


# Similar song and dance as in steps 9/10 above to generate a merged list across filters for each region
all_10_counts <- all_10_counts %>%
  mutate(gene_full_name = paste0(gene, "_", str_replace(region, "_flank", ""))) %>%
  select(-gene, -region) %>%
  rename(all_10_DRR0105 = DRR0105, all_10_DRR0106 = DRR0106, all_10_KW1727 = KW1727, all_10_MM0372 = MM0372)

all_0_counts <- all_0_counts %>%
  mutate(gene_full_name = paste0(gene, "_", str_replace(region, "_flank", ""))) %>%
  select(-gene, -region) %>%
  rename(all_0_DRR0105 = DRR0105, all_0_DRR0106 = DRR0106, all_0_KW1727 = KW1727, all_0_MM0372 = MM0372)

all_20_counts <- all_20_counts %>%
  mutate(gene_full_name = paste0(gene, "_", str_replace(region, "_flank", ""))) %>%
  select(-gene, -region) %>%
  rename(all_20_DRR0105 = DRR0105, all_20_DRR0106 = DRR0106, all_20_KW1727 = KW1727, all_20_MM0372 = MM0372)

none_10_counts <- none_10_counts %>%
  mutate(gene_full_name = paste0(gene, "_", str_replace(region, "_flank", ""))) %>%
  select(-gene, -region) %>%
  rename(none_10_DRR0105 = DRR0105, none_10_DRR0106 = DRR0106, none_10_KW1727 = KW1727, none_10_MM0372 = MM0372)

# Make a non-redundant list of all genes
genes <- c(all_10_counts$gene_full_name, all_0_counts$gene_full_name, all_20_counts$gene_full_name, none_10_counts$gene_full_name)
combined <- data.frame(gene_full_name = unique(genes))

# Serially merge everything
combined <- merge(combined, all_10_counts, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, all_0_counts, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, all_20_counts, by = "gene_full_name", all.x = T, sort = F)
combined <- merge(combined, none_10_counts, by = "gene_full_name", all.x = T, sort = F)


# Use the plot DF list to keep only counts that I ended up plotting. This represents the final
# list of genes (with 1 region per gene) to be plotted
plot_df_list <- paste0(plot_df$gene, "_", plot_df$region)
combined <- combined[combined$gene_full_name %in% plot_df_list,]


# Re-generate the gene col
combined <- combined %>%
  mutate(gene = str_split(gene_full_name, "_", simplify = T)[,1]) %>%
  relocate(gene, .before = "gene_full_name") %>%
  select(-gene_full_name)


# Finally, get the median number of counts across each filter
median_atac_counts <- data.frame(gene = combined$gene,
                                 median_DRR0105 = apply(combined[, c("all_10_DRR0105", "all_0_DRR0105", "all_20_DRR0105", "none_10_DRR0105")], 1, (function (x) round(median(x, na.rm = T)))),
                                 median_DRR0106 = apply(combined[, c("all_10_DRR0106", "all_0_DRR0106", "all_20_DRR0106", "none_10_DRR0106")], 1, (function (x) round(median(x, na.rm = T)))),
                                 median_KW1727 = apply(combined[, c("all_10_KW1727", "all_0_KW1727", "all_20_KW1727", "none_10_KW1727")], 1, (function (x) round(median(x, na.rm = T)))),
                                 median_MM0372 = apply(combined[, c("all_10_MM0372", "all_0_MM0372", "all_20_MM0372", "none_10_MM0372")], 1, (function (x) round(median(x, na.rm = T)))))


# Write to file
write.csv(median_atac_counts, "ATAC_counts/ATAC_adults_no_MM0114.htseq-count.all_gene_regions_summed.filtered_singletons_sub_1000_counts.median_filters.14-Jan-2025.DGG.csv", row.names = F)




# 12. Plot - EnhancedVolcano Final ----
# Load in plottable DF
plot_df <- read.csv("plots/volcanoes/biased_genes/flank_sum/ATAC.LFC_1.pval_0.9.median_filter.max_LFC.consistent_bias.13-Jan-2025.DGG.csv") %>%
  mutate(gene = str_replace(gene, "VENOM-", ""), gene_label = str_replace(gene_label, "VENOM-", "")) %>%
  rename(FDR = median_FDR, log2FoldChange = median_LFC)
rownames(plot_df) <- plot_df$gene

# Color candidate biased genes
keyvals <- if_else(plot_df$bias == "Island", "#AA000E", if_else(plot_df$bias == "Mainland", "#00008B", "#7F7F7F"))
names(keyvals)[keyvals == '#00008B'] <- 'Mainland biased'
names(keyvals)[keyvals == '#7F7F7F'] <- 'No bias'
names(keyvals)[keyvals == '#AA000E'] <- 'Island biased'


# x/y lims WITH beta-defensin outlier
# xlim = c(-3.5, 5),
# ylim = c(0, 8),

# x/y lims WITHOUT beta-defensin outlier
xlim = c(-3.5, 3)
ylim = c(0, 2)


pdf("plots/volcanoes/EnhancedVolcano.ATAC.DGG_filters.pdf", width = 5, height = 6)
EnhancedVolcano(plot_df,
                lab = rownames(plot_df),
                x = 'log2FoldChange',
                y = 'FDR',
                ylab = bquote(~-Log[10] ~ FDR),
                title = "Island Adult - Mainland Adult",
                subtitle = NULL,
                caption = NULL,
                selectLab = plot_df$gene_label,
                pCutoff = 0.05,
                FCcutoff = 1,
                pointSize = 2.0,
                labSize = 3,
                labCol = 'black',
                labFace = 'bold',
                colAlpha = 1,
                legendLabSize = 14,
                legendIconSize = 4.0,
                legendPosition = 'bottom',
                drawConnectors = TRUE,
                widthConnectors = 0.5,
                colConnectors = 'black', 
                max.overlaps = 100, 
                arrowheads = FALSE,
                gridlines.major = FALSE,
                gridlines.minor = FALSE,
                border = "full",
                xlim = xlim,
                ylim = ylim,
                colCustom = keyvals)
dev.off()
