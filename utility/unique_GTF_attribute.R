library(argparse)
library(stringr)
library(dplyr)


# CLI arguments
parser <- ArgumentParser()
parser$add_argument("gtf_path", help="Path to the GTF file")
parser$add_argument("-o", "--output", type="character", default="", help="Path to write output to. If not provided, the original file is overwritten")
args <- parser$parse_args()

# Read in GTF
gtf <- read.table(args$gtf_path, sep = "\t")

# Convert attribute column to a DF
attribute <- gtf[, ncol(gtf)]
attribute <- data.frame(str_split(attribute, ";", simplify = T))
attr_cols <- attribute[1, ]
attr_cols <- str_split(attr_cols, "=", simplify = T)[, 1]
colnames(attribute) <- attr_cols

# Add category to gene names
category <- str_split(attribute$category, "=", simplify = T)[, 2]
attribute$gene_name <- paste0(attribute$gene_name, "|", category)

# Add unique identifiers to target column
# Identifiers are added as sequential _1, _2, etc
attribute <- attribute %>%
  group_by(gene_name) %>%
  mutate(unique_ID = 1:n())
attribute$gene_name <- paste0(attribute$gene_name, "_", attribute$unique_ID)
attribute <- attribute[, 1:(ncol(attribute)-1)]

# Convert attribute back to a string and replace the original attribute col
attr_args <- c(attribute, sep = ";")
attribute <- do.call(paste, attr_args)
gtf[, ncol(gtf)] <- attribute

# Write to output
if(args$output == ""){
  args$output <- args$gtf_path
}
write.table(gtf, args$output, sep = "\t", row.names = F, col.names = F, quote = F)