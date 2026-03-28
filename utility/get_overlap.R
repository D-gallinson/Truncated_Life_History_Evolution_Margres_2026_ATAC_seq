library(argparse)

# CLI arguments
parser <- ArgumentParser()
parser$add_argument("gtf_path", help="Path to the GTF file (NOTE: this should be the same GTF for which bedtools merge was run")
parser$add_argument("gtf_merged_path", help="Path to the merged GTF file (NOTE: this file should have 3 cols: chrom, start, end)")
parser$add_argument("-f", "--filter", type = "character", default="", help = "Additional filter to remove only overlaps matching the --filter pattern [default=\"\"]")
parser$add_argument("-o", "--output_base", type="character", default="", help="Base path to write output files to (e.g., -o my_path makes my_path_no_overlap.gtf and my_path_overlap.gtf) [default=\"\"]")
args <- parser$parse_args()

# Open raw GTF and merged GTF
cats <- read.table(args$gtf_path, sep = "\t")
cats_merged <- read.table(args$gtf_merged_path, sep = "\t")

# bedtools merge was run with -d -1 (to avoid merging bookends). For whatever reason,
# this subtracts 1 from chromStart, so 1 is added again
cats_merged$V2 <- cats_merged$V2 + 1
cats_merged$merged <- F

# Merge loci which match (i.e., those which overlapped with nothing else). All others are thus overlaps
cats <- merge(cats, cats_merged, by.x = c("V1", "V4", "V5"), by.y = c("V1", "V2", "V3"), all.x = T, sort = F)
cats <- cats[c(1, 4, 5, 2, 3, 6:10)]

# Get overlapping loci (with optional filter) and non-overlapping loci
cats_overlap <- cats[which(is.na(cats$merged) & grepl(args$filter, cats$V9)), 1:9]
cats_overlap <- cats_overlap[order(cats_overlap$V1, cats_overlap$V4),]
cats_nonoverlap <- cats[!(rownames(cats) %in% rownames(cats_overlap)), 1:9]
cats_nonoverlap <- cats_nonoverlap[order(cats_nonoverlap$V1, cats_nonoverlap$V4),]

# Write overlaps and non-overlaps to file
if(args$output_base != ""){
  args$output_base <- paste0(args$output_base, ".")
}
write.table(cats_nonoverlap, paste0(args$output_base, "non_overlap.gff"), row.names = F, col.names = F, quote = F, sep = "\t")
write.table(cats_overlap, paste0(args$output_base, "overlap.gff"), row.names = F, col.names = F, quote = F, sep = "\t")