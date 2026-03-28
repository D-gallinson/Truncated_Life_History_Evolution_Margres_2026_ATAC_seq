library(argparse)

# GTF MUST BE POSITION SORTED

# CLI arguments
parser <- ArgumentParser()
parser$add_argument("gtf_path", help="Path to the GTF file")
parser$add_argument("-o", "--output", type="character", default="", help="Path to write output to. If not provided, only stats are displayed")
args <- parser$parse_args()

# Read GTF
gtf <- read.table(args$gtf_path, sep = "\t")

# Find where overlaps occur by comparing the end of one locus to the beginning of the next
bp <- gtf$V5[1:nrow(gtf)-1] - gtf$V4[2:nrow(gtf)]
bp <- c(bp, -100)
gtf$bp <- bp

# Find where the chromosome changes
# e.g., if we're at the end of chrom1:1000000-1200000, the next locus will be
# something like chrom2:1-500, making bp 1200000 - 500 a very large positive number
# which falsely implies overlap
chrom <- gtf$V1[1:nrow(gtf)-1] == gtf$V1[2:nrow(gtf)]
chrom <- c(chrom, F)
gtf$chrom <- chrom

# Overlap only occurs where the end - beginning bp is positive and the chroms are the same
gtf$overlap <- F
gtf[gtf$bp >= 0 & gtf$chrom == T, "overlap"] <- T

# And bookends occur when there's a 1bp difference between two loci
gtf$bookends <- F
gtf[gtf$bp == -1 & gtf$chrom == T, "bookends"] <- T

# Print stats
paste0("Number of overlapping loci = ", sum(gtf$overlap))
paste0("Number of bookend loci = ", sum(gtf$bookends))

# Optionally write to file
if(args$output != ""){
  write.table(gtf[gtf$overlap == T | gtf$bookends,], args$output, sep = "\t", col.names = F, row.names = F, quote = F)
}