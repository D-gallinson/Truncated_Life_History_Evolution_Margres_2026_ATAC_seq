library(argparse)
library(stringr)


# CLI arguments
parser <- ArgumentParser()
parser$add_argument("closest_path", help="Path to output of bedtools closest")
parser$add_argument("-o", "--output", type="character", default="venom_peaks.gtf", help="Path to write output to [default=venom_peaks.gtf]")
args <- parser$parse_args()

# Read file
closest <- read.table(args$closest_path, sep = "\t")
peaks_start <- nrow(closest)

# Remove peaks on chromosomes that lack a venom gene
# These are identified by all typical venom GTF cols having "."
# Specifically, I'm removing rows if the venom GTF attribute col has "."
closest <- closest[closest$V19 != ".",]

# Get venom gene names for closest genes
venom_names <- str_extract(closest$V19, "(?<=Name=).*(?=;gene=)")

# Get final column containing distance to closest gene
closest_dist <- closest$V20

# Maintain only relevant cols
closest <- closest[, 1:10]
closest$venom_name <- venom_names
closest$dist <- closest_dist

# Remove peaks not within 10kb of a venom gene
closest <- closest[which(abs(closest$dist) <= 10000),]
peaks_end <- nrow(closest)

# Create categories for each peak
closest$category <- ""
closest[which(closest$dist == 0), "category"] <- "genic"
closest[which(closest$dist <= 1000 & closest$dist > 0 & closest$category == ""), "category"] <- "1kb_downstream"
closest[which(closest$dist <= 10000 & closest$dist > 0 & closest$category == ""), "category"] <- "10kb_downstream"
closest[which(closest$dist >= -1000 & closest$dist < 0 & closest$category == ""), "category"] <- "1kb_upstream"
closest[which(closest$dist >= -10000 & closest$dist < 0  & closest$category == ""), "category"] <- "10kb_upstream"

# Write to file
write.table(closest, args$output, sep = "\t", quote = F, row.names = F, col.names = F)

# Print stats
paste0("===== ", args$closest_path, " =====")
paste0("Starting number of peaks: ", peaks_start)
paste0("Ending number of peaks: ", peaks_end)
paste0("Number of peaks removed: ", (peaks_start - peaks_end))