library(stringr)
library(dplyr, quietly = T)


# Input and output
annotation_in <- "toxin_genes.TFs.22-Jun-2024.gff"
annotation_out <- "toxin_genes.TFs.categories.22-Jun-2024.gff"

# Load toxin gene annotations
toxin <- read.table(paste0("../Annotations/", annotation_in), sep = "\t", quote = "")
toxin_base <- toxin[, 1:8]


# Convert attribute column to a DF
attribute <- toxin[, ncol(toxin)]
attribute <- data.frame(str_split(attribute, ";", simplify = T))
attr_cols <- attribute[1, ]
attr_cols <- str_split(attr_cols, "=", simplify = T)[, 1]
colnames(attribute) <- attr_cols


# Create different up/downstream classes
# Upstream: from 1000 bp before chromStart to 1 bp before chromStart
upstream_1kb <- toxin_base %>%
  mutate(V5 = V4 - 1, V4 = V4 - 1000) %>%
  cbind(attribute) %>%
  mutate(Name = paste0(Name, "_1kb_upstream"))

# Upstream: from 10000 bp before chromStart to 1001 bp before chromStart (to avoid overlapping with 1kb upstream)
upstream_10kb <- toxin_base %>%
  mutate(V5 = V4 - 1001, V4 = V4 - 10000) %>%
  cbind(attribute) %>%
  mutate(Name = paste0(Name, "_10kb_upstream"))

# Upstream: from 1 bp after chromEnd to 1000 bp after chromEnd
downstream_1kb <- toxin_base %>%
  mutate(V4 = V5 + 1, V5 = V5 + 1000) %>%
  cbind(attribute) %>%
  mutate(Name = paste0(Name, "_1kb_downstream"))

# Upstream: from 1001 bp after chromEnd (to avoid overlapping with 1kb downstream) to 10000 bp after chromEnd
downstream_10kb <- toxin_base %>%
  mutate(V4 = V5 + 1001, V5 = V5 + 10000) %>%
  cbind(attribute) %>%
  mutate(Name = paste0(Name, "_10kb_downstream"))


# Add attribute back as ";" delim
# 1kb upstream
attr_args <- c(upstream_1kb[, 9:ncol(upstream_1kb)], sep = ";")
attribute_1kb <- do.call(paste, attr_args)
upstream_1kb <- cbind(upstream_1kb[, 1:8], attribute_1kb)
colnames(upstream_1kb)[9] <- "V9"

# 10kb upstream
attr_args <- c(upstream_10kb[, 9:ncol(upstream_10kb)], sep = ";")
attribute_10kb <- do.call(paste, attr_args)
upstream_10kb <- cbind(upstream_10kb[, 1:8], attribute_10kb)
colnames(upstream_10kb)[9] <- "V9"

# 1kb downstream
attr_args <- c(downstream_1kb[, 9:ncol(downstream_1kb)], sep = ";")
attribute_1kb <- do.call(paste, attr_args)
downstream_1kb <- cbind(downstream_1kb[, 1:8], attribute_1kb)
colnames(downstream_1kb)[9] <- "V9"

# 10kb downstream
attr_args <- c(downstream_10kb[, 9:ncol(downstream_10kb)], sep = ";")
attribute_10kb <- do.call(paste, attr_args)
downstream_10kb <- cbind(downstream_10kb[, 1:8], attribute_10kb)
colnames(downstream_10kb)[9] <- "V9"


# Bind, sort, and write
toxin_final <- rbind(toxin, upstream_1kb, upstream_10kb, downstream_1kb, downstream_10kb)
toxin_final <- toxin_final[order(toxin_final$V1, toxin_final$V4),]
write.table(toxin_final, paste0("../Annotations/", annotation_out), sep = "\t", quote = F, row.names = F, col.names = F)