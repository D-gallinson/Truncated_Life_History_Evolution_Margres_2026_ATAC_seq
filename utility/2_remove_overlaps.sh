module add apps/bedtools

# Remove 10kb up/downstream regions that overlap with anything else
# Find which regions overlap
bedtools merge -i ../../toxin_genes.categories.gff -d -1 > ../tmp_toxin.merged.gff

# Run my script to separate 10kb overlaps out
Rscript get_overlap.R -f 10kb -o ../10kb ../../toxin_genes.categories.gff ../tmp_toxin.merged.gff


# THE BELOW IS LIKELY UNECESSARY
# Find any other peak regions that still overlap and remove them
# Find which regions overlap in the new non-overlapping 10kb file
# bedtools merge -i ../10kb.non_overlap.gff -d -1 > ../tmp_toxin.merged.gff

# # Run my script to separate all other overlaps out
# Rscript get_overlap.R -o ../toxin_genes.categories ../10kb.non_overlap.gff ../tmp_toxin.merged.gff


# Clean up
rm ../tmp*
mv ../10kb.non_overlap.gff ../../toxin_genes.categories.no_10kb_overlap.gff