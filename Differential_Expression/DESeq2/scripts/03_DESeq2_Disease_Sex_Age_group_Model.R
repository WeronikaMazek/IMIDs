# ==============================================================================
# Sex-specific Differential Gene Expression Analysis in Autoimmune Diseases
# Script 03: Differential Expression Analysis using DESeq2
# (~Age_Group + Disease * Sex) Model
# ==============================================================================
#
# Input: Processed count matrix and metadata
# Output: DE results saved as ".rds" file
# ==============================================================================

####################
## Loading DESeq2 ##
####################

library(BiocParallel)
register(MulticoreParam(6))  #(specific to my laptop's best performance)

BiocManager::install("DESeq2")
library(DESeq2)

# Create output directory
dir.create("~/DESeq2/results",
           recursive = TRUE, showWarnings = FALSE)



##################
# Data wrangling #==============================================================
##################

# Rounding up the counts, as DESeq2 expects integers
transcript_counts_integer <- round(transcript_counts_numeric)

# Changing the storage type(mode) to integer
storage.mode(transcript_counts_integer) <- "integer"

####################
## Filtering Step ##============================================================
####################

# Determine which genes to keep based on expression criteria:
# For each gene (each row in transcript_counts_integer):
#   - Check expression values within each Sex-Disease group
#   - A gene passes if in at least one group, at least 50% of samples
#     have expression counts >= 10


# Create a combined grouping factor for Sex and Disease from metadata
# This groups samples by both Sex and Disease status
group_sex_disease <- interaction(full_metadata$Sex,
                                 full_metadata$Disease,
                                 drop = TRUE)

## For each gene (row in transcript_counts_integer):
Keep <- apply(transcript_counts_integer, 1, function(gene_expression_counts) {
  
  ## Count how many samples have expression counts >= 10 for each Sex-Disease group
  group_expression_counts <- tapply(gene_expression_counts, group_sex_disease,
                                    function(group_counts) {
    ## Check if at least 50% of the samples in this group have counts >= 10
    sum(group_counts >= 10) >= ceiling(0.5 * length(group_counts))
  })
  
  ## Keep the gene if any group meets the passing criterion
  any(group_expression_counts)
})

# Subset the transcript counts matrix to keep only the filtered genes
filtered_counts <- transcript_counts_integer[Keep, ]

# Calculate summary statistics for filtering
total_genes <- nrow(transcript_counts_integer) # genes before filtering
removed_genes <- total_genes - sum(Keep)       # genes removed by filter

# Print out filtering summary information
cat("Total genes:", total_genes, "\n")
cat("Kept:", sum(Keep), "\n")
cat("Removed:", removed_genes, "\n")
cat("Percentage removed:", round(removed_genes / total_genes * 100, 2), "%\n")


################################
# Visualising how many removed #
################################

library(ggplot2)

# Get mean expression per gene (before filtering)
mean_expr_before <- rowMeans(transcript_counts_integer)

# Get mean expression per gene (after filtering)
mean_expr_after <- rowMeans(transcript_counts_integer[Keep, ])

# Put into one data frame for plotting
expr_df <- data.frame(
  MeanExpression = c(mean_expr_before, mean_expr_after),
  Status = c(rep("Before filtering", length(mean_expr_before)),
             rep("After filtering", length(mean_expr_after)))
)

# Log scale for better visualisation
ggplot(expr_df, aes(x = log10(MeanExpression + 1), fill = Status, color = Status)) +
  geom_density(alpha = 0.75, linewidth = 0.5) +  # alpha closer to 1, thicker outline
  labs(x = "log10(Mean counts + 1)", y = "Density",
       title = "Expression distribution before vs after filtering") +
  scale_fill_manual(values = c("Before filtering" = "#003366",  # dark blue
                               "After filtering" = "#8B0000")) + # dark red
  scale_color_manual(values = c("Before filtering" = "black",   # darker outline blue
                                "After filtering" = "black")) +  # darker outline red
  theme_minimal()

##########
# DESeq2 #======================================================================
##########

dds <- DESeqDataSetFromMatrix(countData = filtered_counts,
                              colData = full_metadata,
                              design = ~ Age_Group + Disease * Sex)




dds <- DESeq(dds, parallel = TRUE)

# View the results
resultsNames(dds)

# Saving the results
saveRDS(dds, "~/DESeq2/results/dds_disease_sex_age_groups_final.rds")

# Use to reload
#dds <- readRDS("~/DESeq2/results/dds_disease_sex_age_groups_final.rds")

