# ================================================================
# Combine DESeq2 Sex-Specific Results Across Diseases + Annotation
# ================================================================

cat("=== COMBINING RESULTS ===\n")

# Make sure each disease table has unique column names
all_results_named <- lapply(names(all_results), function(disease) {
  df <- all_results[[disease]]
  
  # Rename all columns except "gene" to include the disease name
  colnames(df)[-1] <- paste(colnames(df)[-1], disease, sep = "_")
  
  return(df)
})

# Merge all disease tables by "gene"
combined_results <- Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE),
                           all_results_named)

# Optional: set gene as rownames
rownames(combined_results) <- combined_results$gene

cat("✓ Combined results contain",
    nrow(combined_results), "genes and", ncol(combined_results) - 1, "columns\n")

# ================================================================
# Order columns so each disease's results are grouped together
# ================================================================
disease_order <- names(all_results)

# Start with "gene" column
ordered_cols <- "gene"

# For each disease, grab its columns in logical order
for (disease in disease_order) {
  disease_cols <- grep(paste0("_", disease, "$"),
                       colnames(combined_results), value = TRUE)
  
  # Order within disease: male, female, interaction
  order_pattern <- c("log2FC_male", "pval_male", "padj_male",
                     "log2FC_female", "pval_female", "padj_female",
                     "log2FC_interaction", "pval_interaction", "padj_interaction")
  
  disease_cols <- unlist(lapply(order_pattern, function(p) {
    grep(paste0("^", p, "_", disease, "$"), disease_cols, value = TRUE)
  }))
  
  ordered_cols <- c(ordered_cols, disease_cols)
}

# Reorder combined results
combined_results <- combined_results[, ordered_cols]

cat("✓ Columns ordered by disease and effect type\n")


# ================================================================
# Gene Annotation with biomaRt
# ================================================================

cat("=== STARTING GENE ANNOTATION ===\n")
annotated_results <- combined_results  # placeholder before annotation


# Load package
if (!requireNamespace("biomaRt", quietly = TRUE)) {
  install.packages("biomaRt")
}
library(biomaRt)

cat("=== STARTING GENE ANNOTATION ===\n")

# Connect to Ensembl (human genes, current release)
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Get annotation for all genes in combined_results
# Assumes your "gene" column contains Ensembl IDs without version numbers
gene_ids <- gsub("\\..*$", "", combined_results$gene)  # remove version suffix 

annotation <- getBM(
  attributes = c("ensembl_gene_id",
                 "hgnc_symbol",
                 "gene_biotype",
                 "description"),
  filters    = "ensembl_gene_id",
  values     = gene_ids,
  mart       = mart
)

# Merge annotation with combined results
annotated_results <- merge(annotation,
                           combined_results,
                           by.x = "ensembl_gene_id",
                           by.y = "gene",
                           all.y = TRUE)

# Optional: reorder so annotation columns are first
annotation_cols <- c("ensembl_gene_id",
                     "hgnc_symbol",
                     "gene_biotype",
                     "description")
other_cols <- setdiff(colnames(annotated_results), annotation_cols)
annotated_results <- annotated_results[, c(annotation_cols, other_cols)]

cat("✓ Annotation complete — table now has",
    nrow(annotated_results),"rows and",ncol(annotated_results),"columns\n")

# Save to file
write.csv(annotated_results,
          "~/DESeq2/results/combined_results_with_annotation.csv",
          row.names = FALSE)


