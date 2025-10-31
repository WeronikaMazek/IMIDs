# ==============================================================================
# Sex-specific Differential Gene Expression Analysis in Autoimmune Diseases
# Script 04: Extracting DESeq2 results for all diseases (sex-specific analysis)
# ==============================================================================
# Input: DESeq2 object (dds), filtered_counts
# Output: CSV tables containing:
#   * Male Disease vs Male CTRL (main effect)
#   * Female Disease vs Male CTRL (contrast combines main effect + interaction)
#   * Interaction (additive effect of being a female x disease)
# ==============================================================================

# ------------------------
# Parameters
# ------------------------

# Define the diseases from the resultsNames output
diseases <- c("MCTD", "PAPs", "RA", "SjS", "SLE", "SSc", "UCTD")

# Output directory
output_dir <- "~/DESeq2/results/"


# ------------------------
# Helper function: extract results for one disease
# ------------------------

extract_disease_results <- function(dds, disease, filtered_counts, output_dir) {
  
  cat("\nProcessing", disease, "...\n")
  
  # --- Define hardcoded names exactly as in resultsNames(dds) ---
  main_contrast    <- paste0("Disease_", disease, "_vs_CTRL") # Disease main 
  interaction_term <- paste0("Disease", disease, ".SexFemale") # Interaction
  
  # --- Extract results ---
  res_male       <- results(dds, name = main_contrast)
  res_female     <- results(dds, contrast = list(c(main_contrast,
                                                   interaction_term)))
  res_interaction <- results(dds, name = interaction_term)
  
  # --- Combine into one table ---
  res_table <- data.frame(
    gene = rownames(filtered_counts),
    
    log2FC_male   = res_male$log2FoldChange,
    pval_male     = res_male$pvalue,
    padj_male     = res_male$padj,
    
    log2FC_female = res_female$log2FoldChange,
    pval_female   = res_female$pvalue,
    padj_female   = res_female$padj,
    
    log2FC_interaction = res_interaction$log2FoldChange,
    pval_interaction   = res_interaction$pvalue,
    padj_interaction   = res_interaction$padj
  )
  
  # --- Save ---
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  file_path <- file.path(output_dir,
                         paste0("results_", disease, "_interaction_table.csv"))
  write.csv(res_table, file_path, row.names = FALSE)
  
  cat("Saved:", file_path, "\n")
  
  return(res_table)
}

# Run for all diseases
all_results <- lapply(diseases, extract_disease_results,
                      dds = dds,
                      filtered_counts = filtered_counts,
                      output_dir = output_dir)

names(all_results) <- diseases

cat("\nAnalysis complete for:", paste(diseases, collapse = ", "), "\n")

