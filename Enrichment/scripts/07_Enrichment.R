# ============================
# Load required libraries
# ============================
cat("Loading libraries...\n")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(DOSE)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(AnnotationDbi)
})
cat("Libraries loaded successfully!\n")

# ============================
# Filter genes by bias & disease
# ============================
cat("\nFiltering genes by sex bias and disease...\n")
significant_genes_list <- list()

disease_names <- unique(gsub("^log2FC_interaction_", "", 
                             grep("^log2FC_interaction_", colnames(annotated_results), value = TRUE)))

cat("Found diseases:", paste(disease_names, collapse = ", "), "\n")

for (disease in disease_names) {
  cat("Processing disease:", disease, "\n")
  logfc_col <- paste0("log2FC_interaction_", disease)
  pval_col <- paste0("pval_interaction_", disease)
  
  sig_genes <- annotated_results[annotated_results[[pval_col]] < 0.05, ]
  cat("  Significant genes (p < 0.05):", nrow(sig_genes), "\n")
  
  if (nrow(sig_genes) > 0) {
    # FIX: Use ensembl_gene_id instead of gene
    male_genes <- sig_genes$ensembl_gene_id[sig_genes[[logfc_col]] < 0]
    female_genes <- sig_genes$ensembl_gene_id[sig_genes[[logfc_col]] > 0]
    
    male_genes <- male_genes[!is.na(male_genes)]
    female_genes <- female_genes[!is.na(female_genes)]
    
    cat("  Male-biased genes:", length(male_genes), "\n")
    cat("  Female-biased genes:", length(female_genes), "\n")
    
    significant_genes_list[[paste0(disease, "_MaleBiased")]] <- male_genes
    significant_genes_list[[paste0(disease, "_FemaleBiased")]] <- female_genes
  } else {
    cat("  No significant genes found for", disease, "\n")
  }
}

cat("\nTotal gene sets created:", length(significant_genes_list), "\n")
cat("Gene set sizes:\n")
for (name in names(significant_genes_list)) {
  cat("  ", name, ":", length(significant_genes_list[[name]]), "genes\n")
}

# ============================
# Prepare universe genes
# ============================
cat("\nPreparing universe genes...\n")
# FIX: Use ensembl_gene_id instead of gene
universe_genes <- annotated_results$ensembl_gene_id
universe_genes <- universe_genes[!is.na(universe_genes)]
cat("Universe size:", length(universe_genes), "genes\n")

# ============================
# Run enrichment AND create plots immediately
# ============================
cat("\n", rep("=", 50), "\n")
cat("STARTING ENRICHMENT ANALYSIS\n")
cat(rep("=", 50), "\n")

enrichment_results <- list()
plot_results <- list()   # Initialize plot_results here!

for (analysis_name in names(significant_genes_list)) {
  cat("\n", rep("=", 30), "\n")
  cat("ANALYZING:", analysis_name, "\n")
  cat(rep("=", 30), "\n")
  
  enrichment_results[[analysis_name]] <- perform_go_enrichment(
    gene_list = significant_genes_list[[analysis_name]],
    comparison_name = analysis_name,
    universe_genes = universe_genes
  )
  
  # Create plots right after enrichment
  plot_results[[analysis_name]] <- create_enrichment_plots(enrichment_results[[analysis_name]], analysis_name)
}

cat("\n", rep("=", 50), "\n")
cat("ENRICHMENT ANALYSIS COMPLETE\n")
cat(rep("=", 50), "\n")

# ============================
# Save tables and plots
# ============================
cat("\nSaving results...\n")
save(enrichment_results, plot_results, file = "enrichment_results_bias.RData")
cat("Results saved to: enrichment_results_bias.RData\n")

cat("\nSaving tables and plots...\n")
save_enrichment_tables(enrichment_results)
save_enrichment_plots(plot_results)

# ============================
# Display top results in R console
# ============================
cat("\nDisplaying top results in R...\n")
for (name in names(enrichment_results)) {
  res <- enrichment_results[[name]]
  if (is.null(res)) next
  
  cat("\n=== Top 5 results for", name, "===\n")
  
  if (!is.null(res$BP) && !is.null(res$BP@result) && nrow(res$BP@result) > 0) {
    cat("\nGO Biological Process:\n")
    print(head(res$BP@result[order(res$BP@result$p.adjust), ], 5))
  }
  
  if (!is.null(res$KEGG) && !is.null(res$KEGG@result) && nrow(res$KEGG@result) > 0) {
    cat("\nKEGG Pathways:\n")
    print(head(res$KEGG@result[order(res$KEGG@result$p.adjust), ], 5))
  }
}

# ============================
# Summary
# ============================
cat("\n", rep("=", 50), "\n")
cat("ANALYSIS SUMMARY\n")
cat(rep("=", 50), "\n")

cat("Diseases analyzed:", length(disease_names), "\n")
cat("Gene sets analyzed:", length(significant_genes_list), "\n")
cat("Successful enrichments:", sum(!sapply(enrichment_results, is.null)), "\n")

cat("\nEnrichment results summary:\n")
for (name in names(enrichment_results)) {
  result <- enrichment_results[[name]]
  if (!is.null(result)) {
    bp_count <- if (!is.null(result$BP)) nrow(result$BP@result) else 0
    kegg_count <- if (!is.null(result$KEGG)) nrow(result$KEGG@result) else 0
    cat("  ", name, "- GO BP:", bp_count, ", KEGG:", kegg_count, "\n")
  }
}

cat("\nPlots created:", length(plot_results), "\n")
cat("\nAnalysis complete! ✓\n")