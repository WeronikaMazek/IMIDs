# ==============================================================================
# 7. COMPREHENSIVE STATISTICAL SUMMARY
# ==============================================================================

cat("\n=== COMPREHENSIVE STATISTICAL SUMMARY ===\n")

# Ensure Expression column is numeric
expr_long$Expression <- as.numeric(expr_long$Expression)

# Debug: Check data structure
cat("Unique diseases:", paste(unique(expr_long$Disease), collapse = ", "), "\n")
cat("Unique sexes:", paste(unique(expr_long$Sex), collapse = ", "), "\n")

# Get all diseases except CTRL
diseases <- unique(expr_long$Disease)
diseases <- diseases[diseases != "CTRL"]
cat("Diseases to analyze:", paste(diseases, collapse = ", "), "\n")

# For each gene, perform comprehensive statistical tests
statistical_results <- list()

for (gene in names(ensembl_ids)) {
  if (gene %in% expr_long$Gene) {
    gene_data <- expr_long[expr_long$Gene == gene, ]
    cat("\n=== Gene:", gene, "===\n")
    
    # Get control data for comparisons
    ctrl_male <- gene_data[gene_data$Disease == "CTRL" & gene_data$Sex == "Male", "Expression"]
    ctrl_female <- gene_data[gene_data$Disease == "CTRL" & gene_data$Sex == "Female", "Expression"]
    ctrl_male <- ctrl_male[!is.na(ctrl_male)]
    ctrl_female <- ctrl_female[!is.na(ctrl_female)]
    
    cat("Control samples - Males:", length(ctrl_male), "| Females:", length(ctrl_female), "\n")
    
    # === DISEASE vs CONTROL COMPARISONS ===
    for (disease in diseases) {
      disease_data <- gene_data[gene_data$Disease == disease, ]
      
      if (nrow(disease_data) > 0) {
        # Males: Disease vs Control
        disease_male <- disease_data[disease_data$Sex == "Male", "Expression"]
        disease_male <- disease_male[!is.na(disease_male)]
        
        if (length(disease_male) >= 3 & length(ctrl_male) >= 3) {
          tryCatch({
            test_result <- wilcox.test(as.numeric(disease_male), as.numeric(ctrl_male))
            statistical_results[[paste0(gene, "_", disease, "_Male_vs_Ctrl")]] <- data.frame(
              gene = gene,
              comparison = paste0(disease, "_Male_vs_CTRL_Male"),
              group1_n = length(disease_male),
              group1_median = median(disease_male, na.rm = TRUE),
              group2_n = length(ctrl_male),
              group2_median = median(ctrl_male, na.rm = TRUE),
              p_value = test_result$p.value,
              fold_difference = median(disease_male, na.rm = TRUE) / median(ctrl_male, na.rm = TRUE),
              stringsAsFactors = FALSE
            )
            cat(disease, "males vs CTRL males: p =", round(test_result$p.value, 4), "\n")
          }, error = function(e) {
            cat("Error in", disease, "male test:", e$message, "\n")
          })
        }
        
        # Females: Disease vs Control
        disease_female <- disease_data[disease_data$Sex == "Female", "Expression"]
        disease_female <- disease_female[!is.na(disease_female)]
        
        if (length(disease_female) >= 3 & length(ctrl_female) >= 3) {
          tryCatch({
            test_result <- wilcox.test(as.numeric(disease_female), as.numeric(ctrl_female))
            statistical_results[[paste0(gene, "_", disease, "_Female_vs_Ctrl")]] <- data.frame(
              gene = gene,
              comparison = paste0(disease, "_Female_vs_CTRL_Female"),
              group1_n = length(disease_female),
              group1_median = median(disease_female, na.rm = TRUE),
              group2_n = length(ctrl_female),
              group2_median = median(ctrl_female, na.rm = TRUE),
              p_value = test_result$p.value,
              fold_difference = median(disease_female, na.rm = TRUE) / median(ctrl_female, na.rm = TRUE),
              stringsAsFactors = FALSE
            )
            cat(disease, "females vs CTRL females: p =", round(test_result$p.value, 4), "\n")
          }, error = function(e) {
            cat("Error in", disease, "female test:", e$message, "\n")
          })
        }
        
        # Sex differences within disease
        if (length(disease_male) >= 3 & length(disease_female) >= 3) {
          tryCatch({
            test_result <- wilcox.test(as.numeric(disease_male), as.numeric(disease_female))
            statistical_results[[paste0(gene, "_", disease, "_Sex_diff")]] <- data.frame(
              gene = gene,
              comparison = paste0(disease, "_Male_vs_", disease, "_Female"),
              group1_n = length(disease_male),
              group1_median = median(disease_male, na.rm = TRUE),
              group2_n = length(disease_female),
              group2_median = median(disease_female, na.rm = TRUE),
              p_value = test_result$p.value,
              fold_difference = median(disease_male, na.rm = TRUE) / median(disease_female, na.rm = TRUE),
              stringsAsFactors = FALSE
            )
            cat(disease, "sex difference: p =", round(test_result$p.value, 4), "\n")
          }, error = function(e) {
            cat("Error in", disease, "sex comparison:", e$message, "\n")
          })
        }
      }
    }
  }
}

# Convert to data frame and save
if (length(statistical_results) > 0) {
  stats_df <- do.call(rbind, statistical_results)
  write.csv(stats_df, 
            "~/DESeq2/results/interferon_analysis/statistical_summary.csv",
            row.names = FALSE)
  cat("Statistical summary saved with", nrow(stats_df), "comparisons\n")
  
  # Also create a summary table showing significant results
  sig_results <- stats_df[stats_df$p_value < 0.05, ]
  if (nrow(sig_results) > 0) {
    write.csv(sig_results, 
              "~/DESeq2/results/interferon_analysis/significant_results.csv",
              row.names = FALSE)
    cat("Significant results (p < 0.05) saved with", nrow(sig_results), "comparisons\n")
  } else {
    cat("No significant results found (p < 0.05)\n")
  }
  
} else {
  cat("No statistical results to save - check if RA samples are available\n")
  # Create empty file with headers
  empty_df <- data.frame(
    gene = character(0),
    comparison = character(0),
    group1_n = numeric(0),
    group1_median = numeric(0),
    group2_n = numeric(0),
    group2_median = numeric(0),
    p_value = numeric(0),
    fold_difference = numeric(0)
  )
  write.csv(empty_df, 
            "~/DESeq2/results/interferon_analysis/statistical_summary.csv",
            row.names = FALSE)
}

cat("Statistical analysis complete!\n")
cat("Results saved to: ~/DESeq2/results/interferon_analysis/\n")

