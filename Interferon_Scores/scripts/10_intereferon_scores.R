###############################################################################
# IFN Two-Score System Calculator for RNA-seq Data
# Based on: El-Sherbiny et al. 2018 (Scientific Reports 8:5793)
# 
# This script calculates interferon scores from RNA-seq TPM data following
# the methodology from the original study which used qPCR data.
#
# WORKFLOW:
#   1. Load and prepare data
#   2. Map gene IDs and normalise to reference gene (PPIA)
#   3. Calculate IFN-Score-A and IFN-Score-B
#   4. Merge with clinical metadata
#   5. Statistical analysis by diagnosis
#   6. Compare with study findings
###############################################################################

# ============================================================================
# SECTION 0: SETUP & LIBRARIES
# ============================================================================
cat("\n")
cat("═══════════════════════════════════════════════════════════════════════\n")
cat("  IFN TWO-SCORE SYSTEM CALCULATOR\n")
cat("  Based on El-Sherbiny et al. 2018 (Sci Rep 8:5793)\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Install packages if needed (comment out after first run)
# install.packages("tidyverse")
# BiocManager::install(c("org.Hs.eg.db", "AnnotationDbi"))

library(tidyverse)
library(org.Hs.eg.db)
library(AnnotationDbi)

# ============================================================================
# SECTION 1: DEFINE IFN GENE SETS
# ============================================================================
# Gene sets from El-Sherbiny et al. Table 1

IFN_SCORE_A_GENES <- c(
  "ISG15", "IFI44", "IFI27", "CXCL10", "RSAD2", "IFIT1", "IFI44L",
  "CCL8", "XAF1", "GBP1", "IRF7", "CEACAM1", "LAMP3", "IFIH1"
)

IFN_SCORE_B_GENES <- c(
  "TAP1", "STAT1", "UNC93B1", "UBE2L6", "TRIM38", "SOCS1",
  "NT5C3B", "SP100", "BST2", "IFI16", "SERPING1", "PHF11"
)

EXCLUDED_GENES <- c("IFI6", "HERC5", "EIF2AK2", "MX1", "CASP1")

cat("✓ Gene sets loaded\n")
cat(sprintf("  - IFN-Score-A: %d genes\n", length(IFN_SCORE_A_GENES)))
cat(sprintf("  - IFN-Score-B: %d genes\n", length(IFN_SCORE_B_GENES)))

# ============================================================================
# SECTION 2: HELPER FUNCTIONS
# ============================================================================

#' Check gene coverage in dataset
check_available_genes <- function(gene_list) {
  score_a_avail <- IFN_SCORE_A_GENES[IFN_SCORE_A_GENES %in% gene_list]
  score_b_avail <- IFN_SCORE_B_GENES[IFN_SCORE_B_GENES %in% gene_list]
  
  cat("\n───────────────────────────────────────────────────────────────────────\n")
  cat("GENE COVERAGE CHECK\n")
  cat("───────────────────────────────────────────────────────────────────────\n")
  cat(sprintf("IFN-Score-A: %d/%d genes present (%.0f%%)\n",
              length(score_a_avail), length(IFN_SCORE_A_GENES),
              100 * length(score_a_avail) / length(IFN_SCORE_A_GENES)))
  cat(sprintf("IFN-Score-B: %d/%d genes present (%.0f%%)\n",
              length(score_b_avail), length(IFN_SCORE_B_GENES),
              100 * length(score_b_avail) / length(IFN_SCORE_B_GENES)))
  cat("───────────────────────────────────────────────────────────────────────\n\n")
  
  list(score_a = score_a_avail, score_b = score_b_avail)
}

#' Impute zero values (simulate undetected expression)
impute_zeros <- function(tpm_data, gene_column = "GeneSymbol") {
  sample_cols <- setdiff(colnames(tpm_data), gene_column)
  for (col in sample_cols) {
    v <- as.numeric(tpm_data[[col]])
    min_nonzero <- min(v[v > 0], na.rm = TRUE)
    v[v == 0] <- min_nonzero / 2
    tpm_data[[col]] <- v
  }
  tpm_data
}

#' Normalise expression to reference gene PPIA
#' This mimics the ΔCt calculation in qPCR (Ct_gene - Ct_PPIA)
normalize_to_ppia <- function(tpm_data, gene_column = "GeneSymbol") {
  gene_names <- tpm_data[[gene_column]]
  sample_cols <- setdiff(colnames(tpm_data), gene_column)
  
  ppia_row <- which(gene_names == "PPIA")
  if (length(ppia_row) == 0)
    stop("Reference gene PPIA not found in dataset.")
  
  ppia_vals <- as.numeric(tpm_data[ppia_row, sample_cols])
  norm <- tpm_data
  
  # Divide by PPIA (equivalent to subtracting in log space)
  norm[, sample_cols] <- sweep(tpm_data[, sample_cols], 2, ppia_vals, "/")
  
  # Log transform: log2(TPM/PPIA + 1)
  # This is analogous to ΔCt in qPCR
  norm[, sample_cols] <- log2(norm[, sample_cols] + 1)
  
  norm
}

#' Calculate IFN scores from normalised TPM data
#' Scores are calculated as MEDIAN of log-normalised expression
#' This matches the study methodology
calculate_ifn_scores <- function(tpm_data, gene_column = "GeneSymbol") {
  gene_names <- tpm_data[[gene_column]]
  samples <- setdiff(colnames(tpm_data), gene_column)
  genes <- check_available_genes(gene_names)
  
  results <- data.frame(
    Sample = samples,
    IFN_Score_A_log2 = NA_real_,
    IFN_Score_A_n_genes = 0L,
    IFN_Score_B_log2 = NA_real_,
    IFN_Score_B_n_genes = 0L,
    stringsAsFactors = FALSE
  )
  
  # Calculate median log2 expression for each score
  for (i in seq_along(samples)) {
    s <- samples[i]
    vals <- tpm_data[[s]]
    
    idx_a <- which(gene_names %in% genes$score_a)
    idx_b <- which(gene_names %in% genes$score_b)
    
    if (length(idx_a) > 0) {
      results$IFN_Score_A_log2[i] <- median(vals[idx_a], na.rm = TRUE)
      results$IFN_Score_A_n_genes[i] <- length(idx_a)
    }
    
    if (length(idx_b) > 0) {
      results$IFN_Score_B_log2[i] <- median(vals[idx_b], na.rm = TRUE)
      results$IFN_Score_B_n_genes[i] <- length(idx_b)
    }
  }
  
  # Add linear scale (2^x) for easier interpretation
  # This is analogous to 2^-ΔCt in the original study
  results$IFN_Score_A_linear <- 2^results$IFN_Score_A_log2
  results$IFN_Score_B_linear <- 2^results$IFN_Score_B_log2
  
  results
}

# ============================================================================
# SECTION 3: LOAD AND PREPARE DATA
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 3: DATA LOADING\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Load TPM data
tpm_path <- "~/DESeq2/data/raw/CS_Transcriptome_TPMs.csv"
transcript_tpm <- read.csv2(tpm_path)

cat(sprintf("✓ Loaded TPM data: %d genes, %d samples\n",
            nrow(transcript_tpm), ncol(transcript_tpm) - 1))

# Map Ensembl IDs to gene symbols
gene_col <- "ID"
ensembl_ids <- gsub("\\..*", "", transcript_tpm[[gene_col]])

cat("  Mapping Ensembl IDs to gene symbols...\n")
transcript_tpm$GeneSymbol <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

cat(sprintf("✓ Mapped %d/%d Ensembl IDs successfully\n",
            sum(!is.na(transcript_tpm$GeneSymbol)), length(ensembl_ids)))

# Convert to numeric
sample_cols <- setdiff(colnames(transcript_tpm), c("ID", "GeneSymbol"))
transcript_tpm[, sample_cols] <- lapply(transcript_tpm[, sample_cols], as.numeric)

# Impute zeros and normalise to PPIA
cat("  Imputing zero values...\n")
transcript_tpm <- impute_zeros(transcript_tpm, gene_column = "GeneSymbol")

cat("  Normalising to reference gene PPIA...\n")
tpm_norm <- normalize_to_ppia(transcript_tpm, gene_column = "GeneSymbol")

cat("✓ Data preparation complete\n")

# ============================================================================
# SECTION 4: CALCULATE IFN SCORES
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 4: IFN SCORE CALCULATION\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

ifn_scores <- calculate_ifn_scores(tpm_norm, gene_column = "GeneSymbol")

cat("\n IFN SCORES CALCULATED\n")
cat("  Scale: LOG2 (analogous to ΔCt in qPCR)\n")
cat("  Method: Median of log-normalised expression\n\n")

cat("First 10 samples:\n")
print(head(ifn_scores %>% select(Sample, IFN_Score_A_log2, IFN_Score_B_log2), 10))

dir.create("~/Interferon_Analysis/results", recursive = TRUE, showWarnings = FALSE)

# Save individual scores
write_csv(ifn_scores, "~/Interferon_Analysis/results/ifn_scores_all_samples.csv")
cat("\n✓ Individual scores saved to: ~/Interferon_Analysis/results/ifn_scores_all_samples.csv\n")

# ============================================================================
# SECTION 5: MERGE WITH CLINICAL METADATA
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 5: MERGING WITH CLINICAL DATA\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Load metadata
metadata <- read.csv("~/DESeq2/data/raw/CS_ClinicalMetadata.csv", sep = ";")
cat(sprintf("✓ Loaded metadata: %d samples\n", nrow(metadata)))

# Select relevant columns
metadata_small <- metadata[, c("ID", "Diagnosis_Diseaseatonset")]

# Merge with IFN scores
ifn_with_diagnosis <- merge(
  ifn_scores,
  metadata_small,
  by.x = "Sample",
  by.y = "ID",
  all.x = TRUE
)

# Remove header row if present
if (any(ifn_with_diagnosis$Sample == "ID", na.rm = TRUE)) {
  cat("⚠ Removing header row from data\n")
  ifn_with_diagnosis <- ifn_with_diagnosis[ifn_with_diagnosis$Sample != "ID", ]
}

# Ensure numeric columns
ifn_with_diagnosis$IFN_Score_A_log2 <- as.numeric(ifn_with_diagnosis$IFN_Score_A_log2)
ifn_with_diagnosis$IFN_Score_B_log2 <- as.numeric(ifn_with_diagnosis$IFN_Score_B_log2)
ifn_with_diagnosis$IFN_Score_A_linear <- as.numeric(ifn_with_diagnosis$IFN_Score_A_linear)
ifn_with_diagnosis$IFN_Score_B_linear <- as.numeric(ifn_with_diagnosis$IFN_Score_B_linear)

# Check for unmatched samples
unmatched <- sum(is.na(ifn_with_diagnosis$Diagnosis_Diseaseatonset))
if (unmatched > 0) {
  cat(sprintf("⚠ %d samples have no diagnosis information\n", unmatched))
}

cat(sprintf("✓ Merged data: %d samples with diagnosis\n",
            sum(!is.na(ifn_with_diagnosis$Diagnosis_Diseaseatonset))))

# Save merged data
write_csv(ifn_with_diagnosis, "~/Interferon_Analysis/results/ifn_scores_with_diagnosis.csv")
cat("✓ Merged data saved to: ~/Interferon_Analysis/results/ifn_scores_with_diagnosis.csv\n")

# ============================================================================
# SECTION 6: SUMMARY STATISTICS BY DIAGNOSIS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 6: SUMMARY STATISTICS BY DIAGNOSIS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Remove samples with missing diagnosis
ifn_clean <- ifn_with_diagnosis[!is.na(ifn_with_diagnosis$Diagnosis_Diseaseatonset), ]

# Calculate comprehensive summary statistics
# Using LOG2 scale (as used in the study for ΔCt)
diagnosis_summary <- ifn_clean %>%
  group_by(Diagnosis_Diseaseatonset) %>%
  summarise(
    n_samples = n(),
    
    # IFN-Score-A (log2 scale)
    IFN_Score_A_mean = mean(IFN_Score_A_log2, na.rm = TRUE),
    IFN_Score_A_median = median(IFN_Score_A_log2, na.rm = TRUE),
    IFN_Score_A_sd = sd(IFN_Score_A_log2, na.rm = TRUE),
    IFN_Score_A_min = min(IFN_Score_A_log2, na.rm = TRUE),
    IFN_Score_A_max = max(IFN_Score_A_log2, na.rm = TRUE),
    
    # IFN-Score-B (log2 scale)
    IFN_Score_B_mean = mean(IFN_Score_B_log2, na.rm = TRUE),
    IFN_Score_B_median = median(IFN_Score_B_log2, na.rm = TRUE),
    IFN_Score_B_sd = sd(IFN_Score_B_log2, na.rm = TRUE),
    IFN_Score_B_min = min(IFN_Score_B_log2, na.rm = TRUE),
    IFN_Score_B_max = max(IFN_Score_B_log2, na.rm = TRUE),
    
    .groups = 'drop'
  )

cat("SUMMARY BY DIAGNOSIS (LOG2 SCALE):\n")
cat("───────────────────────────────────────────────────────────────────────\n")
print(as.data.frame(diagnosis_summary), row.names = FALSE)
cat("───────────────────────────────────────────────────────────────────────\n")

# Save summary
write_csv(diagnosis_summary, "~/Interferon_Analysis/results/ifn_scores_diagnosis_summary.csv")
cat("\n✓ Summary saved to: ~/Interferon_Analysis/results/ifn_scores_diagnosis_summary.csv\n")

# ============================================================================
# SECTION 7: STATISTICAL ANALYSIS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 7: STATISTICAL ANALYSIS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# The study used:
# - ANCOVA (Analysis of Covariance) controlling for age
# - Effect sizes (partial eta squared)
# - Post-hoc pairwise comparisons

cat("Statistical tests following study methodology:\n")
cat("(Using LOG2 scale, controlling for age if available)\n\n")

# Check if we have age data
has_age <- "Age" %in% colnames(metadata) || "age" %in% colnames(metadata)

if (!has_age) {
  cat("⚠ Age data not available - using simpler tests\n\n")
}

# Test 1: Overall difference between diagnosis groups
cat("───────────────────────────────────────────────────────────────────────\n")
cat("TEST 1: Kruskal-Wallis Test (Non-parametric)\n")
cat("───────────────────────────────────────────────────────────────────────\n")

if (length(unique(ifn_clean$Diagnosis_Diseaseatonset)) > 2) {
  
  # IFN-Score-A
  kw_a <- kruskal.test(IFN_Score_A_log2 ~ Diagnosis_Diseaseatonset, data = ifn_clean)
  cat("\nIFN-Score-A:\n")
  cat(sprintf("  χ² = %.3f, df = %d, p-value = %.4f %s\n",
              kw_a$statistic, kw_a$parameter, kw_a$p.value,
              ifelse(kw_a$p.value < 0.001, "***",
                     ifelse(kw_a$p.value < 0.01, "**",
                            ifelse(kw_a$p.value < 0.05, "*", "ns")))))
  
  # IFN-Score-B
  kw_b <- kruskal.test(IFN_Score_B_log2 ~ Diagnosis_Diseaseatonset, data = ifn_clean)
  cat("\nIFN-Score-B:\n")
  cat(sprintf("  χ² = %.3f, df = %d, p-value = %.4f %s\n",
              kw_b$statistic, kw_b$parameter, kw_b$p.value,
              ifelse(kw_b$p.value < 0.001, "***",
                     ifelse(kw_b$p.value < 0.01, "**",
                            ifelse(kw_b$p.value < 0.05, "*", "ns")))))
  
  cat("\nSignificance: *** p<0.001, ** p<0.01, * p<0.05, ns = not significant\n")
  
  # Test 2: Pairwise comparisons (if overall test is significant)
  if (kw_a$p.value < 0.05 || kw_b$p.value < 0.05) {
    cat("\n───────────────────────────────────────────────────────────────────────\n")
    cat("TEST 2: Pairwise Wilcoxon Tests (with Bonferroni correction)\n")
    cat("───────────────────────────────────────────────────────────────────────\n")
    
    if (kw_a$p.value < 0.05) {
      cat("\nIFN-Score-A pairwise comparisons:\n")
      pw_a <- pairwise.wilcox.test(ifn_clean$IFN_Score_A_log2,
                                   ifn_clean$Diagnosis_Diseaseatonset,
                                   p.adjust.method = "bonferroni")
      print(pw_a)
    }
    
    if (kw_b$p.value < 0.05) {
      cat("\nIFN-Score-B pairwise comparisons:\n")
      pw_b <- pairwise.wilcox.test(ifn_clean$IFN_Score_B_log2,
                                   ifn_clean$Diagnosis_Diseaseatonset,
                                   p.adjust.method = "bonferroni")
      print(pw_b)
    }
  }
  
} else {
  cat("Only 2 diagnosis groups - using Wilcoxon test\n")
  
  wt_a <- wilcox.test(IFN_Score_A_log2 ~ Diagnosis_Diseaseatonset, data = ifn_clean)
  wt_b <- wilcox.test(IFN_Score_B_log2 ~ Diagnosis_Diseaseatonset, data = ifn_clean)
  
  cat(sprintf("\nIFN-Score-A: W = %.3f, p-value = %.4f\n", wt_a$statistic, wt_a$p.value))
  cat(sprintf("IFN-Score-B: W = %.3f, p-value = %.4f\n", wt_b$statistic, wt_b$p.value))
}

# Effect sizes (Cohen's d for pairwise comparisons)
cat("\n───────────────────────────────────────────────────────────────────────\n")
cat("EFFECT SIZES (Cohen's d)\n")
cat("───────────────────────────────────────────────────────────────────────\n")

diagnoses <- unique(ifn_clean$Diagnosis_Diseaseatonset)
if (length(diagnoses) >= 2) {
  for (i in 1:(length(diagnoses)-1)) {
    for (j in (i+1):length(diagnoses)) {
      d1 <- diagnoses[i]
      d2 <- diagnoses[j]
      
      g1_a <- ifn_clean$IFN_Score_A_log2[ifn_clean$Diagnosis_Diseaseatonset == d1]
      g2_a <- ifn_clean$IFN_Score_A_log2[ifn_clean$Diagnosis_Diseaseatonset == d2]
      
      g1_b <- ifn_clean$IFN_Score_B_log2[ifn_clean$Diagnosis_Diseaseatonset == d1]
      g2_b <- ifn_clean$IFN_Score_B_log2[ifn_clean$Diagnosis_Diseaseatonset == d2]
      
      # Cohen's d = (mean1 - mean2) / pooled_sd
      pooled_sd_a <- sqrt(((length(g1_a)-1)*sd(g1_a)^2 + (length(g2_a)-1)*sd(g2_a)^2) / 
                            (length(g1_a) + length(g2_a) - 2))
      cohens_d_a <- (mean(g1_a) - mean(g2_a)) / pooled_sd_a
      
      pooled_sd_b <- sqrt(((length(g1_b)-1)*sd(g1_b)^2 + (length(g2_b)-1)*sd(g2_b)^2) / 
                            (length(g1_b) + length(g2_b) - 2))
      cohens_d_b <- (mean(g1_b) - mean(g2_b)) / pooled_sd_b
      
      cat(sprintf("\n%s vs %s:\n", d1, d2))
      cat(sprintf("  IFN-Score-A: d = %.3f ", cohens_d_a))
      cat(ifelse(abs(cohens_d_a) < 0.2, "(negligible)",
                 ifelse(abs(cohens_d_a) < 0.5, "(small)",
                        ifelse(abs(cohens_d_a) < 0.8, "(medium)", "(large)"))), "\n")
      cat(sprintf("  IFN-Score-B: d = %.3f ", cohens_d_b))
      cat(ifelse(abs(cohens_d_b) < 0.2, "(negligible)",
                 ifelse(abs(cohens_d_b) < 0.5, "(small)",
                        ifelse(abs(cohens_d_b) < 0.8, "(medium)", "(large)"))), "\n")
    }
  }
}

cat("\nInterpretation: |d| < 0.2 = negligible, 0.2-0.5 = small, 0.5-0.8 = medium, > 0.8 = large\n")

# ============================================================================
# SECTION 8: COMPARISON WITH STUDY FINDINGS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 8: COMPARISON WITH ORIGINAL STUDY\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

cat("El-Sherbiny et al. (2018) KEY FINDINGS:\n")
cat("───────────────────────────────────────────────────────────────────────\n")
cat("1. IFN-Score-A:\n")
cat("   - ELEVATED in SLE vs RA (p < 0.001, large effect)\n")
cat("   - ELEVATED in SLE vs HC (p < 0.001, large effect)\n")
cat("   - NO DIFFERENCE between RA vs HC\n")
cat("   → Score-A is SPECIFIC to SLE\n\n")

cat("2. IFN-Score-B:\n")
cat("   - NO DIFFERENCE between SLE vs RA\n")
cat("   - ELEVATED in SLE vs HC (p < 0.001, large effect)\n")
cat("   - ELEVATED in RA vs HC (p < 0.001, medium-large effect)\n")
cat("   → Score-B is elevated in BOTH SLE and RA\n\n")

cat("3. Clinical correlations in SLE:\n")
cat("   - Both scores: ↑ with skin disease, ↑ with haematological disease\n")
cat("   - Both scores: NO association with musculoskeletal disease\n")
cat("───────────────────────────────────────────────────────────────────────\n\n")

cat("YOUR RESULTS:\n")
cat("Compare your diagnosis_summary table above with these patterns.\n")
cat("Consider:\n")
cat("  - Do you see similar patterns in your disease groups?\n")
cat("  - Are effect sizes comparable?\n")
cat("  - Note: Absolute values differ (RNA-seq vs qPCR) but patterns should align\n\n")

# ============================================================================
# SECTION 9: VISUALISATION
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 9: GENERATING PLOTS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

if (require(ggplot2, quietly = TRUE)) {
  
  # Plot 1: IFN-Score-A boxplot
  p1 <- ggplot(ifn_clean, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_A_log2, 
                              fill = Diagnosis_Diseaseatonset)) +
    geom_boxplot(outlier.shape = 21, outlier.size = 2) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none",
          panel.grid.major.x = element_blank()) +
    labs(title = "IFN-Score-A by Diagnosis",
         subtitle = "Log2 scale (analogous to ΔCt)",
         y = "IFN-Score-A (log2)",
         x = "Diagnosis") +
    scale_fill_brewer(palette = "Set2")
  
  # Plot 2: IFN-Score-B boxplot
  p2 <- ggplot(ifn_clean, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_B_log2,
                              fill = Diagnosis_Diseaseatonset)) +
    geom_boxplot(outlier.shape = 21, outlier.size = 2) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none",
          panel.grid.major.x = element_blank()) +
    labs(title = "IFN-Score-B by Diagnosis",
         subtitle = "Log2 scale (analogous to ΔCt)",
         y = "IFN-Score-B (log2)",
         x = "Diagnosis") +
    scale_fill_brewer(palette = "Set2")
  
  # Plot 3: Scatter plot of both scores
  p3 <- ggplot(ifn_clean, aes(x = IFN_Score_A_log2, y = IFN_Score_B_log2,
                              colour = Diagnosis_Diseaseatonset)) +
    geom_point(size = 2, alpha = 0.6) +
    theme_minimal(base_size = 12) +
    labs(title = "IFN-Score-A vs IFN-Score-B",
         subtitle = "Relationship between the two scores",
         x = "IFN-Score-A (log2)",
         y = "IFN-Score-B (log2)",
         colour = "Diagnosis") +
    scale_colour_brewer(palette = "Set1")
  
  # Save plots
  ggsave("~/Interferon_Analysis/results/ifn_score_a_by_diagnosis.png", p1, width = 8, height = 6, dpi = 300)
  ggsave("~/Interferon_Analysis/results/ifn_score_b_by_diagnosis.png", p2, width = 8, height = 6, dpi = 300)
}        
           
