###############################################################################
# Extended IFN Score System Development
# Based on: El-Sherbiny et al. 2018 (Scientific Reports 8:5793)
# Extended with custom interferon gene set
#
# WORKFLOW:
#   1. Load data and gene lists
#   2. Gene filtering and selection criteria
#   3. Correlation analysis and gene clustering
#   4. Parallel analysis to determine number of factors
#   5. Factor Analysis to derive IFN scores
#   6. Clinical validation
###############################################################################

# ============================================================================
# SECTION 0: SETUP & LIBRARIES
# ============================================================================
cat("\n")
cat("═══════════════════════════════════════════════════════════════════════\n")
cat("  EXTENDED IFN SCORE SYSTEM DEVELOPMENT\n")
cat("  Expanding El-Sherbiny et al. 2018 methodology\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

install.packages("psych")

library(tidyverse)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(psych)        # For factor analysis and parallel analysis
library(corrplot)     # For correlation visualization
library(pheatmap)     # For heatmaps

# ============================================================================
# SECTION 1: DEFINE GENE SETS
# ============================================================================

# Original study genes (IFN-Score-A)
ORIGINAL_SCORE_A <- c(
  "ISG15", "IFI44", "IFI27", "CXCL10", "RSAD2", "IFIT1", "IFI44L",
  "CCL8", "XAF1", "GBP1", "IRF7", "CEACAM1", "LAMP3", "IFIH1"
)

# Original study genes (IFN-Score-B)
ORIGINAL_SCORE_B <- c(
  "TAP1", "STAT1", "UNC93B1", "UBE2L6", "TRIM38", "SOCS1",
  "NT5C3B", "SP100", "BST2", "IFI16", "SERPING1", "PHF11"
)

# Original excluded genes
ORIGINAL_EXCLUDED <- c("IFI6", "HERC5", "EIF2AK2", "MX1", "CASP1")

# Your extended interferon gene list (100+ genes)
EXTENDED_IFN_GENES <- c(
  "ADAM9", "ADAR", "AGRN", "ANXA1", "APCDD1", "APOBEC3B", "ARRDC4", 
  "ATP10D", "AZI2", "C3AR1", "CACNA1A", "CARD16", "CASP1", "CCR1", 
  "CCR2", "CD300E", "CD36", "CD86", "CHMP5", "CMPK2", "CTSB", "CYP1B1", 
  "DDX60L", "DHX58", "DISC1", "DUSP3", "DUSP6", "EIF2AK2", "EPHB2", 
  "EPS8L1", "F5", "FAM20A", "FGF13", "FGFR2", "FKBP1B", "FLVCR1", 
  "GPR137B", "GPR171", "GTF2B", "HEATR3", "HERC5", "IFI16", "IFI44", 
  "IFI44L", "IFI6", "IFIH1", "IFIT1", "IFIT2", "IFIT3", "IFIT5", "IFT20", 
  "IL1RN", "ISG15", "ITGAV", "JPH4", "KLF4", "KLF5", "LAMP3", "LARP7", 
  "LGALS3", "LGALS9", "LILRB1", "LILRB4", "LPAR1", "MAP3K1", "MERTK", 
  "MGST1", "MLKL", "MX1", "MX2", "NFKBIZ", "NLRP2", "NLRP3", "NOD2", 
  "NOTCH2", "NRG1", "OAS1", "OAS2", "OAS3", "OASL", "P2RX7", "PAPSS2", 
  "PARP9", "PDCD6IP", "PDLIM5", "PLA2G4A", "PLA2G7", "PLEKHA8", "PLSCR1", 
  "PNPT1", "PTGFR", "RAB10", "RAP1GAP", "RICTOR", "RIGI", "RIN2", 
  "RNF213", "RSAD2", "SCARB2", "SDC4", "SHTN1", "SIGLEC1", "SLC35A1", 
  "SLC46A2", "SMPDL3A", "SP100", "SPPL2A", "SPRY3", "SRGAP2C", "STAT2", 
  "TASL", "TENT5A", "TIAM2", "TNFAIP6", "TNFSF10", "TNFSF13B", "TRBC1", 
  "TRIM22", "TRIM5", "TRIM6", "USP18", "USP25", "VCAN", "VRK2", "XAF1", 
  "XRCC4", "ZBTB20", "IFI27", "CXCL10", "CCL8", "GBP1", "IRF7", 
  "CEACAM1", "TAP1", "STAT1", "UNC93B1", "UBE2L6", "TRIM38", "SOCS1", 
  "NT5C3B", "BST2", "SERPING1", "PHF11", "PPIA"
  )

# Combine and get unique genes
ALL_ORIGINAL <- unique(c(ORIGINAL_SCORE_A, ORIGINAL_SCORE_B))
ALL_GENES <- unique(EXTENDED_IFN_GENES)

cat("Gene set summary:\n")
cat(sprintf("  - Original Score-A genes: %d\n", length(ORIGINAL_SCORE_A)))
cat(sprintf("  - Original Score-B genes: %d\n", length(ORIGINAL_SCORE_B)))
cat(sprintf("  - Total original genes: %d\n", length(ALL_ORIGINAL)))
cat(sprintf("  - Extended gene list: %d\n", length(ALL_GENES)))
cat(sprintf("  - New genes (not in original): %d\n", 
            length(setdiff(ALL_GENES, ALL_ORIGINAL))))

# ============================================================================
# SECTION 2: LOAD AND PREPARE DATA
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 2: DATA LOADING\n")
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

# ============================================================================
# SECTION 3: GENE FILTERING STRATEGY
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 3: GENE FILTERING AND SELECTION\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Check which genes from your extended list are available
available_genes <- intersect(ALL_GENES, transcript_tpm$GeneSymbol)
missing_genes <- setdiff(ALL_GENES, transcript_tpm$GeneSymbol)

cat(sprintf("Available genes: %d/%d (%.1f%%)\n", 
            length(available_genes), length(ALL_GENES),
            100 * length(available_genes) / length(ALL_GENES)))

if (length(missing_genes) > 0) {
  cat("\nMissing genes:\n")
  cat(paste("  -", missing_genes[1:min(10, length(missing_genes))], collapse="\n"))
  if (length(missing_genes) > 10) {
    cat(sprintf("\n  ... and %d more\n", length(missing_genes) - 10))
  }
}

# Extract expression data for available genes
gene_expr_data <- transcript_tpm[transcript_tpm$GeneSymbol %in% available_genes, ]
rownames(gene_expr_data) <- gene_expr_data$GeneSymbol

# ============================================================================
# SECTION 4: FILTERING CRITERIA
# ============================================================================
cat("\n───────────────────────────────────────────────────────────────────────\n")
cat("FILTERING CRITERIA\n")
cat("───────────────────────────────────────────────────────────────────────\n\n")

# Criterion 1: Minimum expression level
# Remove genes with very low expression across all samples
# expr_matrix <- as.matrix(gene_expr_data[, sample_cols])
# mean_expr <- rowMeans(expr_matrix, na.rm = TRUE)
# min_expr_threshold <- quantile(mean_expr, 0.25)  # Keep genes in top 75%
# 
# cat(sprintf("Criterion 1 - Minimum expression (>%.2f TPM): ", min_expr_threshold))
# genes_pass_expr <- names(mean_expr[mean_expr > min_expr_threshold])
# cat(sprintf("%d genes pass\n", length(genes_pass_expr)))
# 
# # Criterion 2: Variability across samples
# # Keep genes that show variation (not constitutively expressed)
# cv <- apply(expr_matrix, 1, function(x) sd(x, na.rm=TRUE) / mean(x, na.rm=TRUE))
# cv_threshold <- quantile(cv, 0.25, na.rm=TRUE)  # Keep genes in top 75% variability
# 
# cat(sprintf("Criterion 2 - Coefficient of variation (>%.2f): ", cv_threshold))
# genes_pass_var <- names(cv[cv > cv_threshold & !is.na(cv)])
# cat(sprintf("%d genes pass\n", length(genes_pass_var)))
# 
# # Criterion 3: Detection rate
# # Keep genes detected in at least 50% of samples
# detection_rate <- rowSums(expr_matrix > 0.1) / ncol(expr_matrix)
# detection_threshold <- 0.5
# 
# cat(sprintf("Criterion 3 - Detection rate (>%.0f%%): ", detection_threshold * 100))
# genes_pass_detect <- names(detection_rate[detection_rate > detection_threshold])
# cat(sprintf("%d genes pass\n", length(genes_pass_detect)))
# 
# # Combine all criteria
# genes_filtered <- Reduce(intersect, list(genes_pass_expr, genes_pass_var, genes_pass_detect))
# 
# cat(sprintf("\n✓ Total genes passing all filters: %d\n", length(genes_filtered)))
# cat(sprintf("  - Original genes retained: %d/%d\n", 
#             length(intersect(genes_filtered, ALL_ORIGINAL)),
#             length(ALL_ORIGINAL)))
# cat(sprintf("  - New genes retained: %d\n", 
#             length(setdiff(genes_filtered, ALL_ORIGINAL))))

# ============================================================================
# SECTION 5: IMPUTE ZEROS AND NORMALIZE TO PPIA
# ============================================================================
# Function to normalize to PPIA (Simplified to only use a column argument)
# We assume the data frame has 'ID' and 'GeneSymbol' columns.
normalize_to_ppia <- function(tpm_data, gene_column = "GeneSymbol") {
  
  # --- STEP 1: Find PPIA Index and Define Sample Columns ---
  
  # Identify gene names from the specified column
  gene_names <- tpm_data[[gene_column]]
  
  # Robustly identify sample columns by excluding known non-numeric columns
  # This list MUST include your gene_column ("GeneSymbol") and the "ID" column.
  non_sample_cols <- c("ID", gene_column)
  sample_cols <- setdiff(colnames(tpm_data), non_sample_cols)
  
  # Find the row index for PPIA
  ppia_row_index <- which(gene_names == "PPIA")
  
  if (length(ppia_row_index) == 0) {
    stop(paste0("Reference gene PPIA not found in the '", gene_column, "' column."))
  }
  
  # --- STEP 2: Perform Normalization ---
  
  # Extract PPIA values from sample columns
  ppia_vals <- as.numeric(tpm_data[ppia_row_index, sample_cols])
  norm <- tpm_data
  
  # Divide by PPIA and log transform
  norm[, sample_cols] <- sweep(tpm_data[, sample_cols], 2, ppia_vals, "/")
  norm[, sample_cols] <- log2(norm[, sample_cols] + 1)
  
  return(norm)
}


# The impute_zeros function should also be run using this same logic.
# (You may need to define gene_expr_data$GeneSymbol <- rownames(gene_expr_data) 
#  before imputation if you want imputation to use the column logic too.)

gene_expr_data$GeneSymbol <- rownames(gene_expr_data)

cat("═══════════════════════════════════════════════════════════════════════\n\n")

# 1. Prepare Unfiltered Data by creating the GeneSymbol column
gene_expr_data$GeneSymbol <- rownames(gene_expr_data)

# 2. Assign the working data frame
gene_expr_filtered <- gene_expr_data 

cat("  Imputing zero values...\n")
# Using the updated impute_zeros function that excludes 'GeneSymbol' and 'ID'
# (Note: You must define 'impute_zeros' to handle 'GeneSymbol' exclusion)
gene_expr_filtered <- impute_zeros(gene_expr_filtered, gene_column = "GeneSymbol")

cat("  Normalizing to reference gene PPIA...\n")
# Using the new, simpler normalization function based on the GeneSymbol column
gene_expr_norm <- normalize_to_ppia(gene_expr_filtered, gene_column = "GeneSymbol")

cat("✓ Data normalization complete using GeneSymbol column.\n")


# ============================================================================
# SECTION 6: CORRELATION ANALYSIS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 6: CORRELATION ANALYSIS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Define the non-sample columns (GeneSymbol and ID)
non_sample_cols <- c("ID", "GeneSymbol")

# Define the sample columns by excluding the non-sample columns
sample_cols <- setdiff(colnames(gene_expr_norm), non_sample_cols)

# 1. Filter out the PPIA gene before creating the matrix
gene_expr_for_cor <- gene_expr_norm[gene_expr_norm$GeneSymbol != "PPIA", ]

# 2. Extract normalized expression matrix from the filtered data
norm_matrix <- as.matrix(gene_expr_for_cor[, sample_cols])

# 3. Set the row names using the GeneSymbol column from the filtered data
rownames(norm_matrix) <- gene_expr_for_cor$GeneSymbol

# 4. Calculate correlation matrix (This should now work without a warning)
cor_matrix <- cor(t(norm_matrix), use = "pairwise.complete.obs")

cat("✓ Correlation matrix calculated successfully, excluding the PPIA reference gene.\n")

cat(sprintf("Correlation matrix: %d x %d genes\n", nrow(cor_matrix), ncol(cor_matrix)))
cat(sprintf("Mean correlation: %.3f\n", mean(cor_matrix[upper.tri(cor_matrix)])))
cat(sprintf("Median correlation: %.3f\n", median(cor_matrix[upper.tri(cor_matrix)])))

# Create correlation heatmap
pdf("ifn_gene_correlation_heatmap.pdf", width = 12, height = 12)
pheatmap(
  cor_matrix,
  main = "Correlation between IFN genes",
  color = colorRampPalette(c("blue", "white", "red"))(100),
  breaks = seq(-1, 1, length.out = 101),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = ifelse(nrow(cor_matrix) < 50, TRUE, FALSE),
  show_colnames = ifelse(ncol(cor_matrix) < 50, TRUE, FALSE),
  fontsize = 8
)
dev.off()
cat("✓ Correlation heatmap saved: ifn_gene_correlation_heatmap.pdf\n")

# Identify highly correlated gene clusters
# This helps validate if genes group into modules
cat("\nHighly correlated gene pairs (r > 0.7):\n")
high_cor <- which(cor_matrix > 0.7 & cor_matrix < 1, arr.ind = TRUE)
if (nrow(high_cor) > 0) {
  high_cor_pairs <- data.frame(
    Gene1 = rownames(cor_matrix)[high_cor[, 1]],
    Gene2 = colnames(cor_matrix)[high_cor[, 2]],
    Correlation = cor_matrix[high_cor]
  )
  high_cor_pairs <- high_cor_pairs[!duplicated(t(apply(high_cor_pairs[,1:2], 1, sort))), ]
  print(head(high_cor_pairs, 10))
  cat(sprintf("  ... %d high-correlation pairs total\n", nrow(high_cor_pairs)))
}

# ============================================================================
# SECTION 7: PARALLEL ANALYSIS - DETERMINE NUMBER OF FACTORS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 7: PARALLEL ANALYSIS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

cat("Running parallel analysis to determine optimal number of factors...\n")
cat("(This compares eigenvalues from real data vs. random data)\n\n")

# Parallel analysis
set.seed(42)  # For reproducibility
parallel_results <- fa.parallel(
  t(norm_matrix),
  fm = "ml",        # Maximum likelihood factor analysis
  fa = "fa",        # Factor analysis (not PCA)
  n.iter = 100,     # Number of random simulations
  main = "Parallel Analysis Scree Plot"
)

# Save the plot
pdf("ifn_parallel_analysis.pdf", width = 10, height = 7)
fa.parallel(
  t(norm_matrix),
  fm = "ml",
  fa = "fa",
  n.iter = 100,
  main = "Parallel Analysis: Determining Number of IFN Factors"
)
dev.off()

cat(sprintf("\n✓ Parallel analysis suggests %d factors\n", parallel_results$nfact))
cat("  (Original study used 2 factors)\n")
cat("✓ Scree plot saved: ifn_parallel_analysis.pdf\n")

# ============================================================================
# SECTION 8: FACTOR ANALYSIS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 8: FACTOR ANALYSIS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Test factor solutions with 2-7 factors
n_factors_to_test <- 2:min(7, parallel_results$nfact + 2)

cat("Testing factor solutions:\n")
fa_results <- list()

for (nf in n_factors_to_test) {
  cat(sprintf("\nFitting %d-factor model...\n", nf))
  
  fa_fit <- fa(
    t(norm_matrix),
    nfactors = nf,
    rotate = "promax",      # Oblique rotation (allows correlated factors)
    fm = "ml",              # Maximum likelihood
    scores = "regression"
  )
  
  fa_results[[paste0("F", nf)]] <- fa_fit
  
  cat(sprintf("  - Variance explained: %.1f%%\n", 
              sum(fa_fit$Vaccounted[3,]) * 100))
  cat(sprintf("  - RMSEA: %.3f\n", fa_fit$RMSEA[1]))
  cat(sprintf("  - TLI: %.3f\n", fa_fit$TLI))
}

# Select best model (start with 2-factor as in original study)
selected_nfactors <- 2
fa_model <- fa_results[[paste0("F", selected_nfactors)]]

cat(sprintf("\n✓ Selected %d-factor solution\n", selected_nfactors))

# ============================================================================
# SECTION 9: INTERPRET FACTOR LOADINGS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 9: FACTOR INTERPRETATION\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Extract loadings
loadings_matrix <- fa_model$loadings
loadings_df <- as.data.frame(unclass(loadings_matrix))
loadings_df$Gene <- rownames(loadings_df)

# Identify genes loading on each factor (threshold = 0.4)
loading_threshold <- 0.4

for (i in 1:selected_nfactors) {
  factor_name <- paste0("ML", i)
  
  # Primary loadings (no cross-loading)
  primary_genes <- loadings_df$Gene[
    abs(loadings_df[[factor_name]]) > loading_threshold &
      apply(abs(loadings_df[, 1:selected_nfactors, drop=FALSE]), 1, function(x) sum(x > loading_threshold)) == 1
  ]
  
  # Cross-loaded genes
  cross_genes <- loadings_df$Gene[
    abs(loadings_df[[factor_name]]) > loading_threshold &
      apply(abs(loadings_df[, 1:selected_nfactors, drop=FALSE]), 1, function(x) sum(x > loading_threshold)) > 1
  ]
  
  cat(sprintf("\nFactor %d (%s):\n", i, factor_name))
  cat(sprintf("  - Primary loading genes: %d\n", length(primary_genes)))
  cat(sprintf("  - Cross-loading genes: %d\n", length(cross_genes)))
  
  if (length(primary_genes) > 0) {
    cat("  Primary genes:\n")
    cat(paste("    ", primary_genes, collapse="\n"))
    cat("\n")
  }
  
  # Check overlap with original scores
  if (i == 1) {
    overlap_a <- intersect(primary_genes, ORIGINAL_SCORE_A)
    cat(sprintf("  Overlap with original Score-A: %d/%d genes\n", 
                length(overlap_a), length(ORIGINAL_SCORE_A)))
  } else if (i == 2) {
    overlap_b <- intersect(primary_genes, ORIGINAL_SCORE_B)
    cat(sprintf("  Overlap with original Score-B: %d/%d genes\n", 
                length(overlap_b), length(ORIGINAL_SCORE_B)))
  }
}

# Save loadings table
loadings_export <- loadings_df %>%
  arrange(desc(abs(ML1)))

write_csv(loadings_export, "ifn_factor_loadings.csv")
cat("\n✓ Factor loadings saved: ifn_factor_loadings.csv\n")

# Visualization of loadings
pdf("ifn_factor_loadings_plot.pdf", width = 12, height = 10)
par(mfrow = c(1, 2))

for (i in 1:selected_nfactors) {
  factor_name <- paste0("ML", i)
  loadings_sorted <- sort(loadings_df[[factor_name]], decreasing = TRUE)
  
  barplot(
    loadings_sorted[abs(loadings_sorted) > loading_threshold],
    main = paste("Factor", i, "Loadings (>", loading_threshold, ")"),
    ylab = "Factor Loading",
    las = 2,
    cex.names = 0.7,
    col = ifelse(loadings_sorted[abs(loadings_sorted) > loading_threshold] > 0, 
                 "steelblue", "coral")
  )
  abline(h = 0, lty = 2)
  abline(h = c(-loading_threshold, loading_threshold), lty = 2, col = "red")
}
dev.off()

cat("✓ Factor loading plots saved: ifn_factor_loadings_plot.pdf\n")

# ============================================================================
# SECTION 10: CALCULATE NEW IFN SCORES
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 10: CALCULATE IFN SCORES\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Extract genes for each score (no cross-loading)
score_genes <- list()
for (i in 1:selected_nfactors) {
  factor_name <- paste0("ML", i)
  score_genes[[paste0("Score_", i)]] <- loadings_df$Gene[
    abs(loadings_df[[factor_name]]) > loading_threshold &
      apply(abs(loadings_df[, 1:selected_nfactors, drop=FALSE]), 1, 
            function(x) sum(x > loading_threshold)) == 1
  ]
}

# Calculate scores as median of gene expression
calculate_score <- function(norm_data, genes, sample_cols) {
  if (length(genes) == 0) return(rep(NA, length(sample_cols)))
  
  gene_data <- norm_data[norm_data$GeneSymbol %in% genes, sample_cols]
  if (nrow(gene_data) == 0) return(rep(NA, length(sample_cols)))
  
  apply(gene_data, 2, median, na.rm = TRUE)
}

# Calculate all scores
score_results <- data.frame(Sample = sample_cols)

for (i in 1:selected_nfactors) {
  score_name <- paste0("IFN_Score_", i)
  genes <- score_genes[[paste0("Score_", i)]]
  
  cat(sprintf("Calculating %s using %d genes...\n", score_name, length(genes)))
  
  score_values <- calculate_score(gene_expr_norm, genes, sample_cols)
  score_results[[paste0(score_name, "_log2")]] <- score_values
  score_results[[paste0(score_name, "_linear")]] <- 2^score_values
  score_results[[paste0(score_name, "_n_genes")]] <- length(genes)
}

# Save scores
write_csv(score_results, "ifn_scores_extended_all_samples.csv")
cat("\n✓ IFN scores calculated and saved: ifn_scores_extended_all_samples.csv\n")

# ============================================================================
# SECTION 11: COMPARE WITH ORIGINAL STUDY SCORES
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 11: COMPARISON WITH ORIGINAL STUDY\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Calculate original study scores for comparison
cat("Calculating original El-Sherbiny scores for comparison...\n")

original_score_a_val <- calculate_score(
  gene_expr_norm, 
  intersect(ORIGINAL_SCORE_A, gene_expr_norm$GeneSymbol), 
  sample_cols
)

original_score_b_val <- calculate_score(
  gene_expr_norm, 
  intersect(ORIGINAL_SCORE_B, gene_expr_norm$GeneSymbol), 
  sample_cols
)

score_results$Original_Score_A_log2 <- original_score_a_val
score_results$Original_Score_B_log2 <- original_score_b_val

# Calculate correlations
cat("\nCorrelations between new and original scores:\n")

cor_new1_origA <- cor(score_results$IFN_Score_1_log2, 
                      score_results$Original_Score_A_log2, 
                      use = "complete.obs")
cor_new1_origB <- cor(score_results$IFN_Score_1_log2, 
                      score_results$Original_Score_B_log2, 
                      use = "complete.obs")

cat(sprintf("  New Score-1 vs Original Score-A: r = %.3f\n", cor_new1_origA))
cat(sprintf("  New Score-1 vs Original Score-B: r = %.3f\n", cor_new1_origB))

if (selected_nfactors >= 2) {
  cor_new2_origA <- cor(score_results$IFN_Score_2_log2, 
                        score_results$Original_Score_A_log2, 
                        use = "complete.obs")
  cor_new2_origB <- cor(score_results$IFN_Score_2_log2, 
                        score_results$Original_Score_B_log2, 
                        use = "complete.obs")
  
  cat(sprintf("  New Score-2 vs Original Score-A: r = %.3f\n", cor_new2_origA))
  cat(sprintf("  New Score-2 vs Original Score-B: r = %.3f\n", cor_new2_origB))
}

# Scatter plots comparing scores
pdf("ifn_scores_comparison.pdf", width = 12, height = 6)
par(mfrow = c(1, 2))

plot(score_results$Original_Score_A_log2, score_results$IFN_Score_1_log2,
     xlab = "Original Score-A (log2)", ylab = "New Score-1 (log2)",
     main = sprintf("Correlation: r = %.3f", cor_new1_origA),
     pch = 16, col = rgb(0, 0, 1, 0.5))
abline(lm(IFN_Score_1_log2 ~ Original_Score_A_log2, data = score_results), 
       col = "red", lwd = 2)

if (selected_nfactors >= 2) {
  plot(score_results$Original_Score_B_log2, score_results$IFN_Score_2_log2,
       xlab = "Original Score-B (log2)", ylab = "New Score-2 (log2)",
       main = sprintf("Correlation: r = %.3f", cor_new2_origB),
       pch = 16, col = rgb(0, 1, 0, 0.5))
  abline(lm(IFN_Score_2_log2 ~ Original_Score_B_log2, data = score_results), 
         col = "red", lwd = 2)
}

dev.off()
cat("\n✓ Score comparison plots saved: ifn_scores_comparison.pdf\n")

# ============================================================================
# SECTION 12: MERGE WITH CLINICAL METADATA
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 12: MERGING WITH CLINICAL DATA\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Load metadata
metadata <- read.csv("~/DESeq2/data/raw/CS_ClinicalMetadata.csv", sep = ";")
cat(sprintf("✓ Loaded metadata: %d samples\n", nrow(metadata)))

# Select relevant columns
metadata_small <- metadata[, c("ID", "Diagnosis_Diseaseatonset", "Sex", "Age")]

# Merge with IFN scores
ifn_with_metadata <- merge(
  score_results,
  metadata_small,
  by.x = "Sample",
  by.y = "ID",
  all.x = TRUE
)

# Rename CTRL to match original study nomenclature
ifn_with_metadata$Diagnosis <- ifelse(
  ifn_with_metadata$Diagnosis_Diseaseatonset == "CTRL",
  "HC",
  ifn_with_metadata$Diagnosis_Diseaseatonset
)

# Remove header rows if present
if (any(ifn_with_metadata$Sample == "ID", na.rm = TRUE)) {
  cat("⚠ Removing header row from data\n")
  ifn_with_metadata <- ifn_with_metadata[ifn_with_metadata$Sample != "ID", ]
}

# Ensure numeric columns
numeric_cols <- grep("IFN_Score|Original_Score", names(ifn_with_metadata), value = TRUE)
for (col in numeric_cols) {
  ifn_with_metadata[[col]] <- as.numeric(ifn_with_metadata[[col]])
}

# Check for unmatched samples
unmatched <- sum(is.na(ifn_with_metadata$Diagnosis))
if (unmatched > 0) {
  cat(sprintf("⚠ %d samples have no diagnosis information\n", unmatched))
}

cat(sprintf("✓ Merged data: %d samples with diagnosis\n",
            sum(!is.na(ifn_with_metadata$Diagnosis))))

# Check disease group sizes
cat("\nSample sizes by diagnosis:\n")
diagnosis_counts <- table(ifn_with_metadata$Diagnosis)
print(diagnosis_counts)

# Save merged data
write_csv(ifn_with_metadata, "ifn_scores_extended_with_metadata.csv")
cat("\n✓ Merged data saved: ifn_scores_extended_with_metadata.csv\n")

# ============================================================================
# SECTION 13: SUMMARY STATISTICS BY DIAGNOSIS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 13: SUMMARY STATISTICS BY DIAGNOSIS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Remove samples with missing diagnosis
ifn_clean <- ifn_with_metadata[!is.na(ifn_with_metadata$Diagnosis), ]

# Calculate summary statistics for new scores
summary_stats_list <- list()

for (i in 1:selected_nfactors) {
  score_name <- paste0("IFN_Score_", i, "_log2")
  
  summary_stats <- ifn_clean %>%
    group_by(Diagnosis) %>%
    summarise(
      n_samples = n(),
      mean = mean(.data[[score_name]], na.rm = TRUE),
      median = median(.data[[score_name]], na.rm = TRUE),
      sd = sd(.data[[score_name]], na.rm = TRUE),
      min = min(.data[[score_name]], na.rm = TRUE),
      max = max(.data[[score_name]], na.rm = TRUE),
      .groups = 'drop'
    )
  
  summary_stats$Score <- paste0("Score_", i)
  summary_stats_list[[i]] <- summary_stats
}

# Combine all summaries
summary_all <- bind_rows(summary_stats_list)

cat("SUMMARY BY DIAGNOSIS (LOG2 SCALE):\n")
cat("───────────────────────────────────────────────────────────────────────\n")
print(as.data.frame(summary_all), row.names = FALSE)
cat("───────────────────────────────────────────────────────────────────────\n")

# Save summary
write_csv(summary_all, "ifn_scores_extended_diagnosis_summary.csv")
cat("\n✓ Summary saved: ifn_scores_extended_diagnosis_summary.csv\n")

# ============================================================================
# SECTION 14: STATISTICAL TESTS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 14: STATISTICAL ANALYSIS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Check which diagnoses are present
diagnoses_present <- unique(ifn_clean$Diagnosis)
cat("Diagnoses present:", paste(diagnoses_present, collapse = ", "), "\n\n")

# Function to perform statistical tests
perform_stat_tests <- function(data, score_col) {
  
  # Overall test (Kruskal-Wallis for >2 groups)
  if (length(unique(data$Diagnosis)) > 2) {
    kw_result <- kruskal.test(
      formula(paste(score_col, "~ Diagnosis")),
      data = data
    )
    
    cat(sprintf("\n%s - Kruskal-Wallis Test:\n", score_col))
    cat(sprintf("  χ² = %.3f, df = %d, p-value = %.4f %s\n",
                kw_result$statistic, kw_result$parameter, kw_result$p.value,
                ifelse(kw_result$p.value < 0.001, "***",
                       ifelse(kw_result$p.value < 0.01, "**",
                              ifelse(kw_result$p.value < 0.05, "*", "ns")))))
    
    # Pairwise comparisons if significant
    if (kw_result$p.value < 0.05) {
      cat("\n  Pairwise comparisons (Bonferroni-adjusted):\n")
      pw_result <- pairwise.wilcox.test(
        data[[score_col]],
        data$Diagnosis,
        p.adjust.method = "bonferroni"
      )
      print(pw_result)
    }
    
  } else if (length(unique(data$Diagnosis)) == 2) {
    # Wilcoxon test for 2 groups
    wt_result <- wilcox.test(
      formula(paste(score_col, "~ Diagnosis")),
      data = data
    )
    
    cat(sprintf("\n%s - Wilcoxon Test:\n", score_col))
    cat(sprintf("  W = %.3f, p-value = %.4f %s\n",
                wt_result$statistic, wt_result$p.value,
                ifelse(wt_result$p.value < 0.001, "***",
                       ifelse(wt_result$p.value < 0.01, "**",
                              ifelse(wt_result$p.value < 0.05, "*", "ns")))))
  }
}

# Run tests for each score
cat("Testing new IFN scores:\n")
cat("═══════════════════════════════════════════════════════════════════════\n")

for (i in 1:selected_nfactors) {
  score_name <- paste0("IFN_Score_", i, "_log2")
  perform_stat_tests(ifn_clean, score_name)
}

# Compare with original scores
cat("\n\nTesting original study scores for comparison:\n")
cat("═══════════════════════════════════════════════════════════════════════\n")

perform_stat_tests(ifn_clean, "Original_Score_A_log2")
perform_stat_tests(ifn_clean, "Original_Score_B_log2")

cat("\n\nSignificance: *** p<0.001, ** p<0.01, * p<0.05, ns = not significant\n")

# ============================================================================
# SECTION 15: VISUALIZATION
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 15: GENERATING VISUALIZATIONS\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

if (require(ggplot2, quietly = TRUE)) {
  
  # Create plots for each new score
  for (i in 1:selected_nfactors) {
    score_name <- paste0("IFN_Score_", i, "_log2")
    
    p <- ggplot(ifn_clean, aes(x = Diagnosis, y = .data[[score_name]], 
                               fill = Diagnosis)) +
      geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
      theme_minimal(base_size = 12) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        panel.grid.major.x = element_blank()
      ) +
      labs(
        title = sprintf("Extended IFN Score-%d by Diagnosis", i),
        subtitle = sprintf("Based on %d genes (log2 scale)", 
                           length(score_genes[[paste0("Score_", i)]])),
        y = sprintf("IFN Score-%d (log2)", i),
        x = "Diagnosis"
      ) +
      scale_fill_brewer(palette = "Set2")
    
    ggsave(
      sprintf("ifn_extended_score_%d_by_diagnosis.pdf", i),
      p, width = 8, height = 6
    )
    
    cat(sprintf("✓ Saved: ifn_extended_score_%d_by_diagnosis.pdf\n", i))
  }
  
  # Scatter plot comparing new scores
  if (selected_nfactors >= 2) {
    p_scatter <- ggplot(ifn_clean, 
                        aes(x = IFN_Score_1_log2, y = IFN_Score_2_log2,
                            colour = Diagnosis)) +
      geom_point(size = 2, alpha = 0.6) +
      theme_minimal(base_size = 12) +
      labs(
        title = "Extended IFN Score-1 vs Score-2",
        subtitle = "Relationship between the two extended scores",
        x = "IFN Score-1 (log2)",
        y = "IFN Score-2 (log2)",
        colour = "Diagnosis"
      ) +
      scale_colour_brewer(palette = "Set1")
    
    ggsave("ifn_extended_scores_scatter.pdf", p_scatter, 
           width = 8, height = 6)
    cat("✓ Saved: ifn_extended_scores_scatter.pdf\n")
  }
  
  # Comparison plot: New vs Original
  comparison_data <- ifn_clean %>%
    select(Sample, Diagnosis, 
           IFN_Score_1_log2, IFN_Score_2_log2,
           Original_Score_A_log2, Original_Score_B_log2) %>%
    pivot_longer(
      cols = c(IFN_Score_1_log2, IFN_Score_2_log2, 
               Original_Score_A_log2, Original_Score_B_log2),
      names_to = "Score_Type",
      values_to = "Value"
    ) %>%
    mutate(
      Score_Type = factor(
        Score_Type,
        levels = c("Original_Score_A_log2", "IFN_Score_1_log2",
                   "Original_Score_B_log2", "IFN_Score_2_log2"),
        labels = c("Original\nScore-A", "Extended\nScore-1",
                   "Original\nScore-B", "Extended\nScore-2")
      )
    )
  
  p_comparison <- ggplot(comparison_data, 
                         aes(x = Score_Type, y = Value, fill = Score_Type)) +
    geom_boxplot(alpha = 0.7) +
    facet_wrap(~Diagnosis, ncol = length(unique(ifn_clean$Diagnosis))) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      legend.position = "none"
    ) +
    labs(
      title = "Comparison: Extended vs Original IFN Scores",
      subtitle = "Distribution across diagnosis groups",
      y = "Score Value (log2)",
      x = ""
    ) +
    scale_fill_manual(values = c("#E69F00", "#F0E442", "#56B4E9", "#009E73"))
  
  ggsave("ifn_scores_original_vs_extended.pdf", p_comparison, 
         width = 12, height = 6)
  cat("✓ Saved: ifn_scores_original_vs_extended.pdf\n")
}

# ============================================================================
# SECTION 16: GENE ENRICHMENT SUMMARY
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 16: GENE ENRICHMENT SUMMARY\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# Create comprehensive gene assignment table
gene_assignment <- data.frame(
  Gene = rownames(loadings_matrix),
  stringsAsFactors = FALSE
)

for (i in 1:selected_nfactors) {
  factor_name <- paste0("ML", i)
  gene_assignment[[paste0("Loading_F", i)]] <- loadings_matrix[, i]
  gene_assignment[[paste0("Assigned_F", i)]] <- 
    gene_assignment$Gene %in% score_genes[[paste0("Score_", i)]]
}

# Add original score assignments
gene_assignment$Original_ScoreA <- gene_assignment$Gene %in% ORIGINAL_SCORE_A
gene_assignment$Original_ScoreB <- gene_assignment$Gene %in% ORIGINAL_SCORE_B
gene_assignment$Is_New_Gene <- !(gene_assignment$Gene %in% ALL_ORIGINAL)

# Summary
cat("Gene assignment summary:\n")
cat("───────────────────────────────────────────────────────────────────────\n\n")

for (i in 1:selected_nfactors) {
  assigned_col <- paste0("Assigned_F", i)
  genes_in_score <- gene_assignment$Gene[gene_assignment[[assigned_col]]]
  
  new_genes <- sum(gene_assignment[[assigned_col]] & gene_assignment$Is_New_Gene)
  original_genes <- sum(gene_assignment[[assigned_col]] & !gene_assignment$Is_New_Gene)
  
  cat(sprintf("Score-%d (%d total genes):\n", i, length(genes_in_score)))
  cat(sprintf("  - From original study: %d\n", original_genes))
  cat(sprintf("  - New genes added: %d\n", new_genes))
  
  if (new_genes > 0) {
    new_gene_list <- gene_assignment$Gene[
      gene_assignment[[assigned_col]] & gene_assignment$Is_New_Gene
    ]
    cat("  New genes:\n")
    cat(paste("    ", new_gene_list, collapse = "\n"))
    cat("\n")
  }
  cat("\n")
}

# Save gene assignment table
write_csv(gene_assignment, "ifn_gene_assignments.csv")
cat("✓ Gene assignment table saved: ifn_gene_assignments.csv\n")

# ============================================================================
# SECTION 17: FINAL SUMMARY AND RECOMMENDATIONS
# ============================================================================
cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("SECTION 17: FINAL SUMMARY\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

cat("ANALYSIS COMPLETE!\n\n")

cat("Key findings:\n")
cat("───────────────────────────────────────────────────────────────────────\n")
cat(sprintf("1. Started with %d interferon genes\n", length(ALL_GENES)))
cat(sprintf("2. After filtering: %d genes retained\n", length(genes_filtered)))
cat(sprintf("3. Factor analysis identified %d factors\n", selected_nfactors))

for (i in 1:selected_nfactors) {
  n_genes <- length(score_genes[[paste0("Score_", i)]])
  cat(sprintf("4. Extended IFN Score-%d uses %d genes\n", i, n_genes))
}

cat("\nNext steps:\n")
cat("───────────────────────────────────────────────────────────────────────\n")
cat("1. Review factor loadings (ifn_factor_loadings.csv)\n")
cat("2. Check correlation with original scores\n")
cat("3. Validate clinical associations (disease activity, etc.)\n")
cat("4. Consider testing different numbers of factors if needed\n")
cat("5. Examine biological pathways enriched in each score\n")

cat("\nGenerated files:\n")
cat("───────────────────────────────────────────────────────────────────────\n")
cat("  - ifn_gene_correlation_heatmap.pdf\n")
cat("  - ifn_parallel_analysis.pdf\n")
cat("  - ifn_factor_loadings.csv\n")
cat("  - ifn_factor_loadings_plot.pdf\n")
cat("  - ifn_scores_extended_all_samples.csv\n")
cat("  - ifn_scores_extended_with_metadata.csv\n")
cat("  - ifn_scores_extended_diagnosis_summary.csv\n")
cat("  - ifn_scores_comparison.pdf\n")
cat("  - ifn_extended_score_*_by_diagnosis.pdf\n")
cat("  - ifn_scores_original_vs_extended.pdf\n")
cat("  - ifn_gene_assignments.csv\n")

cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("Analysis timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")
