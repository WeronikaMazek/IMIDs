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
