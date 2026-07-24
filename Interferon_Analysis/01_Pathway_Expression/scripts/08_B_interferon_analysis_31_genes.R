# ==============================================================================
# Interferon Gene Expression Analysis Across Diseases and Sexes
# Script: Visualizing key interferon genes from RA male-biased pathways
# ==============================================================================

# Load required libraries
library(DESeq2)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)  # for rownames_to_column
library(ggpubr)  # for statistical comparisons
library(RColorBrewer)

# Create specific output directory for this analysis
output_dir <- "~/DESeq2/results/interferon_analysis_custom_genes"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cat("Output directory created:", output_dir, "\n")

# ==============================================================================
# 1. LOAD DATA AND EXTRACT EXPRESSION VALUES
# ==============================================================================

# Load your DESeq2 object (adjust path if needed)
dds <- readRDS("~/DESeq2/results/dds_disease_sex_age_groups_final.rds")

# Extract variance-stabilized transformed counts
vst_counts <- vst(dds, blind = FALSE)
vst_data <- assay(vst_counts)

# Get metadata
metadata <- colData(dds)

cat("VST data dimensions:", dim(vst_data), "\n")
cat("Metadata dimensions:", dim(metadata), "\n")

# ==============================================================================
# 2. DEFINE KEY INTERFERON GENES (YOUR UPDATED LIST)
# ==============================================================================

# Your custom interferon gene list
key_interferon_genes <- c(
  "ISG15", "IFI44", "IFI27", "CXCL10", "RSAD2", "IFIT1", "IFI44L",
  "CCL8", "XAF1", "GBP1", "IRF7", "CEACAM1", "LAMP3", "IFIH1",
  "TAP1", "STAT1", "UNC93B1", "UBE2L6", "TRIM38", "SOCS1",
  "NT5C3B", "SP100", "BST2", "IFI16", "SERPING1", "PHF11",
  "IFI6", "HERC5", "EIF2AK2", "MX1", "CASP1"
)

cat("Looking for", length(key_interferon_genes), "key interferon genes\n")

# ==============================================================================
# 3. MAP GENE SYMBOLS TO ENSEMBL IDs
# ==============================================================================

# Load annotation (you might need to adjust this based on your annotation method)
if (exists("annotated_results")) {
  # Use your existing annotation
  gene_mapping <- annotated_results[, c("ensembl_gene_id", "hgnc_symbol")]
  gene_mapping <- gene_mapping[!is.na(gene_mapping$hgnc_symbol), ]
} else {
  # Alternative: use biomaRt if annotated_results not available
  library(biomaRt)
  mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  gene_mapping <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "hgnc_symbol",
    values = key_interferon_genes,
    mart = mart
  )
}

# Find which genes are available in our data
available_genes <- gene_mapping[gene_mapping$hgnc_symbol %in% key_interferon_genes, ]

cat("\n=== Gene mapping summary ===\n")
cat("Total Ensembl IDs retrieved:", nrow(available_genes), "\n")

# Check for duplicates
dup_genes <- available_genes$hgnc_symbol[duplicated(available_genes$hgnc_symbol)]
if (length(dup_genes) > 0) {
  cat("Genes with multiple Ensembl IDs:\n")
  for (gene in unique(dup_genes)) {
    count <- sum(available_genes$hgnc_symbol == gene)
    cat("  -", gene, ":", count, "IDs\n")
  }
}

# Get rownames from vst_data for checking
available_rownames <- rownames(vst_data)
rownames_no_version <- sub("\\..*", "", available_rownames)

# SMART DEDUPLICATION: For genes with multiple IDs, keep the one that exists in vst_data
# For genes with only one ID, keep it as is
unique_genes <- unique(available_genes$hgnc_symbol)
selected_genes <- data.frame(ensembl_gene_id = character(0), 
                             hgnc_symbol = character(0),
                             stringsAsFactors = FALSE)

for (gene in unique_genes) {
  # Get all Ensembl IDs for this gene symbol
  gene_rows <- available_genes[available_genes$hgnc_symbol == gene, ]
  
  # Try to find which one exists in vst_data
  found <- FALSE
  for (i in 1:nrow(gene_rows)) {
    ensembl_id <- gene_rows$ensembl_gene_id[i]
    ensembl_id_no_version <- sub("\\..*", "", ensembl_id)
    
    # Check exact match or version-less match
    if (ensembl_id %in% available_rownames) {
      selected_genes <- rbind(selected_genes, 
                              data.frame(ensembl_gene_id = ensembl_id,
                                         hgnc_symbol = gene,
                                         stringsAsFactors = FALSE))
      found <- TRUE
      break
    } else if (ensembl_id_no_version %in% rownames_no_version) {
      # Use the actual ID from vst_data (with version number)
      actual_id <- available_rownames[which(rownames_no_version == ensembl_id_no_version)[1]]
      selected_genes <- rbind(selected_genes,
                              data.frame(ensembl_gene_id = actual_id,
                                         hgnc_symbol = gene,
                                         stringsAsFactors = FALSE))
      found <- TRUE
      break
    }
  }
  
  # If none of the IDs exist, keep the first one for reporting (will be marked as NOT FOUND later)
  if (!found) {
    selected_genes <- rbind(selected_genes,
                            data.frame(ensembl_gene_id = gene_rows$ensembl_gene_id[1],
                                       hgnc_symbol = gene,
                                       stringsAsFactors = FALSE))
  }
}

ensembl_ids <- selected_genes$ensembl_gene_id
gene_symbols <- selected_genes$hgnc_symbol
names(ensembl_ids) <- gene_symbols

# CRITICAL: Check which Ensembl IDs actually exist in the data
cat("\n=== Checking gene availability ===\n")
cat("Total unique genes requested:", length(ensembl_ids), "\n")

# Final verification
matched_ids <- character(0)
matched_symbols <- character(0)

for (i in seq_along(ensembl_ids)) {
  gene_id <- ensembl_ids[i]
  gene_symbol <- names(ensembl_ids)[i]
  gene_id_no_version <- sub("\\..*", "", gene_id)
  
  # Check exact match first
  if (gene_id %in% available_rownames) {
    matched_ids <- c(matched_ids, gene_id)
    matched_symbols <- c(matched_symbols, gene_symbol)
    cat("  ✓", gene_symbol, ":", gene_id, "(exact match)\n")
  } else if (gene_id_no_version %in% rownames_no_version) {
    # Use the version that exists in the data
    actual_id <- available_rownames[which(rownames_no_version == gene_id_no_version)[1]]
    matched_ids <- c(matched_ids, actual_id)
    matched_symbols <- c(matched_symbols, gene_symbol)
    cat("  ✓", gene_symbol, ":", actual_id, "(matched without version)\n")
  } else {
    cat("  ✗", gene_symbol, ":", gene_id, "(NOT FOUND)\n")
  }
}

# Update ensembl_ids with only the genes we found
ensembl_ids <- matched_ids
names(ensembl_ids) <- matched_symbols

cat("\n=== Final Summary ===\n")
cat("Genes found in data:", length(ensembl_ids), "\n")
cat("Genes available for analysis:\n")
print(paste(names(ensembl_ids), collapse = ", "))

# Stop if no genes were found
if (length(ensembl_ids) == 0) {
  stop("ERROR: No interferon genes found in the dataset. Check your gene annotation and data.")
}

# ==============================================================================
# 4. PREPARE DATA FOR PLOTTING
# ==============================================================================

# Extract expression data for our genes of interest
interferon_expr <- vst_data[ensembl_ids, ]
rownames(interferon_expr) <- names(ensembl_ids)  # Use gene symbols as row names

# Convert to long format for ggplot
# Base R alternative without rownames_to_column
expr_df <- as.data.frame(interferon_expr)
expr_df$Gene <- rownames(expr_df)

# Prepare metadata
metadata_df <- as.data.frame(metadata)
metadata_df$Sample <- rownames(metadata_df)
metadata_clean <- metadata_df[, c("Sample", "Disease", "Sex")]

expr_long <- expr_df %>%
  pivot_longer(cols = -Gene, names_to = "Sample", values_to = "Expression") %>%
  left_join(metadata_clean, by = "Sample")

# Create Disease-Sex combination factor for plotting
expr_long$Group <- interaction(expr_long$Disease, expr_long$Sex, sep = "_")

cat("Expression data prepared with", nrow(expr_long), "observations\n")

# ==============================================================================
# 5. CREATE INDIVIDUAL GENE BOXPLOTS
# ==============================================================================

# Function to create boxplot for one gene
create_gene_boxplot <- function(gene_name, data) {
  gene_data <- data[data$Gene == gene_name, ]
  
  p <- ggplot(gene_data, aes(x = Disease, y = Expression, fill = Sex)) +
    geom_boxplot(position = position_dodge(0.8), alpha = 0.8) +
    geom_point(position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.2),
               size = 0.5, alpha = 0.6) +
    scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A")) +
    labs(
      title = paste("Expression of", gene_name, "across diseases and sexes"),
      subtitle = "Interferon-responsive gene from RA male-biased pathway",
      x = "Disease",
      y = "VST-normalized Expression",
      fill = "Sex"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 12, face = "bold"),
      plot.subtitle = element_text(size = 10),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "top"
    ) +
    stat_compare_means(aes(group = Sex), 
                       method = "wilcox.test",
                       label = "p.signif",
                       hide.ns = TRUE)
  
  return(p)
}

# Create plots for all available genes
plots <- list()
for (gene in names(ensembl_ids)) {
  if (gene %in% expr_long$Gene) {
    plots[[gene]] <- create_gene_boxplot(gene, expr_long)
    
    # Save individual plot
    ggsave(
      filename = file.path(output_dir, paste0(gene, "_boxplot.pdf")),
      plot = plots[[gene]],
      width = 10, height = 6
    )
    cat("Saved plot for", gene, "\n")
  }
}

# ==============================================================================
# 6. CREATE SUMMARY HEATMAPS
# ==============================================================================

# Calculate mean expression by Disease-Sex group
summary_data <- expr_long %>%
  group_by(Gene, Disease, Sex) %>%
  summarise(Mean_Expression = mean(Expression, na.rm = TRUE), .groups = 'drop') %>%
  unite("Group", Disease, Sex, sep = "_")

# Convert to wide format for heatmap
heatmap_data <- summary_data %>%
  pivot_wider(names_from = Group, values_from = Mean_Expression)

# Convert to matrix with gene names as rownames
heatmap_matrix <- as.matrix(heatmap_data[, -1])
rownames(heatmap_matrix) <- heatmap_data$Gene

# ------------------------------------------------------------------------------
# HEATMAP 1: Original - Row-scaled (Z-scores)
# ------------------------------------------------------------------------------
library(pheatmap)
pdf(file.path(output_dir, "interferon_genes_heatmap_zscores.pdf"), 
    width = 12, height = 10)
pheatmap(
  heatmap_matrix,
  main = "Mean VST Expression of Interferon Genes\nAcross Disease-Sex Groups (Row Z-scores)",
  color = colorRampPalette(c("blue", "white", "red"))(100),
  scale = "row",  # Scale by gene (row-wise z-score)
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 10,
  angle_col = 45
)
dev.off()
cat("Z-score heatmap saved!\n")

# ------------------------------------------------------------------------------
# HEATMAP 2: Control-referenced (Difference from sex-matched controls)
# ------------------------------------------------------------------------------

# Calculate fold changes relative to sex-matched controls
heatmap_fc <- heatmap_matrix

# For each gene (row), calculate difference relative to appropriate control
for (i in 1:nrow(heatmap_fc)) {
  # Get control values
  ctrl_male_val <- heatmap_matrix[i, "CTRL_Male"]
  ctrl_female_val <- heatmap_matrix[i, "CTRL_Female"]
  
  # Calculate difference for each column
  for (j in 1:ncol(heatmap_fc)) {
    col_name <- colnames(heatmap_fc)[j]
    
    # Determine which control to use based on sex
    if (grepl("_Male$", col_name)) {
      # Use male control as reference
      heatmap_fc[i, j] <- heatmap_matrix[i, j] - ctrl_male_val
    } else if (grepl("_Female$", col_name)) {
      # Use female control as reference
      heatmap_fc[i, j] <- heatmap_matrix[i, j] - ctrl_female_val
    }
  }
}

# Set control columns to zero (they are the reference)
heatmap_fc[, "CTRL_Male"] <- 0
heatmap_fc[, "CTRL_Female"] <- 0

# Reorder columns to put controls at the beginning
col_order <- c("CTRL_Male", "CTRL_Female", 
               setdiff(colnames(heatmap_fc), c("CTRL_Male", "CTRL_Female")))
heatmap_fc_ordered <- heatmap_fc[, col_order]

pdf(file.path(output_dir, "interferon_genes_heatmap_control_referenced.pdf"), 
    width = 12, height = 12)
pheatmap(
  heatmap_fc_ordered,
  main = "Interferon Gene Expression Relative to Sex-Matched Controls\n(Difference from Control VST Expression)",
  color = colorRampPalette(c("blue", "white", "red"))(100),
  scale = "none",  # Don't scale - we're already showing differences from control
  cluster_rows = TRUE,
  cluster_cols = FALSE,  # Keep column order (controls first)
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 10,
  angle_col = 45,
  breaks = seq(-3, 3, length.out = 101),  # Symmetrical color scale
  legend_breaks = c(-3, -2, -1, 0, 1, 2, 3),
  legend_labels = c("-3", "-2", "-1", "0 (Control)", "1", "2", "3")
)
dev.off()
cat("Control-referenced heatmap saved!\n")

# Save the fold change matrix for reference
write.csv(heatmap_fc_ordered, 
          file.path(output_dir, "interferon_fc_matrix.csv"),
          row.names = TRUE)

cat("Both heatmaps created successfully!\n")

# ==============================================================================
# 7. STATISTICAL SUMMARY
# ==============================================================================

cat("\n=== STATISTICAL SUMMARY ===\n")

# Ensure Expression column is numeric
expr_long$Expression <- as.numeric(expr_long$Expression)

# Debug: Check data structure
cat("Unique diseases:", paste(unique(expr_long$Disease), collapse = ", "), "\n")
cat("Unique sexes:", paste(unique(expr_long$Sex), collapse = ", "), "\n")
cat("Expression data type:", class(expr_long$Expression), "\n")

# For each gene, test comparisons for both males and females
statistical_results <- list()

for (gene in names(ensembl_ids)) {
  if (gene %in% expr_long$Gene) {
    gene_data <- expr_long[expr_long$Gene == gene, ]
    
    # Debug: Check RA data availability
    ra_data <- gene_data[gene_data$Disease == "RA", ]
    cat("Gene:", gene, "- RA samples found:", nrow(ra_data), "\n")
    if (nrow(ra_data) > 0) {
      cat("  RA sexes:", paste(unique(ra_data$Sex), collapse = ", "), "\n")
    }
    
    # === MALE COMPARISONS ===
    # Compare RA males vs other males (same sex, different diseases)
    ra_male <- gene_data[gene_data$Disease == "RA" & gene_data$Sex == "Male", "Expression"]
    other_males <- gene_data[gene_data$Disease != "RA" & gene_data$Sex == "Male", "Expression"]
    
    # Remove any NA values
    ra_male <- ra_male[!is.na(ra_male)]
    other_males <- other_males[!is.na(other_males)]
    
    cat("  RA males:", length(ra_male), "| Other males:", length(other_males), "\n")
    
    if (length(ra_male) >= 3 & length(other_males) >= 3) {
      tryCatch({
        test_result_male <- wilcox.test(as.numeric(ra_male), as.numeric(other_males))
        statistical_results[[paste0(gene, "_Male")]] <- data.frame(
          gene = gene,
          comparison = "RA_Male_vs_Other_Males",
          group1_n = length(ra_male),
          group1_median = median(ra_male, na.rm = TRUE),
          group2_n = length(other_males),
          group2_median = median(other_males, na.rm = TRUE),
          p_value = test_result_male$p.value,
          fold_difference = median(ra_male, na.rm = TRUE) / median(other_males, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
        cat("  Male statistical test completed for", gene, "\n")
      }, error = function(e) {
        cat("  Error in male statistical test for", gene, ":", e$message, "\n")
      })
    } else {
      cat("  Insufficient male samples for", gene, "(need ≥3 per group)\n")
    }
    
    # === FEMALE COMPARISONS ===
    # Compare RA females vs other females (same sex, different diseases)
    ra_female <- gene_data[gene_data$Disease == "RA" & gene_data$Sex == "Female", "Expression"]
    other_females <- gene_data[gene_data$Disease != "RA" & gene_data$Sex == "Female", "Expression"]
    
    # Remove any NA values
    ra_female <- ra_female[!is.na(ra_female)]
    other_females <- other_females[!is.na(other_females)]
    
    cat("  RA females:", length(ra_female), "| Other females:", length(other_females), "\n")
    
    if (length(ra_female) >= 3 & length(other_females) >= 3) {
      tryCatch({
        test_result_female <- wilcox.test(as.numeric(ra_female), as.numeric(other_females))
        statistical_results[[paste0(gene, "_Female")]] <- data.frame(
          gene = gene,
          comparison = "RA_Female_vs_Other_Females",
          group1_n = length(ra_female),
          group1_median = median(ra_female, na.rm = TRUE),
          group2_n = length(other_females),
          group2_median = median(other_females, na.rm = TRUE),
          p_value = test_result_female$p.value,
          fold_difference = median(ra_female, na.rm = TRUE) / median(other_females, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
        cat("  Female statistical test completed for", gene, "\n")
      }, error = function(e) {
        cat("  Error in female statistical test for", gene, ":", e$message, "\n")
      })
    } else {
      cat("  Insufficient female samples for", gene, "(need ≥3 per group)\n")
    }
    
    # === SEX DIFFERENCE WITHIN RA ===
    # Compare RA males vs RA females (same disease, different sex)
    if (length(ra_male) >= 3 & length(ra_female) >= 3) {
      tryCatch({
        test_result_sex <- wilcox.test(as.numeric(ra_male), as.numeric(ra_female))
        statistical_results[[paste0(gene, "_RA_Sex")]] <- data.frame(
          gene = gene,
          comparison = "RA_Male_vs_RA_Female",
          group1_n = length(ra_male),
          group1_median = median(ra_male, na.rm = TRUE),
          group2_n = length(ra_female),
          group2_median = median(ra_female, na.rm = TRUE),
          p_value = test_result_sex$p.value,
          fold_difference = median(ra_male, na.rm = TRUE) / median(ra_female, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
        cat("  RA sex comparison completed for", gene, "\n")
      }, error = function(e) {
        cat("  Error in RA sex comparison for", gene, ":", e$message, "\n")
      })
    } else {
      cat("  Insufficient RA samples for sex comparison in", gene, "\n")
    }
    
    cat("  ---\n")  # Separator between genes
  }
}

# Convert to data frame and save
if (length(statistical_results) > 0) {
  stats_df <- do.call(rbind, statistical_results)
  write.csv(stats_df, 
            file.path(output_dir, "statistical_summary.csv"),
            row.names = FALSE)
  cat("Statistical summary saved with", nrow(stats_df), "comparisons\n")
  
  # Also create a summary table showing significant results
  sig_results <- stats_df[stats_df$p_value < 0.05, ]
  if (nrow(sig_results) > 0) {
    write.csv(sig_results, 
              file.path(output_dir, "significant_results.csv"),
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
            file.path(output_dir, "statistical_summary.csv"),
            row.names = FALSE)
}

cat("Statistical analysis complete!\n")
cat("Results saved to:", output_dir, "\n")

# ==============================================================================
# 8. SAVE WORKSPACE
# ==============================================================================

save(plots, expr_long, heatmap_matrix, statistical_results,
     file = file.path(output_dir, "interferon_analysis.RData"))

cat("\nAnalysis complete! ✓\n")
cat("Generated files:\n")
cat("- Individual gene boxplots (PDF)\n")
cat("- Summary heatmaps (PDF)\n") 
cat("- Statistical summary (CSV)\n")
cat("- Analysis workspace (RData)\n")

