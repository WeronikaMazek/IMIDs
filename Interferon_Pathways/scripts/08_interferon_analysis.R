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

# Create output directory
dir.create("~/DESeq2/results/interferon_analysis", 
           recursive = TRUE, showWarnings = FALSE)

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
# 2. DEFINE KEY INTERFERON GENES
# ==============================================================================

# Key interferon-responsive genes from your "defense response to virus" pathway
key_interferon_genes <- c(
  "MX1",      # Myxovirus resistance protein 1
  "MX2",      # Myxovirus resistance protein 2  
  "IFIT1",    # Interferon-induced protein with tetratricopeptide repeats 1
  "IFIT2",    # Interferon-induced protein with tetratricopeptide repeats 2
  "IFIT3",    # Interferon-induced protein with tetratricopeptide repeats 3
  "OAS1",     # 2'-5'-oligoadenylate synthetase 1
  "OAS2",     # 2'-5'-oligoadenylate synthetase 2
  "OAS3",     # 2'-5'-oligoadenylate synthetase 3
  "ISG15",    # Interferon-stimulated gene 15
  "RSAD2",    # Radical S-adenosyl methionine domain containing 2 (Viperin)
  "IFI44L",   # Interferon-induced protein 44 like
  "OASL",     # 2'-5'-oligoadenylate synthetase like
  "USP18"     # Ubiquitin specific peptidase 18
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
ensembl_ids <- available_genes$ensembl_gene_id
gene_symbols <- available_genes$hgnc_symbol
names(ensembl_ids) <- gene_symbols

cat("Found", length(ensembl_ids), "genes in the data:\n")
print(paste(names(ensembl_ids), collapse = ", "))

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
      filename = paste0("~/DESeq2/results/interferon_analysis/", gene, "_boxplot.pdf"),
      plot = plots[[gene]],
      width = 10, height = 6
    )
    cat("Saved plot for", gene, "\n")
  }
}

# ==============================================================================
# 6. CREATE SUMMARY HEATMAP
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

# Create heatmap
library(pheatmap)
pdf("~/DESeq2/results/interferon_analysis/interferon_genes_heatmap.pdf", 
    width = 12, height = 8)
pheatmap(
  heatmap_matrix,
  main = "Mean VST Expression of Interferon Genes\nAcross Disease-Sex Groups",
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

# ==============================================================================
# 8. SAVE WORKSPACE
# ==============================================================================

save(plots, expr_long, heatmap_matrix, statistical_results,
     file = "~/DESeq2/results/interferon_analysis/interferon_analysis.RData")

cat("\nAnalysis complete! ✓\n")
cat("Generated files:\n")
cat("- Individual gene boxplots (PDF)\n")
cat("- Summary heatmap (PDF)\n") 
cat("- Statistical summary (CSV)\n")
cat("- Analysis workspace (RData)\n")

