# ==============================================================================
# Custom Interferon Gene Expression Analysis Across Diseases and Sexes
# Script: Analyzing your custom list of interferon-related genes
# ==============================================================================

# Load required libraries
library(DESeq2)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(ggpubr)
library(RColorBrewer)
library(pheatmap)

# Create specific output directory for this analysis
output_dir <- "~/DESeq2/results/custom_interferon_analysis"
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
# 2. DEFINE YOUR CUSTOM GENE LIST
# ==============================================================================

# Your custom interferon gene list (151 genes)
custom_genes <- c(
  "IFI27",
  "RSAD2",
  "IFI44L",
  "SIGLEC1",
  "IFIT1",
  "ISG15",
  "CMPK2",
  "IFI44",
  "OAS3",
  "MX1",
  "IFI6",
  "IFIT3",
  "USP18",
  "HERC5",
  "SERPING1",
  "OAS1",
  "OASL",
  "APOBEC3B",
  "XAF1",
  "IFIT2",
  "OAS2",
  "IRF7",
  "TNFAIP6",
  "LAMP3",
  "RAP1GAP",
  "EIF2AK2",
  "AGRN",
  "IFIT5",
  "CXCL10",
  "PLSCR1",
  "GBP1",
  "DDX60L",
  "DHX58",
  "RIGI",
  "IFIH1",
  "CEACAM1",
  "NRG1",
  "EPHB2",
  "TRIM22",
  "PARP9",
  "NLRP2",
  "TNFSF13B",
  "IL1RN",
  "MX2",
  "F5",
  "TRIM6",
  "C3AR1",
  "CYP1B1",
  "CCR1",
  "STAT2"
)


# Remove duplicates and sort
custom_genes <- unique(custom_genes)
custom_genes <- sort(custom_genes)

cat("\n=== Custom Gene List ===\n")
cat("Total genes requested:", length(custom_genes), "\n")
cat("Genes:\n")
print(paste(head(custom_genes, 20), collapse = ", "))
cat("... and", length(custom_genes) - 20, "more\n\n")

# ==============================================================================
# 3. MAP GENE SYMBOLS TO ENSEMBL IDs
# ==============================================================================

# Load annotation
if (exists("annotated_results")) {
  gene_mapping <- annotated_results[, c("ensembl_gene_id", "hgnc_symbol")]
  gene_mapping <- gene_mapping[!is.na(gene_mapping$hgnc_symbol), ]
  cat("Using existing annotated_results for gene mapping\n")
} else {
  # Alternative: use biomaRt
  library(biomaRt)
  cat("Loading gene annotation from biomaRt...\n")
  mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  gene_mapping <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "hgnc_symbol",
    values = custom_genes,
    mart = mart
  )
}

# Find which genes are available in our data
available_genes <- gene_mapping[gene_mapping$hgnc_symbol %in% custom_genes, ]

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

# SMART DEDUPLICATION: For genes with multiple IDs, keep the one in vst_data
unique_gene_symbols <- unique(available_genes$hgnc_symbol)
selected_genes <- data.frame(
  ensembl_gene_id = character(0), 
  hgnc_symbol = character(0),
  stringsAsFactors = FALSE
)

for (gene in unique_gene_symbols) {
  gene_rows <- available_genes[available_genes$hgnc_symbol == gene, ]
  
  found <- FALSE
  for (i in 1:nrow(gene_rows)) {
    ensembl_id <- gene_rows$ensembl_gene_id[i]
    ensembl_id_no_version <- sub("\\..*", "", ensembl_id)
    
    # Check exact match
    if (ensembl_id %in% available_rownames) {
      selected_genes <- rbind(
        selected_genes, 
        data.frame(
          ensembl_gene_id = ensembl_id,
          hgnc_symbol = gene,
          stringsAsFactors = FALSE
        )
      )
      found <- TRUE
      break
    } else if (ensembl_id_no_version %in% rownames_no_version) {
      # Use the actual ID from vst_data (with version number)
      actual_id <- available_rownames[which(rownames_no_version == ensembl_id_no_version)[1]]
      selected_genes <- rbind(
        selected_genes,
        data.frame(
          ensembl_gene_id = actual_id,
          hgnc_symbol = gene,
          stringsAsFactors = FALSE
        )
      )
      found <- TRUE
      break
    }
  }
  
  # If not found, keep first ID for reporting
  if (!found) {
    selected_genes <- rbind(
      selected_genes,
      data.frame(
        ensembl_gene_id = gene_rows$ensembl_gene_id[1],
        hgnc_symbol = gene,
        stringsAsFactors = FALSE
      )
    )
  }
}

ensembl_ids <- selected_genes$ensembl_gene_id
gene_symbols <- selected_genes$hgnc_symbol
names(ensembl_ids) <- gene_symbols

# ==============================================================================
# 4. VERIFY GENE AVAILABILITY IN DATA
# ==============================================================================

cat("\n=== Checking gene availability in VST data ===\n")

matched_ids <- character(0)
matched_symbols <- character(0)
missing_genes <- character(0)

for (i in seq_along(ensembl_ids)) {
  gene_id <- ensembl_ids[i]
  gene_symbol <- names(ensembl_ids)[i]
  gene_id_no_version <- sub("\\..*", "", gene_id)
  
  if (gene_id %in% available_rownames) {
    matched_ids <- c(matched_ids, gene_id)
    matched_symbols <- c(matched_symbols, gene_symbol)
  } else if (gene_id_no_version %in% rownames_no_version) {
    actual_id <- available_rownames[which(rownames_no_version == gene_id_no_version)[1]]
    matched_ids <- c(matched_ids, actual_id)
    matched_symbols <- c(matched_symbols, gene_symbol)
  } else {
    missing_genes <- c(missing_genes, gene_symbol)
  }
}

# Update ensembl_ids with only found genes
ensembl_ids <- matched_ids
names(ensembl_ids) <- matched_symbols

cat("\n=== Final Summary ===\n")
cat("Genes FOUND in data:", length(ensembl_ids), "out of", length(custom_genes), "\n")
cat("Genes NOT FOUND:", length(missing_genes), "\n")

if (length(missing_genes) > 0) {
  cat("\nMissing genes:\n")
  print(paste(missing_genes, collapse = ", "))
  
  # Save missing genes to file
  write.csv(
    data.frame(Missing_Genes = missing_genes),
    file.path(output_dir, "missing_genes.csv"),
    row.names = FALSE
  )
}

# Save found genes to file
write.csv(
  data.frame(
    Gene_Symbol = matched_symbols,
    Ensembl_ID = matched_ids
  ),
  file.path(output_dir, "found_genes.csv"),
  row.names = FALSE
)

if (length(ensembl_ids) == 0) {
  stop("ERROR: No genes found in the dataset. Check gene annotation.")
}

cat("\nProceeding with", length(ensembl_ids), "genes\n")

# ==============================================================================
# 5. PREPARE DATA FOR PLOTTING
# ==============================================================================

# Extract expression data for genes of interest
interferon_expr <- vst_data[ensembl_ids, ]
rownames(interferon_expr) <- names(ensembl_ids)

# Convert to long format
expr_df <- as.data.frame(interferon_expr)
expr_df$Gene <- rownames(expr_df)

# Prepare metadata
metadata_df <- as.data.frame(metadata)
metadata_df$Sample <- rownames(metadata_df)
metadata_clean <- metadata_df[, c("Sample", "Disease", "Sex")]

expr_long <- expr_df %>%
  pivot_longer(cols = -Gene, names_to = "Sample", values_to = "Expression") %>%
  left_join(metadata_clean, by = "Sample")

# Create Disease-Sex combination factor
expr_long$Group <- interaction(expr_long$Disease, expr_long$Sex, sep = "_")

cat("Expression data prepared:", nrow(expr_long), "observations\n")

# ==============================================================================
# 6. CREATE INDIVIDUAL GENE BOXPLOTS
# ==============================================================================

cat("\n=== Creating individual gene boxplots ===\n")

create_gene_boxplot <- function(gene_name, data) {
  gene_data <- data[data$Gene == gene_name, ]
  
  p <- ggplot(gene_data, aes(x = Disease, y = Expression, fill = Sex)) +
    geom_boxplot(position = position_dodge(0.8), alpha = 0.8) +
    geom_point(
      position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.2),
      size = 0.5, alpha = 0.6
    ) +
    scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A")) +
    labs(
      title = paste("Expression of", gene_name, "across diseases and sexes"),
      subtitle = "Custom interferon-related gene",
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
    stat_compare_means(
      aes(group = Sex), 
      method = "wilcox.test",
      label = "p.signif",
      hide.ns = TRUE
    )
  
  return(p)
}

# Create plots for all genes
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
    
    if (length(plots) %% 10 == 0) {
      cat("  Saved", length(plots), "plots...\n")
    }
  }
}

cat("✓ Saved", length(plots), "individual gene boxplots\n")

# ==============================================================================
# 7. CREATE SUMMARY HEATMAPS
# ==============================================================================

cat("\n=== Creating summary heatmaps ===\n")

# Calculate mean expression by Disease-Sex group
summary_data <- expr_long %>%
  group_by(Gene, Disease, Sex) %>%
  summarise(Mean_Expression = mean(Expression, na.rm = TRUE), .groups = 'drop') %>%
  unite("Group", Disease, Sex, sep = "_")

# Convert to wide format for heatmap
heatmap_data <- summary_data %>%
  pivot_wider(names_from = Group, values_from = Mean_Expression)

# Convert to matrix
heatmap_matrix <- as.matrix(heatmap_data[, -1])
rownames(heatmap_matrix) <- heatmap_data$Gene

# HEATMAP 1: Row-scaled (Z-scores)
pdf(file.path(output_dir, "all_genes_heatmap_zscores.pdf"), 
    width = 12, height = max(10, length(ensembl_ids) * 0.2))
pheatmap(
  heatmap_matrix,
  main = paste0("Mean VST Expression of ", length(ensembl_ids), 
                " Genes\nAcross Disease-Sex Groups (Row Z-scores)"),
  color = colorRampPalette(c("blue", "white", "red"))(100),
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  fontsize_row = 6,
  angle_col = 45
)
dev.off()
cat("✓ Z-score heatmap saved\n")

# HEATMAP 2: Control-referenced
heatmap_fc <- heatmap_matrix

for (i in 1:nrow(heatmap_fc)) {
  ctrl_male_val <- heatmap_matrix[i, "CTRL_Male"]
  ctrl_female_val <- heatmap_matrix[i, "CTRL_Female"]
  
  for (j in 1:ncol(heatmap_fc)) {
    col_name <- colnames(heatmap_fc)[j]
    
    if (grepl("_Male$", col_name)) {
      heatmap_fc[i, j] <- heatmap_matrix[i, j] - ctrl_male_val
    } else if (grepl("_Female$", col_name)) {
      heatmap_fc[i, j] <- heatmap_matrix[i, j] - ctrl_female_val
    }
  }
}

# Set controls to zero
heatmap_fc[, "CTRL_Male"] <- 0
heatmap_fc[, "CTRL_Female"] <- 0

# Reorder columns
col_order <- c("CTRL_Male", "CTRL_Female", 
               setdiff(colnames(heatmap_fc), c("CTRL_Male", "CTRL_Female")))
heatmap_fc_ordered <- heatmap_fc[, col_order]

pdf(file.path(output_dir, "all_genes_heatmap_control_referenced.pdf"), 
    width = 12, height = max(10, length(ensembl_ids) * 0.2))
pheatmap(
  heatmap_fc_ordered,
  main = paste0("Expression of ", length(ensembl_ids), 
                " Genes Relative to Sex-Matched Controls\n",
                "(Difference from Control VST Expression)"),
  color = colorRampPalette(c("blue", "white", "red"))(100),
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  fontsize_row = 6,
  angle_col = 45,
  breaks = seq(-3, 3, length.out = 101),
  legend_breaks = c(-3, -2, -1, 0, 1, 2, 3),
  legend_labels = c("-3", "-2", "-1", "0 (Control)", "1", "2", "3")
)
dev.off()
cat("✓ Control-referenced heatmap saved\n")

# Save fold change matrix
write.csv(
  heatmap_fc_ordered, 
  file.path(output_dir, "expression_differences_from_control.csv"),
  row.names = TRUE
)

# ==============================================================================
# 8. STATISTICAL ANALYSIS
# ==============================================================================

cat("\n=== Performing statistical analysis ===\n")

expr_long$Expression <- as.numeric(expr_long$Expression)

# Get all diseases except CTRL
diseases <- unique(expr_long$Disease)
diseases <- diseases[diseases != "CTRL"]

statistical_results <- list()

for (gene in names(ensembl_ids)) {
  if (gene %in% expr_long$Gene) {
    gene_data <- expr_long[expr_long$Gene == gene, ]
    
    # Get control data
    ctrl_male <- gene_data[gene_data$Disease == "CTRL" & gene_data$Sex == "Male", "Expression"]
    ctrl_female <- gene_data[gene_data$Disease == "CTRL" & gene_data$Sex == "Female", "Expression"]
    ctrl_male <- ctrl_male[!is.na(ctrl_male)]
    ctrl_female <- ctrl_female[!is.na(ctrl_female)]
    
    # Disease vs Control comparisons
    for (disease in diseases) {
      disease_data <- gene_data[gene_data$Disease == disease, ]
      
      if (nrow(disease_data) > 0) {
        # Males: Disease vs Control
        disease_male <- disease_data[disease_data$Sex == "Male", "Expression"]
        disease_male <- disease_male[!is.na(disease_male)]
        
        if (length(disease_male) >= 3 && length(ctrl_male) >= 3) {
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
          }, error = function(e) invisible(NULL))
        }
        
        # Females: Disease vs Control
        disease_female <- disease_data[disease_data$Sex == "Female", "Expression"]
        disease_female <- disease_female[!is.na(disease_female)]
        
        if (length(disease_female) >= 3 && length(ctrl_female) >= 3) {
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
          }, error = function(e) invisible(NULL))
        }
        
        # Sex differences within disease
        if (length(disease_male) >= 3 && length(disease_female) >= 3) {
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
          }, error = function(e) invisible(NULL))
        }
      }
    }
  }
  
  if (length(statistical_results) %% 100 == 0) {
    cat("  Processed", length(statistical_results), "statistical comparisons...\n")
  }
}

# Save statistical results
if (length(statistical_results) > 0) {
  stats_df <- do.call(rbind, statistical_results)
  write.csv(
    stats_df, 
    file.path(output_dir, "statistical_summary.csv"),
    row.names = FALSE
  )
  cat("✓ Statistical summary saved:", nrow(stats_df), "comparisons\n")
  
  # Save significant results
  sig_results <- stats_df[stats_df$p_value < 0.05, ]
  if (nrow(sig_results) > 0) {
    write.csv(
      sig_results, 
      file.path(output_dir, "significant_results_p005.csv"),
      row.names = FALSE
    )
    cat("✓ Significant results (p < 0.05):", nrow(sig_results), "comparisons\n")
  }
  
  # Also save highly significant
  highly_sig <- stats_df[stats_df$p_value < 0.01, ]
  if (nrow(highly_sig) > 0) {
    write.csv(
      highly_sig,
      file.path(output_dir, "significant_results_p001.csv"),
      row.names = FALSE
    )
    cat("✓ Highly significant results (p < 0.01):", nrow(highly_sig), "comparisons\n")
  }
}

# ==============================================================================
# 9. SAVE WORKSPACE
# ==============================================================================

save(
  plots, expr_long, heatmap_matrix, heatmap_fc_ordered, 
  statistical_results, ensembl_ids, custom_genes,
  file = file.path(output_dir, "custom_interferon_analysis.RData")
)

cat("\n" , rep("=", 70), "\n", sep = "")
cat("ANALYSIS COMPLETE! ✓\n")
cat(rep("=", 70), "\n\n", sep = "")
cat("Summary:\n")
cat("- Genes analyzed:", length(ensembl_ids), "/", length(custom_genes), "\n")
cat("- Individual boxplots created:", length(plots), "\n")
cat("- Heatmaps created: 2\n")
cat("- Statistical comparisons:", length(statistical_results), "\n")
cat("\nOutput directory:", output_dir, "\n")
cat("\nGenerated files:\n")
cat("  • Individual gene boxplots (", length(plots), " PDF files)\n", sep = "")
cat("  • Summary heatmaps (2 PDF files)\n")
cat("  • Statistical summaries (CSV files)\n")
cat("  • Gene lists (found_genes.csv, missing_genes.csv)\n")
cat("  • Analysis workspace (RData)\n")

