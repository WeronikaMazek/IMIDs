# ==============================================================================
# 31-Gene El-Sherbiny Interferon Heatmap
# Generates control-referenced heatmap with score category annotation
# Output: interferon_genes_heatmap_control_referenced.pdf
# ==============================================================================

library(DESeq2)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(RColorBrewer)

# ==============================================================================
# 1. SET UP OUTPUT DIRECTORY AND LOAD DATA
# ==============================================================================

output_dir <- "~/Interferon_Analysis/results/interferon_analysis_custom_genes"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dds        <- readRDS("~/DESeq2/results/dds_disease_sex_age_groups_final.rds")
vst_counts <- vst(dds, blind = FALSE)
vst_data   <- assay(vst_counts)
metadata   <- as.data.frame(colData(dds))
metadata$Sample <- rownames(metadata)

cat("VST data dimensions:", dim(vst_data), "\n")

# ==============================================================================
# 2. DEFINE EL-SHERBINY GENE SETS
# IFN-Score-A: type I IFN-specific (elevated in SLE only)
# IFN-Score-B: broader IFN activity (elevated in SLE and RA)
# Excluded: cross-loaded or below threshold in original study
# ==============================================================================

score_a_genes  <- c("ISG15","IFI44","IFI27","CXCL10","RSAD2","IFIT1",
                    "IFI44L","CCL8","XAF1","GBP1","IRF7","CEACAM1","LAMP3","IFIH1")
score_b_genes  <- c("TAP1","STAT1","UNC93B1","UBE2L6","TRIM38","SOCS1",
                    "NT5C3B","SP100","BST2","IFI16","SERPING1","PHF11")
excluded_genes <- c("IFI6","HERC5","EIF2AK2","MX1","CASP1")
all_genes      <- c(score_a_genes, score_b_genes, excluded_genes)

# ==============================================================================
# 3. MAP GENE SYMBOLS TO ENSEMBL IDs
# Tries annotation file first, falls back to biomaRt
# CCL8 is absent from the dataset after expression filtering — expected
# ==============================================================================

annotation_paths <- c(
  "~/DESeq2/results/DE_results_tables/combined_results_with_annotation.csv",
  "~/DESeq2/results/combined_results_with_annotation.csv",
  "~/combined_results_with_annotation.csv"
)

annotation_loaded <- FALSE
for (path in annotation_paths) {
  if (file.exists(path)) {
    annotation <- read.csv(path)
    gene_map   <- annotation[, c("ensembl_gene_id", "hgnc_symbol")]
    gene_map   <- gene_map[!duplicated(gene_map$hgnc_symbol), ]
    gene_map   <- gene_map[gene_map$hgnc_symbol %in% all_genes, ]
    annotation_loaded <- TRUE
    cat("Annotation loaded from:", path, "\n")
    break
  }
}

if (!annotation_loaded) {
  cat("Annotation file not found — using biomaRt\n")
  library(biomaRt)
  mart     <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  gene_map <- getBM(attributes = c("ensembl_gene_id","hgnc_symbol"),
                    filters    = "hgnc_symbol",
                    values     = all_genes,
                    mart       = mart)
  gene_map <- gene_map[!duplicated(gene_map$hgnc_symbol), ]
  cat("biomaRt mapping complete:", nrow(gene_map), "genes mapped\n")
}

# Match Ensembl IDs to VST rownames — handles version suffixes
available_rownames  <- rownames(vst_data)
rownames_no_version <- sub("\\..*", "", available_rownames)
matched_ids         <- character(0)
matched_symbols     <- character(0)

for (i in seq_len(nrow(gene_map))) {
  eid    <- gene_map$ensembl_gene_id[i]
  sym    <- gene_map$hgnc_symbol[i]
  eid_nv <- sub("\\..*", "", eid)
  if (eid %in% available_rownames) {
    matched_ids     <- c(matched_ids, eid)
    matched_symbols <- c(matched_symbols, sym)
    cat("  Found:", sym, "\n")
  } else if (eid_nv %in% rownames_no_version) {
    actual_id       <- available_rownames[which(rownames_no_version == eid_nv)[1]]
    matched_ids     <- c(matched_ids, actual_id)
    matched_symbols <- c(matched_symbols, sym)
    cat("  Found (version-matched):", sym, "\n")
  } else {
    cat("  NOT FOUND:", sym, "\n")
  }
}

cat("\nTotal genes matched:", length(matched_ids), "of", length(all_genes), "\n")

# ==============================================================================
# 4. EXTRACT EXPRESSION AND CALCULATE GROUP MEANS
# ==============================================================================

expr_matrix <- vst_data[matched_ids, ]
rownames(expr_matrix) <- matched_symbols

metadata_clean <- metadata[, c("Sample", "Disease", "Sex")]

expr_long <- as.data.frame(expr_matrix) %>%
  tibble::rownames_to_column("Gene") %>%
  pivot_longer(-Gene, names_to = "Sample", values_to = "Expression") %>%
  left_join(metadata_clean, by = "Sample")

summary_data <- expr_long %>%
  group_by(Gene, Disease, Sex) %>%
  summarise(Mean_Expression = mean(Expression, na.rm = TRUE), .groups = "drop") %>%
  unite("Group", Disease, Sex, sep = "_")

heatmap_data   <- summary_data %>%
  pivot_wider(names_from = Group, values_from = Mean_Expression)
heatmap_matrix <- as.matrix(heatmap_data[, -1])
rownames(heatmap_matrix) <- heatmap_data$Gene

# ==============================================================================
# 5. CALCULATE CONTROL-REFERENCED EXPRESSION
# Each gene expressed as difference from sex-matched healthy control mean
# Controls set to zero (they are the reference)
# ==============================================================================

heatmap_fc <- heatmap_matrix
for (i in seq_len(nrow(heatmap_fc))) {
  ctrl_m <- heatmap_matrix[i, "CTRL_Male"]
  ctrl_f <- heatmap_matrix[i, "CTRL_Female"]
  for (j in seq_len(ncol(heatmap_fc))) {
    cn <- colnames(heatmap_fc)[j]
    if (grepl("_Male$", cn))   heatmap_fc[i, j] <- heatmap_matrix[i, j] - ctrl_m
    if (grepl("_Female$", cn)) heatmap_fc[i, j] <- heatmap_matrix[i, j] - ctrl_f
  }
}
heatmap_fc[, "CTRL_Male"]   <- 0
heatmap_fc[, "CTRL_Female"] <- 0

# Order columns: controls first then diseases paired by sex
col_order <- c("CTRL_Male","CTRL_Female",
               "MCTD_Male","MCTD_Female",
               "PAPs_Male","PAPs_Female",
               "RA_Male","RA_Female",
               "SjS_Male","SjS_Female",
               "SLE_Male","SLE_Female",
               "SSc_Male","SSc_Female",
               "UCTD_Male","UCTD_Female")
col_order          <- col_order[col_order %in% colnames(heatmap_fc)]
heatmap_fc_ordered <- heatmap_fc[, col_order]

# ==============================================================================
# 6. ANNOTATION: SCORE CATEGORY (ROWS) AND SEX (COLUMNS)
# Score: red = Score-A, blue = Score-B, grey = Excluded
# Sex: green = Male, purple = Female
# ==============================================================================

gene_categories <- data.frame(
  row.names = rownames(heatmap_fc_ordered),
  Score = ifelse(rownames(heatmap_fc_ordered) %in% score_a_genes, "IFN-Score-A",
                 ifelse(rownames(heatmap_fc_ordered) %in% score_b_genes, "IFN-Score-B",
                        "Excluded"))
)

col_annotation <- data.frame(
  row.names = colnames(heatmap_fc_ordered),
  Sex = ifelse(grepl("_Male$", colnames(heatmap_fc_ordered)), "Male", "Female")
)

annotation_colors <- list(
  Score = c(
    "IFN-Score-A" = "#D73027",
    "IFN-Score-B" = "#4575B4",
    "Excluded"    = "#BDBDBD"
  ),
  Sex = c(
    "Male"   = "#1B7837",
    "Female" = "#762A83"
  )
)

# ==============================================================================
# 7. GENERATE AND SAVE HEATMAP
# Blue-white-red colour scheme for heatmap body
# Large fonts throughout for publication quality
# ==============================================================================

output_path <- file.path(output_dir, "interferon_genes_heatmap_control_referenced.pdf")
pdf(output_path, width = 22, height = 16)

pheatmap(
  heatmap_fc_ordered,
  main                 = "Interferon Gene Expression Relative to Sex-Matched Controls\n(Difference from Control VST Expression)",
  color                = colorRampPalette(c("blue", "white", "red"))(100),
  scale                = "none",
  cluster_rows         = TRUE,
  cluster_cols         = FALSE,
  show_rownames        = TRUE,
  show_colnames        = TRUE,
  annotation_row       = gene_categories,
  annotation_col       = col_annotation,
  annotation_colors    = annotation_colors,
  fontsize             = 20,
  fontsize_row         = 18,
  fontsize_col         = 16,
  angle_col            = 45,
  breaks               = seq(-3, 3, length.out = 101),
  legend_breaks        = c(-3, -2, -1, 0, 1, 2, 3),
  legend_labels        = c("-3", "-2", "-1", "0 (Control)", "1", "2", "3"),
  border_color         = "grey90",
  annotation_legend    = TRUE,
  annotation_names_row = TRUE,
  annotation_names_col = TRUE
)

dev.off()
cat("\nHeatmap saved to:", output_path, "\n")
cat("Done!\n")