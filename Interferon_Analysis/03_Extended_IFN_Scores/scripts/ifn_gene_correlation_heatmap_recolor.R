# ==============================================================================
# Re-colored gene correlation heatmap (extended 33-gene IFN panel)
# Same clustering/data as ifn_gene_correlation_heatmap.pdf — only the palette
# is changed to match the OG El-Sherbiny heatmap style (blue-white-red).
# ==============================================================================

library(pheatmap)

# Reads the same z-scored expression matrix used to build the original figure
panel_z <- readRDS("IFN_outputs_20260626_211839/panel_expression_zscored.rds")

corr_mat <- cor(panel_z, method = "pearson")

output_path <- "IFN_outputs_20260626_211839/ifn_gene_correlation_heatmap_bluewhitered.pdf"
pdf(output_path, width = 12, height = 12)

pheatmap(
  corr_mat,
  main              = "Correlation: IFN candidate genes (z-scored across samples)",
  color             = colorRampPalette(c("blue", "white", "red"))(100),
  scale             = "none",
  cluster_rows      = TRUE,
  cluster_cols      = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_rownames     = TRUE,
  show_colnames     = TRUE,
  fontsize          = 11,
  fontsize_row      = 9,
  fontsize_col      = 9,
  angle_col         = 45,
  border_color      = "grey60",
  legend            = TRUE
)

dev.off()
cat("Heatmap saved to:", output_path, "\n")
