# ==============================================================================
# Re-colored gene correlation heatmap (extended 33-gene IFN panel)
# Same clustering/data as ifn_gene_correlation_heatmap.pdf — palette swapped
# to viridis (colorblind-safe, perceptually uniform).
# ==============================================================================

library(pheatmap)
library(viridisLite)   # install.packages("viridisLite") if not already present

panel_z <- readRDS("IFN_outputs_20260626_211839/panel_expression_zscored.rds")
corr_mat <- cor(panel_z, method = "pearson")

output_path <- "IFN_outputs_20260626_211839/ifn_gene_correlation_heatmap_viridis.pdf"
pdf(output_path, width = 12, height = 12)

pheatmap(
  corr_mat,
  main              = "Correlation: IFN candidate genes (z-scored across samples)",
  color             = viridis(100),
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

