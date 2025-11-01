# ============================
# Load required libraries
# ============================
cat("Loading libraries...\n")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(DOSE)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(AnnotationDbi)
})
cat("Libraries loaded successfully!\n")

# ============================
# Function: Perform enrichment
# ============================
perform_go_enrichment <- function(gene_list, comparison_name, universe_genes = NULL,
                                  OrgDb = org.Hs.eg.db, organism = "hsa") {
  
  cat("\n----", comparison_name, "----\n")
  
  if (is.null(gene_list) || length(gene_list) == 0) {
    cat("⚠ No input genes for", comparison_name, "\n")
    return(NULL)
  }
  
  # Clean IDs
  gene_list <- unique(na.omit(as.character(gene_list)))
  gene_list <- gsub("\\..*$", "", gene_list)
  
  if (length(gene_list) == 0) {
    cat("⚠ After cleaning, no genes remain for", comparison_name, "\n")
    return(NULL)
  }
  
  cat("Input genes:", length(gene_list), "\n")
  
  # Detect ID type
  sample_id <- gene_list[1]
  id_type <- if (grepl("^ENSG", sample_id)) {
    "ENSEMBL"
  } else if (grepl("^[0-9]+$", sample_id)) {
    "ENTREZID"
  } else {
    "SYMBOL"
  }
  cat("Detected ID type:", id_type, "\n")
  
  # Helper: convert to ENTREZ IDs
  to_entrez <- function(ids, fromType) {
    ids <- unique(na.omit(as.character(ids)))
    ids <- gsub("\\..*$", "", ids)
    if (length(ids) == 0) return(character(0))
    
    out <- NULL
    try({
      df <- bitr(ids, fromType = fromType, toType = "ENTREZID", OrgDb = OrgDb)
      if (!is.null(df) && nrow(df) > 0) out <- unique(na.omit(as.character(df$ENTREZID)))
    }, silent = TRUE)
    
    if (is.null(out) || length(out) == 0) {
      try({
        sel <- AnnotationDbi::select(OrgDb, keys = ids, columns = "ENTREZID", keytype = fromType)
        if (!is.null(sel) && nrow(sel) > 0) out <- unique(na.omit(as.character(sel$ENTREZID)))
      }, silent = TRUE)
    }
    
    return(if (is.null(out)) character(0) else out)
  }
  
  # Map gene list to ENTREZ IDs
  if (id_type == "ENSEMBL") {
    entrez_genes <- to_entrez(gene_list, "ENSEMBL")
  } else if (id_type == "ENTREZID") {
    entrez_genes <- unique(gene_list)
  } else {
    entrez_genes <- to_entrez(gene_list, "SYMBOL")
  }
  
  cat("Mapped", length(entrez_genes), "ENTREZ IDs\n")
  if (length(entrez_genes) == 0) {
    cat("✗ Skipping enrichment — no mapped IDs\n")
    return(NULL)
  }
  
  # Map universe
  universe_entrez <- NULL
  if (!is.null(universe_genes)) {
    universe_genes <- unique(na.omit(as.character(universe_genes)))
    universe_genes <- gsub("\\..*$", "", universe_genes)
    u_type <- if (grepl("^ENSG", universe_genes[1])) {
      "ENSEMBL"
    } else if (grepl("^[0-9]+$", universe_genes[1])) {
      "ENTREZID"
    } else {
      "SYMBOL"
    }
    if (u_type == "ENSEMBL") universe_entrez <- to_entrez(universe_genes, "ENSEMBL")
    else if (u_type == "ENTREZID") universe_entrez <- unique(universe_genes)
    else universe_entrez <- to_entrez(universe_genes, "SYMBOL")
    cat("Universe mapped to", length(universe_entrez), "ENTREZ IDs\n")
    if (length(universe_entrez) == 0) universe_entrez <- NULL
  }
  
  # Safe enrichment wrapper
  safe_enrichGO <- function(entrez_ids, ont) {
    tryCatch({
      enrichGO(gene = entrez_ids,
               OrgDb = OrgDb,
               ont = ont,
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2,
               universe = universe_entrez,
               readable = TRUE)
    }, error = function(e) {
      cat("⚠ enrichGO(", ont, ") error:", e$message, "\n")
      NULL
    })
  }
  
  cat("Running GO enrichment...\n")
  go_bp <- safe_enrichGO(entrez_genes, "BP")
  go_mf <- safe_enrichGO(entrez_genes, "MF")
  go_cc <- safe_enrichGO(entrez_genes, "CC")
  
  # KEGG enrichment
  kegg_res <- NULL
  if (length(entrez_genes) > 0) {
    cat("Running KEGG enrichment...\n")
    tryCatch({
      kegg_res <- enrichKEGG(gene = entrez_genes,
                             organism = organism,
                             pvalueCutoff = 0.05,
                             qvalueCutoff = 0.2,
                             universe = universe_entrez)
    }, error = function(e) {
      cat("⚠ enrichKEGG error:", e$message, "\n")
    })
  }
  
  # Report results
  if (!is.null(go_bp)) cat("GO BP terms found:", nrow(go_bp@result), "\n")
  if (!is.null(go_mf)) cat("GO MF terms found:", nrow(go_mf@result), "\n")
  if (!is.null(go_cc)) cat("GO CC terms found:", nrow(go_cc@result), "\n")
  if (!is.null(kegg_res)) cat("KEGG pathways found:", nrow(kegg_res@result), "\n")
  
  return(list(BP = go_bp, MF = go_mf, CC = go_cc, KEGG = kegg_res,
              mapped_genes = entrez_genes))
}

# ============================
# Function: Create plots
# ============================
create_enrichment_plots <- function(enrichment_result, comparison_name) {
  plots <- list()
  
  # Check if enrichment_result exists and has results
  if (is.null(enrichment_result)) {
    cat("No enrichment results for", comparison_name, "\n")
    return(plots)
  }
  
  # Create GO BP plot if results exist
  if (!is.null(enrichment_result$BP) && 
      !is.null(enrichment_result$BP@result) && 
      nrow(enrichment_result$BP@result) > 0) {
    cat("Creating GO BP plot for", comparison_name, "\n")
    tryCatch({
      # Limit to top 15 significant terms
      bp_data <- head(enrichment_result$BP@result[order(enrichment_result$BP@result$p.adjust), ], 15)
      if (nrow(bp_data) > 0) {
        plots$GO_BP <- ggplot(bp_data, aes(x = GeneRatio, y = Description, 
                                           size = Count, color = p.adjust)) +
          geom_point() +
          scale_color_gradient(low = "red", high = "blue") +
          labs(title = paste(comparison_name, "GO BP"),
               x = "Gene Ratio", y = "") +
          theme_bw() +
          theme(plot.title = element_text(size = 10))
      }
    }, error = function(e) {
      cat("⚠ Failed to create BP plot:", e$message, "\n")
    })
  }
  
  # Create KEGG plot if results exist
  if (!is.null(enrichment_result$KEGG) && 
      !is.null(enrichment_result$KEGG@result) && 
      nrow(enrichment_result$KEGG@result) > 0) {
    cat("Creating KEGG plot for", comparison_name, "\n")
    tryCatch({
      # Limit to top 15 significant pathways
      kegg_data <- head(enrichment_result$KEGG@result[order(enrichment_result$KEGG@result$p.adjust), ], 15)
      if (nrow(kegg_data) > 0) {
        plots$KEGG <- ggplot(kegg_data, aes(x = GeneRatio, y = Description,
                                            size = Count, color = p.adjust)) +
          geom_point() +
          scale_color_gradient(low = "red", high = "blue") +
          labs(title = paste(comparison_name, "KEGG"),
               x = "Gene Ratio", y = "") +
          theme_bw() +
          theme(plot.title = element_text(size = 10))
      }
    }, error = function(e) {
      cat("⚠ Failed to create KEGG plot:", e$message, "\n")
    })
  }
  
  return(plots)
}

# ============================
# Function: Save enrichment tables
# ============================
save_enrichment_tables <- function(enrichment_results, output_dir = "enrichment_tables") {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  for (name in names(enrichment_results)) {
    res <- enrichment_results[[name]]
    if (is.null(res)) next
    
    # Save each ontology table
    for (ont in c("BP", "MF", "CC", "KEGG")) {
      if (!is.null(res[[ont]]) && !is.null(res[[ont]]@result) && nrow(res[[ont]]@result) > 0) {
        filename <- file.path(output_dir, paste0(gsub("/", "_", name), "_GO_", ont, ".csv"))
        tryCatch({
          write.csv(as.data.frame(res[[ont]]), filename, row.names = FALSE)
          cat("Saved:", filename, "\n")
        }, error = function(e) {
          cat("⚠ Failed to save", ont, "table for", name, ":", e$message, "\n")
        })
      }
    }
  }
}

# ============================
# Function: Save plots as PDFs
# ============================
save_enrichment_plots <- function(plot_results, output_dir = "enrichment_plots") {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  for (name in names(plot_results)) {
    plots <- plot_results[[name]]
    if (length(plots) == 0) {
      cat("No plots to save for", name, "\n")
      next
    }
    
    for (plot_name in names(plots)) {
      filename <- file.path(output_dir, paste0(gsub("/", "_", name), "_", plot_name, ".pdf"))
      
      tryCatch({
        if (!is.null(plots[[plot_name]]) && inherits(plots[[plot_name]], "ggplot")) {
          ggsave(filename, plot = plots[[plot_name]], width = 10, height = 8, limitsize = FALSE)
          cat("Successfully saved:", filename, "\n")
        } else {
          cat("Invalid plot object - not saving:", filename, "\n")
        }
      }, error = function(e) {
        cat("⚠ Failed to save plot", filename, ":", e$message, "\n")
        try({
          # Alternative saving method
          pdf(filename, width = 10, height = 8)
          print(plots[[plot_name]])
          dev.off()
          cat("Saved using alternative method:", filename, "\n")
        }, error = function(e2) {
          cat("⚠ Alternative save method also failed for", filename, ":", e2$message, "\n")
        })
      })
    }
  }
}
