# ==============================================================================
# Sex-specific Differential Gene Expression Analysis in Autoimmune Diseases
# Script 01: Package Setup and Installation
# ==============================================================================
# 
# Purpose: Install and load all required R packages for the analysis
# Author: Weronika Mazek
# Date: 31/05/2025
# ==============================================================================

# Function to install packages if not already installed
install_if_missing <- function(pkg_list, source = "CRAN") {
  for (pkg in pkg_list) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      if (source == "Bioconductor") {
        if (!require("BiocManager", quietly = TRUE)) {
          install.packages("BiocManager")
        }
        BiocManager::install(pkg)
      } else {
        install.packages(pkg)
      }
      library(pkg, character.only = TRUE)
    }
  }
}

# Install BiocManager if needed
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Bioconductor packages
bioc_packages <- c(
  "limma",
  "edgeR", 
  "org.Hs.eg.db",
  "clusterProfiler",
  "DOSE",
  "enrichplot",
  "EnhancedVolcano",
  "GO.db",
  "AnnotationDbi"
)

# CRAN packages
cran_packages <- c(
  "dplyr",
  "openxlsx"
)

# Install and load packages
cat("Installing and loading Bioconductor packages...\n")
install_if_missing(bioc_packages, "Bioconductor")

cat("Installing and loading CRAN packages...\n") 
install_if_missing(cran_packages, "CRAN")

# Print session information
cat("\n=== SESSION INFORMATION ===\n")
sessionInfo()

cat("\n=== PACKAGE SETUP COMPLETE ===\n")
cat("All required packages have been installed and loaded successfully.\n")
