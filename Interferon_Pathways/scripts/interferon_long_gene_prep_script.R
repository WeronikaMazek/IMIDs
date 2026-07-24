# Define file paths
input_file <- file.path(path.expand("~"), "enrichment_tables", "RA_MaleBiased_GO_BP.csv")
output_file <- file.path(path.expand("~"), "enrichment_tables", "unique_genes_RA_MaleBiased.txt")

# Read the CSV file
df <- read.csv(input_file)

# Extract all genes from the geneID column
all_genes <- unlist(strsplit(df$geneID, "/"))

# Remove duplicates and sort
unique_genes <- sort(unique(all_genes))

# Write to output file (one gene per line)
writeLines(unique_genes, output_file)

# Define genes to check
genes_to_check <- c(
  "ISG15", "IFI44", "IFI27", "CXCL10", "RSAD2", "IFIT1", "IFI44L",
  "CCL8", "XAF1", "GBP1", "IRF7", "CEACAM1", "LAMP3", "IFIH1",
  "TAP1", "STAT1", "UNC93B1", "UBE2L6", "TRIM38", "SOCS1",
  "NT5C3B", "SP100", "BST2", "IFI16", "SERPING1", "PHF11",
  "IFI6", "HERC5", "EIF2AK2", "MX1", "CASP1"
)

# Check which genes are present
genes_found <- genes_to_check[genes_to_check %in% unique_genes]
genes_missing <- genes_to_check[!genes_to_check %in% unique_genes]

# Print summary
cat("Total genes extracted:", length(all_genes), "\n")
cat("Unique genes:", length(unique_genes), "\n")
cat("Output saved to:", output_file, "\n\n")

cat("=== Gene Check Results ===\n")
cat("Genes to check:", length(genes_to_check), "\n")
cat("Genes FOUND:", length(genes_found), "\n")
cat("Genes MISSING:", length(genes_missing), "\n\n")

if (length(genes_found) > 0) {
  cat("Found genes:\n")
  cat(paste(" ", genes_found), sep = "\n")
  cat("\n")
}

if (length(genes_missing) > 0) {
  cat("Missing genes:\n")
  cat(paste(" ", genes_missing), sep = "\n")
  cat("\n")
}

cat("First 10 unique genes from file:\n")
cat(paste(" ", head(unique_genes, 10)), sep = "\n")
