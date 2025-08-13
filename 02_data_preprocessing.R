# ==============================================================================
# Sex-specific Differential Gene Expression Analysis in Autoimmune Diseases
# Script 02: Data Preprocessing
# ==============================================================================
# 
# Purpose: Load, clean, and prepare data for differential expression analysis
# Input: Raw CSV files from IMIDs study
# Output: Processed count matrix and metadata
# ==============================================================================

# Source required packages (assuming 01_setup_packages.R has been run)
source("~/DESeq2/scripts/01_setup_packages.R")

# Create directories if they don't exist
dir.create("~/DESeq2/data/processed", recursive = TRUE,
           showWarnings = FALSE)
dir.create("~/DESeq2/results",
           recursive = TRUE, showWarnings = FALSE)


#####################
### Loading data ####===========================================================
#####################

cat("=== LOADING RAW DATA ===\n")

# Load raw data files
metadata <- read.csv("~/DESeq2/data/raw/CS_ClinicalMetadata.csv", sep = ";")
transcript_counts <- read.csv2("~/DESeq2/data/raw/CS_Transcriptome_counts.csv") 
transcript_qc <- read.csv("~/DESeq2/data/raw/CS_Transcriptome_QC.csv", sep = ";")
transcript_tpm <- read.csv2("~/DESeq2/data/raw/CS_Transcriptome_TPMs.csv")

cat("Data loaded successfully:\n")
cat("- Metadata:", nrow(metadata), "samples\n")
cat("- Transcript counts:", nrow(transcript_counts), "genes,",
    ncol(transcript_counts)-1, "samples\n")
cat("- QC data:", nrow(transcript_qc), "samples\n")

######################
### Data Wrangling ###==========================================================
######################

############
# Metadata #
############

cat("\n=== PREPROCESSING METADATA ===\n")

# Merge patient metadata with QC data
full_metadata <- merge(transcript_qc, metadata, by = "ID")
# Changing the rownames to match the ID
rownames(full_metadata) <- full_metadata$ID

# Convert to appropriate factor types
full_metadata$Sex <- factor(full_metadata$Demography_GENDER)
full_metadata$Disease <- factor(full_metadata$Diagnosis_Diseaseatonset)
full_metadata$Age <- factor(full_metadata$Demography_Age)

# Age categorisation into age groups using custom function
# Add this code after line where you create full_metadata$Age

cat("\n=== CATEGORISING AGE INTO GROUPS ===\n")

# Custom function for age group creation
create_age_groups <- function(age) {
  case_when(
    age <= 39 ~ "below_40",
    age >= 40 & age <= 59 ~ "above_40",
    age >= 60 ~ "above_60",
    TRUE ~ "Unknown"
  )
}

# Apply the function to create age groups
full_metadata$Age_Group <- factor(create_age_groups(full_metadata$Demography_Age))

# Display the results
cat("Age group distribution:\n")
print(table(full_metadata$Age_Group, useNA = "ifany"))

# Cross-tabulation with Disease and Sex
cat("\nAge groups by Disease and Sex:\n")
print(table(full_metadata$Disease, full_metadata$Age_Group, full_metadata$Sex))

# Set reference level for the age group 
full_metadata$Age_Group <- relevel(full_metadata$Age_Group, ref = "below_40")  

cat("✓ Age categorization complete\n")

# Finally, add age groups as a factor
full_metadata$Age_Group <- factor(full_metadata$Age_Group)

# Set reference levels explicitly
# (R will automatically treat the first level of each factor (alphabetically) as
# baseline but for safety it s a good practice)
full_metadata$Disease <- relevel(full_metadata$Disease, ref = "CTRL")
full_metadata$Sex <- relevel(full_metadata$Sex, ref = "Male")
full_metadata$Age_Group <- relevel(full_metadata$Age_Group, ref = "below_40")

cat("Sample distribution:\n")
print(table(full_metadata$Disease, full_metadata$Sex))

# Cross-tabulation with Disease and Sex
cat("\nAge groups by Disease and Sex:\n")
print(table(full_metadata$Disease, full_metadata$Age_Group, full_metadata$Sex))

###################
# Transcriptomics #
###################

cat("\n=== PREPROCESSING TRANSCRIPTOMICS DATA ===\n")

# Prepare count matrix
# Converting gene IDs to row names in transcript counts data
rownames(transcript_counts) <- transcript_counts$ID
transcript_counts <- transcript_counts[, -1]

# Reorder columns to match metadata
transcript_counts <- transcript_counts[, full_metadata$ID]

# Verify column alignment
if (!identical(colnames(transcript_counts), full_metadata$ID)) {
  stop("ERROR: Column names don't match metadata IDs!")
}
cat("✓ Column alignment verified\n")

# Convert to numeric matrix
transcript_counts_numeric <- transcript_counts
transcript_counts_numeric <- sapply(transcript_counts, as.numeric)
# sapply removed the rownames(gene IDs), therefore adding them again
rownames(transcript_counts_numeric) <- rownames(transcript_counts)

# Final safety checks
if (!all(colnames(transcript_counts_numeric) %in% rownames(full_metadata))) {
  stop("ERROR: Count matrix columns don't match metadata!")
}
if (!all(rownames(full_metadata) == colnames(transcript_counts_numeric))) {
  stop("ERROR: Metadata and count matrix order mismatch!")
}
cat("✓ All data integrity checks passed\n")

# Now we can remove the ID column from metadata - no longer needed (we have
# transcriptomics organised by the same ID)
full_metadata <- full_metadata[, -1]

cat("\n=== SAVING PROCESSED DATA ===\n")

# Save processed data
save(full_metadata, transcript_counts_numeric, 
     file = "~/DESeq2/data/processed/preprocessed_data.RData")

# Save summary statistics
write.csv(full_metadata, "~/DESeq2/data/processed/processed_metadata.csv")

cat("Processed data saved to: ~/DESeq2/data/processed/\n")
cat("- preprocessed_data.RData (R workspace)\n")
cat("- processed_metadata.csv (metadata table)\n")

cat("\n=== DATA PREPROCESSING COMPLETE ===\n")
cat("Final data dimensions:\n")
cat("- Genes:", nrow(transcript_counts_numeric), "\n")
cat("- Samples:", ncol(transcript_counts_numeric), "\n")
cat("- Disease + Control groups:", length(levels(full_metadata$Disease)), "\n")
