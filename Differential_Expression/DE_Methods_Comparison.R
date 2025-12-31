# Install required packages if not already present
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Install Bioconductor packages
BiocManager::install(c("DESeq2", "edgeR", "limma"))

# Install CRAN packages
install.packages(c("data.table", "VennDiagram"))

# Load required libraries
library(data.table)
library(limma)
library(edgeR)
library(DESeq2)
library(VennDiagram)



design <- model.matrix(~ Age_Group + Disease * Sex, data = full_metadata)

#############
### Limma ###===================================================================
#############

# Create DGEList object
d0 <- DGEList(counts = transcript_counts_numeric)

# Calculate normalisation factors
d0 <- calcNormFactors(d0)

# Define the model
design_disease_sex_age <- model.matrix(~ Age_Group + Disease * Sex, data = full_metadata)

print(colnames(design_disease_sex_age))

# Filter low-expressed genes
keep_1 <- filterByExpr(d0, design = design_disease_sex_age, min.count = 30)
d1 <- d0[keep_1, , keep.lib.sizes = FALSE]

## Voom 

y1 <- voom(d1, design_disease_sex_age, plot = TRUE)

## Fitting linear models in limma

fit_limma <- lmFit(y1, design_disease_sex_age)

fit_limma <- eBayes(fit_limma)

# Extract results for RA:Sex interaction
res_limma <- topTable(
  fit_limma, 
  coef = "DiseaseRA:SexFemale", 
  n = Inf, 
  adjust.method = "none"  
)

res_limma_filtered <- res_limma[res_limma$P.Value < 0.05, ]

# Saving the results
fwrite(res_limma_filtered, "limma_RA_Sex_Interaction.tsv", sep = "\t", row.names = T)

##############################
## DESeq2 Analysis Pipeline ##==================================================
##############################

group <- full_metadata$Disease

keep <- apply(transcript_counts_integer, 1, function(x) {
  any(tapply(x, group, function(g) sum(g >= 10)) >= 5)
})

# Apply the filter
filtered_counts <- transcript_counts_integer[keep, ]

# Create DESeq2 object
obj_deseq2 <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = full_metadata,
  design = ~ Age_Group + Disease * Sex
)

# DESeq2
obj_deseq2 <- DESeq(obj_deseq2)

# Extract results for RA:Sex interaction
res_deseq2 <- results(
  obj_deseq2, 
  name = "DiseaseRA.SexFemale",  
  independentFiltering = FALSE,  # ensure no auto-filtering
  pAdjustMethod = "none"         # get raw p-values
)

res_deseq2_filtered <- res_deseq2[!is.na(res_deseq2$pvalue) & res_deseq2$pvalue < 0.05, ]

# Save results
fwrite(as.data.frame(res_deseq2_filtered),
       "DEG_DESeq2_p0_fc1.tsv", sep = "\t",
       row.names = TRUE)


#############################
## edgeR Analysis Pipeline ##
#############################

# Create DGEList
dge <- DGEList(counts = transcript_counts_integer)

# Filter lowly expressed genes
keep <- rowSums(cpm(dge) >= 1) >= 10
dge <- dge[keep, , keep.lib.sizes = FALSE]

# Normalise
dge <- calcNormFactors(dge)

# Design matrix with interaction
design <- model.matrix(~ Age_Group + Disease * Sex, data = full_metadata)

# Estimate dispersion
dge <- estimateDisp(dge, design)

# Fit model
fit <- glmQLFit(dge, design)

# Perform quasi-likelihood test for interaction term
qlf <- glmQLFTest(fit, coef = "DiseaseRA:SexFemale")

# Get all results (unadjusted p-values)
res_qlf <- topTags(qlf, n = Inf, adjust.method = "none")
res_qlf_df <- res_qlf$table

# Filter by raw p-value
res_edger_filtered <- res_qlf_df[res_qlf_df$PValue < 0.05, ]

# Save filtered results
fwrite(res_edger_filtered, "DEG_edgeR_interaction_p0.5.tsv", sep = "\t", row.names = TRUE)


######################################
## Comparing Results Across Methods ##==========================================
######################################

# Separate up/down-regulated genes
res_sig_up <- list(
  limma_up = rownames(res_limma_filtered[res_limma_filtered$logFC > 0, ]),
  deseq2_up = rownames(res_deseq2_filtered[res_deseq2_filtered$log2FoldChange > 0, ]),
  edger_qlf_up = rownames(res_edger_filtered[res_edger_filtered$logFC > 0, ])
)

res_sig_dn <- list(
  limma_dn = rownames(res_limma_filtered[res_limma_filtered$logFC < 0, ]),
  deseq2_dn = rownames(res_deseq2_filtered[res_deseq2_filtered$log2FoldChange < 0, ]),
  edger_qlf_dn = rownames(res_edger_filtered[res_edger_filtered$logFC < 0, ])
)

# Create Venn diagrams
venn.diagram(
  x = res_sig_up, 
  filename = "Venn_DEG_up.png", 
  output = TRUE,
  resolution = 300, 
  imagetype = "png", 
  height = 1500, 
  width = 1500
)

venn.diagram(
  x = res_sig_dn, 
  filename = "Venn_DEG_dn.png", 
  output = TRUE,
  resolution = 300, 
  imagetype = "png", 
  height = 1500, 
  width = 1500
)

########################
## Intersection lists ##========================================================
########################

######
# UP #
######

# Genes upregulated in all three methods
common_up_all <- Reduce(intersect, res_sig_up)

# Genes upregulated in limma and DESeq2 only
common_up_limma_deseq2 <- intersect(res_sig_up$limma_up, res_sig_up$deseq2_up)

# Genes upregulated in limma and edgeR only
common_up_limma_edger <- intersect(res_sig_up$limma_up, res_sig_up$edger_qlf_up)

# Genes upregulated in DESeq2 and edgeR only
common_up_deseq2_edger <- intersect(res_sig_up$deseq2_up, res_sig_up$edger_qlf_up)

########
# DOWN #
########

# Genes downregulated in all three methods
common_dn_all <- Reduce(intersect, res_sig_dn)

# Genes downregulated in limma and DESeq2 only
common_dn_limma_deseq2 <- intersect(res_sig_dn$limma_dn, res_sig_dn$deseq2_dn)

# Genes downregulated in limma and edgeR only
common_dn_limma_edger <- intersect(res_sig_dn$limma_dn, res_sig_dn$edger_qlf_dn)

# Genes downregulated in DESeq2 and edgeR only
common_dn_deseq2_edger <- intersect(res_sig_dn$deseq2_dn, res_sig_dn$edger_qlf_dn)


##########
## SAVE ##
##########

write.table(common_up_all, "common_up_all_methods.txt",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)
write.table(common_dn_all, "common_dn_all_methods.txt",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)




#################################
## UpSet Plot for DEG Analysis ##
#################################

# Install and load required package
if (!require("UpSetR")) install.packages("UpSetR")
library(UpSetR)

#----------------------------
# Assumes you already have:
# res_limma_filtered
# res_deseq2_filtered
# res_edger_filtered
#----------------------------

# Separate upregulated gene sets
res_sig_up <- list(
  limma_up = rownames(res_limma_filtered[res_limma_filtered$logFC > 0, ]),
  deseq2_up = rownames(res_deseq2_filtered[res_deseq2_filtered$log2FoldChange > 0, ]),
  edger_qlf_up = rownames(res_edger_filtered[res_edger_filtered$logFC > 0, ])
)

# Separate downregulated gene sets
res_sig_dn <- list(
  limma_dn = rownames(res_limma_filtered[res_limma_filtered$logFC < 0, ]),
  deseq2_dn = rownames(res_deseq2_filtered[res_deseq2_filtered$log2FoldChange < 0, ]),
  edger_qlf_dn = rownames(res_edger_filtered[res_edger_filtered$logFC < 0, ])
)

#------------------------------
# Build binary matrix: UP genes
#------------------------------
all_genes_up <- unique(unlist(res_sig_up))
gene_matrix_up <- data.frame(
  gene = all_genes_up,
  limma = as.integer(all_genes_up %in% res_sig_up$limma_up),
  deseq2 = as.integer(all_genes_up %in% res_sig_up$deseq2_up),
  edger = as.integer(all_genes_up %in% res_sig_up$edger_qlf_up)
)

#-------------------------------
# Build binary matrix: DOWN genes
#-------------------------------
all_genes_dn <- unique(unlist(res_sig_dn))
gene_matrix_dn <- data.frame(
  gene = all_genes_dn,
  limma = as.integer(all_genes_dn %in% res_sig_dn$limma_dn),
  deseq2 = as.integer(all_genes_dn %in% res_sig_dn$deseq2_dn),
  edger = as.integer(all_genes_dn %in% res_sig_dn$edger_qlf_dn)
)

#---------------------
# Plot UpSet: UP genes
#---------------------
upset(
  gene_matrix_up,
  sets = c("limma", "deseq2", "edger"),
  keep.order = TRUE,
  sets.bar.color = "firebrick",
  main.bar.color = "gray30",
  order.by = "freq",
  mainbar.y.label = "Intersection Size",
  sets.x.label = "Genes per Method"
)

#-----------------------
# Plot UpSet: DOWN genes
#-----------------------
upset(
  gene_matrix_dn,
  sets = c("limma", "deseq2", "edger"),
  keep.order = TRUE,
  sets.bar.color = "steelblue",
  main.bar.color = "gray30",
  order.by = "freq",
  mainbar.y.label = "Intersection Size",
  sets.x.label = "Genes per Method"
)

#-----------------------------
# Optional: Save matrices to file
#-----------------------------
write.table(gene_matrix_up, "UpSet_input_up.tsv", sep = "\t", row.names = FALSE)
write.table(gene_matrix_dn, "UpSet_input_dn.tsv", sep = "\t", row.names = FALSE)

