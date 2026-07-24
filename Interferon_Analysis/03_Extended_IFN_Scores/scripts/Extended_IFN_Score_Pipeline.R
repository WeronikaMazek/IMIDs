###############################################################################
# EXTENDED IFN SCORE PIPELINE (NEAT + REPRODUCIBLE)
# - Loads TPM + metadata
# - Maps ENSEMBL -> SYMBOL
# - Imputes zeros, normalises to PPIA, log2
# - Builds:
#     (1) Global IFN score (median across canonical ISG panel)
#     (2) Sex IFN score (median across sex-biased IFN panel)
#     (3) FA Score-1 and Score-2 (2-factor solution; avoids “rubbish Score-3”)
#     (4) RA vs other autoimmune deviation score (sex-matched; centered to AutoNonRA)
# - Saves ALL outputs into ONE folder
###############################################################################

cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("  EXTENDED IFN SCORE PIPELINE (NEAT + REPRODUCIBLE)\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")

# =========================
# 0) USER SETTINGS
# =========================
tpm_path  <- "~/DESeq2/data/raw/CS_Transcriptome_TPMs.csv"
meta_path <- "~/DESeq2/data/raw/CS_ClinicalMetadata.csv"

# Output folder (everything goes here)
out_dir <- file.path(getwd(), paste0("IFN_outputs_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat("✓ Output folder:\n  ", out_dir, "\n\n", sep="")

# Helper to write into output folder
out <- function(fname) file.path(out_dir, fname)

# =========================
# 1) LIBRARIES
# =========================
suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(psych)
  library(pheatmap)
})

HAS_GGPLOT <- requireNamespace("ggplot2", quietly = TRUE)

# =========================
# 2) GENE SETS
# =========================

# Canonical / global IFN-ish genes (you can tweak, but keep stable)
IFN_GLOBAL_GENES <- c(
  "ISG15","IFI44","IFI27","CXCL10","RSAD2","IFIT1","IFI44L",
  "XAF1","GBP1","IRF7","CEACAM1","LAMP3","IFIH1","SERPING1",
  "MX1","HERC5","BST2"
)

# Sex-biased / antigen presentation / regulation leaning genes
IFN_SEX_GENES <- c(
  "USP18","HLA-DQB1","HLA-DRB5","SP100","CEACAM1","TAP1","STAT1","EIF2AK2"
)

# Extension candidates (used for FA + RA-vs-auto training)
EXTENDED_IFN_GENES <- unique(c(
  IFN_GLOBAL_GENES, IFN_SEX_GENES,
  "SIGLEC1","GBP5","IDO1","DDX60L","DHX58","ZBP1","PHF11","UNC93B1","UBE2L6"
))

# Reference gene
REF_GENE <- "PPIA"

cat("Gene set sizes:\n")
cat("  - IFN_GLOBAL_GENES:  ", length(IFN_GLOBAL_GENES), "\n", sep="")
cat("  - IFN_SEX_GENES:     ", length(IFN_SEX_GENES), "\n", sep="")
cat("  - EXTENDED_IFN_GENES:", length(EXTENDED_IFN_GENES), "\n\n", sep="")

# =========================
# 3) LOAD TPM + MAP SYMBOLS
# =========================
cat("Loading TPM data...\n")
transcript_tpm <- read.csv2(tpm_path)

# Expect: first column is gene id (ENSEMBL w/ version); adjust if needed
gene_col <- "ID"
if (!gene_col %in% colnames(transcript_tpm)) stop("Expected gene column 'ID' not found in TPM file.")

ensembl_ids <- gsub("\\..*", "", transcript_tpm[[gene_col]])

transcript_tpm$GeneSymbol <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

sample_cols <- setdiff(colnames(transcript_tpm), c("ID","GeneSymbol"))
transcript_tpm[, sample_cols] <- lapply(transcript_tpm[, sample_cols], function(x) as.numeric(as.character(x)))

cat(sprintf("✓ TPM loaded: %d genes x %d samples\n\n", nrow(transcript_tpm), length(sample_cols)))

# =========================
# 4) FILTER TO AVAILABLE GENES
# =========================
all_needed <- unique(c(EXTENDED_IFN_GENES, REF_GENE))
available_genes <- intersect(all_needed, transcript_tpm$GeneSymbol)
missing_genes   <- setdiff(all_needed, transcript_tpm$GeneSymbol)

writeLines(available_genes, out("available_genes.txt"))
writeLines(missing_genes,   out("missing_genes.txt"))

cat(sprintf("Available genes: %d / %d\n", length(available_genes), length(all_needed)))
if (length(missing_genes) > 0) cat("✓ Saved missing_genes.txt (in output folder)\n\n")

gene_expr <- transcript_tpm[transcript_tpm$GeneSymbol %in% available_genes, , drop = FALSE]
rownames(gene_expr) <- gene_expr$GeneSymbol

# =========================
# 5) IMPUTE ZEROS + NORMALISE TO PPIA + LOG2
# =========================
cat("Imputing zeros + normalising to PPIA...\n")

impute_zeros <- function(df, gene_column = "GeneSymbol") {
  non_sample_cols <- c("ID", gene_column)
  scols <- setdiff(colnames(df), non_sample_cols)
  for (col in scols) {
    v <- as.numeric(df[[col]])
    if (all(is.na(v))) next
    min_nonzero <- suppressWarnings(min(v[v > 0], na.rm = TRUE))
    if (is.finite(min_nonzero)) v[v == 0] <- min_nonzero / 2
    df[[col]] <- v
  }
  df
}

normalize_to_ref <- function(df, ref_gene = "PPIA", gene_column = "GeneSymbol") {
  non_sample_cols <- c("ID", gene_column)
  scols <- setdiff(colnames(df), non_sample_cols)
  idx <- which(df[[gene_column]] == ref_gene)
  if (length(idx) == 0) stop(ref_gene, " not found (needed as reference gene).")
  ref_vals <- as.numeric(df[idx[1], scols])
  outdf <- df
  outdf[, scols] <- sweep(as.matrix(df[, scols]), 2, ref_vals, "/")
  outdf[, scols] <- log2(outdf[, scols] + 1)
  outdf
}

gene_expr_imp  <- impute_zeros(gene_expr, gene_column = "GeneSymbol")
gene_expr_norm <- normalize_to_ref(gene_expr_imp, ref_gene = REF_GENE, gene_column = "GeneSymbol")
cat("✓ Created log2(TPM/PPIA + 1)\n\n")

# Build matrix: genes x samples, exclude REF_GENE from analyses
expr_all <- as.matrix(gene_expr_norm[, sample_cols, drop = FALSE])
rownames(expr_all) <- gene_expr_norm$GeneSymbol
expr_all <- expr_all[rownames(expr_all) != REF_GENE, , drop = FALSE]

# =========================
# 6) LOAD METADATA + ALIGN
# =========================
cat("Loading metadata...\n")
metadata <- read.csv(meta_path, sep = ";")

need_cols <- c("ID","Diagnosis_Diseaseatonset","Demography_GENDER","Demography_Age")
if (!all(need_cols %in% colnames(metadata))) {
  stop("Metadata missing one of required columns: ", paste(setdiff(need_cols, colnames(metadata)), collapse=", "))
}

meta <- metadata[, need_cols]
colnames(meta)[colnames(meta) == "ID"] <- "Sample"

meta$Diagnosis <- ifelse(meta$Diagnosis_Diseaseatonset == "CTRL", "HC", meta$Diagnosis_Diseaseatonset)

meta$Sex <- ifelse(meta$Demography_GENDER %in% c("M","Male","MALE"), "Male",
                   ifelse(meta$Demography_GENDER %in% c("F","Female","FEMALE"), "Female", NA))

# Align samples to expression columns
meta <- meta[meta$Sample %in% colnames(expr_all), , drop = FALSE]
meta <- meta[match(colnames(expr_all), meta$Sample), , drop = FALSE]
stopifnot(nrow(meta) == ncol(expr_all))

write.csv(meta, out("metadata_aligned.csv"), row.names = FALSE)
cat("✓ Metadata aligned to expression\n\n")

# =========================
# 7) CORRELATION HEATMAP (CANDIDATE GENES)
# =========================
cat("Saving correlation heatmap...\n")
expr_z <- t(scale(t(expr_all)))
expr_z[is.na(expr_z)] <- 0
cor_matrix <- cor(t(expr_z), use = "pairwise.complete.obs")

pdf(out("ifn_gene_correlation_heatmap.pdf"), width = 12, height = 12)
pheatmap(
  cor_matrix,
  main = "Correlation: IFN candidate genes (z-scored across samples)",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = (nrow(cor_matrix) < 60),
  show_colnames = (ncol(cor_matrix) < 60),
  fontsize = 8
)
dev.off()
cat("✓ Saved: ifn_gene_correlation_heatmap.pdf\n\n")

# =========================
# 8) FACTOR ANALYSIS (2 FACTORS) + SCORES
#    (We intentionally avoid 3-factor “Score-3” instability.)
# =========================
cat("Running factor analysis (2 factors)...\n")
set.seed(42)

# Parallel analysis plot
pdf(out("ifn_parallel_analysis.pdf"), width = 10, height = 7)
pa <- fa.parallel(t(expr_z), fm = "ml", fa = "fa", n.iter = 100,
                  main = "Parallel Analysis: IFN candidate genes")
dev.off()

nfactors <- 2
fa_model <- fa(t(expr_z), nfactors = nfactors, rotate = "promax", fm = "ml", scores = "regression")

loadings_df <- as.data.frame(unclass(fa_model$loadings))
loadings_df$Gene <- rownames(loadings_df)
write.csv(loadings_df, out("ifn_factor_loadings.csv"), row.names = FALSE)
cat("✓ Saved: ifn_parallel_analysis.pdf + ifn_factor_loadings.csv\n\n")

# Assign genes uniquely to one factor (above threshold)
loading_threshold <- 0.40

assign_factor_genes <- function(loadings_df, nfactors, thr = 0.40) {
  fcols <- paste0("ML", seq_len(nfactors))
  L <- as.matrix(loadings_df[, fcols, drop = FALSE])
  rownames(L) <- loadings_df$Gene
  n_over <- apply(abs(L), 1, function(x) sum(x > thr))
  max_fac <- apply(abs(L), 1, which.max)
  out <- vector("list", nfactors)
  for (k in seq_len(nfactors)) out[[k]] <- rownames(L)[(n_over == 1) & (max_fac == k)]
  names(out) <- paste0("FA_Score_", seq_len(nfactors))
  out
}

fa_genes <- assign_factor_genes(loadings_df, nfactors, thr = loading_threshold)
writeLines(fa_genes[[1]], out("FA_Score_1_genes.txt"))
writeLines(fa_genes[[2]], out("FA_Score_2_genes.txt"))

calc_median_score <- function(expr_mat, genes) {
  genes <- intersect(genes, rownames(expr_mat))
  if (length(genes) < 3) return(rep(NA_real_, ncol(expr_mat)))
  m <- expr_mat[genes, , drop = FALSE]
  apply(m, 2, median, na.rm = TRUE)
}

# =========================
# 9) HAND-CURATED SCORES (GLOBAL IFN + SEX IFN)
# =========================
cat("Computing Global IFN + Sex IFN scores...\n")
global_genes_avail <- intersect(IFN_GLOBAL_GENES, rownames(expr_all))
sex_genes_avail    <- intersect(IFN_SEX_GENES,    rownames(expr_all))

writeLines(global_genes_avail, out("IFN_GLOBAL_genes_used.txt"))
writeLines(sex_genes_avail,    out("IFN_SEX_genes_used.txt"))

IFN_Global_log2 <- calc_median_score(expr_all, global_genes_avail)
IFN_Sex_log2    <- calc_median_score(expr_all, sex_genes_avail)

# =========================
# 10) RA vs OTHER AUTOIMMUNE DEVIATION SCORE (SEX-MATCHED; CENTER AutoNonRA)
# =========================
cat("Computing RA vs other autoimmune deviation score (sex-matched)...\n")

cohens_d_base <- function(x, g) {
  g <- as.character(g)
  lv <- unique(g)
  if (length(lv) != 2) return(NA_real_)
  x1 <- x[g == lv[1]]; x2 <- x[g == lv[2]]
  x1 <- x1[!is.na(x1)]; x2 <- x2[!is.na(x2)]
  n1 <- length(x1); n2 <- length(x2)
  if (n1 < 10 || n2 < 10) return(NA_real_)
  s_pooled <- sqrt(((n1 - 1) * var(x1) + (n2 - 1) * var(x2)) / (n1 + n2 - 2))
  if (!is.finite(s_pooled) || s_pooled == 0) return(NA_real_)
  (mean(x1) - mean(x2)) / s_pooled
}

build_ra_vsauto_score <- function(expr_mat, meta, top_n = 20, sexes = c("Female","Male")) {
  diag <- as.character(meta$Diagnosis)
  is_ra <- diag == "RA"
  is_hc <- diag == "HC"
  is_auto_nonra <- !is_ra & !is_hc
  
  genes <- rownames(expr_mat)
  d_vec <- setNames(rep(NA_real_, length(genes)), genes)
  
  for (g in genes) {
    ds <- c()
    for (s in sexes) {
      idx <- which(meta$Sex == s & (is_ra | is_auto_nonra))
      if (length(idx) < 40) next
      grp <- ifelse(is_ra[idx], "RA", "AutoNonRA")
      grp <- factor(grp, levels = c("RA","AutoNonRA"))  # positive => higher in RA
      ds <- c(ds, cohens_d_base(as.numeric(expr_mat[g, idx]), grp))
    }
    d_vec[g] <- if (length(ds) > 0) mean(ds, na.rm = TRUE) else NA_real_
  }
  
  d_vec <- d_vec[is.finite(d_vec)]
  d_vec <- sort(d_vec, decreasing = TRUE)
  d_pos <- d_vec[d_vec > 0]
  
  picked  <- names(head(d_pos, top_n))
  weights <- head(d_pos, top_n)
  
  score <- rep(NA_real_, ncol(expr_mat))
  names(score) <- colnames(expr_mat)
  
  for (s in sexes) {
    idx_all <- which(meta$Sex == s)
    idx_ref <- which(meta$Sex == s & is_auto_nonra)  # center to AutoNonRA within sex
    if (length(idx_all) < 20 || length(idx_ref) < 20) next
    
    X <- expr_mat[picked, idx_all, drop = FALSE]
    mu <- rowMeans(expr_mat[picked, idx_ref, drop = FALSE], na.rm = TRUE)
    sdv <- apply(expr_mat[picked, idx_ref, drop = FALSE], 1, sd, na.rm = TRUE)
    sdv[!is.finite(sdv) | sdv == 0] <- 1
    
    Z <- sweep(X, 1, mu, "-")
    Z <- sweep(Z, 1, sdv, "/")
    
    score[idx_all] <- as.numeric(crossprod(weights, Z) / sum(weights))
  }
  
  list(score = score, genes = picked, weights = weights, d_all = d_vec)
}

ra_vsauto <- build_ra_vsauto_score(expr_all, meta, top_n = 20)
writeLines(ra_vsauto$genes, out("IFN_RA_vsAuto_genes.txt"))

# =========================
# 11) BUILD FINAL RESULTS TABLE
# =========================
scores <- data.frame(
  Sample = colnames(expr_all),
  IFN_Global_log2 = IFN_Global_log2,
  IFN_Sex_log2    = IFN_Sex_log2,
  FA_Score_1_log2 = calc_median_score(expr_all, fa_genes[[1]]),
  FA_Score_2_log2 = calc_median_score(expr_all, fa_genes[[2]]),
  IFN_RA_vsAuto_z = ra_vsauto$score,
  stringsAsFactors = FALSE
)

final <- merge(scores, meta[, c("Sample","Diagnosis","Sex","Demography_Age")], by = "Sample", all.x = TRUE)
write.csv(final, out("ifn_final_scores_with_metadata.csv"), row.names = FALSE)
cat("✓ Saved: ifn_final_scores_with_metadata.csv\n\n")

# =========================
# 12) PLOTS (ALL SAVED TO OUTPUT FOLDER)
# =========================
plot_box <- function(df, x, y, title, subtitle = NULL, filename,
                     stratify_sex = FALSE) {
  if (!HAS_GGPLOT) return(invisible(NULL))
  library(ggplot2)
  
  if (stratify_sex) {
    p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]], fill = Sex)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.75, position = position_dodge(width = 0.8)) +
      geom_jitter(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.8),
                  alpha = 0.25, size = 0.8)
  } else {
    p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
      geom_boxplot(outlier.shape = NA, alpha = 0.75) +
      geom_jitter(width = 0.18, alpha = 0.25, size = 0.9)
  }
  
  p <- p +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major.x = element_blank()) +
    labs(title = title, subtitle = subtitle, x = x, y = y)
  
  ggsave(out(filename), p, width = ifelse(stratify_sex, 10, 9), height = 5)
  cat("✓ Saved: ", filename, "\n", sep="")
}

if (HAS_GGPLOT) {
  # Stable order (optional)
  final$Diagnosis <- factor(final$Diagnosis, levels = sort(unique(final$Diagnosis)))
  
  plot_box(final, "Diagnosis", "IFN_Global_log2",
           "IFN Global score by Diagnosis",
           "Median log2(TPM/PPIA + 1) across canonical IFN genes",
           "plot_IFN_Global_by_diagnosis.pdf",
           stratify_sex = TRUE)
  
  plot_box(final, "Diagnosis", "IFN_Sex_log2",
           "IFN Sex score by Diagnosis",
           "Median log2(TPM/PPIA + 1) across sex-focused IFN genes",
           "plot_IFN_Sex_by_diagnosis.pdf",
           stratify_sex = TRUE)
  
  plot_box(final, "Diagnosis", "FA_Score_1_log2",
           "FA Score-1 by Diagnosis",
           paste0("Median log2(TPM/PPIA + 1); threshold=", loading_threshold),
           "plot_FA_Score_1_by_diagnosis.pdf",
           stratify_sex = FALSE)
  
  plot_box(final, "Diagnosis", "FA_Score_2_log2",
           "FA Score-2 by Diagnosis",
           paste0("Median log2(TPM/PPIA + 1); threshold=", loading_threshold),
           "plot_FA_Score_2_by_diagnosis.pdf",
           stratify_sex = FALSE)
  
  plot_box(final, "Diagnosis", "IFN_RA_vsAuto_z",
           "RA vs other autoimmune IFN deviation score",
           "Sex-matched; z-scored to AutoNonRA within each sex",
           "plot_IFN_RA_vsAuto_by_diagnosis.pdf",
           stratify_sex = FALSE)
  
  plot_box(final, "Diagnosis", "IFN_RA_vsAuto_z",
           "RA vs other autoimmune IFN deviation score (sex-stratified)",
           "Sex-matched; z-scored to AutoNonRA within each sex",
           "plot_IFN_RA_vsAuto_by_diagnosis_sex.pdf",
           stratify_sex = TRUE)
  
} else {
  cat("ggplot2 not installed; skipping plots.\n")
}

# =========================
# 13) FINAL SUMMARY FILE
# =========================
summary_lines <- c(
  "EXTENDED IFN PIPELINE OUTPUTS",
  paste0("Timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "Core tables:",
  "  - metadata_aligned.csv",
  "  - ifn_final_scores_with_metadata.csv",
  "",
  "Gene lists:",
  "  - available_genes.txt",
  "  - missing_genes.txt",
  "  - IFN_GLOBAL_genes_used.txt",
  "  - IFN_SEX_genes_used.txt",
  "  - FA_Score_1_genes.txt",
  "  - FA_Score_2_genes.txt",
  "  - IFN_RA_vsAuto_genes.txt",
  "",
  "Figures:",
  "  - ifn_gene_correlation_heatmap.pdf",
  "  - ifn_parallel_analysis.pdf",
  "  - plot_IFN_Global_by_diagnosis.pdf",
  "  - plot_IFN_Sex_by_diagnosis.pdf",
  "  - plot_FA_Score_1_by_diagnosis.pdf",
  "  - plot_FA_Score_2_by_diagnosis.pdf",
  "  - plot_IFN_RA_vsAuto_by_diagnosis.pdf",
  "  - plot_IFN_RA_vsAuto_by_diagnosis_sex.pdf"
)
writeLines(summary_lines, out("README_outputs.txt"))

cat("\n═══════════════════════════════════════════════════════════════════════\n")
cat("DONE. All results saved in:\n")
cat(out_dir, "\n")
cat("See README_outputs.txt inside that folder.\n")
cat("═══════════════════════════════════════════════════════════════════════\n\n")
