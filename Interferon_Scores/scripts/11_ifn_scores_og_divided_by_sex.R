###############################################################################
# IFN Scores - Sex-Stratified Visualization
# Generates plots separating results by biological sex
# Creates separate panels for Males and Females
###############################################################################

library(tidyverse)
library(ggplot2)
library(ggpubr)

cat("\n============================================================\n")
cat("SEX-STRATIFIED IFN SCORE VISUALIZATION\n")
cat("============================================================\n\n")

# ============================================================================
# SECTION 1: PREPARE DATA WITH SEX INFORMATION
# ============================================================================

cat("Loading data with sex information...\n\n")

# You'll need to merge your ifn_with_diagnosis with sex data from metadata
# Load the metadata to get sex information
metadata <- read.csv("~/DESeq2/data/raw/CS_ClinicalMetadata.csv", sep = ";")

# Select ID and sex column
sex_data <- metadata[, c("ID", "Demography_GENDER")]
colnames(sex_data) <- c("Sample", "Sex")

# Merge with your IFN scores
ifn_with_sex <- merge(
  ifn_with_diagnosis,
  sex_data,
  by = "Sample",
  all.x = TRUE
)

# Clean up sex labels
ifn_with_sex$Sex <- trimws(ifn_with_sex$Sex)
ifn_with_sex$Sex <- factor(ifn_with_sex$Sex, levels = c("Male", "Female"))

# Remove samples with missing diagnosis or sex
ifn_clean_sex <- ifn_with_sex[!is.na(ifn_with_sex$Diagnosis_Diseaseatonset) & 
                                !is.na(ifn_with_sex$Sex), ]

cat("Data prepared for sex-stratified analysis:\n")
cat("Total samples:", nrow(ifn_clean_sex), "\n")
cat("By sex:\n")
print(table(ifn_clean_sex$Sex))
cat("\nBy diagnosis and sex:\n")
print(table(ifn_clean_sex$Diagnosis_Diseaseatonset, ifn_clean_sex$Sex))
cat("\n")

# ============================================================================
# SECTION 2: SUMMARY STATISTICS BY DIAGNOSIS AND SEX
# ============================================================================

cat("\n============================================================\n")
cat("SUMMARY STATISTICS BY DIAGNOSIS AND SEX (LOG2 SCALE)\n")
cat("============================================================\n\n")

diagnosis_sex_summary <- ifn_clean_sex %>%
  group_by(Diagnosis_Diseaseatonset, Sex) %>%
  summarise(
    n_samples = n(),
    
    # IFN-Score-A
    IFN_Score_A_mean = mean(IFN_Score_A_log2, na.rm = TRUE),
    IFN_Score_A_median = median(IFN_Score_A_log2, na.rm = TRUE),
    IFN_Score_A_sd = sd(IFN_Score_A_log2, na.rm = TRUE),
    
    # IFN-Score-B
    IFN_Score_B_mean = mean(IFN_Score_B_log2, na.rm = TRUE),
    IFN_Score_B_median = median(IFN_Score_B_log2, na.rm = TRUE),
    IFN_Score_B_sd = sd(IFN_Score_B_log2, na.rm = TRUE),
    
    .groups = 'drop'
  )

print(as.data.frame(diagnosis_sex_summary), row.names = FALSE)

# Save summary
write_csv(diagnosis_sex_summary, "~/Interferon_Analysis/results/ifn_scores_by_diagnosis_and_sex_summary.csv")
cat("\nSummary saved to: ~/Interferon_Analysis/results/ifn_scores_by_diagnosis_and_sex_summary.csv\n")

# ============================================================================
# SECTION 3: STATISTICAL ANALYSIS BY SEX
# ============================================================================

cat("\n============================================================\n")
cat("STATISTICAL ANALYSIS: MALES vs FEMALES BY DIAGNOSIS\n")
cat("============================================================\n\n")

diagnoses <- unique(ifn_clean_sex$Diagnosis_Diseaseatonset)
diagnoses <- diagnoses[!is.na(diagnoses)]

sex_comparison_results <- list()

for (diag in diagnoses) {
  diag_data <- ifn_clean_sex[ifn_clean_sex$Diagnosis_Diseaseatonset == diag, ]
  
  if (nrow(diag_data) > 0) {
    cat("\n", diag, ":\n")
    cat("---\n")
    
    males_a <- diag_data$IFN_Score_A_log2[diag_data$Sex == "Male"]
    females_a <- diag_data$IFN_Score_A_log2[diag_data$Sex == "Female"]
    
    males_b <- diag_data$IFN_Score_B_log2[diag_data$Sex == "Male"]
    females_b <- diag_data$IFN_Score_B_log2[diag_data$Sex == "Female"]
    
    # IFN-Score-A comparison
    if (length(males_a) >= 3 & length(females_a) >= 3) {
      wt_a <- wilcox.test(males_a, females_a)
      effect_a <- (mean(males_a, na.rm = TRUE) - mean(females_a, na.rm = TRUE)) / 
        sqrt((sd(males_a, na.rm = TRUE)^2 + sd(females_a, na.rm = TRUE)^2) / 2)
      
      cat("  IFN-Score-A:\n")
      cat(sprintf("    Males (n=%d): mean=%.3f, sd=%.3f\n", 
                  length(males_a), mean(males_a, na.rm=TRUE), sd(males_a, na.rm=TRUE)))
      cat(sprintf("    Females (n=%d): mean=%.3f, sd=%.3f\n", 
                  length(females_a), mean(females_a, na.rm=TRUE), sd(females_a, na.rm=TRUE)))
      cat(sprintf("    Wilcoxon p-value: %.4f %s\n", wt_a$p.value,
                  ifelse(wt_a$p.value < 0.05, "***", "ns")))
      cat(sprintf("    Effect size (Cohen's d): %.3f\n\n", effect_a))
    }
    
    # IFN-Score-B comparison
    if (length(males_b) >= 3 & length(females_b) >= 3) {
      wt_b <- wilcox.test(males_b, females_b)
      effect_b <- (mean(males_b, na.rm = TRUE) - mean(females_b, na.rm = TRUE)) / 
        sqrt((sd(males_b, na.rm = TRUE)^2 + sd(females_b, na.rm = TRUE)^2) / 2)
      
      cat("  IFN-Score-B:\n")
      cat(sprintf("    Males (n=%d): mean=%.3f, sd=%.3f\n", 
                  length(males_b), mean(males_b, na.rm=TRUE), sd(males_b, na.rm=TRUE)))
      cat(sprintf("    Females (n=%d): mean=%.3f, sd=%.3f\n", 
                  length(females_b), mean(females_b, na.rm=TRUE), sd(females_b, na.rm=TRUE)))
      cat(sprintf("    Wilcoxon p-value: %.4f %s\n", wt_b$p.value,
                  ifelse(wt_b$p.value < 0.05, "***", "ns")))
      cat(sprintf("    Effect size (Cohen's d): %.3f\n", effect_b))
    }
  }
}

# ============================================================================
# SECTION 4: VISUALIZATION - IFN-Score-A
# ============================================================================

cat("\n============================================================\n")
cat("GENERATING PLOTS\n")
cat("============================================================\n\n")

# Plot 1: IFN-Score-A by Diagnosis and Sex (Faceted)
p1 <- ggplot(ifn_clean_sex, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_A_log2, 
                                fill = Sex)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1, aes(color = Sex)) +
  facet_wrap(~Sex, scales = "free_x") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = 12)) +
  labs(title = "IFN-Score-A by Diagnosis and Sex",
       subtitle = "Log2 scale (analogous to ΔCt)",
       y = "IFN-Score-A (log2)",
       x = "Diagnosis",
       fill = "Sex",
       color = "Sex") +
  scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A")) +
  scale_color_manual(values = c("Male" = "#2E5C8A", "Female" = "#A01A1A"))

ggsave("~/Interferon_Analysis/results/ifn_score_a_by_diagnosis_and_sex_faceted.png", p1, width = 12, height = 6, dpi = 300)
cat("Saved: ifn_score_a_by_diagnosis_and_sex_faceted.png\n")

# Plot 2: IFN-Score-A Grouped by Sex
p2 <- ggplot(ifn_clean_sex, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_A_log2, 
                                fill = Sex)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.8, 
               position = position_dodge(0.8)) +
  geom_jitter(alpha = 0.3, size = 1, 
              position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.2)) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right",
        panel.grid.major.x = element_blank()) +
  labs(title = "IFN-Score-A by Diagnosis and Sex (Grouped)",
       subtitle = "Comparing males and females within each diagnosis",
       y = "IFN-Score-A (log2)",
       x = "Diagnosis",
       fill = "Sex") +
  scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A"))

ggsave("~/Interferon_Analysis/results/ifn_score_a_by_diagnosis_and_sex_grouped.png", p2, width = 10, height = 6, dpi = 300)
cat("Saved: ifn_score_a_by_diagnosis_and_sex_grouped.png\n")

# ============================================================================
# SECTION 5: VISUALIZATION - IFN-Score-B
# ============================================================================

# Plot 3: IFN-Score-B by Diagnosis and Sex (Faceted)
p3 <- ggplot(ifn_clean_sex, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_B_log2, 
                                fill = Sex)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1, aes(color = Sex)) +
  facet_wrap(~Sex, scales = "free_x") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = 12)) +
  labs(title = "IFN-Score-B by Diagnosis and Sex",
       subtitle = "Log2 scale (analogous to ΔCt)",
       y = "IFN-Score-B (log2)",
       x = "Diagnosis",
       fill = "Sex",
       color = "Sex") +
  scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A")) +
  scale_color_manual(values = c("Male" = "#2E5C8A", "Female" = "#A01A1A"))

ggsave("~/Interferon_Analysis/results/ifn_score_b_by_diagnosis_and_sex_faceted.png", p3, width = 12, height = 6, dpi = 300)
cat("Saved: ifn_score_b_by_diagnosis_and_sex_faceted.png\n")

# Plot 4: IFN-Score-B Grouped by Sex
p4 <- ggplot(ifn_clean_sex, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_B_log2, 
                                fill = Sex)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.8,
               position = position_dodge(0.8)) +
  geom_jitter(alpha = 0.3, size = 1,
              position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.2)) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right",
        panel.grid.major.x = element_blank()) +
  labs(title = "IFN-Score-B by Diagnosis and Sex (Grouped)",
       subtitle = "Comparing males and females within each diagnosis",
       y = "IFN-Score-B (log2)",
       x = "Diagnosis",
       fill = "Sex") +
  scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A"))

ggsave("~/Interferon_Analysis/results/ifn_score_b_by_diagnosis_and_sex_grouped.png", p4, width = 10, height = 6, dpi = 300)
cat("Saved: ifn_score_b_by_diagnosis_and_sex_grouped.png\n")

# ============================================================================
# SECTION 6: SCATTER PLOTS - Both Scores by Sex
# ============================================================================

# Plot 5: Both scores colored by sex
p5 <- ggplot(ifn_clean_sex, aes(x = IFN_Score_A_log2, y = IFN_Score_B_log2,
                                color = Sex, shape = Diagnosis_Diseaseatonset)) +
  geom_point(size = 3, alpha = 0.7) +
  theme_minimal(base_size = 12) +
  labs(title = "IFN-Score-A vs IFN-Score-B",
       subtitle = "Colored by sex, shaped by diagnosis",
       x = "IFN-Score-A (log2)",
       y = "IFN-Score-B (log2)",
       color = "Sex",
       shape = "Diagnosis") +
  scale_color_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A")) +
  theme(legend.position = "right")

ggsave("~/Interferon_Analysis/results/ifn_scores_scatter_by_sex_and_diagnosis.png", p5, width = 10, height = 7, dpi = 300)
cat("Saved: ifn_scores_scatter_by_sex_and_diagnosis.png\n")

# Plot 6: Separate scatter plots by sex
p6 <- ggplot(ifn_clean_sex, aes(x = IFN_Score_A_log2, y = IFN_Score_B_log2,
                                color = Diagnosis_Diseaseatonset)) +
  geom_point(size = 3, alpha = 0.7) +
  facet_wrap(~Sex) +
  theme_minimal(base_size = 12) +
  labs(title = "IFN-Score-A vs IFN-Score-B by Sex",
       x = "IFN-Score-A (log2)",
       y = "IFN-Score-B (log2)",
       color = "Diagnosis") +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position = "right",
        strip.text = element_text(face = "bold", size = 12))

ggsave("~/Interferon_Analysis/results/ifn_scores_scatter_by_sex_separate.png", p6, width = 12, height = 5, dpi = 300)
cat("Saved: ifn_scores_scatter_by_sex_separate.png\n")

# ============================================================================
# SECTION 7: VIOLIN PLOTS
# ============================================================================

# Plot 7: Violin plots for Score-A by sex
p7 <- ggplot(ifn_clean_sex, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_A_log2, 
                                fill = Sex)) +
  geom_violin(alpha = 0.6, position = position_dodge(0.9)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9), 
             alpha = 0.3, size = 1) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right",
        panel.grid.major.x = element_blank()) +
  labs(title = "Distribution of IFN-Score-A by Diagnosis and Sex",
       y = "IFN-Score-A (log2)",
       x = "Diagnosis",
       fill = "Sex") +
  scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A"))

ggsave("~/Interferon_Analysis/results/ifn_score_a_violin_by_sex.png", p7, width = 10, height = 6, dpi = 300)
cat("Saved: ifn_score_a_violin_by_sex.png\n")

# Plot 8: Violin plots for Score-B by sex
p8 <- ggplot(ifn_clean_sex, aes(x = Diagnosis_Diseaseatonset, y = IFN_Score_B_log2, 
                                fill = Sex)) +
  geom_violin(alpha = 0.6, position = position_dodge(0.9)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9), 
             alpha = 0.3, size = 1) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right",
        panel.grid.major.x = element_blank()) +
  labs(title = "Distribution of IFN-Score-B by Diagnosis and Sex",
       y = "IFN-Score-B (log2)",
       x = "Diagnosis",
       fill = "Sex") +
  scale_fill_manual(values = c("Male" = "#4A90E2", "Female" = "#E24A4A"))

ggsave("~/Interferon_Analysis/results/ifn_score_b_violin_by_sex.png", p8, width = 10, height = 6, dpi = 300)
cat("Saved: ifn_score_b_violin_by_sex.png\n")

# ============================================================================
# SECTION 8: COMBINE PLOTS INTO PUBLICATION-READY FIGURE
# ============================================================================

cat("\nCreating combined publication-ready figures...\n")

# Combined IFN-Score-A
p_combined_a <- ggarrange(
  p2 + rremove("x.text") + rremove("xlab"),
  p5 + rremove("legend"),
  ncol = 2,
  labels = c("A", "B"),
  widths = c(1, 1)
)

ggsave("~/Interferon_Analysis/results/ifn_score_a_combined_figure.png", p_combined_a, width = 14, height = 6, dpi = 300)
cat("Saved: ifn_score_a_combined_figure.png\n")

# Combined IFN-Score-B
p_combined_b <- ggarrange(
  p4 + rremove("x.text") + rremove("xlab"),
  p6 + rremove("legend"),
  ncol = 2,
  labels = c("A", "B"),
  widths = c(1, 1)
)

ggsave("~/Interferon_Analysis/results/ifn_score_b_combined_figure.png", p_combined_b, width = 14, height = 6, dpi = 300)
cat("Saved: ifn_score_b_combined_figure.png\n")

# ============================================================================
# SUMMARY
# ============================================================================

cat("\n============================================================\n")
cat("ANALYSIS COMPLETE!\n")
cat("============================================================\n\n")

cat("Generated files:\n\n")

cat("SUMMARY DATA:\n")
cat("- ifn_scores_by_diagnosis_and_sex_summary.csv\n\n")

cat("INDIVIDUAL PLOTS (IFN-Score-A):\n")
cat("- ifn_score_a_by_diagnosis_and_sex_faceted.png\n")
cat("- ifn_score_a_by_diagnosis_and_sex_grouped.png\n")
cat("- ifn_score_a_violin_by_sex.png\n\n")

cat("INDIVIDUAL PLOTS (IFN-Score-B):\n")
cat("- ifn_score_b_by_diagnosis_and_sex_faceted.png\n")
cat("- ifn_score_b_by_diagnosis_and_sex_grouped.png\n")
cat("- ifn_score_b_violin_by_sex.png\n\n")

cat("SCATTER PLOTS (Both Scores):\n")
cat("- ifn_scores_scatter_by_sex_and_diagnosis.png\n")
cat("- ifn_scores_scatter_by_sex_separate.png\n\n")

cat("PUBLICATION-READY FIGURES:\n")
cat("- ifn_score_a_combined_figure.png\n")
cat("- ifn_score_b_combined_figure.png\n\n")

cat("All files saved at 300 DPI for publication quality.\n")