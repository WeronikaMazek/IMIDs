# =============================================================================
# 13_ifn_final_plots.R
# IFN Score Visualisation — Score-A and Score-B by diagnosis and sex
# Requires: ifn_clean (from 10_intereferon_scores.R)
#           ifn_clean_sex (from 11_ifn_scores_og_divided_by_sex.R)
# Output:   ~/Interferon_Analysis/results/ifn_score_a_by_diagnosis.pdf
#           ~/Interferon_Analysis/results/ifn_score_b_by_diagnosis.pdf
#           ~/Interferon_Analysis/results/ifn_score_a_by_diagnosis_sex.pdf
#           ~/Interferon_Analysis/results/ifn_score_b_by_diagnosis_sex.pdf
# =============================================================================

library(ggplot2)
library(patchwork)
library(ggpubr)

# Score-A shades of red
colours_a <- c(
  "CTRL" = "#FDDBC7",
  "MCTD" = "#F4A582",
  "PAPs" = "#D6604D",
  "RA"   = "#B2182B",
  "SjS"  = "#E32F27",
  "SLE"  = "#D73027",
  "SSc"  = "#C2523C",
  "UCTD" = "#EF8A62"
)

# Score-B shades of blue
colours_b <- c(
  "CTRL" = "#D1E5F0",
  "MCTD" = "#92C5DE",
  "PAPs" = "#4393C3",
  "RA"   = "#2166AC",
  "SjS"  = "#4575B4",
  "SLE"  = "#053061",
  "SSc"  = "#6BAED6",
  "UCTD" = "#74ADD1"
)

# Sex-stratified colours
sex_colours <- c("Male" = "#1B7837", "Female" = "#762A83")

# Shared y limits
# Shared y limit for Score-A and Score-B diagnosis plots (directly comparable)
y_max <- max(c(ifn_clean$IFN_Score_A_log2,
               ifn_clean$IFN_Score_B_log2), na.rm = TRUE) * 2.2
y_max_a <- y_max
y_max_b <- y_max
y_min   <- 0

# Key comparisons
comparisons_a <- list(
  c("CTRL", "MCTD"), c("CTRL", "PAPs"), c("CTRL", "RA"),
  c("CTRL", "SjS"),  c("CTRL", "SLE"),  c("CTRL", "SSc"),
  c("CTRL", "UCTD"), c("RA", "SLE")
)
comparisons_b <- list(
  c("CTRL", "MCTD"), c("CTRL", "PAPs"), c("CTRL", "RA"),
  c("CTRL", "SjS"),  c("CTRL", "SLE"),  c("CTRL", "SSc"),
  c("CTRL", "UCTD"), c("RA", "SLE")
)

# ==============================================================================
# PLOT 1: Score-A by diagnosis (red shades)
# ==============================================================================
p_a <- ggplot(ifn_clean,
              aes(x    = Diagnosis_Diseaseatonset,
                  y    = IFN_Score_A_log2,
                  fill = Diagnosis_Diseaseatonset)) +
  geom_boxplot(outlier.shape = 21,
               outlier.fill  = "grey60",
               outlier.color = "grey40",
               outlier.size  = 2,
               alpha         = 0.85) +
  geom_jitter(width  = 0.2, alpha = 0.25,
              size   = 1,   colour = "grey30") +
  stat_compare_means(comparisons = comparisons_a,
                     method      = "wilcox.test",
                     label       = "p.signif",
                     size        = 5) +
  scale_fill_manual(values = colours_a) +
  scale_y_continuous(limits = c(y_min, y_max_a)) +
  labs(title = "IFN-Score-A by Diagnosis",
       x     = "Diagnosis",
       y     = "IFN-Score-A log2(TPM/PPIA + 1)") +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y        = element_text(size = 14),
    axis.title         = element_text(size = 16, face = "bold"),
    plot.title         = element_text(size = 18, face = "bold"),
    legend.position    = "none",
    panel.grid.major.x = element_blank()
  )

# ==============================================================================
# PLOT 2: Score-B by diagnosis (blue shades)
# ==============================================================================
p_b <- ggplot(ifn_clean,
              aes(x    = Diagnosis_Diseaseatonset,
                  y    = IFN_Score_B_log2,
                  fill = Diagnosis_Diseaseatonset)) +
  geom_boxplot(outlier.shape = 21,
               outlier.fill  = "grey60",
               outlier.color = "grey40",
               outlier.size  = 2,
               alpha         = 0.85) +
  geom_jitter(width  = 0.2, alpha = 0.25,
              size   = 1,   colour = "grey30") +
  stat_compare_means(comparisons = comparisons_b,
                     method      = "wilcox.test",
                     label       = "p.signif",
                     size        = 5) +
  scale_fill_manual(values = colours_b) +
  scale_y_continuous(limits = c(y_min, y_max_b)) +
  labs(title = "IFN-Score-B by Diagnosis",
       x     = "Diagnosis",
       y     = "IFN-Score-B log2(TPM/PPIA + 1)") +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y        = element_text(size = 14),
    axis.title         = element_text(size = 16, face = "bold"),
    plot.title         = element_text(size = 18, face = "bold"),
    legend.position    = "none",
    panel.grid.major.x = element_blank()
  )

# ==============================================================================
# PLOT 3: Score-A by diagnosis and sex (green/purple)
# ==============================================================================
p_a_sex <- ggplot(ifn_clean_sex,
                  aes(x    = Diagnosis_Diseaseatonset,
                      y    = IFN_Score_A_log2,
                      fill = Sex)) +
  geom_boxplot(outlier.shape = 21,
               outlier.fill  = "grey60",
               outlier.color = "grey40",
               outlier.size  = 1.5,
               alpha         = 0.85,
               position      = position_dodge(0.8)) +
  geom_jitter(aes(group = Sex),
              position = position_jitterdodge(jitter.width = 0.15,
                                              dodge.width  = 0.8),
              alpha    = 0.2, size = 0.8, colour = "grey30") +
  stat_compare_means(aes(group = Sex),
                     method   = "wilcox.test",
                     label    = "p.signif",
                     size     = 5,
                     hide.ns  = TRUE) +
  scale_fill_manual(values = sex_colours) +
  scale_y_continuous(limits = c(y_min, y_max_a)) +
  labs(title = "IFN-Score-A by Diagnosis and Sex",
       x     = "Diagnosis",
       y     = "IFN-Score-A log2(TPM/PPIA + 1)",
       fill  = "Sex") +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y        = element_text(size = 14),
    axis.title         = element_text(size = 16, face = "bold"),
    plot.title         = element_text(size = 18, face = "bold"),
    legend.position    = "right",
    legend.title       = element_text(size = 14, face = "bold"),
    legend.text        = element_text(size = 13),
    panel.grid.major.x = element_blank()
  )

# ==============================================================================
# PLOT 4: Score-B by diagnosis and sex (green/purple)
# ==============================================================================
p_b_sex <- ggplot(ifn_clean_sex,
                  aes(x    = Diagnosis_Diseaseatonset,
                      y    = IFN_Score_B_log2,
                      fill = Sex)) +
  geom_boxplot(outlier.shape = 21,
               outlier.fill  = "grey60",
               outlier.color = "grey40",
               outlier.size  = 1.5,
               alpha         = 0.85,
               position      = position_dodge(0.8)) +
  geom_jitter(aes(group = Sex),
              position = position_jitterdodge(jitter.width = 0.15,
                                              dodge.width  = 0.8),
              alpha    = 0.2, size = 0.8, colour = "grey30") +
  stat_compare_means(aes(group = Sex),
                     method   = "wilcox.test",
                     label    = "p.signif",
                     size     = 5,
                     hide.ns  = TRUE) +
  scale_fill_manual(values = sex_colours) +
  scale_y_continuous(limits = c(y_min, y_max_b)) +
  labs(title = "IFN-Score-B by Diagnosis and Sex",
       x     = "Diagnosis",
       y     = "IFN-Score-B log2(TPM/PPIA + 1)",
       fill  = "Sex") +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y        = element_text(size = 14),
    axis.title         = element_text(size = 16, face = "bold"),
    plot.title         = element_text(size = 18, face = "bold"),
    legend.position    = "right",
    legend.title       = element_text(size = 14, face = "bold"),
    legend.text        = element_text(size = 13),
    panel.grid.major.x = element_blank()
  )

# ==============================================================================
# SAVE
# ==============================================================================
ggsave("~/Interferon_Analysis/results/ifn_score_a_by_diagnosis.pdf",     p_a,     width = 10, height = 8)
ggsave("~/Interferon_Analysis/results/ifn_score_b_by_diagnosis.pdf",     p_b,     width = 10, height = 8)
ggsave("~/Interferon_Analysis/results/ifn_score_a_by_diagnosis_sex.pdf", p_a_sex, width = 12, height = 8)
ggsave("~/Interferon_Analysis/results/ifn_score_b_by_diagnosis_sex.pdf", p_b_sex, width = 12, height = 8)

cat("✓ Saved: ~/Interferon_Analysis/results/ifn_score_a_by_diagnosis.pdf\n")
cat("✓ Saved: ~/Interferon_Analysis/results/ifn_score_b_by_diagnosis.pdf\n")
cat("✓ Saved: ~/Interferon_Analysis/results/ifn_score_a_by_diagnosis_sex.pdf\n")
cat("✓ Saved: ~/Interferon_Analysis/results/ifn_score_b_by_diagnosis_sex.pdf\n")
