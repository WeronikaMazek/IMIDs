# =============================================================================
# extended_ifn_plots_ogstyle.R
# FA Score-1/2 and RA-deviation plots, restyled to match the OG El-Sherbiny
# figures (13b_ifn_final_plots_clean.R): theme_bw, bold titles, green/purple
# sex palette, CTRL label, no vertical gridlines. FA Score-1/2 share one
# y-axis (like OG's shared y_max across Score-A/B); RA deviation diagnosis-only
# and sex-split share their own common y-axis too.
#
# Reads:  IFN_outputs_20260626_211839/ifn_final_scores_with_metadata.csv
# Output: Figure8a1_FA_Score_1_by_diagnosis_ogstyle.pdf       (diagnosis only)
#         Figure8a2_FA_Score_1_by_diagnosis_sex_ogstyle.pdf   (+ sex)
#         Figure8b1_FA_Score_2_by_diagnosis_ogstyle.pdf       (diagnosis only)
#         Figure8b2_FA_Score_2_by_diagnosis_sex_ogstyle.pdf   (+ sex)
#         Figure9a_RA_deviation_by_diagnosis_ogstyle.pdf
#         Figure9b_RA_deviation_by_diagnosis_sex_ogstyle.pdf
# =============================================================================

library(ggplot2)
library(dplyr)

scores <- read.csv("IFN_outputs_20260626_211839/ifn_final_scores_with_metadata.csv")

# Match OG labelling: HC -> CTRL
scores$Diagnosis[scores$Diagnosis == "HC"] <- "CTRL"

dx_order <- c("CTRL", "MCTD", "PAPs", "RA", "SjS", "SLE", "SSc", "UCTD")
scores$Diagnosis <- factor(scores$Diagnosis, levels = dx_order)

# Explicitly relevel Sex so the legend shows Male before Female, matching
# the OG script's convention (sex_colours below). Without this, ggplot
# defaults to alphabetical legend order (Female, Male) regardless of how
# sex_colours is written, since scale_fill_manual's colour order alone
# does not control legend order.
scores$Sex <- factor(scores$Sex, levels = c("Male", "Female"))

sex_colours <- c("Male" = "#1B7837", "Female" = "#762A83")

# Diagnosis palettes, reused directly from 13b_ifn_final_plots_clean.R —
# FA Score-1 (type-I core) mirrors Score-A's red/orange scale, FA Score-2
# (IFN-gamma/antigen) mirrors Score-B's blue scale.
colours_a <- c("CTRL" = "#FDDBC7", "MCTD" = "#F4A582", "PAPs" = "#D6604D",
               "RA"   = "#B2182B", "SjS"  = "#E32F27", "SLE"  = "#D73027",
               "SSc"  = "#C2523C", "UCTD" = "#EF8A62")
colours_b <- c("CTRL" = "#D1E5F0", "MCTD" = "#92C5DE", "PAPs" = "#4393C3",
               "RA"   = "#2166AC", "SjS"  = "#4575B4", "SLE"  = "#053061",
               "SSc"  = "#6BAED6", "UCTD" = "#74ADD1")

# Shared axis limits (matches OG's shared y_max between Score-A and Score-B)
fa_y_max <- max(c(scores$FA_Score_1_log2, scores$FA_Score_2_log2), na.rm = TRUE) * 1.1
fa_y_min <- 0
ra_y_min <- min(scores$IFN_RA_vsAuto_z, na.rm = TRUE) * 1.1
ra_y_max <- max(scores$IFN_RA_vsAuto_z, na.rm = TRUE) * 1.1

ogtheme <- theme_bw(base_size = 16) +
  theme(axis.text.x        = element_text(angle = 45, hjust = 1, size = 14),
        axis.text.y        = element_text(size = 14),
        axis.title         = element_text(size = 16, face = "bold"),
        plot.title         = element_text(size = 18, face = "bold"),
        legend.title       = element_text(size = 14, face = "bold"),
        legend.text        = element_text(size = 13),
        panel.grid.major.x = element_blank())

sex_box_plot <- function(data, ycol, ylab, title, ylim) {
  ggplot(data, aes(x = Diagnosis, y = .data[[ycol]], fill = Sex)) +
    geom_boxplot(outlier.shape = 21, outlier.fill = "grey60",
                 outlier.color = "grey40", outlier.size = 1.5, alpha = 0.85,
                 position = position_dodge(0.8)) +
    geom_jitter(aes(group = Sex),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
                alpha = 0.2, size = 0.8, colour = "grey30") +
    scale_fill_manual(values = sex_colours) +
    scale_y_continuous(limits = ylim) +
    labs(title = title, x = "Diagnosis", y = ylab, fill = "Sex") +
    ogtheme +
    theme(legend.position = "right")
}

# diag_box_plot: colour = a named diagnosis palette (e.g. colours_a/colours_b) for
# score-specific diagnosis colouring, or a single hex string for a flat fill
# (used for the RA deviation score, which has no OG diagnosis palette).
diag_box_plot <- function(data, ycol, ylab, title, ylim, fill_spec) {
  p <- ggplot(data, aes(x = Diagnosis, y = .data[[ycol]]))
  if (length(fill_spec) > 1) {
    p <- p + geom_boxplot(aes(fill = Diagnosis), outlier.shape = 21, outlier.fill = "grey60",
                          outlier.color = "grey40", outlier.size = 1.5, alpha = 0.85) +
      scale_fill_manual(values = fill_spec)
  } else {
    p <- p + geom_boxplot(fill = fill_spec, outlier.shape = 21, outlier.fill = "grey60",
                          outlier.color = "grey40", outlier.size = 1.5, alpha = 0.85)
  }
  p + geom_jitter(width = 0.2, alpha = 0.2, size = 0.8, colour = "grey30") +
    scale_y_continuous(limits = ylim) +
    labs(title = title, x = "Diagnosis", y = ylab) +
    ogtheme +
    theme(legend.position = "none")
}

# FA Score-1/2: diagnosis-only + sex-split, all four share one y-axis (fa_y_min/fa_y_max)
# Diagnosis-only versions reuse the OG Score-A/B diagnosis palettes.
p_fa1_diag <- diag_box_plot(scores, "FA_Score_1_log2", "FA Score-1 log2(TPM/PPIA + 1)",
                             "FA Score-1 by Diagnosis", c(fa_y_min, fa_y_max), colours_a)
p_fa2_diag <- diag_box_plot(scores, "FA_Score_2_log2", "FA Score-2 log2(TPM/PPIA + 1)",
                             "FA Score-2 by Diagnosis", c(fa_y_min, fa_y_max), colours_b)
p_fa1_sex <- sex_box_plot(scores, "FA_Score_1_log2", "FA Score-1 log2(TPM/PPIA + 1)",
                           "FA Score-1 by Diagnosis and Sex", c(fa_y_min, fa_y_max))
p_fa2_sex <- sex_box_plot(scores, "FA_Score_2_log2", "FA Score-2 log2(TPM/PPIA + 1)",
                           "FA Score-2 by Diagnosis and Sex", c(fa_y_min, fa_y_max))

# RA deviation: diagnosis-only + sex-split share their own y-axis (ra_y_min/ra_y_max)
p_ra_diag <- diag_box_plot(scores, "IFN_RA_vsAuto_z", "IFN RA-vs-Autoimmune deviation (z)",
                            "RA vs Other Autoimmune IFN Deviation Score", c(ra_y_min, ra_y_max), "grey80")
p_ra_sex  <- sex_box_plot(scores, "IFN_RA_vsAuto_z", "IFN RA-vs-Autoimmune deviation (z)",
                           "RA vs Other Autoimmune IFN Deviation Score by Sex", c(ra_y_min, ra_y_max))

ggsave("Figure8a1_FA_Score_1_by_diagnosis_ogstyle.pdf",       p_fa1_diag, width = 9,  height = 7)
ggsave("Figure8a2_FA_Score_1_by_diagnosis_sex_ogstyle.pdf",   p_fa1_sex,  width = 10, height = 7)
ggsave("Figure8b1_FA_Score_2_by_diagnosis_ogstyle.pdf",       p_fa2_diag, width = 9,  height = 7)
ggsave("Figure8b2_FA_Score_2_by_diagnosis_sex_ogstyle.pdf",   p_fa2_sex,  width = 10, height = 7)
ggsave("Figure9a_RA_deviation_by_diagnosis_ogstyle.pdf",      p_ra_diag,  width = 9,  height = 7)
ggsave("Figure9b_RA_deviation_by_diagnosis_sex_ogstyle.pdf",  p_ra_sex,   width = 10, height = 7)

cat("Saved 6 restyled figures.\n")
