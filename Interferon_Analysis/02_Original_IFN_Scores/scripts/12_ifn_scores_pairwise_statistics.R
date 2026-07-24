# =============================================================================
# 12_ifn_scores_pairwise_statistics.R
# IFN Score Pairwise Statistics — Table X
# Wilcoxon rank-sum tests with Bonferroni adjustment + Cohen's d
# Comparisons: all disease groups vs CTRL, plus RA vs SLE
# Requires: ifn_scores_with_diagnosis.csv (output of 10_intereferon_scores.R)
# Output:   results/ifn/ifn_scores_pairwise_statistics.csv
# =============================================================================

library(dplyr)
library(rstatix)
library(readr)

# -----------------------------------------------------------------------------
# LOAD DATA
# -----------------------------------------------------------------------------
# Requires ifn_scores_with_diagnosis.csv produced by 10_intereferon_scores.R
ifn <- read_csv("~/Interferon_Analysis/results/ifn_scores_with_diagnosis.csv")

# Keep only the columns we need and drop NAs
ifn_clean <- ifn %>%
  select(Sample, Diagnosis_Diseaseatonset, IFN_Score_A_log2, IFN_Score_B_log2) %>%
  filter(!is.na(Diagnosis_Diseaseatonset),
         !is.na(IFN_Score_A_log2),
         !is.na(IFN_Score_B_log2))

cat("Samples per diagnosis group:\n")
print(table(ifn_clean$Diagnosis_Diseaseatonset))

# -----------------------------------------------------------------------------
# DEFINE SPECIFIC COMPARISONS
# (all disease groups vs HC, plus RA vs SLE)
# -----------------------------------------------------------------------------
our_comparisons <- data.frame(
  group1 = c("CTRL","CTRL","CTRL","CTRL","CTRL","CTRL","CTRL","RA"),
  group2 = c("MCTD","PAPs","RA",  "SjS", "SLE", "SSc", "UCTD","SLE"),
  stringsAsFactors = FALSE
)

# -----------------------------------------------------------------------------
# COHEN'S D FUNCTION (pooled SD, unsigned)
# -----------------------------------------------------------------------------
cohens_d <- function(data, score_col, g1, g2) {
  x <- data[[score_col]][data$Diagnosis_Diseaseatonset == g1]
  y <- data[[score_col]][data$Diagnosis_Diseaseatonset == g2]
  abs((mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE)) /
        sqrt((sd(x, na.rm = TRUE)^2 + sd(y, na.rm = TRUE)^2) / 2))
}

# -----------------------------------------------------------------------------
# PAIRWISE WILCOXON WITH BONFERRONI ADJUSTMENT (all pairs, then filter)
# -----------------------------------------------------------------------------
run_comparisons <- function(data, score_col, score_label) {

  # Full pairwise test across all groups with Bonferroni adjustment
  pw <- data %>%
    rstatix::pairwise_wilcox_test(
      formula        = as.formula(paste(score_col, "~ Diagnosis_Diseaseatonset")),
      p.adjust.method = "bonferroni",
      detailed        = FALSE
    )

  # Filter to only our pre-specified comparisons
  pw_filtered <- pw %>%
    inner_join(our_comparisons, by = c("group1", "group2")) %>%
    mutate(
      Score    = score_label,
      Cohens_d = mapply(
        cohens_d,
        MoreArgs = list(data = data, score_col = score_col),
        g1 = group1,
        g2 = group2
      ),
      Cohens_d = round(Cohens_d, 3),
      Effect   = case_when(
        Cohens_d >= 0.8 ~ "Large",
        Cohens_d >= 0.5 ~ "Medium",
        TRUE            ~ "Small"
      ),
      p.signif = case_when(
        p.adj < 0.0001 ~ "****",
        p.adj < 0.001  ~ "***",
        p.adj < 0.01   ~ "**",
        p.adj < 0.05   ~ "*",
        TRUE           ~ "ns"
      )
    ) %>%
    select(Score, group1, group2, p, p.adj, p.signif, Cohens_d, Effect)

  pw_filtered
}

# -----------------------------------------------------------------------------
# RUN FOR BOTH SCORES
# -----------------------------------------------------------------------------
results_a <- run_comparisons(ifn_clean, "IFN_Score_A_log2", "IFN-Score-A")
results_b <- run_comparisons(ifn_clean, "IFN_Score_B_log2", "IFN-Score-B")

all_results <- bind_rows(results_a, results_b)

# -----------------------------------------------------------------------------
# PRINT
# -----------------------------------------------------------------------------
cat("\n=== TABLE X: IFN Score Pairwise Comparisons ===\n")
cat("Wilcoxon rank-sum test, Bonferroni adjusted\n")
cat("Effect size: Small d<0.5, Medium d=0.5-0.8, Large d>0.8\n\n")
print(all_results, n = 20)

# -----------------------------------------------------------------------------
# SAVE
# -----------------------------------------------------------------------------
write_csv(all_results, "~/Interferon_Analysis/results/ifn_scores_pairwise_statistics.csv")
cat("\n✓ Saved: ~/Interferon_Analysis/results/ifn_scores_pairwise_statistics.csv\n")
