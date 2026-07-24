# 02 — Original El-Sherbiny IFN-Score-A/B

Adapts the two-score interferon system from El-Sherbiny et al. (2018, *Scientific Reports*)
to RNA-seq TPM data. Corresponds to dissertation §2.7.1-2.7.3 / §3.7.2-3.7.3 (Figure 5B-E,
Table 5).

## Scripts (run order)

1. `10_intereferon_scores.R` — calculates IFN-Score-A and IFN-Score-B (PPIA-normalised,
   log2-transformed TPM).
2. `11_ifn_scores_og_divided_by_sex.R` — stratifies both scores by biological sex within
   each diagnosis.
3. `12_ifn_scores_pairwise_statistics.R` — Wilcoxon rank-sum tests with Bonferroni
   correction, Cohen's d effect sizes (Table 5).
4. `13_ifn_final_plots.R` / `13b_ifn_final_plots_clean.R` — final publication plots
   (boxplots, violin plots, combined figures).

## Results

CSV score tables and PDF/PNG plots for IFN-Score-A and IFN-Score-B, by diagnosis and by
diagnosis x sex, plus the pairwise statistics table.
