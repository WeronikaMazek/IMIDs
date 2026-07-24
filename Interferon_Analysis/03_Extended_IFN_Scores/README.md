# 03 — Extended IFN Score Pipeline

Extends the El-Sherbiny panel to a broader, data-driven interferon gene set and derives
new scores via factor analysis, plus an RA-specific deviation score. Corresponds to
dissertation §2.7.4-2.7.7 / §3.7.4-3.7.6 (Figures 6-9, Table 6).

## Script

`Extended_IFN_Score_Pipeline.R` — single, reproducible script that:

1. Loads TPM + clinical metadata, maps Ensembl IDs to gene symbols.
2. Imputes zeros, normalises to PPIA, log2-transforms.
3. Builds the extended interferon gene panel and plots its correlation heatmap
   (Figure 7) — `ext_ifn_heatmap_corr_viridis.R` produces a colourblind-safe
   recolour of the same heatmap.
4. Runs parallel analysis (Figure 6) and a 2-factor exploratory factor analysis to
   derive **FA Score-1** and **FA Score-2** (§3.7.4-3.7.5).
5. Builds the sex-matched **RA-vs-autoimmune deviation score**, centred to
   non-RA autoimmune disease within each sex (§3.7.6, Figure 9, Table 6).
6. Also computes two hand-curated candidate scores (`IFN_Global`, `IFN_Sex`) as
   supplementary/exploratory measures alongside the factor-derived scores — check
   the dissertation text before citing these, as they are not the headline FA/RA
   scores reported in §3.7.5-3.7.6.

This replaces an earlier, more verbose exploratory draft of the same pipeline
(`Extended_IFN_Score_System_Development.R`) that lacked the RA deviation score step.

## Results

Gene lists (`FA_Score_1/2_genes.txt`, `IFN_RA_vsAuto_genes.txt`, etc.), the aligned
metadata and final scores table (`ifn_final_scores_with_metadata.csv`), factor loadings,
and all figures (correlation heatmap, parallel analysis, per-score boxplots by diagnosis
and sex).
