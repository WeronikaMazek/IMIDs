# 01 — Pathway-Level Interferon Gene Expression

Visualises raw (variance-stabilised) expression of interferon-stimulated genes across
disease and sex groups, ahead of any score-based analysis. Corresponds to dissertation
§2.7 (introductory expression analysis) and the gene-level results in §3.6/§3.7.1.

## Scripts (run order)

- `08_interferon_analysis.R`, `08_B_interferon_analysis_31_genes.R` — expression of key
  interferon genes / the El-Sherbiny 31-gene panel across RA male-biased pathways.
- `09_interferon_analysis_all diseases_statistics.R` — comprehensive statistical summary
  across all disease groups.
- `50_genes_intereferon_analysis_heatmap.R` — custom 50-gene interferon panel heatmap.
- `New_Interferon_Heatmap.R` — control-referenced 31-gene El-Sherbiny heatmap with score
  category annotation (Figure 5A).
- `interferon_long_gene_prep_script.R` — extracts the male-biased RA gene list from the
  Enrichment output for use here.

## Results

- `results/custom_interferon_analysis/` — output of `50_genes_intereferon_analysis_heatmap.R`
  (per-gene boxplots for the custom panel, z-scored and control-referenced heatmaps,
  statistical summary). The script's original `.RData` cache was not copied in (too
  large for the repo, and regenerable from the script).
- `results/interferon_analysis_custom_genes/` — output of `08_B_interferon_analysis_31_genes.R`
  (31-gene control-referenced heatmap, Figure 5A).
- `results/unattributed_gene_level_outputs/` — individual gene boxplots, top-50/top-10
  interferon gene comparisons, sex-split heatmaps (males/females, control-referenced and
  z-scored), and variance-ranking tables found in `~/DESeq2/results/`. **No script
  producing these was found** in any connected folder — they were likely generated from
  ad hoc code (e.g. run directly in a chat session) that wasn't saved as a standalone
  `.R` file. Kept for completeness/provenance; treat with more caution than the
  script-backed results above if citing specific numbers from them.

