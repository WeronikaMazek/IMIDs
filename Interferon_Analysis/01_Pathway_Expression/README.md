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

Outputs from this stage are not checked in separately; see `results/interferon_analysis_custom_genes/`
in `02_Original_IFN_Scores` for the control-referenced heatmap PDF.
