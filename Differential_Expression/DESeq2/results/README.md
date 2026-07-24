# DESeq2 Results

Outputs of `03_DESeq2_Disease_Sex_Age_group_Model.R` / `04_Table_Construction.R` /
`05_combine_results_across_diseases_and_annotation.R`.

- `combined_results_with_annotation.csv`, `results_<DISEASE>_interaction_table.csv` —
  per-disease disease x sex interaction results.
- **Table 2 source** — the dissertation's Table 2 ("Summary of disease-sex interaction
  effects... under nominal (p<0.05) and FDR<0.05 thresholds... relative to the male
  reference level") is most closely matched by
  `DESeq2_interaction_only_summary_direction_male.csv` and
  `Interaction_direction_counts_raw_and_FDR.csv` — both contain identical underlying
  counts (raw/FDR significant interaction genes, Female/Male-higher direction), with the
  former adding an explicit `DirectionBy=male` column matching the caption's callout.
  `Interaction_direction_counts_padj_0.05.csv` (FDR-only subset) and
  `DESeq2_DEG_counts_summary_by_disease.csv` (broader male/female up/down granularity)
  are earlier/intermediate versions of the same summary — kept for provenance, not
  necessarily the exact table that was pasted into the dissertation.
