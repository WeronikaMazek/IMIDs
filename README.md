# IMIDs — Sex-Specific Transcriptomic Analysis

Analysis code and results for a QMUL Bioinformatics MSc dissertation investigating
sex-dependent gene expression signatures in immune-mediated inflammatory diseases (IMIDs),
using whole-blood RNA-seq data from the PRECISEADS cohort. Scripts are numbered in the
order they were run; each folder pairs `scripts/` with the `results/` it produced.

## Structure (mapped to dissertation Methods §2)

| Folder | Dissertation section | Contents |
|---|---|---|
| `Differential_Expression/DESeq2` | §2.5.2 Model Design, §3.4 | Preprocessing, DESeq2 disease x sex x age model, results tables, disease-sex interaction summary (Table 2) |
| `Differential_Expression/Methods_Comparison` | §2.5.1 Method Comparison | DESeq2 vs edgeR vs limma concordance (Venn/UpSet) |
| `Enrichment` | §2.6 Functional Enrichment | GO/KEGG enrichment on sex-biased gene sets per disease |
| `Interferon_Analysis/01_Pathway_Expression` | §2.7 (intro), §3.6 | Raw expression heatmaps for El-Sherbiny (31-gene) and custom (50-gene) IFN panels |
| `Interferon_Analysis/02_Original_IFN_Scores` | §2.7.1-2.7.3 | El-Sherbiny IFN-Score-A/B adaptation, sex-stratification, pairwise stats (Figure 5, Table 5) |
| `Interferon_Analysis/03_Extended_IFN_Scores` | §2.7.4-2.7.7 | Extended gene panel, factor analysis (FA Score-1/2), RA-vs-autoimmune deviation score (Figures 6-9, Table 6) |
| `Interferon_Analysis/04_IFN_Score_Statistics` | §2.7.2, §2.7.7 | Consolidated significance testing (Kruskal-Wallis, pairwise Wilcoxon+Bonferroni, Cohen's d) for Tables 5 and 6, and RA deviation sex stats |

## Notes

- Raw sequencing/TPM data are not included; scripts expect `CS_Transcriptome_TPMs.csv` and
  `CS_ClinicalMetadata.csv` (paths are set near the top of the relevant scripts).
- `02_Original_IFN_Scores` and `03_Extended_IFN_Scores` are two distinct analyses described
  in the dissertation (the basic two-score adaptation vs. the extended, factor-analysis-derived
  scores) - not two versions of the same thing.
