# 03 — Extended IFN Score Pipeline

Extends the El-Sherbiny panel to a broader, data-driven interferon gene set and derives
new scores via factor analysis, plus an RA-specific deviation score. Corresponds to
dissertation §2.7.4-2.7.7 / §3.7.4-3.7.6 (Figures 6-9, Table 6).

## Scripts

1. **`Extended_IFN_Score_Pipeline.R`** — main pipeline: loads TPM + metadata, imputes/
   normalises to PPIA/log2, builds the extended gene panel, runs parallel analysis
   (Figure 6) and 2-factor exploratory factor analysis to derive **FA Score-1** and
   **FA Score-2** (§3.7.4-3.7.5), and builds the sex-matched **RA-vs-autoimmune
   deviation score** (§3.7.6, Table 6/Figure 9). Also computes two hand-curated
   candidate scores (`IFN_Global`, `IFN_Sex`) — supplementary/exploratory, not the
   headline FA/RA scores reported in the Results (per your own notes, superseded by
   FA Score-1 and original Score-A; see `IFN_gene_set_comparison.md`).
   Replaces an earlier, more verbose draft (`Extended_IFN_Score_System_Development.R`)
   that lacked the RA deviation score step.
2. **`extended_ifn_plots_ogstyle.R`** — restyles FA Score-1/2 and RA-deviation plots to
   match the original El-Sherbiny figure style (theme_bw, shared axes, CTRL labelling).
   This is what actually produces the dissertation-ready **Figure 8 (A-D)** and
   **Figure 9 (A-B)** panels — diagnosis-only and sex-stratified versions of each score,
   sharing y-axes the same way the original Score-A/B figures do.
3. **`ifn_gene_correlation_heatmap_recolor.R`** / **`ext_ifn_heatmap_corr_viridis.R`** —
   re-colour the Figure 7 correlation heatmap (blue-white-red to match the OG style, and
   a colourblind-safe viridis version respectively). Same underlying data, palette only.

Statistical testing for Table 6 and the RA deviation score lives in the sibling folder
`../04_IFN_Score_Statistics` (shared with the original scores' Table 5).

## Results

Gene lists, aligned metadata, final scores table, factor loadings, and all figures
(correlation heatmaps in 3 palettes, parallel analysis, per-score boxplots).

`results/dissertation_final_figures/` — the actual Figure 8 and Figure 9 images as they
appear in the submitted dissertation, recovered by extracting the embedded media from
`Dissertation_Cleaned_v4.docx`. These are composites of the individual `Figure8*_ogstyle.pdf`
/ `Figure9*_ogstyle.pdf` panels from script #2 above (4 panels merged into Figure 8, 2
into Figure 9) - the merge itself was done outside any script (Word/Canva), so the
individual PDF panels remain the closest thing to "source" files for these images.

## Supporting documentation

`IFN_gene_set_comparison.md` — gene-by-gene comparison of which El-Sherbiny Score-A/B
genes map onto FA Score-1/2, supporting the Discussion's interpretation of the two
score systems.
