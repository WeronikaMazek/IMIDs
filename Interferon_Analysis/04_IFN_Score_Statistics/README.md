# 04 — IFN Score Statistics (Tables 5 & 6)

`ifn_stats.R` is the consolidated significance/effect-size script for **all** IFN scores
(original El-Sherbiny Score-A/B *and* the extended FA Score-1/2 and RA deviation score).
It supersedes the disease-pairwise portion of `02_Original_IFN_Scores/scripts/12_ifn_scores_pairwise_statistics.R`
so that both original and extended scores use identical Bonferroni-corrected Wilcoxon
tests and Cohen's d (small <0.5, medium 0.5-0.8, large >0.8), matching Table 5's caption.

Computes, per score:
1. Median [IQR] by diagnosis, and by diagnosis x sex.
2. Kruskal-Wallis across diagnoses.
3. Pairwise Wilcoxon between diagnoses (Bonferroni) + Cohen's d -> **Table 5** (Score-A/B)
   and **Table 6** (FA Score-1/2), both pulled from `pairwise_between_diagnoses.csv`.
4. Sex (M vs F) within each diagnosis: Wilcoxon (Bonferroni) + Cohen's d.
5. RA vs other-autoimmune within sex, for the deviation score (§3.7.6 prose).

## Results

- `pairwise_between_diagnoses.csv` — source for Table 5 and Table 6.
- `kruskal_across_diagnoses.csv`, `sex_within_diagnosis.csv`, `RA_vs_otherAuto_by_sex.csv`.

Input: `IFN_outputs_20260626_211839/ifn_final_scores_with_metadata.csv` (see
`03_Extended_IFN_Scores/results/ifn_final_scores_with_metadata.csv`); reusable for the
original scores by pointing `scores_path` at their score CSV instead.
