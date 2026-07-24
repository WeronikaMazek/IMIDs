# IFN Gene-Set Comparison — extended scores vs the original El-Sherbiny system

*Supports the Discussion. All memberships are exact: extended panels/factor assignments from `ifn.R` + `IFN_outputs_20260626_211839/`; original Score-A/B from your `10_intereferon_scores.R`.*

## Original El-Sherbiny gene sets (your script 10, from El-Sherbiny et al. 2018 Table 1)

- **Score-A (14):** ISG15, IFI44, IFI27, CXCL10, RSAD2, IFIT1, IFI44L, CCL8, XAF1, GBP1, IRF7, CEACAM1, LAMP3, IFIH1
- **Score-B (12):** TAP1, STAT1, UNC93B1, UBE2L6, TRIM38, SOCS1, NT5C3B, SP100, BST2, IFI16, SERPING1, PHF11
- **Excluded (5):** IFI6, HERC5, EIF2AK2, MX1, CASP1

14 + 12 + 5 = **31** — this is the reconciliation for the "26 vs 31" wording: 31 ISGs were measured (your heatmap panel), 26 entered the two scores, 5 were excluded for cross-loading/multicollinearity. *Add one clarifying sentence to Section 2.7.1.*

## Full membership matrix

"El-Sherbiny" = original assignment (A / B / excl / new). Glob/Sex/Ext = extended input panel; FA1/FA2 = factor it loaded onto; RAdev = used in the RA deviation score.

| Gene | El-Sherbiny | Glob | Sex | Ext | FA1 | FA2 | RAdev |
|---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| BST2 | B | ✓ |  |  | ✓ |  | ✓ |
| DHX58 | **new** |  |  | ✓ | ✓ |  | ✓ |
| EIF2AK2 | excl |  | ✓ |  | ✓ |  | ✓ |
| HERC5 | excl | ✓ |  |  | ✓ |  | ✓ |
| IFI27 | A | ✓ |  |  | ✓ |  | ✓ |
| IFI44 | A | ✓ |  |  | ✓ |  | ✓ |
| IFI44L | A | ✓ |  |  | ✓ |  | ✓ |
| IFIH1 | A | ✓ |  |  | ✓ |  | ✓ |
| IFIT1 | A | ✓ |  |  | ✓ |  | ✓ |
| IRF7 | A | ✓ |  |  | ✓ |  |  |
| ISG15 | A | ✓ |  |  | ✓ |  | ✓ |
| LAMP3 | A | ✓ |  |  | ✓ |  | ✓ |
| MX1 | excl | ✓ |  |  | ✓ |  | ✓ |
| PHF11 | B |  |  | ✓ | ✓ |  | ✓ |
| RSAD2 | A | ✓ |  |  | ✓ |  | ✓ |
| SIGLEC1 | **new** |  |  | ✓ | ✓ |  | ✓ |
| USP18 | **new** |  | ✓ |  | ✓ |  | ✓ |
| XAF1 | A | ✓ |  |  | ✓ |  | ✓ |
| ZBP1 | **new** |  |  | ✓ | ✓ |  | ✓ |
| CEACAM1 | A | ✓ | ✓ |  |  | ✓ |  |
| GBP1 | A | ✓ |  |  |  | ✓ |  |
| GBP5 | **new** |  |  | ✓ |  | ✓ |  |
| IDO1 | **new** |  |  | ✓ |  | ✓ |  |
| STAT1 | B |  | ✓ |  |  | ✓ |  |
| TAP1 | B |  | ✓ |  |  | ✓ |  |
| UBE2L6 | B |  |  | ✓ |  | ✓ |  |
| UNC93B1 | B |  |  | ✓ |  | ✓ |  |
| CXCL10 | A | ✓ |  |  |  |  | ✓ |
| DDX60L | **new** |  |  | ✓ |  |  |  |
| HLA-DQB1 | **new** |  | ✓ |  |  |  |  |
| HLA-DRB5 | **new** |  | ✓ |  |  |  |  |
| SERPING1 | B | ✓ |  |  |  |  | ✓ |
| SP100 | B |  | ✓ |  |  |  |  |

## What the comparison shows

**FA Score-1 is a refined, broadened Score-A.** It keeps 10 of the 14 Score-A genes (ISG15, IFI44, IFI27, RSAD2, IFIT1, IFI44L, XAF1, IRF7, LAMP3, IFIH1), **rescues three canonical type-I ISGs that El-Sherbiny had excluded** for multicollinearity (MX1, HERC5, EIF2AK2 — your larger cohort tolerates them), and adds new type-I markers (SIGLEC1, USP18, DHX58, ZBP1). It also pulls in BST2 and PHF11, which El-Sherbiny had placed in Score-B but which are biologically type-I ISGs.

**FA Score-2 partially reconstructs Score-B as a cleaner IFN-γ module.** It retains 4 Score-B genes (TAP1, STAT1, UNC93B1, UBE2L6) and — tellingly — **reassigns GBP1 and CEACAM1 out of Score-A into this module**, which is biologically sensible because GBPs and CEACAM1 are IFN-γ-responsive. Be honest in the text, though: Score-B is only loosely recovered — four of its genes (TRIM38, SOCS1, NT5C3B, IFI16) were not in your extended panel at all, and SP100/SERPING1 didn't load.

**The reshuffling is biologically coherent, not random.** Genes that moved between factors moved along the type-I (IFN-α) vs type-II (IFN-γ) axis: type-I effectors (BST2, PHF11) consolidated into FA1; IFN-γ-responsive genes (GBP1, CEACAM1) consolidated into FA2. Your data-driven extension therefore **refined El-Sherbiny's assignments along cleaner biological lines**, on a 33-gene panel and 1,222 patients versus their 31 genes and 328.

**IFN_Global is essentially a curated El-Sherbiny type-I panel** (13 of its 17 genes are Score-A), which is why it behaves like a canonical type-I readout.

**The RA male signature is a Score-A / type-I phenomenon.** The 20 RA-deviation genes are dominated by Score-A genes (10) plus rescued canonical ISGs (MX1, HERC5, EIF2AK2); it shares **zero** genes with the IFN-γ module. This is the crucial link to the original study: El-Sherbiny reported Score-A as **flat in RA** (no difference from HC) — but that was sex-aggregated. Your sex-resolved data show the Score-A-type signal **is** present in RA, confined to males. Your extension plausibly uncovers a sex-specific Score-A elevation the original two-score system could not see.

## New biology beyond the original panel
Genes carried into the extended scores that were **not** in the El-Sherbiny 31: USP18, SIGLEC1, ZBP1, DHX58, GBP5, IDO1, DDX60L, HLA-DQB1, HLA-DRB5. SIGLEC1 (CD169) and USP18 are strong, well-established type-I IFN markers — useful additions. The HLA class II genes, by contrast, failed to load (see below).

## Honest caveats for the Discussion
- **Score-B is only partially reconstructed** — don't claim FA2 "is" Score-B; call it a related IFN-γ module.
- The **antigen-presentation "sex" genes did not cohere**: HLA-DQB1, HLA-DRB5 (new) and SP100 (Score-B) all failed to load and sit isolated in the correlation heatmap. Treat any sex-specific antigen-presentation claim cautiously.
- Two El-Sherbiny genes you dropped are notable: **CCL8** (Score-A) and **IFI16** (Score-B); worth a sentence on why they weren't carried forward.

## Statistical conventions — reconcile before submitting
Comparing your scripts surfaced a small internal inconsistency to fix for the thesis:
- `10_intereferon_scores.R` uses **standard Cohen thresholds** (negligible <0.2 / small 0.2–0.5 / medium 0.5–0.8 / large) and a **weighted** pooled-SD Cohen's d.
- `12_ifn_scores_pairwise_statistics.R` (which produced Table 5) uses **small <0.5 / medium / large** and an **unweighted** pooled-SD Cohen's d.

Pick one convention and apply it everywhere — the new `ifn_stats.R` lets you match whichever you choose, so the extended-score table and your original Table 5 stay apples-to-apples. *Recommend the standard weighted Cohen's d and 0.2/0.5/0.8 thresholds, and regenerating Table 5 to match.*
