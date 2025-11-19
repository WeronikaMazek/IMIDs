# Documentation: Extended IFN Score System Development

## Overview

This R script extends the methodology from El-Sherbiny et al. (2018) to develop interferon (IFN) scores from RNA-seq data. The original study identified two IFN scores (IFN-Score-A and IFN-Score-B) using 31 interferon-stimulated genes (ISGs). 
This extended analysis incorporates 150+ ISGs to potentially discover additional IFN-related patterns in autoimmune disease.

Step-by-Step Workflow

## Section 0: Setup & Libraries

*What it does:*

Loads required R packages for data manipulation, annotation, factor analysis, and visualisation

### Key libraries:

***tidyverse:*** Data manipulation and visualization

***org.Hs.eg.db:*** Human gene annotation

***psych:*** Factor analysis and parallel analysis

***corrplot, pheatmap:*** Visualisation tools


## Section 1: Define Gene Sets

*What it does:*

Defines three gene lists:

***Original Score-A genes (14 genes):*** SLE-specific markers

***Original Score-B genes (12 genes):*** Elevated in both SLE and RA

***Extended IFN genes (150+ genes):*** Your expanded interferon gene list


### Output:

*Original Score-A genes: 14*

*Original Score-B genes: 12*

*Extended gene list: 150+*

*New genes (not in original): ~124*

***Why this matters:*** Shows how much you're expanding beyond the original study.


## Section 2: Load and Prepare Data

*What it does:*

Loads TPM (Transcripts Per Million) expression data
Maps Ensembl IDs to gene symbols using human genome annotation
Converts data to numeric format


***Critical checkpoint:***

*✓ Loaded TPM data: X genes, Y samples*

*✓ Mapped Z/X Ensembl IDs successfully*

***Troubleshooting:***

If mapping success rate <80%, check Ensembl ID format:
Missing gene symbols will be dropped from analysis


## Section 3: Gene Filtering and Selection

*What it does:*

Checks which genes from your extended list are present in the dataset
Reports missing genes

### Output metrics:
Available genes: X/150 (Y%)
Missing genes: [list of first 10]
Why this matters: Not all genes may be in your RNA-seq data. This shows your actual working gene set.

## Section 4: Filtering Criteria

*What it does:*
Applies three quality filters to remove unreliable genes:

### Minimum Expression Filter

Removes genes with very low expression

Current threshold: Top 75% by mean expression (25th percentile cutoff)

*Rationale:* Low-expressed genes are noisy and unreliable


### Variability Filter

Removes constitutively expressed genes
Current threshold: Coefficient of variation > 25th percentile
Rationale: IFN genes should vary across disease conditions


### Detection Rate Filter

Removes sporadically detected genes
Current threshold: Detected in >50% of samples
Rationale: Genes should be measurable in most samples



### Output:

* Criterion 1 - * Minimum expression: X genes pass
  
* Criterion 2 - * Coefficient of variation: Y genes pass
  
* Criterion 3 - * Detection rate: Z genes pass
  
*Total genes passing all filters:* N

### Parameter tuning considerations:

***Current:***

Expression percentile: 25th 

CV percentile: 25th

Detection rate: 50%

***When to adjust:***

Too few genes pass (<30), 
OR
Including noise.

## Section 5: Data Normalisation

*What it does:*

### Zero imputation: Replaces zero values with half the minimum non-zero value

Prevents log transformation errors

Mimics detection limit in qPCR (original study method).


### PPIA normalisation: Divides all genes by reference gene PPIA expression

PPIA (cyclophilin A) is a housekeeping gene. This gene was used in the original study.

Analogous to ΔCt calculation in original qPCR study


### Log2 transformation: Applies log2(TPM/PPIA + 1)

Normalises distribution

Makes data comparable to original study's ΔCt values

***Why PPIA?***

Not induced by interferon (confirmed in original study)

Stably expressed across conditions

Standard reference in IFN studies


## Section 6: Correlation Analysis


*What it does:*

Calculates pairwise correlations between all filtered genes

Creates correlation heatmap

Identifies highly correlated gene pairs (r > 0.7)


### Key outputs:

Mean correlation: 0.XXX

Highly correlated gene pairs: N pairs

Generated file: ifn_gene_correlation_heatmap.pdf 


### What to look for:

✅ Block patterns: Suggest distinct gene modules
✅ High correlations within blocks: Validates biological coherence
❌ Uniform high correlation everywhere: Suggests overcorrection or confounding
❌ No structure: May need different filtering or more samples


## Section 7: Parallel Analysis

*What it does:*

Determines optimal number of factors (scores) to extract

Compares real data eigenvalues to random data

Decision rule: Extract factors where real eigenvalues > random eigenvalues


### Theory:

Real data with structure has larger eigenvalues than noise

Random data sets the noise threshold

Factors above threshold capture biological signal


### Output:
✓ Parallel analysis suggests X factors

  (Original study used 2 factors)
  
**Generated file:** ifn_parallel_analysis.pdf 


### Interpreting the scree plot:

***X-axis:*** Factor number
***Y-axis:*** Eigenvalue (variance explained)

**Blue line (FA Actual Data):** Your real data

**Red dashed line (FA Simulated Data):** Random data threshold

**Green triangle (FA Resampled Data):** Resampling-based threshold


### Decision guide:

**Suggested factors** 

*IF: 5+ -* Likely overfitting, use 2-3 

*IF: 1 -* Check data quality, may need more samples

*IF: 2 -* Use 2 (matches original study)

*IF: 3-4 -* Try both 2 and 3, compare clinical validity


