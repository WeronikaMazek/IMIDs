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


# Section 2: Load and Prepare Data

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


# Section 3: Gene Filtering and Selection

*What it does:*

Checks which genes from your extended list are present in the dataset
Reports missing genes

### Output metrics:
Available genes: X/150 (Y%)
Missing genes: [list of first 10]
Why this matters: Not all genes may be in your RNA-seq data. This shows your actual working gene set.

# Section 4: Filtering Criteria CRITICAL SECTION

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

