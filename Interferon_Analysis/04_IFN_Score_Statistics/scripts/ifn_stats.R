###############################################################################
# IFN SCORE STATISTICS (significance + effect size)
# Companion to ifn.R — reads the per-sample scores and computes:
#   (1) Median [IQR] by diagnosis, and by diagnosis x sex
#   (2) Kruskal-Wallis across diagnoses (per score)
#   (3) Pairwise Wilcoxon between diagnoses (Bonferroni) + Cohen's d   -> disease table
#   (4) Sex (M vs F) within each diagnosis: Wilcoxon (Bonferroni) + Cohen's d
#   (5) RA vs other-autoimmune within sex (for the deviation score)
# Base R only — no extra packages required.
#
# Re-usable for the ORIGINAL El-Sherbiny scores: point `scores_path` at a CSV
# containing Score-A / Score-B columns and edit SCORE_COLS below. Using the SAME
# script on both keeps the multiple-testing correction identical (apples-to-apples).
###############################################################################

# =========================
# 0) USER SETTINGS
# =========================
scores_path <- "IFN_outputs_20260626_211839/ifn_final_scores_with_metadata.csv"  # edit path
out_dir     <- file.path(getwd(), paste0("IFN_stats_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(f) file.path(out_dir, f)

# Score columns to test, and pretty labels
SCORE_COLS <- c("IFN_Global_log2","IFN_Sex_log2","FA_Score_1_log2","FA_Score_2_log2","IFN_RA_vsAuto_z")

DX_ORDER  <- c("HC","RA","SLE","SjS","SSc","MCTD","UCTD","PAPs")  # HC first = reference
REF_DX    <- "HC"
MIN_PER_SEX <- 10   # minimum n per sex to test a within-diagnosis sex difference

# Effect-size labels: matches the convention in your Table 5 (small <0.5, med 0.5-0.8, large >0.8).
# NB: Cohen's original thresholds are 0.2/0.5/0.8 — switch here if you prefer those.
effect_label <- function(d) {
  ad <- abs(d)
  ifelse(is.na(ad), NA_character_,
  ifelse(ad < 0.5, "small", ifelse(ad <= 0.8, "medium", "large")))
}

# =========================
# 1) LOAD
# =========================
cat("Reading:", scores_path, "\n")
df <- read.csv(scores_path, stringsAsFactors = FALSE)
stopifnot(all(c("Diagnosis","Sex") %in% colnames(df)))
df <- df[df$Diagnosis %in% DX_ORDER, , drop = FALSE]
df$Diagnosis <- factor(df$Diagnosis, levels = DX_ORDER)

# Cohen's d (pooled SD), positive = group1 > group2  (matches cohens_d_base in ifn.R)
cohen_d <- function(x1, x2) {
  x1 <- x1[!is.na(x1)]; x2 <- x2[!is.na(x2)]
  n1 <- length(x1); n2 <- length(x2)
  if (n1 < 2 || n2 < 2) return(NA_real_)
  sp <- sqrt(((n1 - 1) * var(x1) + (n2 - 1) * var(x2)) / (n1 + n2 - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (mean(x1) - mean(x2)) / sp
}

med_iqr <- function(v) {
  v <- v[!is.na(v)]
  sprintf("%.3f [%.3f, %.3f]", median(v), quantile(v, .25), quantile(v, .75))
}

# =========================
# 2) SUMMARIES (median [IQR])
# =========================
sum_dx <- list(); sum_dxsex <- list()
for (s in SCORE_COLS) {
  for (d in DX_ORDER) {
    v <- df[df$Diagnosis == d, s]
    sum_dx[[length(sum_dx)+1]] <- data.frame(Score=s, Diagnosis=d, n=sum(!is.na(v)),
                                             Median_IQR=med_iqr(v), stringsAsFactors=FALSE)
    for (sx in c("Female","Male")) {
      vv <- df[df$Diagnosis == d & df$Sex == sx, s]
      sum_dxsex[[length(sum_dxsex)+1]] <- data.frame(Score=s, Diagnosis=d, Sex=sx,
        n=sum(!is.na(vv)), Median_IQR=ifelse(sum(!is.na(vv))>0, med_iqr(vv), NA),
        stringsAsFactors=FALSE)
    }
  }
}
write.csv(do.call(rbind, sum_dx),    out("summary_by_diagnosis.csv"),     row.names=FALSE)
write.csv(do.call(rbind, sum_dxsex), out("summary_by_diagnosis_sex.csv"), row.names=FALSE)

# =========================
# 3) KRUSKAL-WALLIS ACROSS DIAGNOSES
# =========================
kw <- data.frame()
for (s in SCORE_COLS) {
  k <- kruskal.test(df[[s]] ~ df$Diagnosis)
  kw <- rbind(kw, data.frame(Score=s, ChiSq=unname(k$statistic), df=unname(k$parameter),
                             p=k$p.value))
}
write.csv(kw, out("kruskal_across_diagnoses.csv"), row.names=FALSE)

# =========================
# 4) PAIRWISE BETWEEN DIAGNOSES (Wilcoxon, Bonferroni) + Cohen's d
#    (Table-5 analogue: full disease-discrimination table)
# =========================
pairs_tbl <- data.frame()
combs <- t(combn(DX_ORDER, 2))
for (s in SCORE_COLS) {
  praw <- c()
  rows <- list()
  for (i in seq_len(nrow(combs))) {
    g1 <- combs[i,1]; g2 <- combs[i,2]
    x1 <- df[df$Diagnosis==g1, s]; x2 <- df[df$Diagnosis==g2, s]
    p  <- suppressWarnings(wilcox.test(x1, x2)$p.value)
    praw <- c(praw, p)
    rows[[i]] <- data.frame(Score=s, Group1=g1, Group2=g2, p_raw=p,
                            Cohen_d=cohen_d(x1, x2), stringsAsFactors=FALSE)
  }
  block <- do.call(rbind, rows)
  block$p_bonf <- p.adjust(block$p_raw, method="bonferroni")
  block$Effect <- effect_label(block$Cohen_d)
  block$Signif <- ifelse(block$p_bonf < 0.05, "*", "ns")
  pairs_tbl <- rbind(pairs_tbl, block)
}
pairs_tbl <- pairs_tbl[, c("Score","Group1","Group2","p_raw","p_bonf","Signif","Cohen_d","Effect")]
write.csv(pairs_tbl, out("pairwise_between_diagnoses.csv"), row.names=FALSE)

# Convenience subset: every disease vs HC
vsHC <- pairs_tbl[pairs_tbl$Group1==REF_DX | pairs_tbl$Group2==REF_DX, ]
write.csv(vsHC, out("pairwise_vs_HC.csv"), row.names=FALSE)

# =========================
# 5) SEX (M vs F) WITHIN EACH DIAGNOSIS  (Wilcoxon, Bonferroni) + Cohen's d
#    positive d = Male > Female
# =========================
sex_tbl <- data.frame()
for (s in SCORE_COLS) {
  rows <- list(); praw <- c(); keep <- c()
  for (d in DX_ORDER) {
    f <- df[df$Diagnosis==d & df$Sex=="Female", s]
    m <- df[df$Diagnosis==d & df$Sex=="Male",   s]
    nf <- sum(!is.na(f)); nm <- sum(!is.na(m))
    if (nm >= MIN_PER_SEX && nf >= MIN_PER_SEX) {
      p <- suppressWarnings(wilcox.test(m, f)$p.value)
      rows[[length(rows)+1]] <- data.frame(Score=s, Diagnosis=d, n_F=nf, n_M=nm,
        Median_F=median(f,na.rm=TRUE), Median_M=median(m,na.rm=TRUE),
        p_raw=p, Cohen_d=cohen_d(m, f), stringsAsFactors=FALSE)
      praw <- c(praw, p)
    }
  }
  if (length(rows)) {
    block <- do.call(rbind, rows)
    block$p_bonf <- p.adjust(block$p_raw, method="bonferroni")  # corrected across diagnoses tested
    block$Effect <- effect_label(block$Cohen_d)
    block$Signif <- ifelse(block$p_bonf < 0.05, "*", "ns")
    sex_tbl <- rbind(sex_tbl, block)
  }
}
sex_tbl <- sex_tbl[, c("Score","Diagnosis","n_F","n_M","Median_F","Median_M",
                       "p_raw","p_bonf","Signif","Cohen_d","Effect")]
write.csv(sex_tbl, out("sex_within_diagnosis.csv"), row.names=FALSE)

# =========================
# 6) RA vs OTHER-AUTOIMMUNE WITHIN SEX (deviation score interpretation)
# =========================
ra_tbl <- data.frame()
dev_col <- "IFN_RA_vsAuto_z"
if (dev_col %in% SCORE_COLS) {
  for (sx in c("Female","Male")) {
    ra <- df[df$Diagnosis=="RA" & df$Sex==sx, dev_col]
    ot <- df[!(df$Diagnosis %in% c("HC","RA")) & df$Sex==sx, dev_col]
    p  <- suppressWarnings(wilcox.test(ra, ot)$p.value)
    ra_tbl <- rbind(ra_tbl, data.frame(Score=dev_col, Sex=sx,
      n_RA=sum(!is.na(ra)), n_otherAuto=sum(!is.na(ot)),
      Median_RA=median(ra,na.rm=TRUE), Median_otherAuto=median(ot,na.rm=TRUE),
      p=p, Cohen_d=cohen_d(ra, ot), Effect=effect_label(cohen_d(ra, ot)),
      stringsAsFactors=FALSE))
  }
  write.csv(ra_tbl, out("RA_vs_otherAuto_by_sex.csv"), row.names=FALSE)
}

# =========================
# 7) DONE
# =========================
cat("\n=== Kruskal-Wallis across diagnoses ===\n"); print(kw, row.names=FALSE)
cat("\n=== Sex (M vs F) within diagnosis ===\n");   print(sex_tbl, row.names=FALSE)
cat("\nAll tables written to:\n  ", out_dir, "\n", sep="")
