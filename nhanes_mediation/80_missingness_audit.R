# =============================================================================
# 80_missingness_audit.R — R2 回应 R1-#5：完整案例缺失计数拆分 + 纳入/排除比较
# 论文: PSY-D-26-02386 (R2)
#
# 【重要】本版基于 full.rds 用 fix_dii_rebuild.R 的同一套 DII 重算逻辑复现
#         27,051 合格层，再拆分 3,032 排除者。不得直接用 full.rds 的旧 DII 列
#         （旧 DII 只得到 21,991 有效，与稿件 27,051 不符）。
#
# 输入: /root/autodl-tmp/nhanes/nhanes_merged_full.rds (28,957 行)
# 输出: /root/autodl-tmp/nhanes/R2_missingness_audit.csv
#       /root/autodl-tmp/nhanes/R2_included_vs_excluded.csv
#       /root/autodl-tmp/nhanes/R2_missingness_overlap.csv
#       /root/autodl-tmp/nhanes/R2_phq_items.csv
# 用法: Rscript 80_missingness_audit.R
# =============================================================================

suppressPackageStartupMessages({ library(data.table); library(dplyr) })

OUT <- "/root/autodl-tmp/nhanes"
lg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n")

df <- as.data.table(readRDS(file.path(OUT, "nhanes_merged_full.rds")))
lg("full.rds N = %d", nrow(df))

# ---- 与 fix_dii_rebuild.R 完全一致的 DII 参考表（15 个实际可得参数）----
dii_ref <- data.frame(
  param  = c("energy","protein","total_fat","sat_fat","cholesterol",
             "carbohydrate","fiber","vit_b6","vit_b12","vit_c","vit_d",
             "iron","magnesium","zinc","alcohol"),
  var    = c("DR1TKCAL","DR1TPROT","DR1TTFAT","DR1TSFAT","DR1TCHOL",
             "DR1TCARB","DR1TFIBE","DR1TVB6","DR1TVB12","DR1TVC","DR1TVD",
             "DR1TIRON","DR1TMAGN","DR1TZINC","DR1TALCO"),
  effect = c( 0.180, 0.021, 0.298, 0.373, 0.110,
              0.097,-0.663,-0.365, 0.106,-0.424,-0.446,
              0.032,-0.484,-0.313,-0.278),
  mean   = c(2056, 79.4, 71.4, 28.6, 279.4,
             272.2, 18.8, 1.47, 5.15, 118.2, 6.26,
             13.35, 310.1, 9.84, 13.98),
  sd     = c(338, 13.9, 19.4, 8.0, 51.2,
             40.0, 4.9, 0.74, 2.70, 43.46, 2.21,
             3.71, 139.4, 2.19, 3.72),
  stringsAsFactors = FALSE)

calc_dii <- function(df) {
  dii <- rep(0, nrow(df)); any_valid <- rep(FALSE, nrow(df))
  n_used <- rep(0L, nrow(df))
  for (i in seq_len(nrow(dii_ref))) {
    v <- dii_ref$var[i]
    if (!v %in% names(df)) next
    x <- as.numeric(df[[v]])
    z <- (x - dii_ref$mean[i]) / dii_ref$sd[i]
    cc <- 2 * pnorm(z) - 1
    contrib <- cc * dii_ref$effect[i]
    valid <- !is.na(contrib)
    any_valid <- any_valid | valid
    n_used <- n_used + as.integer(valid)
    dii <- dii + ifelse(valid, contrib, 0)
  }
  dii[!any_valid] <- NA_real_
  dii
}

# ---- 复现 27,051 合格层 ----
df$DII_rebuilt <- calc_dii(df)
elig <- df[!is.na(RIDAGEYR) & RIDAGEYR >= 18 & !is.na(DII_rebuilt)]
lg("合格人群(成年+DII非缺失) N = %d （应为 27,051）", nrow(elig))

# 缺失指示
elig[, miss_crp := is.na(crp_mgL)]
elig[, miss_phq := is.na(phq9_total)]
elig[, miss_wt  := is.na(weight) | is.na(SDMVPSU) | is.na(SDMVSTRA)]
elig[, excluded := miss_crp | miss_phq | miss_wt]

n_tot  <- nrow(elig)
n_incl <- sum(!elig$excluded)
n_excl <- sum(elig$excluded)
lg("纳入 %d / 排除 %d （应为 24,019 / 3,032）", n_incl, n_excl)

# ---- 各变量单独缺失数（非互斥）----
audit <- data.frame(
  variable = c("hs-CRP (crp_mgL)", "PHQ-9 total (any item missing)",
               "Survey weight / PSU / strata"),
  n_missing = c(sum(elig$miss_crp), sum(elig$miss_phq), sum(elig$miss_wt)),
  pct_of_eligible = round(100 * c(sum(elig$miss_crp), sum(elig$miss_phq),
                                  sum(elig$miss_wt)) / n_tot, 1)
)
lg("各变量缺失:\n%s", paste(capture.output(print(audit)), collapse = "\n"))

# ---- 两两重叠 ----
audit2 <- data.frame(
  combination = c("CRP & PHQ", "CRP & weight", "PHQ & weight", "all three"),
  n = c(sum(elig$miss_crp & elig$miss_phq),
        sum(elig$miss_crp & elig$miss_wt),
        sum(elig$miss_phq & elig$miss_wt),
        sum(elig$miss_crp & elig$miss_phq & elig$miss_wt))
)
lg("重叠:\n%s", paste(capture.output(print(audit2)), collapse = "\n"))

# ---- PHQ-9 条目缺失 ----
phq_cols <- grep("^phq[1-9]$", names(elig), value = TRUE)
audit_phq <- data.frame(
  item = phq_cols,
  n_missing = sapply(phq_cols, function(cc) sum(is.na(elig[[cc]])))
)
lg("PHQ 条目缺失:\n%s", paste(capture.output(print(audit_phq)), collapse = "\n"))

# ---- 纳入 vs 排除 特征比较 ----
inc <- elig[excluded == FALSE]
exc <- elig[excluded == TRUE]

mkn <- function(d) {
  data.frame(
    n            = nrow(d),
    age_mean     = round(mean(d$RIDAGEYR, na.rm = TRUE), 1),
    female_pct   = round(100 * mean(d$RIAGENDR == 2, na.rm = TRUE), 1),
    nhwhite_pct  = round(100 * mean(d$RIDRETH1 == 3, na.rm = TRUE), 1),
    lessHS_pct   = round(100 * mean(d$DMDEDUC2 == 1, na.rm = TRUE), 1),
    PIR_mean     = round(mean(d$INDFMPIR, na.rm = TRUE), 2),
    PIR_miss_pct = round(100 * mean(is.na(d$INDFMPIR)), 1),
    BMI_mean     = round(mean(d$BMXBMI, na.rm = TRUE), 1),
    BMI_miss_pct = round(100 * mean(is.na(d$BMXBMI)), 1),
    DII_mean     = round(mean(d$DII_rebuilt, na.rm = TRUE), 2),
    crp_geomean  = round(exp(mean(log(d$crp_mgL[!is.na(d$crp_mgL)]))), 2),
    crp_obs_pct  = round(100 * mean(!is.na(d$crp_mgL)), 1),
    phq_obs_pct  = round(100 * mean(!is.na(d$phq9_total)), 1),
    smoker_pct   = round(100 * mean(d$smoker == 1, na.rm = TRUE), 1)
  )
}

cmp <- rbind(
  cbind(group = "Included", mkn(inc)),
  cbind(group = "Excluded", mkn(exc))
)

# 简单组间检验（未加权）
female_tab <- rbind(Included = c(Female = sum(inc$RIAGENDR == 2),
                                 Male = sum(inc$RIAGENDR == 1)),
                    Excluded = c(Female = sum(exc$RIAGENDR == 2),
                                 Male = sum(exc$RIAGENDR == 1)))
pvals <- c(
  age    = t.test(inc$RIDAGEYR, exc$RIDAGEYR)$p.value,
  female = chisq.test(female_tab)$p.value,
  BMI    = t.test(inc$BMXBMI, exc$BMXBMI)$p.value,
  DII    = t.test(inc$DII_rebuilt, exc$DII_rebuilt)$p.value
)
cat(sprintf("组间检验 p 值: age=%.3g, female=%.3g, BMI=%.3g, DII=%.3g\n",
    pvals["age"], pvals["female"], pvals["BMI"], pvals["DII"]))
cat("纳入 vs 排除:\n")
print(cmp)

# ---- 写输出 ----
fwrite(audit,    file.path(OUT, "R2_missingness_audit.csv"))
fwrite(audit2,   file.path(OUT, "R2_missingness_overlap.csv"))
fwrite(audit_phq,file.path(OUT, "R2_phq_items.csv"))
fwrite(cmp,      file.path(OUT, "R2_included_vs_excluded.csv"))

lg("========== 80_missingness_audit 完成 ==========")
lg("输出: R2_missingness_audit.csv / R2_missingness_overlap.csv / R2_phq_items.csv / R2_included_vs_excluded.csv")
