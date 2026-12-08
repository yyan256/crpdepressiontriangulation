# =============================================================================
# 84_svyglm_probit_mediation_17param.R — R2 主结果：svyglm + probit + 17参数DII
# 论文: PSY-D-26-02386 (R2)
# 背景: 稿件 Methods 2.4 声称主方法 = svyglm 分步回归，
#       path a = Gaussian(log-CRP), path b/c' = probit-link binomial, delta method。
#       但发现：(1) 原 21_nhanes_mediation.R 用 logit 而非 probit；(2) 数据用 15 参数 DII。
#       本脚本修正两者：probit 链接 + 17 参数 DII，产出唯一主结果真值。
# 输入: /root/autodl-tmp/nhanes/nhanes_merged_analysis_17param.rds (24,019)
# 输出: /root/autodl-tmp/results/R2_svyglm_probit_17param_results.csv
# 用法: Rscript 84_svyglm_probit_mediation_17param.R
# =============================================================================

suppressPackageStartupMessages({
  library(survey)
  library(dplyr)
  library(data.table)
})

OUT <- "/root/autodl-tmp/nhanes"
RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }
options(survey.lonely.psu = "adjust")

df <- readRDS(file.path(OUT, "nhanes_merged_analysis_17param.rds"))
log("17参数分析样本: %d 行, DII mean=%.3f", nrow(df), mean(df$DII))

for (v in c("race","education","cycle")) {
  if (v %in% names(df)) df[[v]] <- factor(df[[v]])
}

make_design <- function(d) {
  svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight, data = d, nest = TRUE)
}
design <- make_design(df)

COV_BASE <- c("RIDAGEYR","sex","race","education","smoker","drinker","cycle")
COV_BMI  <- c(COV_BASE, "BMXBMI")

# 分步回归 + delta method（probit 链接，与稿件 Methods 2.4 一致）
run_med <- function(outcome, covs, label) {
  cov_str <- paste(covs, collapse = " + ")
  # path a: DII -> log_crp (Gaussian)
  f_med <- as.formula(sprintf("log_crp ~ DII + %s", cov_str))
  m_med <- svyglm(f_med, design = design, family = gaussian())
  a    <- coef(m_med)["DII"]
  a_se <- summary(m_med)$coefficients["DII", "Std. Error"]
  a_p  <- summary(m_med)$coefficients["DII", "Pr(>|t|)"]

  # path b + c' : log_crp/DII -> outcome (probit)
  f_out <- as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str))
  m_out <- svyglm(f_out, design = design, family = binomial(link = "probit"))
  b    <- coef(m_out)["log_crp"]
  b_se <- summary(m_out)$coefficients["log_crp", "Std. Error"]
  b_p  <- summary(m_out)$coefficients["log_crp", "Pr(>|t|)"]
  cp    <- coef(m_out)["DII"]
  cp_se <- summary(m_out)$coefficients["DII", "Std. Error"]
  cp_p  <- summary(m_out)$coefficients["DII", "Pr(>|t|)"]

  # total effect: DII -> outcome (probit)
  f_tot <- as.formula(sprintf("%s ~ DII + %s", outcome, cov_str))
  m_tot <- svyglm(f_tot, design = design, family = binomial(link = "probit"))
  c_total <- coef(m_tot)["DII"]
  c_total_se <- summary(m_tot)$coefficients["DII", "Std. Error"]

  indirect    <- a * b
  indirect_se <- sqrt(b^2 * a_se^2 + a^2 * b_se^2)
  indirect_ci_lo <- indirect - 1.96 * indirect_se
  indirect_ci_hi <- indirect + 1.96 * indirect_se
  indirect_p  <- 2 * pnorm(-abs(indirect / indirect_se))

  denom <- indirect + cp
  prop  <- if (abs(denom) > 1e-9) indirect / denom else NA
  prop_se <- if (abs(denom) > 1e-9) {
    sqrt((cp^2 * indirect_se^2 + indirect^2 * cp_se^2) / denom^4)
  } else NA
  prop_lo <- prop - 1.96 * prop_se
  prop_hi <- prop + 1.96 * prop_se

  log("  %-14s: a=%.4f b=%.4f c'=%.4f c=%.4f indirect=%.5f [%.5f, %.5f] prop=%.1f%% [%.1f, %.1f] (n=%d)",
      label, a, b, cp, c_total, indirect, indirect_ci_lo, indirect_ci_hi,
      prop*100, prop_lo*100, prop_hi*100, nrow(df))

  data.frame(label = label, family = "probit",
             a = a, a_se = a_se, a_p = a_p,
             b = b, b_se = b_se, b_p = b_p,
             cp = cp, cp_se = cp_se, cp_p = cp_p,
             c_total = c_total, c_total_se = c_total_se,
             indirect = indirect, indirect_se = indirect_se,
             indirect_ci_lo = indirect_ci_lo, indirect_ci_hi = indirect_ci_hi,
             indirect_p = indirect_p,
             prop = prop, prop_se = prop_se, prop_lo = prop_lo, prop_hi = prop_hi,
             n = nrow(df), stringsAsFactors = FALSE)
}

log("===== 主结果：svyglm + probit + 17参数DII（复杂抽样）=====")
res <- rbind(
  run_med("somatic_high",   COV_BASE, "somatic_noBMI"),
  run_med("somatic_high",   COV_BMI,  "somatic_BMI"),
  run_med("cognitive_high", COV_BASE, "cognitive_noBMI"),
  run_med("cognitive_high", COV_BMI,  "cognitive_BMI")
)

fwrite(res, file.path(RES, "R2_svyglm_probit_17param_results.csv"))
log("\n主结果已保存 R2_svyglm_probit_17param_results.csv")

# ---- 连续结局敏感性（compatible scale，审稿人 R2-4 特别关注）----
log("\n===== 敏感性：连续结局（gaussian，全兼容尺度）=====")
run_cont <- function(outcome, covs, label) {
  cov_str <- paste(covs, collapse = " + ")
  f_med <- as.formula(sprintf("log_crp ~ DII + %s", cov_str))
  m_med <- svyglm(f_med, design = design, family = gaussian())
  a <- coef(m_med)["DII"]; a_se <- summary(m_med)$coefficients["DII","Std. Error"]
  f_out <- as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str))
  m_out <- svyglm(f_out, design = design, family = gaussian())
  b <- coef(m_out)["log_crp"]; b_se <- summary(m_out)$coefficients["log_crp","Std. Error"]
  cp <- coef(m_out)["DII"]; cp_se <- summary(m_out)$coefficients["DII","Std. Error"]
  indirect <- a*b; indirect_se <- sqrt(b^2*a_se^2 + a^2*b_se^2)
  denom <- indirect + cp
  prop <- if (abs(denom)>1e-9) indirect/denom else NA
  prop_se <- if (abs(denom)>1e-9) sqrt((cp^2*indirect_se^2 + indirect^2*cp_se^2)/denom^4) else NA
  log("  %-24s: indirect=%.5f prop=%.1f%% [%.1f, %.1f]", label, indirect, prop*100, (prop-1.96*prop_se)*100, (prop+1.96*prop_se)*100)
  data.frame(label=label, family="gaussian", a=a, a_se=a_se, b=b, b_se=b_se, cp=cp, cp_se=cp_se,
             indirect=indirect, indirect_se=indirect_se, prop=prop, prop_se=prop_se,
             prop_lo=prop-1.96*prop_se, prop_hi=prop+1.96*prop_se, n=nrow(df), stringsAsFactors=FALSE)
}
res_cont <- rbind(
  run_cont("phq9_somatic",   COV_BASE, "cont_somatic_noBMI"),
  run_cont("phq9_somatic",   COV_BMI,  "cont_somatic_BMI"),
  run_cont("phq9_cognitive", COV_BASE, "cont_cognitive_noBMI"),
  run_cont("phq9_cognitive", COV_BMI,  "cont_cognitive_BMI"),
  run_cont("phq9_total",     COV_BASE, "cont_totalPHQ9_noBMI"),
  run_cont("phq9_total",     COV_BMI,  "cont_totalPHQ9_BMI"),
  run_cont("phq9_ge10",      COV_BASE, "bin_phq9ge10_noBMI"),
  run_cont("phq9_ge10",      COV_BMI,  "bin_phq9ge10_BMI")
)
fwrite(res_cont, file.path(RES, "R2_svyglm_probit_17param_continuous.csv"))
log("\n连续结局敏感性已保存 R2_svyglm_probit_17param_continuous.csv")
log("========== 84_svyglm_probit_17param 完成 ==========")
