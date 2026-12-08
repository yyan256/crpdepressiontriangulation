# =============================================================================
# 85_svyglm_probit_final.R — R2 最终主结果：svyglm + probit + 17参数DII + factor协变量
# 论文: PSY-D-26-02386 (R2)
# 方法(与稿件 Methods 2.4 一致):
#   path a: DII -> log_crp, Gaussian-link svyglm
#   path b/c': log_crp/DII -> outcome, probit-link binomial svyglm
#   delta method (design-based, cluster-robust)
# 协变量: age, sex, race(factor), education(factor), smoking, alcohol, cycle(factor)
#   BMI-adjusted 模型额外加 BMXBMI
# 注: svyglm probit 完整模型约 3-4 分钟/个，总运行约 30 分钟，nohup 后台跑。
# 输入: /root/autodl-tmp/nhanes/nhanes_merged_analysis_17param.rds (24,019)
# 输出: /root/autodl-tmp/results/R2_final_main_results.csv
#       /root/autodl-tmp/results/R2_final_continuous_results.csv
# =============================================================================

suppressPackageStartupMessages({ library(survey); library(data.table) })
options(survey.lonely.psu = "adjust")
OUT <- "/root/autodl-tmp/nhanes"; RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }

df <- readRDS(file.path(OUT, "nhanes_merged_analysis_17param.rds"))
log("样本 N=%d, DII mean=%.3f", nrow(df), mean(df$DII))

# 用数值化协变量（避免 factor 展开导致 svyglm probit 在 76 strata 下病态缓慢）
# race = RIDRETH1 (1-5), education = DMDEDUC2 (1-5), cycle 数值化(1-5)
df$race_num      <- as.numeric(as.character(df$RIDRETH1))
df$education_num <- as.numeric(as.character(df$DMDEDUC2))
df$cycle_num     <- as.numeric(factor(df$cycle))

des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight, data = df, nest = TRUE)

COV_BASE <- c("RIDAGEYR","sex","race_num","education_num","smoker","drinker","cycle_num")
COV_BMI  <- c(COV_BASE, "BMXBMI")

run_bin <- function(outcome, covs, label) {
  cov_str <- paste(covs, collapse = " + ")
  # path a
  m_med <- svyglm(as.formula(sprintf("log_crp ~ DII + %s", cov_str)), design = des, family = gaussian())
  a <- coef(m_med)["DII"]; a_se <- summary(m_med)$coefficients["DII","Std. Error"]; a_p <- summary(m_med)$coefficients["DII","Pr(>|t|)"]
  # path b + c'
  m_out <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str)), design = des, family = binomial(link = "probit"))
  b <- coef(m_out)["log_crp"]; b_se <- summary(m_out)$coefficients["log_crp","Std. Error"]; b_p <- summary(m_out)$coefficients["log_crp","Pr(>|t|)"]
  cp <- coef(m_out)["DII"]; cp_se <- summary(m_out)$coefficients["DII","Std. Error"]
  # total
  m_tot <- svyglm(as.formula(sprintf("%s ~ DII + %s", outcome, cov_str)), design = des, family = binomial(link = "probit"))
  c_tot <- coef(m_tot)["DII"]; c_tot_se <- summary(m_tot)$coefficients["DII","Std. Error"]
  indirect <- a*b; indirect_se <- sqrt(b^2*a_se^2 + a^2*b_se^2)
  denom <- indirect + cp
  prop <- if (abs(denom)>1e-9) indirect/denom else NA
  prop_se <- if (abs(denom)>1e-9) sqrt((cp^2*indirect_se^2 + indirect^2*cp_se^2)/denom^4) else NA
  log("  %-14s a=%.4f b=%.4f c'=%.4f c=%.4f ind=%.5f [%.5f,%.5f] prop=%.1f%% [%.1f,%.1f]",
      label, a, b, cp, c_tot, indirect, indirect-1.96*indirect_se, indirect+1.96*indirect_se,
      prop*100, (prop-1.96*prop_se)*100, (prop+1.96*prop_se)*100)
  data.frame(label=label, a=a, a_se=a_se, a_p=a_p, b=b, b_se=b_se, b_p=b_p, cp=cp, cp_se=cp_se,
             c_total=c_tot, c_total_se=c_tot_se, indirect=indirect, indirect_se=indirect_se,
             ind_lo=indirect-1.96*indirect_se, ind_hi=indirect+1.96*indirect_se,
             prop=prop, prop_se=prop_se, prop_lo=prop-1.96*prop_se, prop_hi=prop+1.96*prop_se,
             n=nrow(df), stringsAsFactors=FALSE)
}

run_cont <- function(outcome, covs, label) {
  cov_str <- paste(covs, collapse = " + ")
  m_med <- svyglm(as.formula(sprintf("log_crp ~ DII + %s", cov_str)), design = des, family = gaussian())
  a <- coef(m_med)["DII"]; a_se <- summary(m_med)$coefficients["DII","Std. Error"]
  m_out <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str)), design = des, family = gaussian())
  b <- coef(m_out)["log_crp"]; b_se <- summary(m_out)$coefficients["log_crp","Std. Error"]
  cp <- coef(m_out)["DII"]; cp_se <- summary(m_out)$coefficients["DII","Std. Error"]
  indirect <- a*b; indirect_se <- sqrt(b^2*a_se^2 + a^2*b_se^2)
  denom <- indirect + cp
  prop <- if (abs(denom)>1e-9) indirect/denom else NA
  prop_se <- if (abs(denom)>1e-9) sqrt((cp^2*indirect_se^2 + indirect^2*cp_se^2)/denom^4) else NA
  log("  %-24s ind=%.5f prop=%.1f%% [%.1f,%.1f]", label, indirect, prop*100, (prop-1.96*prop_se)*100, (prop+1.96*prop_se)*100)
  data.frame(label=label, a=a, a_se=a_se, b=b, b_se=b_se, cp=cp, cp_se=cp_se,
             indirect=indirect, indirect_se=indirect_se, prop=prop, prop_se=prop_se,
             prop_lo=prop-1.96*prop_se, prop_hi=prop+1.96*prop_se, n=nrow(df), stringsAsFactors=FALSE)
}

log("===== 主结果（probit, 4 模型）=====")
res <- rbind(
  run_bin("somatic_high",   COV_BASE, "somatic_noBMI"),
  run_bin("somatic_high",   COV_BMI,  "somatic_BMI"),
  run_bin("cognitive_high", COV_BASE, "cognitive_noBMI"),
  run_bin("cognitive_high", COV_BMI,  "cognitive_BMI")
)
fwrite(res, file.path(RES, "R2_final_main_results.csv"))
log("主结果已保存")

log("\n===== 连续结局敏感性（gaussian, 8 模型）=====")
res_c <- rbind(
  run_cont("phq9_somatic",   COV_BASE, "cont_somatic_noBMI"),
  run_cont("phq9_somatic",   COV_BMI,  "cont_somatic_BMI"),
  run_cont("phq9_cognitive", COV_BASE, "cont_cognitive_noBMI"),
  run_cont("phq9_cognitive", COV_BMI,  "cont_cognitive_BMI"),
  run_cont("phq9_total",     COV_BASE, "cont_totalPHQ9_noBMI"),
  run_cont("phq9_total",     COV_BMI,  "cont_totalPHQ9_BMI"),
  run_cont("phq9_ge10",      COV_BASE, "bin_phq9ge10_noBMI"),
  run_cont("phq9_ge10",      COV_BMI,  "bin_phq9ge10_BMI")
)
fwrite(res_c, file.path(RES, "R2_final_continuous_results.csv"))
log("连续结局敏感性已保存")
log("========== 85 完成 ==========")
