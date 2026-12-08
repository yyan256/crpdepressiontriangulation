# =============================================================================
# 91_preg_exclusion_sensitivity.R — 排除孕妇的敏感性分析 + DII×CRP 交互检验
# 论文: PSY-D-26-02386 (R2)
# 背景: 审稿人问"妊娠字段五周期全有却未处理"。本脚本:
#   1) 从 NHANES DEMO 表提取 RIDEXPRG（妊娠状态），merge 回分析样本
#   2) 排除孕妇（RIDEXPRG==1，即当前怀孕），重跑 4 个主中介模型
#   3) 检验 DII×log_crp 交互（乘积法假设无交互）
# 输入: /root/autodl-tmp/nhanes/nhanes_merged_analysis_17param.rds (24,019)
# 输出: results/R2_preg_exclusion_results.csv
#       results/R2_interaction_test.csv
# 用法: Rscript 91_preg_exclusion_sensitivity.R
# =============================================================================

suppressPackageStartupMessages({ library(survey); library(data.table); library(nhanesA) })
options(survey.lonely.psu = "adjust")
OUT <- "/root/autodl-tmp/nhanes"; RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }

safe_nhanes <- function(tbl) {
  tryCatch(nhanes(tbl), error = function(e) { log("  [下载失败] %s: %s", tbl, conditionMessage(e)); NULL })
}

# ---- 1. 读取分析样本 ----
df <- readRDS(file.path(OUT, "nhanes_merged_analysis_17param.rds"))
log("分析样本 N=%d", nrow(df))

# ---- 2. 提取妊娠字段 RIDEXPRG（DEMO 表，5 周期）----
cycles <- c("D","E","F","I","J")  # 2005-2006, 2007-2008, 2009-2010, 2015-2016, 2017-2018
preg_list <- list()
for (pfx in cycles) {
  demo <- safe_nhanes(paste0("DEMO_", pfx))
  if (is.null(demo)) next
  # RIDEXPRG: 1=Yes pregnant, 2=No, 3=Don't know; 男性/非育龄女性通常 NA 或特殊编码
  if ("RIDEXPRG" %in% names(demo)) {
    sub <- demo[, c("SEQN","RIDEXPRG")]
    sub$cycle <- pfx
    preg_list[[pfx]] <- sub
    log("  %s: DEMO N=%d, RIDEXPRG 分布:", pfx, nrow(sub))
    print(table(sub$RIDEXPRG, useNA="ifany"))
  } else {
    log("  %s: DEMO 无 RIDEXPRG 列", pfx)
  }
}
preg <- do.call(rbind, preg_list)
log("合并妊娠记录 N=%d", nrow(preg))

# RIDEXPRG 是 factor 字符串。只有明确"Yes"（怀孕）才算孕妇；其余（not pregnant /
# cannot ascertain / NA，含所有男性和非育龄女性）都保留。
preg$pregnant <- grepl("^Yes", as.character(preg$RIDEXPRG), ignore.case = TRUE)

# ---- 3. merge 回分析样本 ----
df2 <- merge(df, preg[, c("SEQN","pregnant")], by="SEQN", all.x=TRUE)
n_preg <- sum(df2$pregnant, na.rm=TRUE)
n_keep <- sum(!df2$pregnant | is.na(df2$pregnant))
log("妊娠状态: 怀孕=%d, 其余(未怀孕/未知/NA/男性)=%d", n_preg, n_keep)

# ---- 4. 排除孕妇重跑 4 主模型 ----
# 排除 pregnant==TRUE 的人；pregnant==FALSE 或 NA 都保留
df_excl <- df2[!(df2$pregnant %in% TRUE), ]
log("排除孕妇后 N=%d（应≈24019-%d）", nrow(df_excl), n_preg)

df_excl$race_num      <- as.numeric(as.character(df_excl$RIDRETH1))
df_excl$education_num <- as.numeric(as.character(df_excl$DMDEDUC2))
df_excl$cycle_num     <- as.numeric(factor(df_excl$cycle))
des_excl <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight, data = df_excl, nest = TRUE)

COV_BASE <- c("RIDAGEYR","sex","race_num","education_num","smoker","drinker","cycle_num")
COV_BMI  <- c(COV_BASE, "BMXBMI")

run_bin <- function(outcome, covs, label, dd, des) {
  cov_str <- paste(covs, collapse = " + ")
  m_med <- svyglm(as.formula(sprintf("log_crp ~ DII + %s", cov_str)), design = des, family = gaussian())
  a <- coef(m_med)["DII"]; a_se <- summary(m_med)$coefficients["DII","Std. Error"]
  m_out <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str)), design = des, family = binomial(link="probit"))
  b <- coef(m_out)["log_crp"]; b_se <- summary(m_out)$coefficients["log_crp","Std. Error"]
  cp <- coef(m_out)["DII"]; cp_se <- summary(m_out)$coefficients["DII","Std. Error"]
  m_tot <- svyglm(as.formula(sprintf("%s ~ DII + %s", outcome, cov_str)), design = des, family = binomial(link="probit"))
  c_tot <- coef(m_tot)["DII"]; c_tot_se <- summary(m_tot)$coefficients["DII","Std. Error"]
  indirect <- a*b; indirect_se <- sqrt(b^2*a_se^2 + a^2*b_se^2)
  denom <- indirect + cp
  prop <- if (abs(denom)>1e-9) indirect/denom else NA
  prop_se <- if (abs(denom)>1e-9) sqrt((cp^2*indirect_se^2 + indirect^2*cp_se^2)/denom^4) else NA
  log("  %-14s a=%.4f b=%.4f ind=%.5f prop=%.1f%% [%.1f,%.1f]", label, a, b, indirect,
      prop*100, (prop-1.96*prop_se)*100, (prop+1.96*prop_se)*100)
  data.frame(label=label, a=a, a_se=a_se, b=b, b_se=b_se, cp=cp, cp_se=cp_se,
             c_total=c_tot, c_total_se=c_tot_se, indirect=indirect, indirect_se=indirect_se,
             prop=prop, prop_se=prop_se, prop_lo=prop-1.96*prop_se, prop_hi=prop+1.96*prop_se,
             n=nrow(dd), stringsAsFactors=FALSE)
}

log("===== 排除孕妇后 4 主模型 =====")
res_preg <- rbind(
  run_bin("somatic_high",   COV_BASE, "somatic_noBMI_exclPreg", df_excl, des_excl),
  run_bin("somatic_high",   COV_BMI,  "somatic_BMI_exclPreg",    df_excl, des_excl),
  run_bin("cognitive_high", COV_BASE, "cognitive_noBMI_exclPreg",df_excl, des_excl),
  run_bin("cognitive_high", COV_BMI,  "cognitive_BMI_exclPreg",  df_excl, des_excl)
)
fwrite(res_preg, file.path(RES, "R2_preg_exclusion_results.csv"))
log("排除孕妇敏感性已保存")

# ---- 5. DII×log_crp 交互检验（全样本）----
df$race_num      <- as.numeric(as.character(df$RIDRETH1))
df$education_num <- as.numeric(as.character(df$DMDEDUC2))
df$cycle_num     <- as.numeric(factor(df$cycle))
df$DII_x_logcrp  <- df$DII * df$log_crp
des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight, data = df, nest = TRUE)

log("\n===== DII×log_crp 交互检验 =====")
inter_rows <- list()
for (outcome in c("somatic_high","cognitive_high")) {
  for (bmi_adj in c(FALSE, TRUE)) {
    covs <- if (bmi_adj) COV_BMI else COV_BASE
    cov_str <- paste(covs, collapse = " + ")
    m <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + DII_x_logcrp + %s", outcome, cov_str)),
                design = des, family = binomial(link="probit"))
    int_coef <- coef(m)["DII_x_logcrp"]
    int_se <- summary(m)$coefficients["DII_x_logcrp","Std. Error"]
    int_p <- summary(m)$coefficients["DII_x_logcrp","Pr(>|t|)"]
    log("  %s %s: DII×logCRP = %.4f (se %.4f) p=%.3f",
        outcome, if (bmi_adj) "BMI" else "noBMI", int_coef, int_se, int_p)
    inter_rows[[length(inter_rows)+1]] <- data.frame(
      outcome=outcome, bmi_adjusted=bmi_adj, int_coef=int_coef, int_se=int_se, int_p=int_p)
  }
}
inter_df <- do.call(rbind, inter_rows)
fwrite(inter_df, file.path(RES, "R2_interaction_test.csv"))
log("交互检验已保存")
log("========== 91 完成 ==========")
