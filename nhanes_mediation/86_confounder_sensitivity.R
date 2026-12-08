# =============================================================================
# 86_confounder_sensitivity.R — R2 Comment 2：混杂变量 sensitivity analysis
# 目标：下载并 merge 审稿人点名的混杂变量，重跑 svyglm 主模型（加混杂），
#       输出 sensitivity 结果，供 Response Letter Comment 2 回填。
# 变量（5 周期全可得）：
#   妊娠 RIDEXPRG(DEMO), 糖尿病 DIQ010(DIQ), CHF MCQ160B(MCQ), CHD MCQ160C(MCQ),
#   卒中 MCQ160F(MCQ), COPD MCQ160E(MCQ), 癌症 MCQ220(MCQ), 关节炎 MCQ160A(MCQ),
#   肝病 MCQ160L(MCQ), 甲状腺 MCQ160M(MCQ), 处方药 RXQ_RX(RXDDRGID)
# 方法：与 85 脚本一致（svyglm + probit + delta），协变量数值化。
# =============================================================================
suppressPackageStartupMessages({ library(survey); library(data.table); library(nhanesA) })
options(survey.lonely.psu = "adjust")
OUT <- "/root/autodl-tmp/nhanes"; RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }

cycles <- data.frame(cyc=c("2005-2006","2007-2008","2009-2010","2015-2016","2017-2018"),
                     pfx=c("D","E","F","I","J"), stringsAsFactors=FALSE)

fetch <- function(cyc, pfx, tbl) {
  tryCatch({
    d <- nhanes(paste0(tbl, "_", pfx))   # nhanesA 格式: 表名在前, cycle 字母在后 (e.g. "DEMO_D")
    setDT(d)
    d
  }, error=function(e){ log("  FAIL %s %s: %s", cyc, tbl, conditionMessage(e)); NULL })
}

all_cov <- list()
for (i in seq_len(nrow(cycles))) {
  cyc <- cycles$cyc[i]; pfx <- cycles$pfx[i]
  log("下载周期 %s ...", cyc)
  demo <- fetch(cyc, pfx, "DEMO")
  diq  <- fetch(cyc, pfx, "DIQ")
  mcq  <- fetch(cyc, pfx, "MCQ")
  rxq  <- fetch(cyc, pfx, "RXQ_RX")
  if (is.null(demo)) { log("DEMO 失败，跳过 %s", cyc); next }
  vars <- data.table(SEQN = demo$SEQN, RIDEXPRG = demo$RIDEXPRG)
  if (!is.null(diq)) {
    vars <- merge(vars, diq[, .(SEQN, DIQ010)], by="SEQN", all.x=TRUE)
  }
  if (!is.null(mcq)) {
    keep <- intersect(c("SEQN","MCQ160A","MCQ160B","MCQ160C","MCQ160E","MCQ160F","MCQ160L","MCQ160M","MCQ220"), names(mcq))
    vars <- merge(vars, mcq[, ..keep], by="SEQN", all.x=TRUE)
  }
  if (!is.null(rxq)) {
    rx_any <- rxq[, .(rx_any = as.integer(any(!is.na(RXDDRGID)))), by=SEQN]
    vars <- merge(vars, rx_any, by="SEQN", all.x=TRUE)
  } else {
    vars[, rx_any := NA_integer_]
  }
  vars[, cycle_pfx := pfx]
  all_cov[[cyc]] <- vars
}
cov_all <- rbindlist(all_cov, fill=TRUE)
log("混杂变量下载完成，行数=%d", nrow(cov_all))

df <- readRDS(file.path(OUT, "nhanes_merged_analysis_17param.rds"))
setDT(df)
df <- merge(df, cov_all[, .(SEQN, RIDEXPRG, DIQ010, MCQ160A, MCQ160B, MCQ160C,
                            MCQ160E, MCQ160F, MCQ160L, MCQ160M, MCQ220, rx_any)],
            by="SEQN", all.x=TRUE)
log("merge 后 N=%d", nrow(df))

df[, `:=`(
  pregnant  = ifelse(grepl("not pregnant", as.character(RIDEXPRG)), 0,
                     ifelse(grepl("^Yes", as.character(RIDEXPRG)), 1, NA)),
  diabetes  = ifelse(DIQ010=="Yes", 1, ifelse(DIQ010 %in% c("No","Borderline"), 0, NA)),
  chf       = ifelse(MCQ160B=="Yes", 1, ifelse(MCQ160B=="No", 0, NA)),
  chd       = ifelse(MCQ160C=="Yes", 1, ifelse(MCQ160C=="No", 0, NA)),
  stroke    = ifelse(MCQ160F=="Yes", 1, ifelse(MCQ160F=="No", 0, NA)),
  copd      = ifelse(MCQ160E=="Yes", 1, ifelse(MCQ160E=="No", 0, NA)),
  cancer    = ifelse(MCQ220=="Yes", 1, ifelse(MCQ220=="No", 0, NA)),
  arthritis = ifelse(MCQ160A=="Yes", 1, ifelse(MCQ160A=="No", 0, NA)),
  liver     = ifelse(MCQ160L=="Yes", 1, ifelse(MCQ160L=="No", 0, NA)),
  thyroid   = ifelse(MCQ160M=="Yes", 1, ifelse(MCQ160M=="No", 0, NA)),
  rx_meds   = ifelse(rx_any==1, 1, ifelse(rx_any==0, 0, NA))
)]

miss <- sapply(df[, .(pregnant,diabetes,chf,chd,stroke,copd,cancer,arthritis,liver,thyroid,rx_meds)],
               function(x) sum(is.na(x)))
log("混杂变量缺失计数:"); print(miss)

# 共病计数：9 个疾病变量之和；任一 NA 则该行剔除（完整病例敏感性样本）
conf9 <- c("diabetes","chf","chd","stroke","copd","cancer","arthritis","liver","thyroid")
df$comorb_count <- rowSums(df[, ..conf9], na.rm = TRUE)  # NA 按 0 计，先给全样本
df$comorb_na <- rowSums(is.na(df[, ..conf9]))
log("9 疾病变量全非 NA 的人数 = %d / %d", sum(df$comorb_na == 0), nrow(df))

# 敏感性样本：剔除任一疾病变量 NA 的行（保持设计对象干净，避免 svyglm 内部 case-wise 复杂行为）
df_sens <- df[comorb_na == 0]
df_sens$comorb_count <- rowSums(df_sens[, ..conf9], na.rm = TRUE)
log("敏感性样本 N=%d（剔除 %d 例疾病变量缺失）", nrow(df_sens), nrow(df) - nrow(df_sens))

df_sens$race_num      <- as.numeric(as.character(df_sens$RIDRETH1))
df_sens$education_num <- as.numeric(as.character(df_sens$DMDEDUC2))
df_sens$cycle_num     <- as.numeric(factor(df_sens$cycle))

des <- svydesign(id=~SDMVPSU, strata=~SDMVSTRA, weights=~weight, data=df_sens, nest=TRUE)

COV_BASE <- c("RIDAGEYR","sex","race_num","education_num","smoker","drinker","cycle_num")
# 混杂 sensitivity：单一共病计数（连续变量），避免与分项共线性
COV_CONF <- c(COV_BASE, "comorb_count")
COV_BMI  <- c(COV_BASE, "BMXBMI")
COV_BMI_CONF <- c(COV_BMI, "comorb_count")

run_bin <- function(outcome, covs, label) {
  cov_str <- paste(covs, collapse = " + ")
  m_med <- svyglm(as.formula(sprintf("log_crp ~ DII + %s", cov_str)), design=des, family=gaussian())
  a <- coef(m_med)["DII"]; a_se <- summary(m_med)$coefficients["DII","Std. Error"]
  m_out <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str)), design=des, family=binomial(link="probit"))
  b <- coef(m_out)["log_crp"]; b_se <- summary(m_out)$coefficients["log_crp","Std. Error"]
  cp <- coef(m_out)["DII"]; cp_se <- summary(m_out)$coefficients["DII","Std. Error"]
  m_tot <- svyglm(as.formula(sprintf("%s ~ DII + %s", outcome, cov_str)), design=des, family=binomial(link="probit"))
  c_tot <- coef(m_tot)["DII"]
  indirect <- a*b; indirect_se <- sqrt(b^2*a_se^2 + a^2*b_se^2)
  denom <- indirect + cp
  prop <- if(abs(denom)>1e-9) indirect/denom else NA
  prop_se <- if(abs(denom)>1e-9) sqrt((cp^2*indirect_se^2 + indirect^2*cp_se^2)/denom^4) else NA
  log("  %-20s a=%.4f b=%.4f ind=%.5f prop=%.1f%% [%.1f,%.1f] n=%d",
      label, a, b, indirect, prop*100, (prop-1.96*prop_se)*100, (prop+1.96*prop_se)*100, nrow(df_sens))
  data.frame(label=label, a=a, a_se=a_se, b=b, b_se=b_se, cp=cp, cp_se=cp_se,
             indirect=indirect, indirect_se=indirect_se, prop=prop, prop_se=prop_se,
             prop_lo=prop-1.96*prop_se, prop_hi=prop+1.96*prop_se, n=nrow(df_sens))
}

log("===== 混杂变量 sensitivity（probit, 4 模型）=====")
res_conf <- rbind(
  run_bin("somatic_high",   COV_CONF,     "somatic_noBMI_conf"),
  run_bin("somatic_high",   COV_BMI_CONF, "somatic_BMI_conf"),
  run_bin("cognitive_high", COV_CONF,     "cognitive_noBMI_conf"),
  run_bin("cognitive_high", COV_BMI_CONF, "cognitive_BMI_conf")
)
fwrite(res_conf, file.path(RES, "R2_confounder_sensitivity_results.csv"))
log("混杂变量 sensitivity 已保存")
log("========== 86 完成 ==========")
