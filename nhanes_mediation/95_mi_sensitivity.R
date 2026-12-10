# =============================================================================
# 95_mi_sensitivity.R — 多重插补(MI)敏感性分析（回应"缺 MI/IPW 形式化敏感性"）
# 论文: PSY-D-26-02386 (R2)
#
# 目标: 主分析用完整案例分析(listwise deletion, N=24,019)。本脚本对
#   hs-CRP 与 PHQ-9 条目的缺失做多重插补，重跑 4 个主中介模型，
#   用 Rubin 规则合并间接效应/中介比例，检验结论是否稳健。
#
# 起点: nhanes_merged_17param_full.rds（83 脚本生成，DII=17 参数，含缺失）
# 合格层: 成人 + DII + weight + PSU/strata 非缺失 → 约 27,051
# 待插补: log_crp(中介) + phq1..phq9(结局条目) + smoker/drinker/BMXBMI/education_num(协变量)
# 方法:   mice, m=10, maxit=10, pmm(连续/有序) + logreg(二分类)
#
# 结局重建（与 20_nhanes_prep.R 完全一致）:
#   phq9_somatic  = phq3 + phq4 + phq5 + phq8   (睡眠+疲劳+食欲+精神运动)
#   phq9_cognitive = phq1 + phq2 + phq6 + phq7 + phq9
#   somatic_high = (phq9_somatic >= 5); cognitive_high = (phq9_cognitive >= 5)
#
# 输出: /root/autodl-tmp/results/R2_mi_sensitivity.csv
# =============================================================================

# 关键：限制 BLAS 单线程，避免 mclapply worker × svyglm 内部多核 BLAS 线程爆炸
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(survey); library(parallel) })
.libPaths(c("/root/Rlib", .libPaths()))
suppressPackageStartupMessages(library(mice))
options(survey.lonely.psu = "adjust")
OUT <- "/root/autodl-tmp/nhanes"; RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }

M <- 10            # 插补集数
MC <- 10           # 插补集并行核数（峰值 10 核，内存 755Gi 安全）

# ---------- 1. 数据准备 ----------
df <- readRDS(file.path(OUT, "nhanes_merged_17param_full.rds"))
log("17param_full.rds N=%d", nrow(df))

df <- df[!is.na(df$RIDAGEYR) & df$RIDAGEYR >= 18, ]
df <- df[!is.na(df$DII) & !is.na(df$weight) &
           !is.na(df$SDMVPSU) & !is.na(df$SDMVSTRA), ]
log("合格层 N=%d（应≈27,051）", nrow(df))

# 数值化协变量（与 93/94 口径一致；sex 主模型用 factor，此处另建 sex_num 供插补预测）
df$race_num      <- as.numeric(as.character(df$RIDRETH1))
df$education_num <- as.numeric(as.character(df$DMDEDUC2))
df$cycle_num     <- as.numeric(factor(df$cycle))
df$sex_num       <- ifelse(df$sex == "Female", 1, 0)

log("缺失率: log_crp=%.1f%%  phq1=%.1f%%  phq9=%.1f%%  smoker=%.1f%%  drinker=%.1f%%  BMXBMI=%.1f%%",
    mean(is.na(df$log_crp))*100, mean(is.na(df$phq1))*100, mean(is.na(df$phq9))*100,
    mean(is.na(df$smoker))*100, mean(is.na(df$drinker))*100, mean(is.na(df$BMXBMI))*100)

# ---------- 2. 构造插补数据框 ----------
imp_vars <- c("log_crp", paste0("phq", 1:9),
              "smoker", "drinker", "BMXBMI", "education_num")
pred_vars <- c("DII", "RIDAGEYR", "sex_num", "race_num", "cycle_num")

imp_df <- df[, c(imp_vars, pred_vars)]
log("插补数据框: %d 行 × %d 列", nrow(imp_df), ncol(imp_df))

# 预测矩阵：待插补变量由完全观测的 pred_vars 预测
n_all <- ncol(imp_df)
pred <- matrix(0, n_all, n_all)
colnames(pred) <- rownames(pred) <- colnames(imp_df)
for (v in imp_vars) pred[v, pred_vars] <- 1

# 方法
meth <- rep("", n_all); names(meth) <- colnames(imp_df)
meth[c("log_crp", paste0("phq", 1:9), "BMXBMI", "education_num")] <- "pmm"
meth[c("smoker", "drinker")] <- "logreg"

log("开始 MI: m=%d, maxit=10, 待插补=%d 变量", M, length(imp_vars))
set.seed(42)
imp <- mice(imp_df, m = M, method = meth, predictorMatrix = pred,
            maxit = 10, printFlag = FALSE)
log("MI 插补完成")

# ---------- 3. 每插补集重跑 4 个中介模型 ----------
COV_BASE <- c("RIDAGEYR", "sex", "race_num", "education_num", "smoker", "drinker", "cycle_num")
COV_BMI  <- c(COV_BASE, "BMXBMI")

# 单模型：返回 a, b, c', indirect, prop（与 84 主分析口径一致）
fit_one <- function(d, outcome, covs) {
  cov_str <- paste(covs, collapse = " + ")
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight,
                   data = d, nest = TRUE)
  m_med <- svyglm(as.formula(sprintf("log_crp ~ DII + %s", cov_str)),
                  design = des, family = gaussian())
  a    <- unname(coef(m_med)["DII"]); a_se <- unname(summary(m_med)$coefficients["DII", "Std. Error"])
  m_out <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str)),
                  design = des, family = binomial(link = "probit"))
  b    <- unname(coef(m_out)["log_crp"]); b_se <- unname(summary(m_out)$coefficients["log_crp", "Std. Error"])
  cp   <- unname(coef(m_out)["DII"]);      cp_se <- unname(summary(m_out)$coefficients["DII", "Std. Error"])
  indirect    <- a * b
  indirect_se <- sqrt(b^2 * a_se^2 + a^2 * b_se^2)
  denom <- indirect + cp
  prop <- if (abs(denom) > 1e-9) indirect / denom else NA_real_
  prop_se <- if (abs(denom) > 1e-9) sqrt(max((cp^2*indirect_se^2 + indirect^2*cp_se^2)/denom^4, 0)) else NA_real_
  c(a = a, b = b, cp = cp, indirect = indirect, indirect_se = indirect_se,
    prop = prop, prop_se = prop_se)
}

# 从插补集重建结局 + 合并回协变量/设计变量
complete_one <- function(k) {
  d <- complete(imp, k)
  d$phq9_somatic   <- d$phq3 + d$phq4 + d$phq5 + d$phq8
  d$phq9_cognitive <- d$phq1 + d$phq2 + d$phq6 + d$phq7 + d$phq9
  d$somatic_high   <- ifelse(d$phq9_somatic  >= 5, 1, 0)
  d$cognitive_high <- ifelse(d$phq9_cognitive >= 5, 1, 0)
  # 合并回原始设计/协变量列
  d$weight    <- df$weight
  d$SDMVPSU   <- df$SDMVPSU
  d$SDMVSTRA  <- df$SDMVSTRA
  d$DII       <- df$DII
  d$sex       <- df$sex
  d$RIDAGEYR  <- df$RIDAGEYR
  d$race_num  <- df$race_num
  d$cycle_num <- df$cycle_num
  d
}

models <- list(
  list("somatic_high",   COV_BASE, "somatic_noBMI"),
  list("somatic_high",   COV_BMI,  "somatic_BMI"),
  list("cognitive_high", COV_BASE, "cognitive_noBMI"),
  list("cognitive_high", COV_BMI,  "cognitive_BMI")
)

# 对每个插补集跑 4 模型（mclapply 并行，峰值 MC=5 核）
log("开始逐插补集拟合（%d 集 × 4 模型，%d 核并行）", M, MC)
est_list <- mclapply(1:M, function(k) {
  d <- complete_one(k)
  out <- lapply(models, function(mm) fit_one(d, mm[[1]], mm[[2]]))
  names(out) <- sapply(models, function(mm) mm[[3]])
  do.call(rbind, out)
}, mc.cores = MC)
log("逐插补集拟合完成")

# ---------- 4. Rubin 合并 ----------
rubin <- function(theta, se) {
  Mv <- length(theta)
  th_bar <- mean(theta, na.rm = TRUE)
  W <- mean(se^2, na.rm = TRUE)
  B <- var(theta, na.rm = TRUE)
  T_ <- W + (1 + 1 / Mv) * B
  c(est = th_bar, se = sqrt(T_))
}

model_labels <- sapply(models, function(mm) mm[[3]])
mi_rows <- lapply(model_labels, function(lab) {
  idx <- which(sapply(models, function(mm) mm[[3]]) == lab)
  theta_ind <- sapply(est_list, function(e) e[idx, "indirect"])
  se_ind    <- sapply(est_list, function(e) e[idx, "indirect_se"])
  theta_prop <- sapply(est_list, function(e) e[idx, "prop"])
  se_prop    <- sapply(est_list, function(e) e[idx, "prop_se"])
  r_ind  <- rubin(theta_ind, se_ind)
  r_prop <- rubin(theta_prop, se_prop)
  data.frame(model = lab,
             MI_indirect = r_ind["est"], MI_indirect_se = r_ind["se"],
             MI_prop = r_prop["est"], MI_prop_se = r_prop["se"],
             stringsAsFactors = FALSE)
})
mi_res <- do.call(rbind, mi_rows)

# ---------- 5. 完整案例基准（用同一函数，在 analysis_17param.rds 上）----------
df_cc <- readRDS(file.path(OUT, "nhanes_merged_analysis_17param.rds"))
df_cc$race_num      <- as.numeric(as.character(df_cc$RIDRETH1))
df_cc$education_num <- as.numeric(as.character(df_cc$DMDEDUC2))
df_cc$cycle_num     <- as.numeric(factor(df_cc$cycle))
cc_rows <- lapply(models, function(mm) {
  r <- fit_one(df_cc, mm[[1]], mm[[2]])
  data.frame(model = mm[[3]], CC_indirect = r["indirect"], CC_indirect_se = r["indirect_se"],
             CC_prop = r["prop"], CC_prop_se = r["prop_se"], stringsAsFactors = FALSE)
})
cc_res <- do.call(rbind, cc_rows)

out <- merge(cc_res, mi_res, by = "model")
out$CC_prop_pct   <- out$CC_prop * 100
out$MI_prop_pct   <- out$MI_prop * 100
write.csv(out, file.path(RES, "R2_mi_sensitivity.csv"), row.names = FALSE)

log("========== 95 完成 ==========")
print(out)
log("MI 敏感性结果已保存到 %s", file.path(RES, "R2_mi_sensitivity.csv"))
