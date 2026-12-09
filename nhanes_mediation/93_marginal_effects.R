# =============================================================================
# 93_marginal_effects.R — R2 预测概率边际效应（AME + at-means + per-SD）
# 论文: PSY-D-26-02386 (R2)
# 目标: 回应评审"不只给比例，要给绝对效应量"——把间接关联的绝对尺度量化到
#       预测概率（高风险概率百分点）。
#
# 关键口径（与主分析 85 脚本完全一致）:
#   - path a: log_crp ~ DII + covs (gaussian svyglm)
#   - path b/c': outcome ~ log_crp + DII + covs (probit binomial svyglm)
#   - 总效应 m_tot: outcome ~ DII + covs (probit)
#   - 设计: strata SDMVSTRA, PSU SDMVPSU, weight (WTMEC2YR/5)
#   - 协变量: RIDAGEYR, sex(factor), race_num, education_num, smoker, drinker, cycle_num (+BMXBMI)
#   - 模型实际拟合 N: noBMI=22,614 / BMI=22,432（svyglm 对 education/smoker/drinker/BMXBMI 的 NA 做 listwise 删除）
#
# 三类绝对量:
#   1) AME 平均边际效应: DII 每 +1 单位对"高风险概率"的平均边际效应
#      probit 下 dP/dDII = beta_DII * mean(phi(X beta))（加权均值，在模型拟合子集上）
#      总效应 AME(m_tot), 直接效应 AME(m_out 的 c'), 间接效应 AME = 总 - 直接
#      SE 用 delta 法（在 beta 协方差矩阵上线性化）
#   2) at-means 预测概率: 协变量取典型值(连续=加权均值, 分类=加权众数)时,
#      DII=均值 vs DII=均值+1 的高风险预测概率差（总/直接/间接路径分解）
#   3) per-SD: DII 每 +1 加权 SD 的绝对概率变化
#
# 输入: /root/autodl-tmp/nhanes/nhanes_merged_analysis_17param.rds
# 输出: /root/autodl-tmp/results/R2_marginal_effects.csv
# =============================================================================

suppressPackageStartupMessages({ library(survey) })
options(survey.lonely.psu = "adjust")
OUT <- "/root/autodl-tmp/nhanes"; RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }

df <- readRDS(file.path(OUT, "nhanes_merged_analysis_17param.rds"))
log("样本 N=%d", nrow(df))

df$race_num      <- as.numeric(as.character(df$RIDRETH1))
df$education_num <- as.numeric(as.character(df$DMDEDUC2))
df$cycle_num     <- as.numeric(factor(df$cycle))

des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight, data = df, nest = TRUE)

COV_BASE <- c("RIDAGEYR","sex","race_num","education_num","smoker","drinker","cycle_num")
COV_BMI  <- c(COV_BASE, "BMXBMI")

wmean <- function(x, w) weighted.mean(x, w)
wsd   <- function(x, w) { m <- weighted.mean(x, w); sqrt(weighted.mean((x - m)^2, w)) }

# 加权均值/众数（在完整案例子集上，用 weight）
typical_vals <- function(idx, covs) {
  d <- df[idx, ]
  w <- d$weight
  out <- list()
  for (cv in covs) {
    if (cv == "sex") {
      # factor: 取加权众数水平，返回该水平名
      tb <- tapply(w, d$sex, sum); out[[cv]] <- names(which.max(tb))
    } else if (is.factor(d[[cv]])) {
      tb <- tapply(w, d[[cv]], sum); out[[cv]] <- names(which.max(tb))
    } else {
      out[[cv]] <- wmean(d[[cv]], w)
    }
  }
  out
}

# AME: dP/dDII = beta_DII * weighted.mean(phi(eta))，在模型拟合子集上
# SE: delta 法，g_j = dAME/db_j
# 注: predict(m, type="link") 返回与 m 的 model.frame 等长的向量（无 NA，因为 svyglm 已 listwise 删除）；
#     对应权重用 model.frame(m) 的行名映射回 df 的 weight。
ame_dii <- function(m) {
  b <- coef(m); V <- vcov(m)
  beta <- b["DII"]
  eta <- as.numeric(predict(m, type = "link"))   # 长度 = 模型拟合 N（剥离 svystat 属性）
  mf  <- model.frame(m)                      # 模型拟合子集的行
  # 权重: 用行名对齐回 df$weight（已验证 match 无 NA）
  rn <- row.names(mf)
  w <- df$weight[match(rn, row.names(df))]
  if (any(is.na(w))) stop("权重对齐失败：存在未匹配行")
  X <- model.matrix(m)                       # 设计矩阵（拟合子集）
  # 按 coef 名字对齐列（因子展开列名可能顺序不同）
  cn <- names(b)
  if (!all(cn %in% colnames(X))) stop("设计矩阵列与系数名不匹配")
  X <- X[, cn, drop = FALSE]
  phi <- dnorm(eta)
  ame <- weighted.mean(beta * phi, w)
  g <- sapply(seq_along(b), function(j) {
    weighted.mean(beta * (-eta * phi) * X[, j], w) + (cn[j] == "DII") * weighted.mean(phi, w)
  })
  se <- sqrt(as.numeric(t(g) %*% V %*% g))
  c(ame = ame, se = se, nobs = length(eta))
}

# 单个观测的预测概率（给定 model + 一组取值）
# 用 predict(newdata=单行) 构造，避免 model.matrix 的 NA 删除问题
pred_one <- function(m, vals, dII_val, lcrp_val) {
  # 构造单行 data.frame：从模型 frame 取第一行做模板，覆盖取值
  mf <- model.frame(m)
  tmpl <- mf[1, , drop = FALSE]
  for (v in names(vals)) {
    if (v %in% names(tmpl)) tmpl[1, v] <- vals[[v]]
  }
  if ("DII" %in% names(tmpl)) tmpl[1, "DII"] <- dII_val
  if ("log_crp" %in% names(tmpl)) tmpl[1, "log_crp"] <- lcrp_val
  z <- predict(m, newdata = tmpl, type = "link")
  pnorm(as.numeric(z))
}

run <- function(outcome, covs, label) {
  cov_str <- paste(covs, collapse = " + ")
  m_med <- svyglm(as.formula(sprintf("log_crp ~ DII + %s", cov_str)), design = des, family = gaussian())
  m_out <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str)), design = des, family = binomial(link = "probit"))
  m_tot <- svyglm(as.formula(sprintf("%s ~ DII + %s", outcome, cov_str)), design = des, family = binomial(link = "probit"))

  # 模型实际拟合子集：以 m_out 的 model.frame 行名对齐回 df
  mf <- model.frame(m_out)
  idx <- match(row.names(mf), row.names(df))
  # 若 df 无行名，退回用 predict 的 NA 位置
  if (any(is.na(idx))) {
    eta <- predict(m_out, type = "link")
    idx <- which(!is.na(eta))
  }

  a <- coef(m_med)["DII"]

  # 典型取值（在拟合子集上）
  typ <- typical_vals(idx, covs)

  # DII/log_crp/BMXBMI 的加权均值（拟合子集）
  dII_mean  <- wmean(df$DII[idx], df$weight[idx])
  dII_sd    <- wsd(df$DII[idx], df$weight[idx])
  lcrp_mean <- wmean(df$log_crp[idx], df$weight[idx])

  # --- AME ---
  total_ame  <- ame_dii(m_tot)
  direct_ame <- ame_dii(m_out)
  ind_ame    <- total_ame["ame"] - direct_ame["ame"]
  ind_ame_se <- sqrt(total_ame["se"]^2 + direct_ame["se"]^2)

  # --- at-means 预测概率 ---
  p0         <- pred_one(m_tot, typ, dII_mean, lcrp_mean)          # 基线
  p1_total   <- pred_one(m_tot, typ, dII_mean + 1, lcrp_mean)      # DII+1 总效应
  delta_total <- p1_total - p0
  p1_direct  <- pred_one(m_out, typ, dII_mean + 1, lcrp_mean)      # DII+1 直接（控 CRP）
  delta_direct <- p1_direct - p0
  # 间接 = 总 - 直接（at-means 处，用差值口径保证可加）
  delta_indirect <- delta_total - delta_direct

  # --- per-SD ---
  p1_sd_total <- pred_one(m_tot, typ, dII_mean + dII_sd, lcrp_mean)
  delta_total_sd <- p1_sd_total - p0
  p1_sd_out   <- pred_one(m_out, typ, dII_mean, lcrp_mean + a * dII_sd)  # log_crp 随 DII+1SD 增加 a*SD
  delta_ind_sd_raw <- p1_sd_out - p0
  # 直接效应 per-SD
  p1_sd_direct <- pred_one(m_out, typ, dII_mean + dII_sd, lcrp_mean)
  delta_direct_sd <- p1_sd_direct - p0
  delta_ind_sd <- delta_total_sd - delta_direct_sd

  log("  %-14s a=%.4f N=%d | AME tot=%.5f dir=%.5f ind=%.5f (SE=%.5f) | P0=%.4f dTot=%.5f dInd=%.5f | perSD dTot=%.5f dInd=%.5f",
      label, a, total_ame["nobs"], total_ame["ame"], direct_ame["ame"], ind_ame, ind_ame_se,
      p0, delta_total, delta_indirect, delta_total_sd, delta_ind_sd)

  data.frame(
    label = label,
    n_model = total_ame["nobs"],
    DII_wmean = dII_mean, DII_wsd = dII_sd,
    AME_total = as.numeric(total_ame["ame"]), AME_total_se = as.numeric(total_ame["se"]),
    AME_direct = as.numeric(direct_ame["ame"]), AME_direct_se = as.numeric(direct_ame["se"]),
    AME_indirect = ind_ame, AME_indirect_se = ind_ame_se,
    AME_indirect_lo = ind_ame - 1.96 * ind_ame_se, AME_indirect_hi = ind_ame + 1.96 * ind_ame_se,
    P0 = p0, P1_total = p1_total, delta_total = delta_total,
    delta_direct = delta_direct, delta_indirect = delta_indirect,
    delta_total_perSD = delta_total_sd, delta_indirect_perSD = delta_ind_sd,
    stringsAsFactors = FALSE
  )
}

log("===== 边际效应（4 模型，svyglm probit 每模型约 3-4 分钟，总约 25 分钟）=====")
res <- rbind(
  run("somatic_high",   COV_BASE, "somatic_noBMI"),
  run("somatic_high",   COV_BMI,  "somatic_BMI"),
  run("cognitive_high", COV_BASE, "cognitive_noBMI"),
  run("cognitive_high", COV_BMI,  "cognitive_BMI")
)
data.table::fwrite(res, file.path(RES, "R2_marginal_effects.csv"))
log("边际效应已保存到 %s", file.path(RES, "R2_marginal_effects.csv"))
log("========== 93 完成 ==========")
