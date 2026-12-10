# =============================================================================
# 94_ame_bootstrap.R — AME 间接效应的 bootstrap 置信区间（回应"缺 bootstrap CI"）
# 论文: PSY-D-26-02386 (R2)
#
# bootstrap 方案（survey 复杂抽样下 Rao–Wu rescaling）:
#   按 stratum 内对 PSU 做 with-replacement 重抽样，同一 PSU 被抽中 k 次
#   → 该 PSU 内观测权重 × k。
#
# 实测单次拟合: probit svyglm(m_out)=95s, (m_tot)=28.6s → 单次 bootstrap ≈124s。
# 平铺并行: 4 模型 × NB=200 = 800 任务，32 核并行 ≈ 52 分钟。
#
# 输入: /root/autodl-tmp/nhanes/nhanes_merged_analysis_17param.rds (N=24,019)
# 输出: /root/autodl-tmp/results/R2_ame_bootstrap.csv
# =============================================================================

# 关键：限制 BLAS 单线程，避免 mclapply 32 worker × svyglm 内部 32 核 BLAS 线程爆炸（上次 OOM 元凶）
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(survey); library(parallel) })
options(survey.lonely.psu = "adjust")
OUT <- "/root/autodl-tmp/nhanes"; RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }

NB <- 200          # bootstrap 次数（文献下限；124s/次 × 800 任务 ÷ 32 核 ≈ 52min）
NCORE <- 32        # 平铺并行核数（内存 755Gi，32 核峰值安全）

df <- readRDS(file.path(OUT, "nhanes_merged_analysis_17param.rds"))
log("分析样本 N=%d", nrow(df))
df$race_num      <- as.numeric(as.character(df$RIDRETH1))
df$education_num <- as.numeric(as.character(df$DMDEDUC2))
df$cycle_num     <- as.numeric(factor(df$cycle))
df$id <- seq_len(nrow(df))
row.names(df) <- as.character(df$id)

COV_BASE <- c("RIDAGEYR","sex","race_num","education_num","smoker","drinker","cycle_num")
COV_BMI  <- c(COV_BASE, "BMXBMI")

# ---------- AME 点估计（口径与 93_marginal_effects.R 完全一致）----------
indirect_ame <- function(dsub, outcome, covs) {
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight,
                   data = dsub, nest = TRUE)
  cov_str <- paste(covs, collapse = " + ")
  m_out <- svyglm(as.formula(sprintf("%s ~ log_crp + DII + %s", outcome, cov_str)),
                  design = des, family = binomial(link = "probit"))
  m_tot <- svyglm(as.formula(sprintf("%s ~ DII + %s", outcome, cov_str)),
                  design = des, family = binomial(link = "probit"))
  ame <- function(m) {
    b <- coef(m); beta <- b["DII"]
    eta <- as.numeric(predict(m, type = "link"))
    mf <- model.frame(m); rn <- row.names(mf)
    w <- dsub$weight[match(rn, row.names(dsub))]
    X <- model.matrix(m); cn <- names(b); X <- X[, cn, drop = FALSE]
    phi <- dnorm(eta)
    weighted.mean(beta * phi, w)
  }
  ame(m_tot) - ame(m_out)
}

# ---------- 预计算 stratum→行索引 映射（bootstrap 循环外只算一次）----------
strata_idx <- split(seq_len(nrow(df)), df$SDMVSTRA)
psu_of     <- df$SDMVPSU

# ---------- 单次 bootstrap ----------
boot_once <- function(seed, outcome, covs) {
  set.seed(seed)
  mult <- rep(1L, nrow(df)); keep <- rep(FALSE, nrow(df))
  for (rows in strata_idx) {
    psus <- unique(psu_of[rows])
    nh   <- length(psus)
    draw <- sample(psus, size = nh, replace = TRUE)
    for (p in psus) {
      k <- sum(draw == p)
      if (k > 0) {
        sel <- rows[psu_of[rows] == p]
        mult[sel] <- k; keep[sel] <- TRUE
      }
    }
  }
  d2 <- df[keep, , drop = FALSE]
  d2$weight <- d2$weight * mult[keep]
  row.names(d2) <- as.character(d2$id)
  indirect_ame(d2, outcome, covs)
}

# ---------- 4 模型定义 ----------
models <- list(
  list("somatic_high",   COV_BASE, "somatic_noBMI"),
  list("somatic_high",   COV_BMI,  "somatic_BMI"),
  list("cognitive_high", COV_BASE, "cognitive_noBMI"),
  list("cognitive_high", COV_BMI,  "cognitive_BMI")
)

# ---------- 点估计（串行，4 × ~124s ≈ 8min）----------
log("===== 点估计（4 模型串行）=====")
pts <- sapply(models, function(mm) indirect_ame(df, mm[[1]], mm[[2]]))
names(pts) <- sapply(models, function(mm) mm[[3]])
log("点估计: %s", paste(sprintf("%s=%.6f", names(pts), pts), collapse = "  "))

# ---------- 平铺并行 bootstrap ----------
tasks <- expand.grid(mi = seq_along(models), b = 1:NB)
log("===== bootstrap：%d 任务（%d 模型 × %d 次），%d 核并行 =====",
    nrow(tasks), length(models), NB, NCORE)

results <- mclapply(seq_len(nrow(tasks)), function(k) {
  mi <- tasks$mi[k]; b <- tasks$b[k]
  mm <- models[[mi]]
  v <- tryCatch(boot_once(mi * 1000 + b, mm[[1]], mm[[2]]),
                error = function(e) NA_real_)
  c(mi = mi, v = v)
}, mc.cores = NCORE)
results <- do.call(rbind, results)
log("bootstrap 全部完成，共 %d 个结果", nrow(results))

# ---------- 汇总 ----------
out <- lapply(seq_along(models), function(mi) {
  vals <- results[results[, 1] == mi, 2]
  vals <- vals[!is.na(vals)]
  ci <- quantile(vals, c(0.025, 0.975), na.rm = TRUE)
  data.frame(
    label = models[[mi]][[3]], AME_indirect = pts[mi], n_boot = length(vals),
    boot_lo = as.numeric(ci[1]), boot_hi = as.numeric(ci[2]), boot_se = sd(vals),
    stringsAsFactors = FALSE
  )
})
out <- do.call(rbind, out)
write.csv(out, file.path(RES, "R2_ame_bootstrap.csv"), row.names = FALSE)
log("bootstrap 结果已保存到 %s", file.path(RES, "R2_ame_bootstrap.csv"))
log("========== 94 完成 ==========")
print(out)
