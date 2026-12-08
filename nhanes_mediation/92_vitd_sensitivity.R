# =============================================================================
# 92_vitd_sensitivity.R — 补 VitD→CRP step1 的 F/Q/Egger 敏感性统计
# 论文: PSY-D-26-02386 (R2)
# 背景: 20轮评审第16轮指出 VitD→CRP 步骤只报 β/CI，缺 F/Cochran Q/Egger 截距。
# 输入: /root/autodl-tmp/results/instruments/instruments_VitD_to_CRP.csv (42 IVs)
# 输出: results/R2_vitd_step1_sensitivity.csv
# 用法: Rscript 92_vitd_sensitivity.R
# =============================================================================

suppressPackageStartupMessages({ library(data.table); library(MendelianRandomization) })
RES <- "/root/autodl-tmp/results"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
log <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n"); flush(stdout()) }

dat <- fread(file.path(RES, "instruments", "instruments_VitD_to_CRP.csv"))
log("VitD→CRP 工具变量 N=%d", nrow(dat))

bx <- dat$beta_exposure; bxse <- dat$se_exposure
by <- dat$beta_outcome; byse <- dat$se_outcome

# F 统计
F_mean <- mean((bx/bxse)^2)
F_min  <- min((bx/bxse)^2)

# IVW + Q + Egger
inp <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse)
ivw <- mr_ivw(inp, model = "default")
Q <- ivw$Heter.Stat[1]; Q_df <- nrow(dat) - 1
Q_p <- pchisq(Q, df = Q_df, lower.tail = FALSE)

egg <- mr_egger(inp)
egger_b <- egg$Estimate; egger_p <- egg$Pvalue.Est
egger_int <- egg$Intercept; egger_intp <- egg$Pvalue.Int

wm <- mr_median(inp, weighting = "weighted")
wm_b <- wm$Estimate; wm_p <- wm$Pvalue

log("IVW b=%.4f (%.4f, %.4f) p=%.3g", ivw$Estimate, ivw$CILower, ivw$CIUpper, ivw$Pvalue)
log("F: mean=%.1f min=%.1f", F_mean, F_min)
log("Cochran Q=%.2f (df=%d) p=%.4g", Q, Q_df, Q_p)
log("MR-Egger: b=%.4f p=%.3g; intercept=%.4f p=%.3g", egger_b, egger_p, egger_int, egger_intp)
log("Weighted median: b=%.4f p=%.3g", wm_b, wm_p)

out <- data.frame(
  analysis = "VitD_to_CRP_step1",
  exposure = "ieu-b-4812", outcome = "ieu-b-35",
  n_iv = nrow(dat),
  ivw_beta = ivw$Estimate, ivw_se = ivw$StdError,
  ivw_lo = ivw$CILower, ivw_hi = ivw$CIUpper, ivw_p = ivw$Pvalue,
  F_mean = F_mean, F_min = F_min,
  cochran_q = Q, cochran_q_df = Q_df, cochran_q_p = Q_p,
  egger_beta = egger_b, egger_p = egger_p,
  egger_intercept = egger_int, egger_intercept_p = egger_intp,
  wm_beta = wm_b, wm_p = wm_p,
  stringsAsFactors = FALSE
)
fwrite(out, file.path(RES, "R2_vitd_step1_sensitivity.csv"))
log("已保存 R2_vitd_step1_sensitivity.csv")
print(out)
log("========== 92 完成 ==========")
