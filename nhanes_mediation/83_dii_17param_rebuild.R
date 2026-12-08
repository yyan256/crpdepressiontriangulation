# =============================================================================
# 83_dii_17param_rebuild.R — 修复 DII 字段名 bug，重算 17 参数 DII
# 论文: PSY-D-26-02386 (R2)
# 问题: 20_nhanes_prep.R 的 dii_ref 把反式脂肪写成 DR1TTRF(应为 DR1TFA)、
#       维生素E写成 DR1TVE(应为 DR1TATOC)，导致这两个真实可得参数被静默跳过，
#       DII 实际只用 15 参数计算，而正文/Table S4 声称 17。
# 目标:
#   (1) 从各周期 DR1TOT 重新下载，提取 DR1TFA + DR1TATOC，按 SEQN 补回 full.rds；
#   (2) 用 17 参数参考表重算 DII；
#   (3) 重建分析样本，对比 15 vs 17 参数下的样本量与 DII 分布；
#   (4) 保存 17 参数分析样本供主模型重跑。
# 输入: /root/autodl-tmp/nhanes/nhanes_merged_full.rds (28,957 行)
# 输出: /root/autodl-tmp/nhanes/nhanes_merged_17param.rds
#       /root/autodl-tmp/nhanes/dii_15vs17_compare.csv
# 用法: Rscript 83_dii_17param_rebuild.R
# =============================================================================

suppressPackageStartupMessages({
  library(nhanesA)
  library(dplyr)
  library(data.table)
})

log <- function(...) {
  args <- list(...)
  msg <- if (length(args) > 1) do.call(sprintf, args) else args[[1]]
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), msg, "\n", sep = "")
}

to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
OUT <- "/root/autodl-tmp/nhanes"

# ---- 1. 读 full.rds ----
df <- as.data.table(readRDS(file.path(OUT, "nhanes_merged_full.rds")))
log("full.rds N = %d", nrow(df))

# ---- 2. 下载各周期 DR1TOT，提取 DR1TFA + DR1TATOC ----
cycles <- data.frame(
  cyc = c("2005-2006","2007-2008","2009-2010","2015-2016","2017-2018"),
  pfx = c("D","E","F","I","J"), stringsAsFactors = FALSE)

safe <- function(tbl, max_try = 5) {
  out <- NULL
  for (k in seq_len(max_try)) {
    out <- tryCatch(as.data.frame(nhanes(tbl, translated = FALSE)), error = function(e) NULL)
    if (!is.null(out) && nrow(out) > 0) return(out)
    Sys.sleep(2)
  }
  NULL
}

extra <- list()
for (i in seq_len(nrow(cycles))) {
  pfx <- cycles$pfx[i]
  dr1 <- safe(paste0("DR1TOT_", pfx))
  if (is.null(dr1)) { log("  [警告] %s DR1TOT 下载失败", cycles$cyc[i]); next }
  vars <- intersect(c("SEQN", "DR1TFA", "DR1TATOC"), names(dr1))
  log("  周期 %s: DR1TFA=%s DR1TATOC=%s",
      cycles$cyc[i], "DR1TFA" %in% names(dr1), "DR1TATOC" %in% names(dr1))
  extra[[length(extra) + 1]] <- dr1[, vars, drop = FALSE]
}
extra_df <- bind_rows(extra)
extra_df <- as.data.table(extra_df)
log("合并 DR1TFA/DR1TATOC 共 %d 行", nrow(extra_df))

# 数值化
extra_df[, DR1TFA := to_num(DR1TFA)]
extra_df[, DR1TATOC := to_num(DR1TATOC)]

# 按 SEQN 去重（DR1TOT 应唯一，但保险）
extra_df <- extra_df[!duplicated(SEQN)]

# ---- 3. merge 回 full.rds ----
df <- merge(df, extra_df, by = "SEQN", all.x = TRUE)
log("merge 后 N = %d；DR1TFA 非缺失 %d，DR1TATOC 非缺失 %d",
    nrow(df), sum(!is.na(df$DR1TFA)), sum(!is.na(df$DR1TATOC)))

# ---- 4. 17 参数 DII 参考表（修正字段名）----
dii_ref <- data.frame(
  param  = c("energy","protein","total_fat","sat_fat","trans_fat","cholesterol",
             "carbohydrate","fiber","vit_b6","vit_b12","vit_c","vit_d","vit_e",
             "iron","magnesium","zinc","alcohol"),
  var    = c("DR1TKCAL","DR1TPROT","DR1TTFAT","DR1TSFAT","DR1TFA","DR1TCHOL",
             "DR1TCARB","DR1TFIBE","DR1TVB6","DR1TVB12","DR1TVC","DR1TVD","DR1TATOC",
             "DR1TIRON","DR1TMAGN","DR1TZINC","DR1TALCO"),
  effect = c( 0.180, 0.021, 0.298, 0.373, 0.229, 0.110,
              0.097,-0.663,-0.365, 0.106,-0.424,-0.446,-0.419,
              0.032,-0.484,-0.313,-0.278),
  mean   = c(2056, 79.4, 71.4, 28.6, 3.15, 279.4,
             272.2, 18.8, 1.47, 5.15, 118.2, 6.26, 8.73,
             13.35, 310.1, 9.84, 13.98),
  sd     = c(338, 13.9, 19.4, 8.0, 3.75, 51.2,
             40.0, 4.9, 0.74, 2.70, 43.46, 2.21, 1.49,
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
  attr(dii, "n_used") <- n_used
  dii
}

# 实际可用的参数列数
avail <- intersect(dii_ref$var, names(df))
log("17 参数中实际存在的列数 = %d：%s", length(avail), paste(avail, collapse = ", "))

# ---- 5. 重算 DII ----
df$DII_17 <- calc_dii(df)
log("17 参数 DII：非缺失 %d，mean=%.3f sd=%.3f",
    sum(!is.na(df$DII_17)), mean(df$DII_17, na.rm = TRUE), sd(df$DII_17, na.rm = TRUE))
log("15 参数 DII（full.rds 原 DII 列）：非缺失 %d，mean=%.3f sd=%.3f",
    sum(!is.na(df$DII)), mean(df$DII, na.rm = TRUE), sd(df$DII, na.rm = TRUE))

# ---- 6. 对比 15 vs 17 参数下的流程数字 ----
cmp <- data.frame(
  metric = c("成年+DII非缺失", "完整分析样本(非缺DII+CRP+PHQ9+权重)"),
  n_15param = c(
    sum(!is.na(df$RIDAGEYR) & df$RIDAGEYR >= 18 & !is.na(df$DII)),
    sum(!is.na(df$RIDAGEYR) & df$RIDAGEYR >= 18 & !is.na(df$DII) &
          !is.na(df$crp_mgL) & !is.na(df$phq9_total) &
          !is.na(df$weight) & !is.na(df$SDMVPSU) & !is.na(df$SDMVSTRA))
  ),
  n_17param = c(
    sum(!is.na(df$RIDAGEYR) & df$RIDAGEYR >= 18 & !is.na(df$DII_17)),
    sum(!is.na(df$RIDAGEYR) & df$RIDAGEYR >= 18 & !is.na(df$DII_17) &
          !is.na(df$crp_mgL) & !is.na(df$phq9_total) &
          !is.na(df$weight) & !is.na(df$SDMVPSU) & !is.na(df$SDMVSTRA))
  )
)
fwrite(cmp, file.path(OUT, "dii_15vs17_compare.csv"))
log("15 vs 17 参数流程对比:\n%s", paste(capture.output(print(cmp)), collapse = "\n"))

# ---- 7. 保存 17 参数版完整数据（供主模型重跑）----
df$DII <- df$DII_17   # 用 17 参数 DII 覆盖，后续主模型脚本无需改动
df$DII_17 <- NULL
saveRDS(df, file.path(OUT, "nhanes_merged_17param_full.rds"))
log("已保存 nhanes_merged_17param_full.rds (N=%d)", nrow(df))

# 重建分析样本（与 fix_dii_rebuild.R 同一筛选）
df2 <- df[!is.na(df$DII) & !is.na(df$crp_mgL) & !is.na(df$phq9_total) &
            !is.na(df$weight) & !is.na(df$SDMVPSU) & !is.na(df$SDMVSTRA) &
            !is.na(df$RIDAGEYR) & df$RIDAGEYR >= 18]
saveRDS(df2, file.path(OUT, "nhanes_merged_analysis_17param.rds"))
log("17 参数分析样本 N = %d，按周期:", nrow(df2))
print(table(df2$cycle, useNA = "ifany"))

log("========== 83_dii_17param_rebuild 完成 ==========")
