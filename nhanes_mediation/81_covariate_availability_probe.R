# =============================================================================
# 81_covariate_availability_probe.R — R2 回应 R1-#2：混杂变量可得性探查
# 论文: PSY-D-26-02386 (R2)
# 目标: 对审稿人点名的潜在混杂变量，逐周期探查 NHANES 字段可得性，
#       输出一张"变量 / NHANES 字段 / 五周期可得性 / 可否和谐"探查表，
#       作为 P0-2 补充表（Covariate availability and inclusion decisions）的数据底稿。
# 环境: AutoDL Linux；依赖 nhanesA（联网下载 codebook/数据）
# 用法: Rscript 81_covariate_availability_probe.R
# 预计: 每个变量每周期下载 XPT，约 20–40 分钟
# =============================================================================

suppressPackageStartupMessages({
  library(nhanesA)
  library(data.table)
  library(dplyr)
})

log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n")

cycles <- data.frame(
  cyc = c("2005-2006","2007-2008","2009-2010","2015-2016","2017-2018"),
  pfx = c("D","E","F","I","J"),
  stringsAsFactors = FALSE
)

# 探查清单: 组名 / 文件前缀(按周期) / 候选字段 / 说明
probes <- list(
  # 妊娠：RIDEXPRG（20-44 岁女性），DEMO 文件
  list(group="Pregnancy", file="DEMO", vars=c("RIDEXPRG"),
       note="Pregnancy status at exam; females 20-44 only"),
  # 糖尿病/代谢病：DIQ010（糖尿病诊断）+ MCQ160 系列心血管
  list(group="Diabetes", file="DIQ", vars=c("DIQ010"),
       note="Diagnosed diabetes (yes/no/borderline)"),
  list(group="CHD/CHF", file="MCQ", vars=c("MCQ160B","MCQ160C"),
       note="CHF (B), CHD (C) ever told"),
  list(group="Stroke", file="MCQ", vars=c("MCQ160F"),
       note="Stroke ever told"),
  # 主要炎症/自身免疫病：MCQ160A(关节炎)、MCQ160E(COPD)、
  #   类风湿等在 MCQ 后期周期有 MCQ160L? 探查实际字段
  list(group="Arthritis", file="MCQ", vars=c("MCQ160A","MCQ195","MCQ196"),
       note="Arthritis ever told; MCQ195/196 (RA/gout) availability varies by cycle"),
  list(group="COPD", file="MCQ", vars=c("MCQ160E"),
       note="Emphysema/COPD ever told"),
  list(group="Cancer", file="MCQ", vars=c("MCQ220"),
       note="Cancer/malignancy ever told"),
  list(group="Liver", file="MCQ", vars=c("MCQ160L","MCQ170K"),
       note="Liver condition (L) / gallbladder (K); availability varies"),
  list(group="Thyroid", file="MCQ", vars=c("MCQ160M"),
       note="Thyroid problem ever told; availability varies"),
  # 药物：RXQ_RX 处方药文件（RXDDRGID + RXQSEEN），需要按药名匹配
  list(group="Rx-prescriptions", file="RXQ_RX", vars=c("RXDDRGID","RXDDAYS","RXDCOUNT"),
       note="Prescription medications in past 30 days; match antidepressants / corticosteroids / NSAIDs by RXDDRGID"),
  # 抗抑郁药使用：直接字段仅 CDC 自带分类缺失，需要匹配；探查文件存在性
  list(group="Food insecurity", file="FSQ", vars=c("FSDHH"),
       note="Household food security category (0-10 raw, 1-4 cat); availability varies by cycle"),
  list(group="Food insecurity (FSDD)", file="FSQ", vars=c("FSDD"),
       note="Alternative household food security variable in early cycles"),
  # CRP > 10 敏感性（已有）；WBC 与分类白细胞（Mediator 备选，确认可得）
  list(group="WBC", file="CBC", vars=c("LBXWBCSI","LBXNE","LBXLY"),
       note="WBC count and differential for NLR construction"),
  # 急性感染探查：发烧/感染自报（WHQ/HSQ）
  list(group="Acute infection", file="HSQ", vars=c("HSD010"),
       note="Self-rated health only; NHANES has no direct acute-infection field — document as unavailable")
)

res <- list()
for (cy in seq_len(nrow(cycles))) {
  pfx <- cycles$pfx[cy]
  for (pr in probes) {
    fname <- paste0(pr$file, "_", pfx)
    entry <- data.frame(group = pr$group, cycle = cycles$cyc[cy],
                        file = fname, vars = paste(pr$vars, collapse = "/"),
                        available = NA, found_vars = "", note = pr$note)
    tryCatch({
      d <- nhanes(fname)
      found <- intersect(pr$vars, names(d))
      entry$available <- length(found) > 0
      entry$found_vars <- paste(found, collapse = ",")
    }, error = function(e) {
      entry$available <<- FALSE
      entry$note <<- paste(pr$note, "| ERROR:", conditionMessage(e))
    })
    res[[length(res) + 1]] <- entry
  }
  log("周期 %s 探查完成", cycles$cyc[cy])
}

out <- rbindlist(res, fill = TRUE)
setorder(out, group, cycle)
fwrite(out, "/root/autodl-tmp/nhanes/covariate_availability.csv")

# 汇总可和谐性：某变量在全部 5 周期均存在 → 可和谐；否则标注
summ <- out[, .(n_cycles_avail = sum(available, na.rm = TRUE),
                harmonizable_5cyc = all(available, na.rm = TRUE),
                found_fields = paste(unique(found_vars[found_vars != ""]), collapse = " | ")),
            by = .(group, vars)]
fwrite(summ, "/root/autodl-tmp/nhanes/covariate_availability_summary.csv")
log("汇总:\n%s", paste(capture.output(print(summ)), collapse = "\n"))
log("========== 81_covariate_availability_probe 完成 ==========")
