# =============================================================================
# 82_wbc_nlr_mr.R — R2 修复 Table 4 出处问题：WBC / 中性粒 / 淋巴 → MDD de novo MR
# 论文: PSY-D-26-02386 (R2)
# 背景: 原稿 Table 4 的 WBC→MDD / NLR→MDD MR 数值标 "cited from literature"，
#       但出处不可核实（原稿即占位符）。R2 改为 de novo 重跑。
#   WBC        -> MDD:  ieu-b-30 (Astle 2016 blood cell consortium, N=563,946)
#   Neutrophil -> MDD:  ieu-b-34
#   Lymphocyte -> MDD:  ieu-b-32
#   Outcome MDD:        ieu-b-102
# 复用 10_mr_main.R 的同套栈（ieugwasr + plink2 clump + MendelianRandomization）
# 输出: /root/autodl-tmp/Triangulation_Paper2/results/R2_wbc_nlr_mr_summary.csv
# 用法: Rscript 82_wbc_nlr_mr.R
# =============================================================================

suppressPackageStartupMessages({
  library(ieugwasr)
  library(MendelianRandomization)
  library(MRPRESSO)
  library(data.table)
})

OUTDIR  <- "/root/autodl-tmp/Triangulation_Paper2"
RESULTS <- file.path(OUTDIR, "results")
PLINK2  <- "/root/autodl-tmp/ref/plink2"
BFILE   <- "/root/autodl-tmp/ref/1kg.v3/EUR"
CLUMP_R2 <- 0.001
CLUMP_KB <- 10000
PVAL_GWS <- 5e-8
dir.create(RESULTS, showWarnings = FALSE, recursive = TRUE)

log <- function(...) {
  args <- list(...)
  msg <- if (length(args) > 1) do.call(sprintf, args) else args[[1]]
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), msg, "\n", sep = "")
}

pick <- function(df, candidates, default = NA_real_) {
  for (cc in candidates) {
    if (!is.null(df) && cc %in% names(df)) return(df[[cc]])
  }
  rep(default, nrow(df))
}

get_tophits <- function(gwas_id) {
  d <- tryCatch(tophits(gwas_id, pval = PVAL_GWS), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  out <- data.frame(
    rsid     = pick(d, c("rsid"), NA_character_),
    chr      = as.character(pick(d, c("chr", "chromosome"), NA_character_)),
    position = as.numeric(pick(d, c("position", "pos", "bp"), NA_real_)),
    beta     = as.numeric(pick(d, c("beta"), NA_real_)),
    se       = as.numeric(pick(d, c("se"), NA_real_)),
    p        = as.numeric(pick(d, c("p", "pval"), NA_real_)),
    ea       = pick(d, c("ea", "effect_allele"), NA_character_),
    nea      = pick(d, c("nea", "other_allele", "non_effect_allele"), NA_character_),
    eaf      = as.numeric(pick(d, c("eaf", "effect_allele_frequency"), NA_real_)),
    stringsAsFactors = FALSE
  )
  out <- out[!is.na(out$beta) & !is.na(out$se) & !is.na(out$p), ]
  out <- out[out$p < PVAL_GWS, ]
  out <- out[!duplicated(out$rsid), ]
  out
}

ld_clump_plink <- function(dat, analysis_name) {
  if (nrow(dat) <= 1) return(dat)
  bad_rs <- is.na(dat$rsid) | dat$rsid == "" | dat$rsid == "."
  if (any(bad_rs)) dat$rsid[bad_rs] <- paste0(dat$chr[bad_rs], ":", dat$position[bad_rs])
  tmp_in  <- file.path(RESULTS, sprintf("_clump_in_%s.txt", analysis_name))
  tmp_out <- file.path(RESULTS, sprintf("_clump_out_%s", analysis_name))
  fwrite(data.frame(SNP = dat$rsid, P = dat$p), tmp_in, sep = "\t", quote = FALSE)
  cmd <- sprintf("%s --bfile %s --clump %s --clump-p1 %g --clump-p2 %g --clump-r2 %g --clump-kb %d --out %s",
                 PLINK2, BFILE, tmp_in, PVAL_GWS, PVAL_GWS, CLUMP_R2, CLUMP_KB, tmp_out)
  rc <- system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  cf <- paste0(tmp_out, ".clumped")
  if (rc != 0 || !file.exists(cf)) { warning("clump 失败，回退"); return(dat) }
  cl <- fread(cf, header = TRUE, fill = TRUE)
  if ("F" %in% names(cl)) keep <- cl$SNP[cl$F == 1 | cl$F == "1" | is.na(cl$F)] else keep <- cl$SNP
  keep <- keep[!is.na(keep) & keep != ""]
  if (length(keep) == 0) keep <- cl$SNP
  out <- dat[dat$rsid %in% keep, , drop = FALSE]
  if (nrow(out) == 0) out <- dat
  log("  %s: clump %d -> %d", analysis_name, nrow(dat), nrow(out))
  out
}

get_outcome <- function(gwas_id, snps) {
  d <- tryCatch(associations(variants = snps, id = gwas_id), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  data.frame(
    rsid = pick(d, c("rsid", "variant"), NA_character_),
    ea   = pick(d, c("ea", "effect_allele"), NA_character_),
    nea  = pick(d, c("nea", "other_allele", "non_effect_allele"), NA_character_),
    beta = as.numeric(pick(d, c("beta"), NA_real_)),
    se   = as.numeric(pick(d, c("se"), NA_real_)),
    p    = as.numeric(pick(d, c("p", "pval"), NA_real_)),
    eaf  = as.numeric(pick(d, c("eaf", "effect_allele_frequency"), NA_real_)),
    stringsAsFactors = FALSE
  )
}

harmonise <- function(exp_df, out_df) {
  m <- merge(exp_df, out_df, by = "rsid", suffixes = c(".exp", ".out"))
  if (nrow(m) == 0) return(NULL)
  pal <- function(a1, a2) { s <- sort(c(toupper(a1), toupper(a2))); (s[1] == "A" && s[2] == "T") || (s[1] == "C" && s[2] == "G") }
  out <- list()
  for (i in seq_len(nrow(m))) {
    ea_exp <- m$ea.exp[i]; nea_exp <- m$nea.exp[i]
    ea_out <- m$ea.out[i]; nea_out <- m$nea.out[i]
    eaf <- m$eaf.exp[i]
    if (is.na(ea_exp) || is.na(ea_out) || ea_exp == "" || ea_out == "") next
    if (pal(ea_exp, nea_exp) && !is.na(eaf) && eaf > 0.42 && eaf < 0.58) next
    if (ea_exp == ea_out && nea_exp == nea_out) flip <- 1
    else if (ea_exp == nea_out && nea_exp == ea_out) flip <- -1
    else next
    out[[length(out) + 1]] <- data.frame(
      SNP = m$rsid[i], beta.exposure = m$beta.exp[i] * flip,
      se.exposure = m$se.exp[i], beta.outcome = m$beta.out[i],
      se.outcome = m$se.out[i], eaf.exposure = if (flip == -1 && !is.na(eaf)) 1 - eaf else eaf,
      stringsAsFactors = FALSE
    )
  }
  if (length(out) == 0) return(NULL)
  do.call(rbind, out)
}

compute_fstats <- function(beta, se) c(mean_f = mean((beta / se)^2), min_f = min((beta / se)^2))

run_one <- function(name, exp_id, out_id) {
  log("\n=== %s: %s -> %s ===", name, exp_id, out_id)
  exp_all <- get_tophits(exp_id)
  if (is.null(exp_all) || nrow(exp_all) == 0) { log("  [跳过] 无 tophits"); return(NULL) }
  n_before <- nrow(exp_all)
  exp_iv <- ld_clump_plink(exp_all, name)
  snps <- exp_iv$rsid
  out_df <- get_outcome(out_id, snps)
  if (is.null(out_df) || nrow(out_df) == 0) { log("  [跳过] 无结局数据"); return(NULL) }
  dat <- harmonise(exp_iv, out_df)
  if (is.null(dat) || nrow(dat) == 0) { log("  [跳过] harmonize 后空"); return(NULL) }
  n_snp <- nrow(dat)
  bx <- dat$beta.exposure; bxse <- dat$se.exposure
  by <- dat$beta.outcome; byse <- dat$se.outcome
  fs <- compute_fstats(bx, bxse)
  inp <- mr_input(bx = bx, bxse = bxse, by = by, byse = byse)
  ivw <- mr_ivw(inp, model = "default")
  Q <- ivw$Heter.Stat[1]; Q_df <- ivw$Heter.Stat[2]
  Q_p <- if (is.na(Q) || Q_df <= 0) NA else pchisq(Q, df = Q_df, lower.tail = FALSE)
  egger_b <- egger_p <- egger_int <- egger_intp <- NA
  if (n_snp >= 3) {
    egg <- tryCatch(mr_egger(inp), error = function(e) NULL)
    if (!is.null(egg)) { egger_b <- egg$Estimate; egger_p <- egg$Pvalue.Est; egger_int <- egg$Intercept; egger_intp <- egg$Pvalue.Int }
  }
  wm_b <- wm_p <- NA
  if (n_snp >= 3) {
    wm <- tryCatch(mr_median(inp, weighting = "weighted"), error = function(e) NULL)
    if (!is.null(wm)) { wm_b <- wm$Estimate; wm_p <- wm$Pvalue }
  }
  presso_gp <- presso_dp <- NA; presso_ol <- NA_character_
  if (n_snp >= 4) {
    pr <- tryCatch(mr_presso(BetaOutcome = by, BetaExposure = bx, SdOutcome = byse, SdExposure = bxse,
                             OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = dat,
                             NbDistribution = 1000, SignifThreshold = 0.05), error = function(e) NULL)
    if (!is.null(pr)) {
      gp <- tryCatch(pr$`MR-PRESSO results`$`Global Test`$Pvalue, error = function(e) NA)
      dp <- tryCatch(pr$`MR-PRESSO results`$`Distortion Test`$Pvalue, error = function(e) NA)
      ol <- tryCatch(pr$`MR-PRESSO results`$`Outlier Test`$`Outliers`, error = function(e) NA)
      presso_gp <- if (is.null(gp) || length(gp) == 0) NA else gp
      presso_dp <- if (is.null(dp) || length(dp) == 0) NA else dp
      presso_ol <- if (is.null(ol) || length(ol) == 0) "None" else paste(ol, collapse = ";")
    }
  }
  eaf <- dat$eaf.exposure; eaf[is.na(eaf)] <- 0.5
  r2_exp <- sum(2 * eaf * (1 - eaf) * bx^2)
  r2_out <- sum(2 * eaf * (1 - eaf) * by^2)
  steiger <- ifelse(r2_exp > r2_out, "Correct", "Reversed")
  mde <- (qnorm(0.975) + qnorm(0.8)) * ivw$StdError

  log("  IVW b=%.4f (%.4f, %.4f) p=%.3g; F mean=%.1f; Q p=%.3g; Egger p=%.3g; WM p=%.3g",
      ivw$Estimate, ivw$CILower, ivw$CIUpper, ivw$Pvalue, fs["mean_f"], Q_p, egger_p, wm_p)

  data.frame(
    analysis = name, exposure = exp_id, outcome = out_id,
    n_snp = n_snp, n_clump_before = n_before, n_clump_after = nrow(exp_iv),
    ivw_beta = ivw$Estimate, ivw_se = ivw$StdError,
    ivw_ci_lo = ivw$CILower, ivw_ci_hi = ivw$CIUpper, ivw_p = ivw$Pvalue,
    Q = Q, Q_df = Q_df, Q_p = Q_p, mean_f = fs["mean_f"], min_f = fs["min_f"],
    egger_beta = egger_b, egger_p = egger_p, egger_intercept = egger_int, egger_intercept_p = egger_intp,
    wm_beta = wm_b, wm_p = wm_p,
    presso_global_p = presso_gp, presso_dist_p = presso_dp, presso_outliers = presso_ol,
    steiger_r2_exp = r2_exp, steiger_r2_out = r2_out, steiger_direction = steiger,
    mde = mde, stringsAsFactors = FALSE
  )
}

jwt <- Sys.getenv("OPENGWAS_JWT")
if (jwt == "") stop("未读到 OPENGWAS_JWT")

analyses <- list(
  list(name = "WBC_to_MDD",        exp = "ieu-b-30", out = "ieu-b-102"),
  list(name = "Neutrophil_to_MDD", exp = "ieu-b-34", out = "ieu-b-102"),
  list(name = "Lymphocyte_to_MDD", exp = "ieu-b-32", out = "ieu-b-102")
)

res_list <- list()
for (a in analyses) {
  r <- tryCatch(run_one(a$name, a$exp, a$out), error = function(e) {
    log("  [错误] %s: %s", a$name, conditionMessage(e)); NULL
  })
  if (!is.null(r)) res_list[[a$name]] <- r
}

if (length(res_list) > 0) {
  summ <- do.call(rbind, res_list)
  fwrite(summ, file.path(RESULTS, "R2_wbc_nlr_mr_summary.csv"))
  log("\n已保存 R2_wbc_nlr_mr_summary.csv")
  print(summ)
} else {
  log("无任何分析成功")
}
log("========== 82_wbc_nlr_mr 完成 ==========")
