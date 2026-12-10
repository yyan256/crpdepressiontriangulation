# Dietary inflammatory potential, C-reactive protein, and depression

Analysis code for the manuscript:

> **Dietary inflammatory potential, C-reactive protein, and depression: triangulation of NHANES observational mediation and Mendelian randomization**
> *Psychiatry Research*, manuscript PSY-D-26-02386

This repository contains the code used to reproduce all analyses reported in the revised manuscript. The study combines (i) cross-sectional mediation analyses of the Dietary Inflammatory Index (DII), high-sensitivity C-reactive protein (hs-CRP), and depressive symptoms in NHANES, and (ii) two-sample Mendelian randomization (MR) analyses of CRP, MDD, and related exposures.

---

## Repository structure

```
.
├── env/                      # Environment setup
│   ├── env_setup.sh          # One-shot install (system deps + R + Python)
│   └── setup_R_packages.R    # Robust R-package installer (multi-mirror)
├── data_download/            # Reference panel & GWAS summary statistics
│   ├── download_ref_panel.sh # plink2 binary + 1000 Genomes EUR panel
│   ├── download_gwas_vcf.sh  # Download GWAS VCFs from OpenGWAS/MRCIEU
│   └── download_gwas_vcf.R   # R variant of the VCF downloader
├── nhanes_mediation/         # NHANES mediation (observational arm)
│   ├── nhanes_prep.R                # Download + build the 5-cycle analytic sample
│   ├── fix_dii_rebuild.R            # Recompute DII + fix smoker/education/race coding → v2 sample
│   ├── 80_missingness_audit.R       # Missingness counts (Tables S7/S8)
│   ├── 81_covariate_availability_probe.R  # Covariate availability by cycle (Table S6)
│   ├── 82_wbc_nlr_mr.R              # WBC/neutrophil/lymphocyte MR (Table 4)
│   ├── 83_dii_17param_rebuild.R     # 17-parameter DII analytic sample (v3, N=24,019)
│   ├── 84_svyglm_probit_mediation_17param.R  # MAIN: survey svyglm probit mediation
│   ├── 85_svyglm_probit_final.R     # Final main-results table (Table 2)
│   ├── 86_confounder_sensitivity.R  # Confounder sensitivity (Table S9)
│   ├── 90_wbc_clump_fix.R           # Fix blood-cell clump parsing (Table S5)
│   ├── 91_preg_exclusion_sensitivity.R  # Pregnancy-exclusion sensitivity (Table S10)
│   ├── 92_vitd_sensitivity.R        # Vitamin-D step-1 sensitivity (Table S5)
│   ├── 93_marginal_effects.R        # Indirect-effect AME (delta method)
│   ├── 94_ame_bootstrap.R           # AME bootstrap CI (Rao–Wu PSU rescaling; Table 2)
│   ├── 95_mi_sensitivity.R          # Multiple-imputation sensitivity (mice, Rubin; Table S14)
│   ├── mediation_main.R             # Original svyglm/lavaan/glmnet mediation
│   ├── mediation_lavaan_wlsmv.R     # lavaan WLSMV (probit) reproducibility check
│   ├── mediation_delta_ci.R         # Delta-method 95% CIs (sandwich vcov)
│   └── mediation_sensitivity_continuous.R  # Continuous / total-PHQ-9 / PHQ-9≥10
└── mr_analysis/              # Two-sample MR (genetic arm)
    ├── mr_main.R                    # Forward CRP→MDD and reverse MDD→CRP
    ├── mr_il6r_drug_target.R        # IL6R cis drug-target MR
    ├── mr_two_step_mediation.R      # Two-step MR (nutrient → CRP → MDD)
    └── mr_report_table.R            # Full STROBE-MR reporting battery (R1-9)
instruments/                 # Complete instrument lists (versioned; see below)
    ├── instruments_CRP_to_MDD.csv
    ├── instruments_MDD_to_CRP.csv
    ├── instruments_VitD_to_CRP.csv
    ├── instruments_VitD_to_MDD.csv
    └── instruments_IL6R_to_MDD.csv
```

---

## Data sources

All data are publicly available and are **not** stored in this repository.

| Data | Source | Identifier |
|---|---|---|
| NHANES (2005–2018) | [NHANES](https://wwwn.cdc.gov/nchs/nhanes/) via the `nhanesA` R package | 5 cycles with hs-CRP: 2005-2006, 2007-2008, 2009-2010, 2015-2016, 2017-2018 |
| CRP GWAS | [OpenGWAS](https://gwas.mrcieu.ac.uk/) | `ieu-b-35` (Ligthart et al. 2018) |
| MDD GWAS | OpenGWAS | `ieu-b-102` (PGC MDD, Howard et al. 2019) |
| Vitamin D GWAS | OpenGWAS | `ieu-b-4812` |
| Fibre intake GWAS | OpenGWAS | `ukb-b-19085` |
| LD reference | [MRCIEU](https://mrcieu.mrc.ac.uk/) | 1000 Genomes Phase 3, EUR |

Analytic sample (observational arm): **N = 24,019** across the five hs-CRP cycles.

---

## Software requirements

- **R ≥ 4.3** with packages: `nhanesA`, `survey`, `glmnet`, `lavaan`, `MendelianRandomization`, `data.table`, `dplyr`, `tidyr` (installed by `env/setup_R_packages.R`)
- **plink2** (2.0) for LD clumping
- **tabix** for VCF access
- Linux environment (the scripts assume paths under `/root/autodl-tmp/`; adjust `OUT`/`VCFDIR`/`REF` variables at the top of each script if running elsewhere)

---

## Reproduction workflow

**Step 0 — environment**

```bash
bash env/env_setup.sh
```

**Step 1 — reference panel & GWAS data**

```bash
bash data_download/download_ref_panel.sh   # plink2 + 1000G EUR panel
bash data_download/download_gwas_vcf.sh    # CRP, MDD, VitD, fibre GWAS VCFs
```

**Step 2 — NHANES mediation (observational arm)**

```bash
# --- build the 17-parameter analytic sample (v3) ---
Rscript nhanes_mediation/nhanes_prep.R                 # build 5-cycle sample
Rscript nhanes_mediation/fix_dii_rebuild.R             # correct DII + coding → v2
Rscript nhanes_mediation/83_dii_17param_rebuild.R      # 17-param DII → v3 sample (N=24,019)

# --- primary mediation + AME (survey svyglm) ---
Rscript nhanes_mediation/84_svyglm_probit_mediation_17param.R  # main mediation
Rscript nhanes_mediation/85_svyglm_probit_final.R      # Table 2 final
Rscript nhanes_mediation/93_marginal_effects.R         # AME (delta method)
Rscript nhanes_mediation/94_ame_bootstrap.R            # AME bootstrap CI (Rao–Wu)
Rscript nhanes_mediation/95_mi_sensitivity.R           # multiple imputation (mice)

# --- sensitivity & audits ---
Rscript nhanes_mediation/80_missingness_audit.R        # Tables S7/S8
Rscript nhanes_mediation/81_covariate_availability_probe.R  # Table S6
Rscript nhanes_mediation/86_confounder_sensitivity.R   # Table S9
Rscript nhanes_mediation/91_preg_exclusion_sensitivity.R   # Table S10
Rscript nhanes_mediation/92_vitd_sensitivity.R         # Table S5
Rscript nhanes_mediation/mediation_lavaan_wlsmv.R      # lavaan reproducibility
Rscript nhanes_mediation/mediation_delta_ci.R          # delta-method CIs
Rscript nhanes_mediation/mediation_sensitivity_continuous.R  # continuous/total/≥10
```

**Step 3 — two-sample MR (genetic arm)**

```bash
Rscript mr_analysis/mr_main.R                 # forward + reverse MR
Rscript mr_analysis/mr_il6r_drug_target.R     # IL6R drug-target MR
Rscript mr_analysis/mr_two_step_mediation.R   # two-step MR
Rscript mr_analysis/mr_report_table.R         # full STROBE-MR reporting table
```

---

## Key results reproduced by this code

**Observational mediation (DII → hs-CRP → depressive symptom dimensions)**

| Model | Indirect proportion (95% CI) |
|---|---|
| Somatic, without BMI | 15.1% (9.9–20.4) |
| Somatic, with BMI | 7.3% (3.8–10.9) |
| Cognitive, without BMI | 12.9% (5.9–20.0) |
| Cognitive, with BMI | 7.5% (2.5–12.6) |

**Indirect-effect AME (design-based bootstrap, Rao–Wu PSU rescaling, 200 draws)**

| Model | AME (percentage points) | Bootstrap 95% CI |
|---|---|---|
| Somatic, without BMI | 0.250 | 0.202–0.297 |
| Somatic, with BMI | 0.107 | 0.079–0.138 |
| Cognitive, without BMI | 0.123 | 0.088–0.159 |
| Cognitive, with BMI | 0.067 | 0.042–0.093 |

**Multiple-imputation sensitivity (mice, m=10, Rubin pooling)**

| Model | Complete case | MI |
|---|---|---|
| Somatic, without BMI | 15.1% | 12.7% |
| Somatic, with BMI | 7.3% | 6.2% |
| Cognitive, without BMI | 12.9% | 11.5% |
| Cognitive, with BMI | 7.5% | 6.6% |

**Two-sample MR**

| Analysis | Instruments (clump before → after) | Mean F | MR-Egger intercept (p) | Cochran Q (p) | Steiger direction (p) |
|---|---|---|---|---|---|
| CRP → MDD | 3,951 → 54 | 180.4 | 0.0008 (0.538) | 86.8 (0.0024) | correct (0.666) |
| MDD → CRP | 4,613 → 23 | 41.5 | −0.0078 (0.179) | 42.0 (0.0062) | correct (0.021) |
| IL6R → MDD | 117 → 2 | — (2 IVs) | — | — | — |

---

## Complete instrument lists

The full, per-analysis instrument tables (harmonized effect/other alleles, exposure and outcome beta/SE/p, and per-SNP F-statistics) are provided as versioned CSV files in `instruments/`:

| File | Analysis | Harmonized instruments |
|---|---|---|
| `instruments_CRP_to_MDD.csv` | CRP → MDD (forward) | 54 |
| `instruments_MDD_to_CRP.csv` | MDD → CRP (reverse) | 23 |
| `instruments_VitD_to_CRP.csv` | Vitamin D → CRP (two-step, step 1) | 42 |
| `instruments_VitD_to_MDD.csv` | Vitamin D → MDD (total effect) | 94 |
| `instruments_IL6R_to_MDD.csv` | IL6R cis → MDD (drug-target) | 2 |

The fibre-intake GWAS (`ukb-b-19085`) contained no genome-wide significant (p < 5 × 10⁻⁸) variants, so no instrument list is provided for the fibre arm (consistent with the null fibre step reported in the manuscript). All instruments were LD-clumped at r² < 0.001 within 10 Mb using the 1000 Genomes EUR panel.

---

## Methodological notes (added in revision)

**Mediation scale.** The primary mediation results are estimated with the `survey` package (`svyglm`), explicitly specifying the NHANES complex-sampling design — strata (`SDMVSTRA`), PSUs (`SDMVPSU`), and survey weights — so that clustering and stratification enter the standard errors. Path a (DII→log-hs-CRP) is a Gaussian-link `svyglm` and path b / c′ (log-hs-CRP / DII → binary outcome) are probit-link `svyglm`; the indirect effect `a×b` and its proportion `a×b/(a×b+c′)` carry delta-method confidence intervals from the design-based covariance matrices. `lavaan` WLSMV (probit) and `glmnet` ridge-logistic are retained only as **sensitivity** checks.

**AME bootstrap confidence intervals (added in R2).** The absolute indirect effect is expressed on the probability scale as an average marginal effect (AME): `AME_indirect = AME_total − AME_direct`, where each AME is the weighted mean of the probit-scale slope times the normal density (see `94_ame_bootstrap.R`). Because the total and direct AMEs are highly correlated (ρ ≈ 0.99), the delta-method CI (which treats them as independent) overstates the variance; the manuscript therefore reports design-based bootstrap CIs obtained by Rao–Wu PSU rescaling — within each stratum, PSUs are resampled with replacement and each resampled PSU's observation weights are multiplied by its draw count (200 draws).

**Multiple-imputation sensitivity (added in R2).** The primary analysis uses complete cases (N = 24,019). `95_mi_sensitivity.R` imputes missing `log_crp`, PHQ-9 items, `smoker`, `drinker`, `BMXBMI`, and `education` with `mice` (m = 10, predictive mean matching for continuous/ordinal, logistic regression for binary), re-fits the four mediation models on each imputed set, and pools the indirect effect and proportion with Rubin's rules. The pooled proportions (12.7% / 6.2% / 11.5% / 6.6%) are close to the complete-case values, confirming robustness to item non-response.

**Variable coding (fixed in this revision).** The analytic sample defines *current smoker* from SMQ020 (≥100 cigarettes in lifetime) **and** SMQ040 (now smokes every day/some days): never-smoked (SMQ020 = 2) → 0; current (SMQ040 ∈ {1,2}) → 1; former (SMQ040 = 3) → 0. Education uses the correct DMDEDUC2 mapping (<High school = 1,2; High school graduate = 3; >High school = 4,5). Race is collapsed to 4 categories (Hispanic = Mexican American + Other Hispanic). Vitamin E in the DII uses `DR1TATOC` (not `DR1TVE`).

**IL6R Wald-ratio p-values.** In `instruments_IL6R_to_MDD.csv`, the `p_outcome` column is the raw MDD GWAS SNP-outcome p-value; the Wald-ratio p-values reported in the manuscript (Section 3.9) are instead computed as `2·Φ(−|β/SE|)` from the Wald ratio. Both are reproducible from the CSV columns (`beta_outcome`, `se_outcome`, `beta_exposure`).

---

## License

Code is released under the MIT License. Data are governed by their respective original licences (NHANES and OpenGWAS).
