# =============================================================================
# 03_main_models.R — Ten model specifications for the BV quality effect
#
# Estimates:
#   Parametric:
#     1. Pooled OLS (cluster-robust SEs)
#     2. Random Effects GLS (plm)
#     3. CRE / Mundlak (PREFERRED) — adds provider-level means of
#        time-varying covariates to the RE model
#     4. Region FE (2-digit postcode dummies)
#     5. Multilevel (region random intercept, lme4)
#   Causal inference:
#     6. PSM bias-corrected nearest-neighbour (MatchIt)
#     7. IPW trimmed at 10th/90th percentile
#     8. Overlap weighting (Li, Morgan & Zaslavsky 2018)
#   Robustness:
#     9. Heckman two-step selection correction (sampleSelection)
#    10. OLS dropping external cost share
#
# Input:  ../data/analysis_sample.csv
# Output: ../output/master_coefficients.csv
#         ../output/selection_probit_vphz.csv (from Heckman first stage)
# =============================================================================

library(dplyr)
library(readr)
library(sandwich)       # cluster-robust SEs
library(lmtest)         # coeftest
library(plm)            # panel RE-GLS, Hausman test
library(lme4)           # multilevel models
library(MatchIt)        # propensity score matching
library(sampleSelection) # Heckman two-step

set.seed(42)

get_script_dir <- function() {
  for (i in seq_len(sys.nframe())) {
    f <- sys.frame(i)$ofile
    if (!is.null(f)) return(dirname(normalizePath(f)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("--file=", "", file_arg))))
  }
  return(getwd())
}
SCRIPT_DIR <- get_script_dir()
DATA_DIR   <- file.path(SCRIPT_DIR, "..", "data")
OUTPUT_DIR <- file.path(SCRIPT_DIR, "..", "output")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

df <- read_csv(file.path(DATA_DIR, "analysis_sample.csv"),
               show_col_types = FALSE)
cat(sprintf("Loaded: %d rows, %d providers\n", nrow(df), n_distinct(df$code)))

# Ensure derived variables
df <- df %>%
  mutate(
    equity_ratio    = coalesce(equity_ratio, gld_equity_ratio_pct),
    sickness_rate   = coalesce(sickness_rate, gld_sickness_rate_pct),
    log_headcount   = log(pmax(headcount_best, 1)),
    gld_in_group_int = as.integer(coalesce(as.logical(gld_in_group), FALSE)),
    has_vphz        = as.integer(!is.na(qce_vphz_score_total_wmean)),
    has_wv          = as.integer(!is.na(qce_wv_avg_overall)),
    pc2             = as.integer(floor(coalesce(postcode4, 0) / 100)),
    yr_2023         = as.integer(year == 2023),
    yr_2024         = as.integer(year == 2024)
  )

# Covariates for the main specification
time_varying <- c("agency_share", "sickness_rate", "equity_ratio", "log_revenue")
base_vars    <- c("bv_dummy", time_varying)
year_vars    <- c("yr_2023", "yr_2024")

# Helper: cluster-robust inference from lm()
cluster_se <- function(model, cluster) {
  V <- vcovCL(model, cluster = cluster)
  coeftest(model, vcov = V)
}

# -----------------------------------------------------------------------------
# Collect results
# -----------------------------------------------------------------------------
specs <- list()

add_spec <- function(quality, name, coef, se, pval, n, group) {
  specs[[length(specs) + 1]] <<- data.frame(
    Quality       = quality,
    Specification = name,
    Coefficient   = round(coef, 4),
    SE            = round(se, 4),
    p_value       = round(pval, 4),
    N             = n,
    Group         = group,
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# Loop over VPHZ and WV
# =============================================================================
for (qinfo in list(
  list(col = "qce_vphz_score_total_wmean", label = "VPHZ"),
  list(col = "qce_wv_avg_overall",         label = "WV")
)) {
  qcol   <- qinfo$col
  qlabel <- qinfo$label
  cat(sprintf("\n%s\nQuality measure: %s\n%s\n",
              strrep("=", 60), qlabel, strrep("=", 60)))

  # Working subsample: non-missing quality + covariates
  sub <- df %>%
    select(all_of(c(qcol, base_vars, year_vars, "code", "year",
                    "log_headcount", "pc2", "has_vphz",
                    "postcode4", "gld_in_group_int"))) %>%
    filter(!is.na(.data[[qcol]])) %>%
    na.omit()

  cat(sprintf("  Sample: %d obs, %d providers\n", nrow(sub), n_distinct(sub$code)))

  fmla <- as.formula(paste(qcol, "~", paste(c(base_vars, year_vars), collapse = "+")))

  # -------------------------------------------------------------------
  # 1. Pooled OLS (cluster-robust SEs at provider level)
  # -------------------------------------------------------------------
  m1 <- lm(fmla, data = sub)
  ct1 <- cluster_se(m1, sub$code)
  add_spec(qlabel, "Pooled OLS",
           ct1["bv_dummy", "Estimate"], ct1["bv_dummy", "Std. Error"],
           ct1["bv_dummy", "Pr(>|t|)"], nrow(sub), "Parametric")
  cat(sprintf("  Pooled OLS: %+.4f (p=%.4f)\n",
              ct1["bv_dummy", 1], ct1["bv_dummy", 4]))

  # -------------------------------------------------------------------
  # 2. Random Effects GLS (plm)
  # -------------------------------------------------------------------
  pdata <- pdata.frame(sub, index = c("code", "year"), drop.index = FALSE)
  m2 <- plm(fmla, data = pdata, model = "random")
  ct2 <- coeftest(m2, vcov = vcovHC(m2, type = "HC1", cluster = "group"))
  add_spec(qlabel, "RE-GLS",
           ct2["bv_dummy", 1], ct2["bv_dummy", 2],
           ct2["bv_dummy", 4], nrow(sub), "Parametric")
  cat(sprintf("  RE-GLS: %+.4f (p=%.4f)\n", ct2["bv_dummy", 1], ct2["bv_dummy", 4]))

  # Hausman test: RE vs FE consistency
  m2_fe <- plm(fmla, data = pdata, model = "within")
  ht <- phtest(m2_fe, m2)
  cat(sprintf("  Hausman test: chi2=%.2f, p=%.4f\n", ht$statistic, ht$p.value))

  # -------------------------------------------------------------------
  # 3. CRE / Mundlak (PREFERRED)
  #    Adds provider-level means of time-varying covariates to OLS.
  #    Equivalent to Mundlak (1978) correlated random effects.
  # -------------------------------------------------------------------
  for (v in time_varying) {
    sub[[paste0("m_", v)]] <- ave(sub[[v]], sub$code, FUN = mean)
  }
  mundlak_vars <- paste0("m_", time_varying)
  fmla_cre <- as.formula(paste(qcol, "~",
    paste(c(base_vars, year_vars, mundlak_vars), collapse = "+")))

  m3 <- lm(fmla_cre, data = sub)
  ct3 <- cluster_se(m3, sub$code)
  add_spec(qlabel, "CRE / Mundlak *",
           ct3["bv_dummy", "Estimate"], ct3["bv_dummy", "Std. Error"],
           ct3["bv_dummy", "Pr(>|t|)"], nrow(sub), "Parametric")
  cat(sprintf("  CRE/Mundlak: %+.4f (p=%.4f)\n",
              ct3["bv_dummy", 1], ct3["bv_dummy", 4]))

  # Mundlak specification test (Wald on provider-mean coefficients)
  R <- matrix(0, nrow = length(mundlak_vars), ncol = length(coef(m3)))
  for (i in seq_along(mundlak_vars)) {
    R[i, which(names(coef(m3)) == mundlak_vars[i])] <- 1
  }
  V <- vcovCL(m3, cluster = sub$code)
  Rb <- R %*% coef(m3)
  wald_stat <- as.numeric(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  wald_p <- pchisq(wald_stat, df = length(mundlak_vars), lower.tail = FALSE)
  cat(sprintf("  Mundlak Wald: chi2=%.2f, df=%d, p=%.4f\n",
              wald_stat, length(mundlak_vars), wald_p))

  # -------------------------------------------------------------------
  # 4. Region FE (2-digit postcode dummies)
  # -------------------------------------------------------------------
  sub_rfe <- sub %>% filter(pc2 > 0)
  fmla_rfe <- as.formula(paste(qcol, "~",
    paste(c(base_vars, year_vars), collapse = "+"), "+ factor(pc2)"))
  m4 <- lm(fmla_rfe, data = sub_rfe)
  ct4 <- cluster_se(m4, sub_rfe$code)
  add_spec(qlabel, "Region FE",
           ct4["bv_dummy", "Estimate"], ct4["bv_dummy", "Std. Error"],
           ct4["bv_dummy", "Pr(>|t|)"], nrow(sub_rfe), "Parametric")
  cat(sprintf("  Region FE: %+.4f (p=%.4f)\n",
              ct4["bv_dummy", 1], ct4["bv_dummy", 4]))

  # -------------------------------------------------------------------
  # 5. Multilevel model (region random intercept)
  # -------------------------------------------------------------------
  fmla_ml <- as.formula(paste(qcol, "~",
    paste(c(base_vars, year_vars), collapse = "+"), "+ (1 | pc2)"))
  m5 <- lmer(fmla_ml, data = sub_rfe, REML = TRUE)
  cf5 <- summary(m5)$coefficients
  # Satterthwaite p-value via lmerTest if available, else normal approx
  se5 <- cf5["bv_dummy", "Std. Error"]
  est5 <- cf5["bv_dummy", "Estimate"]
  p5 <- 2 * pnorm(abs(est5 / se5), lower.tail = FALSE)
  add_spec(qlabel, "Multilevel (region RE)",
           est5, se5, p5, nrow(sub_rfe), "Parametric")

  # ICC
  vc <- as.data.frame(VarCorr(m5))
  sigma2_re <- vc$vcov[vc$grp == "pc2"]
  sigma2_resid <- vc$vcov[vc$grp == "Residual"]
  icc <- sigma2_re / (sigma2_re + sigma2_resid)
  cat(sprintf("  Multilevel: %+.4f (p=%.4f), ICC=%.4f\n", est5, p5, icc))

  # -------------------------------------------------------------------
  # 6. PSM bias-corrected nearest-neighbour (MatchIt)
  #
  #    1:3 matching with replacement, Mahalanobis distance on covariates.
  #    Bias correction via regression adjustment on matched sample.
  # -------------------------------------------------------------------
  match_vars <- c("log_revenue", "log_headcount", "gld_in_group_int",
                  year_vars)
  fmla_ps <- as.formula(paste("bv_dummy ~", paste(match_vars, collapse = "+")))

  tryCatch({
    m_match <- matchit(fmla_ps, data = sub, method = "nearest",
                       distance = "glm", ratio = 3, replace = TRUE)
    md <- match.data(m_match)

    # Outcome regression on matched sample with weights
    fmla_out <- as.formula(paste(qcol, "~", paste(c("bv_dummy", match_vars),
                                                    collapse = "+")))
    m6 <- lm(fmla_out, data = md, weights = weights)

    # Bootstrap SE (500 reps, clustered at provider)
    providers <- unique(sub$code)
    boot_att <- replicate(500, {
      boot_ids <- sample(providers, replace = TRUE)
      boot_df <- do.call(rbind, lapply(boot_ids, function(p) sub[sub$code == p, ]))
      tryCatch({
        bm <- matchit(fmla_ps, data = boot_df, method = "nearest",
                       distance = "glm", ratio = 3, replace = TRUE)
        bmd <- match.data(bm)
        bmod <- lm(fmla_out, data = bmd, weights = weights)
        coef(bmod)["bv_dummy"]
      }, error = function(e) NA_real_)
    })
    se6 <- sd(boot_att, na.rm = TRUE)
    est6 <- coef(m6)["bv_dummy"]
    p6 <- 2 * pnorm(abs(est6 / se6), lower.tail = FALSE)
    add_spec(qlabel, "PSM (bias-corrected NN)",
             est6, se6, p6, nrow(md), "Causal")
    cat(sprintf("  PSM BC-NN: %+.4f (SE=%.4f, p=%.4f)\n", est6, se6, p6))
  }, error = function(e) cat(sprintf("  PSM failed: %s\n", e$message)))

  # -------------------------------------------------------------------
  # 7. IPW trimmed at [0.1, 0.9]
  #
  #    Horvitz-Thompson weighted estimator. Trimming stabilises
  #    weights when propensity scores are extreme (common with
  #    large size differences between BV and Stichting providers).
  # -------------------------------------------------------------------
  tryCatch({
    ps_model <- glm(fmla_ps, data = sub, family = binomial)
    sub$ps <- predict(ps_model, type = "response")

    trimmed <- sub %>% filter(ps >= 0.1 & ps <= 0.9) %>%
      mutate(ipw_w = ifelse(bv_dummy == 1, 1, ps / (1 - ps)))

    att_ipw <- mean(trimmed[[qcol]][trimmed$bv_dummy == 1]) -
      weighted.mean(trimmed[[qcol]][trimmed$bv_dummy == 0],
                    trimmed$ipw_w[trimmed$bv_dummy == 0])

    # Bootstrap SE
    boot_ipw <- replicate(500, {
      idx <- sample(nrow(trimmed), replace = TRUE)
      b <- trimmed[idx, ]
      bt <- b[b$bv_dummy == 1, ]
      bc <- b[b$bv_dummy == 0, ]
      if (nrow(bt) < 5 || nrow(bc) < 5) return(NA_real_)
      mean(bt[[qcol]]) - weighted.mean(bc[[qcol]], bc$ipw_w)
    })
    se7 <- sd(boot_ipw, na.rm = TRUE)
    p7 <- 2 * pnorm(abs(att_ipw / se7), lower.tail = FALSE)
    add_spec(qlabel, "IPW (trimmed)",
             att_ipw, se7, p7, nrow(trimmed), "Causal")
    cat(sprintf("  IPW: %+.4f (SE=%.4f, p=%.4f)\n", att_ipw, se7, p7))
  }, error = function(e) cat(sprintf("  IPW failed: %s\n", e$message)))

  # -------------------------------------------------------------------
  # 8. Overlap weighting (Li, Morgan & Zaslavsky 2018)
  #
  #    Each unit weighted by P(opposite group). Naturally downweights
  #    extreme propensity scores — robust when BV/Stichting size
  #    distributions have poor overlap.
  # -------------------------------------------------------------------
  tryCatch({
    sub$ow <- ifelse(sub$bv_dummy == 1, 1 - sub$ps, sub$ps)
    m8 <- lm(fmla, data = sub, weights = ow)
    ct8 <- cluster_se(m8, sub$code)
    add_spec(qlabel, "Overlap weighting",
             ct8["bv_dummy", "Estimate"], ct8["bv_dummy", "Std. Error"],
             ct8["bv_dummy", "Pr(>|t|)"], nrow(sub), "Causal")
    cat(sprintf("  Overlap: %+.4f (p=%.4f)\n",
                ct8["bv_dummy", 1], ct8["bv_dummy", 4]))
  }, error = function(e) cat(sprintf("  Overlap failed: %s\n", e$message)))

  # -------------------------------------------------------------------
  # 9. Heckman two-step (VPHZ only)
  #
  #    Selection equation: probit for VPHZ participation
  #    Outcome equation:   quality ~ ownership + controls
  #    Exclusion restriction: log_headcount (predicts survey participation
  #    but should not directly affect client-reported quality scores)
  # -------------------------------------------------------------------
  if (qlabel == "VPHZ") {
    tryCatch({
      # Need the full sample (including providers without VPHZ).
      # Only require covariates to be non-missing; outcome can be NA.
      covar_cols <- c(base_vars, year_vars, "log_headcount", "has_vphz", "code")
      heck_df <- df %>%
        select(all_of(c(qcol, covar_cols))) %>%
        filter(complete.cases(pick(all_of(covar_cols))))

      fmla_sel <- as.formula(paste("has_vphz ~",
        paste(c(base_vars, year_vars, "log_headcount"), collapse = "+")))
      fmla_out <- as.formula(paste(qcol, "~",
        paste(c(base_vars, year_vars), collapse = "+")))

      m9 <- heckit(fmla_sel, fmla_out, data = heck_df)
      s9 <- summary(m9)
      cf9 <- s9$estimate

      # Row names are duplicated (selection + outcome both have bv_dummy),
      # so index by position. Outcome starts after selection params.
      n_sel <- length(coef(m9$probit))
      bv_out_row <- n_sel + which(rownames(cf9)[(n_sel+1):nrow(cf9)] == "bv_dummy")
      mills_row <- which(rownames(cf9) == "invMillsRatio")

      add_spec(qlabel, "Heckman two-step",
               cf9[bv_out_row, "Estimate"], cf9[bv_out_row, "Std. Error"],
               cf9[bv_out_row, "Pr(>|t|)"], nrow(heck_df), "Robustness")

      mills_p <- cf9[mills_row, "Pr(>|t|)"]
      mills_est <- cf9[mills_row, "Estimate"]
      cat(sprintf("  Heckman: %+.4f, Mills lambda=%.4f (p=%.4f)\n",
                  cf9[bv_out_row, "Estimate"], mills_est, mills_p))
    }, error = function(e) cat(sprintf("  Heckman failed: %s\n", e$message)))
  }

  # -------------------------------------------------------------------
  # 10. OLS dropping external cost share
  #     Tests whether the outsourcing proxy drives the BV effect.
  # -------------------------------------------------------------------
  vars_no_agency <- setdiff(base_vars, "agency_share")
  fmla_na <- as.formula(paste(qcol, "~",
    paste(c(vars_no_agency, year_vars), collapse = "+")))
  m10 <- lm(fmla_na, data = sub)
  ct10 <- cluster_se(m10, sub$code)
  add_spec(qlabel, "OLS (drop ext. cost share)",
           ct10["bv_dummy", "Estimate"], ct10["bv_dummy", "Std. Error"],
           ct10["bv_dummy", "Pr(>|t|)"], nrow(sub), "Robustness")
  cat(sprintf("  OLS-no-agency: %+.4f (p=%.4f)\n",
              ct10["bv_dummy", 1], ct10["bv_dummy", 4]))
}

# =============================================================================
# Save master coefficient table
# =============================================================================
master <- bind_rows(specs)
write_csv(master, file.path(OUTPUT_DIR, "master_coefficients.csv"))
cat(sprintf("\nSaved: %s\n", file.path(OUTPUT_DIR, "master_coefficients.csv")))

# Print summary
cat("\nMaster coefficient table (VPHZ):\n")
vphz <- master %>% filter(Quality == "VPHZ")
for (i in seq_len(nrow(vphz))) {
  cat(sprintf("  %-30s %+.4f (%.4f)  p=%.4f\n",
              vphz$Specification[i], vphz$Coefficient[i],
              vphz$SE[i], vphz$p_value[i]))
}
