# =============================================================================
# 04_robustness.R — Robustness and sensitivity analyses
#
# 1. E-values (VanderWeele & Ding 2017) — sensitivity to unmeasured confounding
# 2. Oster (2019) bounds — coefficient stability under proportional selection
# 3. Permutation inference (10,000 permutations)
# 4. Leave-one-out influence (54 BV providers)
# 5. Balanced-panel CRE
# 6. Revenue threshold sensitivity
# 7. BV x year interaction (trend test)
# 8. Panel attrition probit (survivorship bias)
#
# Input:  ../data/analysis_sample.csv
# Output: ../output/loo_results.csv
#         ../output/robustness_log.txt
# =============================================================================

library(dplyr)
library(readr)
library(sandwich)
library(lmtest)
library(EValue)   # VanderWeele's E-value package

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

# Ensure derived variables
df <- df %>%
  mutate(
    equity_ratio     = coalesce(equity_ratio, gld_equity_ratio_pct),
    sickness_rate    = coalesce(sickness_rate, gld_sickness_rate_pct),
    log_headcount    = log(pmax(headcount_best, 1)),
    gld_in_group_int = as.integer(coalesce(as.logical(gld_in_group), FALSE)),
    has_vphz         = as.integer(!is.na(qce_vphz_score_total_wmean)),
    pc2              = as.integer(floor(coalesce(postcode4, 0) / 100)),
    yr_2023          = as.integer(year == 2023),
    yr_2024          = as.integer(year == 2024)
  )

base_vars <- c("bv_dummy", "agency_share", "sickness_rate",
               "equity_ratio", "log_revenue")
year_vars <- c("yr_2023", "yr_2024")
time_varying <- c("agency_share", "sickness_rate", "equity_ratio", "log_revenue")

cluster_se <- function(model, cluster) {
  coeftest(model, vcov = vcovCL(model, cluster = cluster))
}

sink(file.path(OUTPUT_DIR, "robustness_log.txt"), split = TRUE)

# =============================================================================
# 1. E-VALUES
# =============================================================================
cat("\n", strrep("=", 60), "\n1. E-VALUES\n", strrep("=", 60), "\n")

for (qinfo in list(
  list(col = "qce_vphz_score_total_wmean", label = "VPHZ"),
  list(col = "qce_wv_avg_overall",         label = "WV")
)) {
  qcol <- qinfo$col; qlabel <- qinfo$label
  sub <- df %>% select(all_of(c(qcol, base_vars, year_vars, "code"))) %>% na.omit()

  fmla <- as.formula(paste(qcol, "~", paste(c(base_vars, year_vars), collapse = "+")))
  m <- lm(fmla, data = sub)
  ct <- cluster_se(m, sub$code)

  beta <- ct["bv_dummy", "Estimate"]
  se   <- ct["bv_dummy", "Std. Error"]
  resid_sd <- sigma(m)

  # E-value using VanderWeele's package (continuous outcome)
  d <- abs(beta) / resid_sd
  ev <- evalues.OLS(est = beta, se = se, sd = resid_sd)
  cat(sprintf("\n%s: beta=%+.4f, SE=%.4f, Cohen's d=%.4f\n",
              qlabel, beta, se, d))
  print(ev)
}

# =============================================================================
# 2. OSTER (2019) BOUNDS
# =============================================================================
cat("\n", strrep("=", 60), "\n2. OSTER BOUNDS\n", strrep("=", 60), "\n")

for (qinfo in list(
  list(col = "qce_vphz_score_total_wmean", label = "VPHZ"),
  list(col = "qce_wv_avg_overall",         label = "WV")
)) {
  qcol <- qinfo$col; qlabel <- qinfo$label
  sub <- df %>% select(all_of(c(qcol, base_vars, year_vars, "code"))) %>% na.omit()

  # Short regression: BV + year only
  fmla_short <- as.formula(paste(qcol, "~ bv_dummy +", paste(year_vars, collapse = "+")))
  m_short <- lm(fmla_short, data = sub)

  # Full regression: all controls
  fmla_full <- as.formula(paste(qcol, "~", paste(c(base_vars, year_vars), collapse = "+")))
  m_full <- lm(fmla_full, data = sub)

  b_short <- coef(m_short)["bv_dummy"]; r2_short <- summary(m_short)$r.squared
  b_full  <- coef(m_full)["bv_dummy"];  r2_full  <- summary(m_full)$r.squared

  cat(sprintf("\n%s:\n  Short: beta=%+.4f, R2=%.4f\n  Full:  beta=%+.4f, R2=%.4f\n",
              qlabel, b_short, r2_short, b_full, r2_full))

  # delta* at R_max = 1.3 * R_full (Oster's recommended bound)
  r_max <- min(1.3 * r2_full, 1.0)
  denom <- (b_short - b_full) * (r2_full - r2_short)
  delta_star <- if (abs(denom) > 1e-10) {
    b_full * (r_max - r2_full) / denom
  } else Inf

  # Identified set
  bias <- if (abs(r2_full - r2_short) > 1e-10) {
    (b_short - b_full) * (r_max - r2_full) / (r2_full - r2_short)
  } else 0
  b_star <- b_full - bias
  lb <- min(b_full, b_star); ub <- max(b_full, b_star)

  cat(sprintf("  delta* (R_max=1.3R): %+.2f\n", delta_star))
  cat(sprintf("  Identified set: [%+.4f, %+.4f]\n", lb, ub))
  if (abs(delta_star) > 1) cat("  |delta*| > 1: ROBUST by Oster criterion\n")
}

# =============================================================================
# 3. PERMUTATION TEST (10,000 permutations)
# =============================================================================
cat("\n", strrep("=", 60), "\n3. PERMUTATION INFERENCE\n", strrep("=", 60), "\n")

N_PERM <- 10000

for (qinfo in list(
  list(col = "qce_vphz_score_total_wmean", label = "VPHZ"),
  list(col = "qce_wv_avg_overall",         label = "WV")
)) {
  qcol <- qinfo$col; qlabel <- qinfo$label
  sub <- df %>% select(all_of(c(qcol, base_vars, year_vars, "code"))) %>% na.omit()

  # Observed statistic (regression-based)
  fmla <- as.formula(paste(qcol, "~", paste(c(base_vars, year_vars), collapse = "+")))
  beta_obs <- coef(lm(fmla, data = sub))["bv_dummy"]

  # Permute BV labels, re-estimate
  perm_betas <- replicate(N_PERM, {
    sub$bv_perm <- sample(sub$bv_dummy)
    fmla_p <- as.formula(paste(qcol, "~ bv_perm +",
      paste(setdiff(c(base_vars, year_vars), "bv_dummy"), collapse = "+")))
    coef(lm(fmla_p, data = sub))["bv_perm"]
  })

  p_perm <- mean(abs(perm_betas) >= abs(beta_obs))
  cat(sprintf("\n%s: observed beta=%+.4f, permutation p=%.4f (%d perms)\n",
              qlabel, beta_obs, p_perm, N_PERM))
}

# =============================================================================
# 4. LEAVE-ONE-OUT INFLUENCE
# =============================================================================
cat("\n", strrep("=", 60), "\n4. LEAVE-ONE-OUT\n", strrep("=", 60), "\n")

qcol <- "qce_vphz_score_total_wmean"
sub <- df %>% select(all_of(c(qcol, base_vars, year_vars, "code"))) %>% na.omit()
fmla <- as.formula(paste(qcol, "~", paste(c(base_vars, year_vars), collapse = "+")))
m_full <- lm(fmla, data = sub)
ct_full <- cluster_se(m_full, sub$code)
beta_full <- ct_full["bv_dummy", "Estimate"]

bv_providers <- unique(sub$code[sub$bv_dummy == 1])
cat(sprintf("Dropping each of %d BV providers...\n", length(bv_providers)))

loo_results <- lapply(bv_providers, function(prov) {
  sub_loo <- sub %>% filter(code != prov)
  m_loo <- lm(fmla, data = sub_loo)
  ct_loo <- cluster_se(m_loo, sub_loo$code)
  data.frame(
    code  = prov,
    beta  = ct_loo["bv_dummy", "Estimate"],
    se    = ct_loo["bv_dummy", "Std. Error"],
    p     = ct_loo["bv_dummy", "Pr(>|t|)"],
    delta = ct_loo["bv_dummy", "Estimate"] - beta_full
  )
}) %>% bind_rows()

cat(sprintf("  Range: [%+.4f, %+.4f]\n", min(loo_results$beta), max(loo_results$beta)))
cat(sprintf("  Significant (p<0.05): %d/%d\n",
            sum(loo_results$p < 0.05), length(bv_providers)))

threshold <- 2 / sqrt(length(bv_providers))
cat(sprintf("  DFBETA exceedances (>%.4f): %d\n",
            threshold, sum(abs(loo_results$delta) > threshold)))

write_csv(loo_results, file.path(OUTPUT_DIR, "loo_results.csv"))
cat("  Saved: loo_results.csv\n")

# =============================================================================
# 5. BALANCED-PANEL CRE
# =============================================================================
cat("\n", strrep("=", 60), "\n5. BALANCED-PANEL CRE\n", strrep("=", 60), "\n")

prov_years <- df %>% count(code) %>% pull(n)
max_t <- max(prov_years)
balanced_codes <- df %>% count(code) %>% filter(n == max_t) %>% pull(code)

for (qinfo in list(
  list(col = "qce_vphz_score_total_wmean", label = "VPHZ"),
  list(col = "qce_wv_avg_overall",         label = "WV")
)) {
  qcol <- qinfo$col; qlabel <- qinfo$label
  sub_bal <- df %>%
    filter(code %in% balanced_codes) %>%
    select(all_of(c(qcol, base_vars, year_vars, "code"))) %>%
    na.omit()

  # Mundlak means
  for (v in time_varying) {
    sub_bal[[paste0("m_", v)]] <- ave(sub_bal[[v]], sub_bal$code, FUN = mean)
  }
  mundlak_vars <- paste0("m_", time_varying)
  fmla_cre <- as.formula(paste(qcol, "~",
    paste(c(base_vars, year_vars, mundlak_vars), collapse = "+")))

  m_bal <- lm(fmla_cre, data = sub_bal)
  ct_bal <- cluster_se(m_bal, sub_bal$code)

  cat(sprintf("\n%s balanced: N=%d, %d providers, beta=%+.4f (p=%.4f)\n",
              qlabel, nrow(sub_bal), n_distinct(sub_bal$code),
              ct_bal["bv_dummy", 1], ct_bal["bv_dummy", 4]))
}

# =============================================================================
# 6. REVENUE THRESHOLD SENSITIVITY
# =============================================================================
cat("\n", strrep("=", 60), "\n6. REVENUE THRESHOLDS\n", strrep("=", 60), "\n")

for (qinfo in list(
  list(col = "qce_vphz_score_total_wmean", label = "VPHZ"),
  list(col = "qce_wv_avg_overall",         label = "WV")
)) {
  qcol <- qinfo$col; qlabel <- qinfo$label
  cat(sprintf("\n%s:\n", qlabel))

  for (thresh in c(2e6, 3e6, 5e6)) {
    sub_t <- df %>%
      filter(gld_revenue_operating >= thresh) %>%
      select(all_of(c(qcol, base_vars, year_vars, "code"))) %>%
      na.omit()
    if (nrow(sub_t) < 30 || sum(sub_t$bv_dummy == 1) < 10) next

    fmla <- as.formula(paste(qcol, "~", paste(c(base_vars, year_vars), collapse = "+")))
    m <- lm(fmla, data = sub_t)
    ct <- cluster_se(m, sub_t$code)
    cat(sprintf("  EUR %dM: N=%d, N_BV=%d, beta=%+.4f (p=%.4f)\n",
                thresh / 1e6, nrow(sub_t), sum(sub_t$bv_dummy == 1),
                ct["bv_dummy", 1], ct["bv_dummy", 4]))
  }
}

# =============================================================================
# 7. BV x YEAR INTERACTION
# =============================================================================
cat("\n", strrep("=", 60), "\n7. BV x YEAR TREND\n", strrep("=", 60), "\n")

for (qinfo in list(
  list(col = "qce_vphz_score_total_wmean", label = "VPHZ"),
  list(col = "qce_wv_avg_overall",         label = "WV")
)) {
  qcol <- qinfo$col; qlabel <- qinfo$label
  sub <- df %>% select(all_of(c(qcol, base_vars, year_vars, "code", "year"))) %>% na.omit()

  # Interactions
  sub$bv_x_yr2023 <- sub$bv_dummy * sub$yr_2023
  sub$bv_x_yr2024 <- sub$bv_dummy * sub$yr_2024

  fmla_int <- as.formula(paste(qcol, "~",
    paste(c(base_vars, year_vars, "bv_x_yr2023", "bv_x_yr2024"), collapse = "+")))
  m <- lm(fmla_int, data = sub)
  ct <- cluster_se(m, sub$code)

  # Joint Wald test on interactions
  R <- matrix(0, nrow = 2, ncol = length(coef(m)))
  R[1, which(names(coef(m)) == "bv_x_yr2023")] <- 1
  R[2, which(names(coef(m)) == "bv_x_yr2024")] <- 1
  V <- vcovCL(m, cluster = sub$code)
  Rb <- R %*% coef(m)
  wald <- as.numeric(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  wald_p <- pchisq(wald, df = 2, lower.tail = FALSE)
  cat(sprintf("\n%s: Joint Wald chi2=%.2f, p=%.4f\n", qlabel, wald, wald_p))

  # Linear trend
  sub$year_c <- sub$year - mean(sub$year)
  sub$bv_x_trend <- sub$bv_dummy * sub$year_c
  fmla_trend <- as.formula(paste(qcol, "~",
    paste(c(base_vars, year_vars, "bv_x_trend"), collapse = "+")))
  m_t <- lm(fmla_trend, data = sub)
  ct_t <- cluster_se(m_t, sub$code)
  cat(sprintf("  Linear trend: %+.4f (p=%.4f)\n",
              ct_t["bv_x_trend", 1], ct_t["bv_x_trend", 4]))
}

# =============================================================================
# 8. PANEL ATTRITION PROBIT
# =============================================================================
cat("\n", strrep("=", 60), "\n8. ATTRITION PROBIT\n", strrep("=", 60), "\n")

years <- sort(unique(df$year))
exit_df <- lapply(seq_len(length(years) - 1), function(i) {
  yr <- years[i]; yr_next <- years[i + 1]
  codes_next <- unique(df$code[df$year == yr_next])
  df %>%
    filter(year == yr) %>%
    mutate(exited = as.integer(!(code %in% codes_next)))
}) %>% bind_rows()

# Exit rates
for (lf in c("BV", "Stichting")) {
  s <- if (lf == "BV") exit_df[exit_df$bv_dummy == 1, ] else exit_df[exit_df$is_stichting == 1, ]
  cat(sprintf("  %s: %d/%d exited (%.1f%%)\n",
              lf, sum(s$exited), nrow(s), 100 * mean(s$exited)))
}

# BV x quality interaction predicting exit
qcol <- "qce_vphz_score_total_wmean"
sub_att <- exit_df %>%
  select(all_of(c(qcol, "bv_dummy", "log_revenue", "year", "exited"))) %>%
  na.omit() %>%
  mutate(
    vphz_c = .data[[qcol]] - mean(.data[[qcol]]),
    bv_x_vphz = bv_dummy * vphz_c,
    yr_dummy = as.integer(year == years[2])
  )

m_att <- glm(exited ~ bv_dummy + vphz_c + bv_x_vphz + log_revenue + yr_dummy,
             data = sub_att, family = binomial(link = "probit"))

cat(sprintf("\nBV x VPHZ interaction: p = %.4f\n",
            summary(m_att)$coefficients["bv_x_vphz", "Pr(>|z|)"]))
if (summary(m_att)$coefficients["bv_x_vphz", "Pr(>|z|)"] >= 0.05) {
  cat("No quality-selective exit for BV providers. Survivorship bias unlikely.\n")
}

sink()
cat("Robustness log written to output/robustness_log.txt\n")
