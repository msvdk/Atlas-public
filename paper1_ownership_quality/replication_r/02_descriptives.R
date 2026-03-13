# =============================================================================
# 02_descriptives.R — Descriptive statistics and selection analysis
#
# Produces:
#   Table 1:  Summary statistics by ownership (Welch t-tests)
#   Table S1: Selection probit — who participates in quality surveys
#
# Input:  ../data/analysis_sample.csv
# Output: ../output/table1_summary_by_ownership.csv
#         ../output/selection_probit_vphz.csv
#         ../output/selection_probit_wv.csv
# =============================================================================

library(dplyr)
library(readr)
library(margins)  # marginal effects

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
cat(sprintf("Loaded: %d rows\n", nrow(df)))

# -----------------------------------------------------------------------------
# Table 1: Summary statistics by ownership type
# -----------------------------------------------------------------------------
vars_labels <- c(
  qce_vphz_score_total_wmean = "VPHZ quality (0-10)",
  qce_wv_avg_overall         = "WV quality (0-10)",
  agency_share               = "External staffing share",
  sickness_rate              = "Sickness rate (%)",
  equity_ratio               = "Equity ratio (%)",
  gld_revenue_operating      = "Revenue (EUR)",
  log_revenue                = "Log(revenue)",
  headcount_best             = "Staff headcount",
  gld_in_group_int           = "Part of group",
  gld_op_margin_pct          = "Operating margin (%)"
)

bv <- df %>% filter(bv_dummy == 1)
st <- df %>% filter(bv_dummy == 0)

tab1 <- lapply(names(vars_labels), function(v) {
  bv_vals <- na.omit(bv[[v]])
  st_vals <- na.omit(st[[v]])
  tt <- t.test(bv_vals, st_vals)  # Welch's t-test (default)
  data.frame(
    Variable = vars_labels[v],
    BV_N     = length(bv_vals),
    BV_Mean  = mean(bv_vals),
    BV_SD    = sd(bv_vals),
    St_N     = length(st_vals),
    St_Mean  = mean(st_vals),
    St_SD    = sd(st_vals),
    Diff     = mean(bv_vals) - mean(st_vals),
    p_value  = tt$p.value,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

write_csv(tab1, file.path(OUTPUT_DIR, "table1_summary_by_ownership.csv"))
cat("Saved Table 1\n")

# Print key comparisons
cat("\nDescriptive comparison:\n")
for (i in seq_len(nrow(tab1))) {
  cat(sprintf("  %-30s BV: %.3f  St: %.3f  p=%.4f\n",
              tab1$Variable[i], tab1$BV_Mean[i], tab1$St_Mean[i], tab1$p_value[i]))
}

# -----------------------------------------------------------------------------
# Table S1: Selection probit — PREM survey participation
#
# BV providers are less likely to have quality data (VPHZ especially).
# This probit quantifies the selection, which motivates the Heckman
# correction in 03_main_models.R.
# -----------------------------------------------------------------------------
selection_vars <- c("bv_dummy", "log_revenue", "log_headcount",
                    "agency_share", "sickness_rate", "equity_ratio",
                    "gld_in_group_int")

for (qlabel in c("VPHZ", "WV")) {
  dep <- ifelse(qlabel == "VPHZ", "has_vphz", "has_wv")
  cat(sprintf("\nSelection probit: %s\n", qlabel))

  fmla <- as.formula(paste(dep, "~", paste(selection_vars, collapse = " + "),
                           "+ factor(year)"))
  sub <- df %>% select(all_of(c(dep, selection_vars, "year"))) %>% na.omit()

  m <- glm(fmla, data = sub, family = binomial(link = "probit"))
  cat(sprintf("  N = %d, Pseudo-R2 = %.4f\n", nrow(sub),
              1 - m$deviance / m$null.deviance))

  # Marginal effects at means (AME)
  mfx <- margins(m)
  mfx_summary <- summary(mfx)
  print(mfx_summary)

  # Save
  out <- data.frame(
    Variable = names(coef(m)),
    Coefficient = coef(m),
    SE = summary(m)$coefficients[, "Std. Error"],
    z = summary(m)$coefficients[, "z value"],
    p_value = summary(m)$coefficients[, "Pr(>|z|)"],
    row.names = NULL
  )
  write_csv(out, file.path(OUTPUT_DIR,
                           sprintf("selection_probit_%s.csv", tolower(qlabel))))
  cat(sprintf("  Saved selection probit (%s)\n", qlabel))
}

# -----------------------------------------------------------------------------
# Panel structure
# -----------------------------------------------------------------------------
cat("\nPanel structure:\n")
for (yr in sort(unique(df$year))) {
  n_bv <- sum(df$year == yr & df$bv_dummy == 1)
  n_st <- sum(df$year == yr & df$is_stichting == 1)
  cat(sprintf("  %d: %d total (%d BV, %d Stichting)\n",
              yr, n_bv + n_st, n_bv, n_st))
}
