# =============================================================================
# 03_supplementary.R — Within-ownership regressions and quantile regression
#
# Analysis 1: Within-ownership OLS
#   Separate regressions for BV-only and Stichting-only subsamples.
#   Shows which observable factors (staffing, sickness, equity) drive
#   quality within each ownership type. Cluster-robust SEs at provider level.
#
# Analysis 2: Quantile regression
#   BV coefficient at tau = {0.10, 0.25, 0.50, 0.75, 0.90}.
#   Tests whether the BV advantage varies across the quality distribution.
#   Bootstrap CIs (500 reps, clustered at provider level).
#
# Input:  ../data/analysis_sample.csv
# Output: ../output/table_within_ownership_ols.csv
#         ../output/table_quantile_regression.csv
# =============================================================================

library(dplyr)
library(readr)
library(sandwich)
library(lmtest)
library(quantreg)   # Koenker (2005)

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
cat(sprintf("Loaded: %d obs\n", nrow(df)))

OUTCOME    <- "qce_vphz_score_total_wmean"
COVARIATES <- c("agency_share", "sickness_rate", "equity_ratio", "log_revenue")
YEAR_VARS  <- c("year_2023", "year_2024")
ALL_COVS   <- c(COVARIATES, YEAR_VARS)

var_labels <- c(
  agency_share  = "External staffing share",
  sickness_rate = "Sickness absence rate",
  equity_ratio  = "Equity ratio",
  log_revenue   = "Size (log revenue)",
  year_2023     = "Year 2023",
  year_2024     = "Year 2024"
)

# =============================================================================
# 1. Within-ownership OLS
# =============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Analysis 1: Within-ownership OLS\n")
cat(strrep("=", 60), "\n")

fmla <- as.formula(paste(OUTCOME, "~", paste(ALL_COVS, collapse = "+")))

bv_data <- df %>% filter(bv_dummy == 1)
st_data <- df %>% filter(is_stichting == 1)

# BV-only
m_bv <- lm(fmla, data = bv_data)
ct_bv <- coeftest(m_bv, vcov = vcovCL(m_bv, cluster = bv_data$code))
cat(sprintf("\nBV subsample: %d obs, %d providers\n",
            nrow(bv_data), n_distinct(bv_data$code)))
print(ct_bv)

# Stichting-only
m_st <- lm(fmla, data = st_data)
ct_st <- coeftest(m_st, vcov = vcovCL(m_st, cluster = st_data$code))
cat(sprintf("\nStichting subsample: %d obs, %d providers\n",
            nrow(st_data), n_distinct(st_data$code)))
print(ct_st)

# Build comparison table
vnames <- c("(Intercept)", ALL_COVS)
tab_ols <- data.frame(
  Variable = c(var_labels[ALL_COVS], "N", "R-squared", "Providers"),
  stringsAsFactors = FALSE
)

# Extract from coeftest objects
bv_coefs <- as.data.frame(ct_bv[, ])
st_coefs <- as.data.frame(ct_st[, ])

tab_out <- lapply(seq_along(ALL_COVS), function(i) {
  v <- ALL_COVS[i]
  data.frame(
    Variable = var_labels[v],
    BV_coef  = bv_coefs[v, "Estimate"],
    BV_se    = bv_coefs[v, "Std. Error"],
    BV_p     = bv_coefs[v, "Pr(>|t|)"],
    St_coef  = st_coefs[v, "Estimate"],
    St_se    = st_coefs[v, "Std. Error"],
    St_p     = st_coefs[v, "Pr(>|t|)"],
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

# Add N, R2, providers
tab_out <- bind_rows(tab_out, data.frame(
  Variable = c("N", "R-squared", "Providers"),
  BV_coef  = c(nrow(bv_data), summary(m_bv)$r.squared, n_distinct(bv_data$code)),
  BV_se = NA, BV_p = NA,
  St_coef  = c(nrow(st_data), summary(m_st)$r.squared, n_distinct(st_data$code)),
  St_se = NA, St_p = NA
))

write_csv(tab_out, file.path(OUTPUT_DIR, "table_within_ownership_ols.csv"))
cat("Saved: table_within_ownership_ols.csv\n")

# =============================================================================
# 2. Quantile regression
# =============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Analysis 2: Quantile regression\n")
cat(strrep("=", 60), "\n")

TAUS <- c(0.10, 0.25, 0.50, 0.75, 0.90)
QR_VARS <- c("bv_dummy", ALL_COVS)

fmla_qr <- as.formula(paste(OUTCOME, "~", paste(QR_VARS, collapse = "+")))

# Point estimates (quantreg package, Koenker 2005)
qr_models <- lapply(TAUS, function(tau) {
  rq(fmla_qr, data = df, tau = tau)
})
names(qr_models) <- paste0("Q", TAUS * 100)

cat("\nBV coefficient by quantile:\n")
for (i in seq_along(TAUS)) {
  s <- summary(qr_models[[i]], se = "boot", R = 500,
               bsmethod = "cluster", cluster = df$code)
  ct <- coef(s)
  cat(sprintf("  tau=%.2f: beta=%+.4f (SE=%.4f, p=%.4f)\n",
              TAUS[i],
              ct["bv_dummy", "Value"],
              ct["bv_dummy", "Std. Error"],
              ct["bv_dummy", "Pr(>|t|)"]))
}

# Build output table
qr_table <- lapply(seq_along(TAUS), function(i) {
  s <- summary(qr_models[[i]], se = "boot", R = 500,
               bsmethod = "cluster", cluster = df$code)
  ct <- coef(s)
  vnames <- rownames(ct)

  row <- data.frame(Variable = vnames, stringsAsFactors = FALSE)
  row[[paste0("Q", TAUS[i] * 100, "_coef")]] <- ct[, "Value"]
  row[[paste0("Q", TAUS[i] * 100, "_se")]]   <- ct[, "Std. Error"]
  row[[paste0("Q", TAUS[i] * 100, "_p")]]    <- ct[, "Pr(>|t|)"]
  row
})

# Merge across quantiles
qr_merged <- qr_table[[1]]
for (i in 2:length(qr_table)) {
  qr_merged <- merge(qr_merged, qr_table[[i]], by = "Variable", all = TRUE)
}

# Add labels
qr_merged <- qr_merged %>%
  mutate(Variable = case_when(
    Variable == "(Intercept)" ~ "Constant",
    Variable == "bv_dummy"    ~ "BV (for-profit)",
    Variable %in% names(var_labels) ~ var_labels[Variable],
    TRUE ~ Variable
  ))

write_csv(qr_merged, file.path(OUTPUT_DIR, "table_quantile_regression.csv"))
cat("\nSaved: table_quantile_regression.csv\n")

cat("\nSupplementary analyses complete.\n")
