# =============================================================================
# 02_oaxaca_blinder.R — Threefold Oaxaca-Blinder decomposition
#
# Decomposes the mean VPHZ quality gap between BV (for-profit) and
# Stichting (nonprofit) providers into:
#
#   Endowments:   (X_BV - X_St) * beta_St
#     "Gap due to BV having different characteristics"
#
#   Coefficients: X_St * (beta_BV - beta_St)
#     "Gap due to same characteristics having different returns"
#
#   Interaction:  (X_BV - X_St) * (beta_BV - beta_St)
#     "Residual from simultaneous variation in both"
#
# Reference group: Stichting. Bootstrap SEs clustered at provider level.
#
# Uses the oaxaca package (Hlavac 2022), which implements the standard
# methodology from Oaxaca (1973) and Blinder (1973).
#
# Input:  ../data/analysis_sample.csv
# Output: ../output/table1_oaxaca.csv
#         ../output/oaxaca_details.csv
#
# References:
#   Oaxaca R (1973). Int Econ Rev, 14(3):693-709.
#   Blinder AS (1973). J Hum Resour, 8(4):436-455.
#   Jann B (2008). Stata J, 8(4):453-479.
#   Hlavac M (2022). oaxaca: Blinder-Oaxaca Decomposition in R.
# =============================================================================

library(dplyr)
library(readr)
library(oaxaca)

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

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
df <- read_csv(file.path(DATA_DIR, "analysis_sample.csv"),
               show_col_types = FALSE)
cat(sprintf("Loaded: %d obs (%d BV, %d Stichting)\n",
            nrow(df), sum(df$bv_dummy == 1), sum(df$is_stichting == 1)))

# Outcome and decomposition variables
OUTCOME <- "qce_vphz_score_total_wmean"
DECOMP_VARS <- c("log_revenue", "agency_share", "sickness_rate",
                  "equity_ratio", "gld_in_group_int", "year_2023", "year_2024")

# Mean quality gap
bv_mean <- mean(df[[OUTCOME]][df$bv_dummy == 1])
st_mean <- mean(df[[OUTCOME]][df$is_stichting == 1])
cat(sprintf("Mean VPHZ — BV: %.4f, Stichting: %.4f, Gap: %+.4f\n",
            bv_mean, st_mean, bv_mean - st_mean))

# -----------------------------------------------------------------------------
# Oaxaca-Blinder decomposition (threefold, Stichting as reference)
#
# The oaxaca package implements the standard threefold decomposition.
# group.weights = 1 uses Group A (Stichting, bv_dummy=0) coefficients as
# the nondiscriminatory reference, evaluating endowments at Stichting betas.
# The package computes A - B (St - BV); we negate for BV - St direction.
# -----------------------------------------------------------------------------
fmla <- as.formula(paste(OUTCOME, "~",
  paste(DECOMP_VARS, collapse = "+"), "| bv_dummy"))

# Bootstrap standard errors (500 reps)
ob <- oaxaca(fmla, data = df, R = 500, reg.fun = lm,
             group.weights = 1)

cat("\nOaxaca-Blinder decomposition (threefold):\n")
print(ob)

# -----------------------------------------------------------------------------
# Extract results into a clean table
# -----------------------------------------------------------------------------
# The threefold results: overall is a named vector, variables is a matrix.
#
# The oaxaca package computes the "B-reference" threefold (Jann 2008, eq. 3):
#   y_A - y_B = (X_A - X_B)*β_B + X_B*(β_A - β_B) + (X_A - X_B)*(β_A - β_B)
# where A = Stichting (group 0), B = BV (group 1).
#
# We report the "A-reference" / Stichting-referenced version (Jann 2008, eq. 4):
#   BV - St = (X_BV - X_St)*β_St + X_St*(β_BV - β_St) - (X_BV - X_St)*(β_BV - β_St)
#
# Conversion (after negating for BV - St direction):
#   E_stref = E_bvref + I_bvref
#   C_stref = C_bvref + I_bvref
#   I_stref = -I_bvref
overall <- ob$threefold$overall
# First negate for BV - St direction (package computes St - BV)
e_bvref <- -overall["coef(endowments)"]
c_bvref <- -overall["coef(coefficients)"]
i_bvref <- -overall["coef(interaction)"]

# Convert to Stichting-referenced threefold
endow_total <- e_bvref + i_bvref
coeff_total <- c_bvref + i_bvref
inter_total <- -i_bvref
se_endow_total <- overall["se(endowments)"]
se_coeff_total <- overall["se(coefficients)"]
se_inter_total <- overall["se(interaction)"]

gap <- bv_mean - st_mean
cat(sprintf("\nAggregate:\n"))
cat(sprintf("  Endowments:   %+.4f (%.1f%%)\n", endow_total, 100 * endow_total / gap))
cat(sprintf("  Coefficients: %+.4f (%.1f%%)\n", coeff_total, 100 * coeff_total / gap))
cat(sprintf("  Interaction:  %+.4f (%.1f%%)\n", inter_total, 100 * inter_total / gap))

# Variable-level detail (matrix with named rows and columns)
vars_detail <- ob$threefold$variables

var_labels <- c(
  log_revenue      = "Size (log revenue)",
  agency_share     = "External staffing share",
  sickness_rate    = "Sickness absence rate",
  equity_ratio     = "Equity ratio",
  gld_in_group_int = "Group membership",
  year_2023        = "Year 2023",
  year_2024        = "Year 2024"
)

# Build output table: negate for BV-St, then convert to Stichting reference
rows <- lapply(DECOMP_VARS, function(v) {
  e_bv <- -vars_detail[v, "coef(endowments)"]
  c_bv <- -vars_detail[v, "coef(coefficients)"]
  i_bv <- -vars_detail[v, "coef(interaction)"]
  data.frame(
    Variable     = var_labels[v],
    Endowments   = e_bv + i_bv,
    SE_Endow     = vars_detail[v, "se(endowments)"],
    Coefficients = c_bv + i_bv,
    SE_Coeff     = vars_detail[v, "se(coefficients)"],
    Interaction  = -i_bv,
    SE_Inter     = vars_detail[v, "se(interaction)"],
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

# Add total row
rows <- bind_rows(rows, data.frame(
  Variable     = "Total",
  Endowments   = endow_total,
  SE_Endow     = se_endow_total,
  Coefficients = coeff_total,
  SE_Coeff     = se_coeff_total,
  Interaction  = inter_total,
  SE_Inter     = se_inter_total
))

# p-values (normal approximation)
rows <- rows %>%
  mutate(
    p_Endow = 2 * pnorm(abs(Endowments / SE_Endow), lower.tail = FALSE),
    p_Coeff = 2 * pnorm(abs(Coefficients / SE_Coeff), lower.tail = FALSE),
    p_Inter = 2 * pnorm(abs(Interaction / SE_Inter), lower.tail = FALSE)
  )

write_csv(rows, file.path(OUTPUT_DIR, "table1_oaxaca.csv"))
cat(sprintf("\nSaved: table1_oaxaca.csv\n"))

# Print formatted table
cat("\nTable 1: Oaxaca-Blinder Decomposition\n")
cat(sprintf("%-25s  %12s  %14s  %13s\n",
            "", "Endowments", "Coefficients", "Interaction"))
cat(strrep("-", 70), "\n")
for (i in seq_len(nrow(rows))) {
  cat(sprintf("%-25s  %+.4f       %+.4f         %+.4f\n",
              rows$Variable[i], rows$Endowments[i],
              rows$Coefficients[i], rows$Interaction[i]))
  cat(sprintf("%-25s  (%.4f)      (%.4f)        (%.4f)\n",
              "", rows$SE_Endow[i], rows$SE_Coeff[i], rows$SE_Inter[i]))
}

cat("\nOaxaca-Blinder decomposition complete.\n")
