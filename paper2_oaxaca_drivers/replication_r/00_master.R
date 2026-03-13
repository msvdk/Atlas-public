# =============================================================================
# 00_master.R — Run all Paper 2 analysis scripts in order
#
# Usage:
#   Rscript 00_master.R
#
# This script reproduces all results reported in:
#   "Why Do For-Profit Nursing Homes Outperform Nonprofits Under
#    Regulated Pricing? An Oaxaca-Blinder Decomposition of the
#    Quality Gap in Dutch Elderly Care"
#
# Prerequisites:
#   Place the analysis-ready dataset at ../data/analysis_sample.csv
#   (see README for variable definitions and sample construction criteria).
#   Sample construction code is not included as it contains data-source
#   specific paths.
# =============================================================================

set.seed(42)

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("--file=", "", file_arg))))
  }
  return(getwd())
}
SCRIPT_DIR <- get_script_dir()

scripts <- c(
  "02_oaxaca_blinder.R",
  "03_supplementary.R"
)

# Verify data exists before starting
data_path <- file.path(SCRIPT_DIR, "..", "data", "analysis_sample.csv")
if (!file.exists(data_path)) {
  stop("analysis_sample.csv not found at: ", normalizePath(data_path, mustWork = FALSE),
       "\nSee README for data preparation instructions.")
}

for (s in scripts) {
  cat(sprintf("\n%s\n  Running %s\n%s\n",
              strrep("=", 60), s, strrep("=", 60)))
  set.seed(42)
  source(file.path(SCRIPT_DIR, s), local = TRUE)
}

cat(sprintf("\n%s\n  All scripts completed.\n%s\n",
            strrep("=", 60), strrep("=", 60)))
