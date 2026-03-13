# =============================================================================
# 00_master.R — Run all Paper 1 analysis scripts in order
#
# Usage:
#   Rscript 00_master.R           # run all scripts
#   Rscript 00_master.R --from 3  # start from script 03
#
# This script reproduces all results reported in:
#   "Does Regulated Pricing Neutralize the For-Profit Quality Penalty?
#    Evidence from Dutch Elderly Care"
#
# Prerequisites:
#   Place the analysis-ready dataset at ../data/analysis_sample.csv
#   (see README for variable definitions and sample construction criteria).
#   Sample construction code is not included as it contains data-source
#   specific paths.
# =============================================================================

set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
start_from <- 1
if ("--from" %in% args) {
  start_from <- as.integer(args[which(args == "--from") + 1])
}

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
  "02_descriptives.R",
  "03_main_models.R",
  "04_robustness.R",
  "05_figures.R"
)

# Verify data exists before starting
data_path <- file.path(SCRIPT_DIR, "..", "data", "analysis_sample.csv")
if (!file.exists(data_path)) {
  stop("analysis_sample.csv not found at: ", normalizePath(data_path, mustWork = FALSE),
       "\nSee README for data preparation instructions.")
}

for (i in seq_along(scripts)) {
  if (i < start_from) next
  cat(sprintf("\n%s\n  Running %s\n%s\n",
              strrep("=", 60), scripts[i], strrep("=", 60)))
  set.seed(42)  # reset seed before each script
  source(file.path(SCRIPT_DIR, scripts[i]), local = TRUE)
}

cat(sprintf("\n%s\n  All scripts completed.\n%s\n",
            strrep("=", 60), strrep("=", 60)))
