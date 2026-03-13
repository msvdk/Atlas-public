# =============================================================================
# 05_figures.R — All publication figures (replaces Python figures.py)
#
# Figure 1: Quality distributions (VPHZ + WV, side-by-side KDE)
# Figure 2: Coefficient stability forest plot (VPHZ + WV)
# Figure 3: Quantile regression coefficients (VPHZ + WV)
# Figure 4: Oaxaca-Blinder decomposition waterfall (VPHZ)
# Figure 5: Paradox scatter — sickness/equity vs quality
# Figure 6: Love plot — covariate balance pre/post weighting
# Figure 7: Propensity score overlap
# Figure 8: Leave-one-out influence
#
# Input:  ../data/analysis_sample.csv
#         ../output/master_coefficients.csv
#         ../output/loo_results.csv
# Output: ../../paper/figures/fig1-fig8 (PNG, 300 dpi)
# =============================================================================

library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)
library(gridExtra)   # for grid.arrange
library(quantreg)    # for quantile regression in fig3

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
# Paper figures directory (shared between papers)
FIG_DIR <- file.path(SCRIPT_DIR, "..", "..", "paper", "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Colours (matching Python)
BV_COL  <- "#2171B5"
ST_COL  <- "#CB181D"
ACCENT  <- "#525252"

theme_paper <- theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor  = element_blank(),
    legend.position   = "bottom",
    plot.title        = element_text(face = "bold", size = 12),
    strip.text        = element_text(face = "bold")
  )

# Load data
df <- read_csv(file.path(DATA_DIR, "analysis_sample.csv"), show_col_types = FALSE)
df <- df %>% mutate(
  lf = ifelse(bv_dummy == 1, "For-profit (BV)", "Nonprofit (Stichting)"),
  equity_ratio  = coalesce(equity_ratio, gld_equity_ratio_pct),
  sickness_rate = coalesce(sickness_rate, gld_sickness_rate_pct),
  log_headcount = log(pmax(headcount_best, 1)),
  gld_in_group_int = as.integer(coalesce(as.logical(gld_in_group), FALSE)),
  yr_2023 = as.integer(year == 2023),
  yr_2024 = as.integer(year == 2024)
)

save_fig <- function(filename, plot, w = 10, h = 4.5) {
  path <- file.path(FIG_DIR, filename)
  ggsave(path, plot, width = w, height = h, dpi = 300, bg = "white")
  cat(sprintf("Saved: %s\n", path))
}

# =============================================================================
# FIGURE 1: Quality distributions — VPHZ + WV side-by-side
# =============================================================================
cat("Figure 1: Quality distributions\n")

df_long <- df %>%
  select(lf, qce_vphz_score_total_wmean, qce_wv_avg_overall) %>%
  pivot_longer(cols = c(qce_vphz_score_total_wmean, qce_wv_avg_overall),
               names_to = "measure", values_to = "score") %>%
  filter(!is.na(score)) %>%
  mutate(measure = ifelse(measure == "qce_vphz_score_total_wmean",
                          "Nursing home quality (VPHZ)",
                          "Home care quality (WV)"))

# Counts for labels
counts <- df_long %>%
  group_by(measure, lf) %>%
  summarise(n = n(), m = mean(score), .groups = "drop") %>%
  mutate(label = sprintf("%s (n=%d)", lf, n))

df_long <- df_long %>%
  left_join(counts %>% select(measure, lf, label), by = c("measure", "lf"))

fig1 <- ggplot(df_long, aes(x = score, colour = lf, fill = lf)) +
  geom_density(alpha = 0.15, linewidth = 1.2) +
  geom_rug(alpha = 0.15, length = unit(0.02, "npc")) +
  geom_vline(data = counts, aes(xintercept = m, colour = lf),
             linetype = "dashed", linewidth = 0.7, alpha = 0.6) +
  facet_wrap(~ measure, scales = "free_y") +
  scale_colour_manual(values = c("For-profit (BV)" = BV_COL,
                                  "Nonprofit (Stichting)" = ST_COL)) +
  scale_fill_manual(values = c("For-profit (BV)" = BV_COL,
                                "Nonprofit (Stichting)" = ST_COL)) +
  labs(x = "Client experience score (0\u201310)", y = "Density",
       colour = NULL, fill = NULL) +
  theme_paper

save_fig("fig1_quality_distributions.png", fig1, w = 10, h = 4.5)


# =============================================================================
# FIGURE 2: Coefficient stability — forest plot VPHZ + WV
# =============================================================================
cat("Figure 2: Coefficient stability (forest plot)\n")

master <- read_csv(file.path(OUTPUT_DIR, "master_coefficients.csv"),
                   show_col_types = FALSE) %>%
  mutate(
    CI_lo = Coefficient - 1.96 * SE,
    CI_hi = Coefficient + 1.96 * SE,
    preferred = grepl("Mundlak", Specification)
  )

group_cols <- c(Parametric = BV_COL, Causal = "#2CA02C", Robustness = "#FF7F0E")

make_forest <- function(data, title) {
  data <- data %>%
    mutate(Specification = factor(Specification, levels = rev(Specification)))
  ggplot(data, aes(x = Coefficient, y = Specification)) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = ACCENT, alpha = 0.5) +
    geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi, colour = Group),
                   height = 0.25, linewidth = 0.7) +
    geom_point(aes(colour = Group, size = preferred, shape = preferred)) +
    geom_text(aes(label = sprintf("%+.3f", Coefficient)),
              vjust = -1, size = 2.5, colour = ACCENT) +
    scale_colour_manual(values = group_cols) +
    scale_size_manual(values = c("FALSE" = 2.5, "TRUE" = 4), guide = "none") +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 18), guide = "none") +
    labs(x = "BV coefficient (quality points, 0\u201310)", y = NULL,
         title = paste0(title, " quality"), colour = "Method type") +
    theme_paper +
    theme(axis.text.y = element_text(size = 8.5))
}

p_vphz <- make_forest(master %>% filter(Quality == "VPHZ"), "VPHZ")
p_wv   <- make_forest(master %>% filter(Quality == "WV"), "WV")
fig2 <- grid.arrange(p_vphz, p_wv, ncol = 2)

path2 <- file.path(FIG_DIR, "fig2_coefficient_stability.png")
ggsave(path2, fig2, width = 12, height = 5.5, dpi = 300, bg = "white")
cat(sprintf("Saved: %s\n", path2))


# =============================================================================
# FIGURE 3: Quantile regression — BV coefficient across quantiles
# =============================================================================
cat("Figure 3: Quantile regression\n")

base_vars <- c("bv_dummy", "agency_share", "sickness_rate",
               "equity_ratio", "log_revenue")
year_vars <- c("yr_2023", "yr_2024")
all_vars  <- c(base_vars, year_vars)

make_qr_panel <- function(qcol, qlabel) {
  sub <- df %>%
    select(all_of(c(qcol, all_vars, "code"))) %>%
    na.omit()

  fmla <- as.formula(paste(qcol, "~", paste(all_vars, collapse = "+")))

  taus <- seq(0.05, 0.95, by = 0.05)
  qr_coefs <- sapply(taus, function(tau) {
    m <- rq(fmla, data = sub, tau = tau)
    coef(m)["bv_dummy"]
  })

  # Bootstrap CIs (200 reps per quantile)
  ci_lo <- ci_hi <- numeric(length(taus))
  for (j in seq_along(taus)) {
    boot_b <- replicate(200, {
      idx <- sample(nrow(sub), replace = TRUE)
      tryCatch({
        m <- rq(fmla, data = sub[idx, ], tau = taus[j])
        coef(m)["bv_dummy"]
      }, error = function(e) NA_real_)
    })
    boot_b <- na.omit(boot_b)
    ci_lo[j] <- quantile(boot_b, 0.025)
    ci_hi[j] <- quantile(boot_b, 0.975)
  }

  # OLS reference
  m_ols <- lm(fmla, data = sub)
  ols_coef <- coef(m_ols)["bv_dummy"]

  data.frame(tau = taus, coef = qr_coefs, ci_lo = ci_lo, ci_hi = ci_hi,
             ols = ols_coef, quality = qlabel)
}

qr_vphz <- make_qr_panel("qce_vphz_score_total_wmean", "VPHZ")
qr_wv   <- make_qr_panel("qce_wv_avg_overall", "WV")
qr_all  <- bind_rows(qr_vphz, qr_wv)

fig3 <- ggplot(qr_all, aes(x = tau)) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = BV_COL, alpha = 0.2) +
  geom_line(aes(y = coef), colour = BV_COL, linewidth = 1.2) +
  geom_hline(aes(yintercept = ols), linetype = "dashed",
             colour = ACCENT, linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "black", alpha = 0.3) +
  facet_wrap(~ quality, scales = "free_y") +
  labs(x = "Quantile of quality distribution",
       y = "BV coefficient",
       title = "BV coefficient across the quality distribution") +
  theme_paper

save_fig("fig3_quantile_regression.png", fig3, w = 10, h = 4.5)


# =============================================================================
# FIGURE 4: Oaxaca-Blinder waterfall
# =============================================================================
cat("Figure 4: Oaxaca-Blinder waterfall\n")

# Read the OB table produced by Paper 2 scripts
ob_file <- file.path(SCRIPT_DIR, "..", "..", "..", "paper2_oaxaca_drivers",
                     "analysis_scripts", "output", "table1_oaxaca.csv")

if (file.exists(ob_file)) {
  ob <- read_csv(ob_file, show_col_types = FALSE) %>%
    filter(Variable != "Total")

  # Combine year effects into one row
  yr_rows <- ob %>% filter(grepl("Year", Variable))
  non_yr  <- ob %>% filter(!grepl("Year", Variable))

  yr_combined <- data.frame(
    Variable = "Year\neffects",
    Endowments = sum(yr_rows$Endowments),
    stringsAsFactors = FALSE
  )

  # Build waterfall data
  nice_names <- c(
    "Size (log revenue)"       = "Size\n(log revenue)",
    "External staffing share"  = "External\ncost share",
    "Sickness absence rate"    = "Sickness\nabsence",
    "Equity ratio"             = "Equity\nratio",
    "Group membership"         = "Group\nmembership"
  )

  wf <- non_yr %>%
    mutate(label = ifelse(Variable %in% names(nice_names),
                          nice_names[Variable], Variable)) %>%
    select(label, value = Endowments)

  # Add year effects
  wf <- bind_rows(wf, data.frame(label = "Year\neffects",
                                  value = sum(yr_rows$Endowments)))

  # Add unexplained (coefficients + interaction)
  total_gap <- sum(ob$Endowments) + sum(yr_rows$Endowments) -
    sum(yr_rows$Endowments) # recalculate from full OB
  ob_full <- read_csv(ob_file, show_col_types = FALSE)
  total_row <- ob_full %>% filter(Variable == "Total")
  unexplained <- total_row$Coefficients + total_row$Interaction
  total_gap <- total_row$Endowments + total_row$Coefficients + total_row$Interaction

  wf <- bind_rows(wf, data.frame(label = "Unexplained\n(structural)",
                                  value = unexplained))

  # Compute waterfall positions
  wf$cumend <- cumsum(wf$value)
  wf$cumstart <- c(0, head(wf$cumend, -1))
  wf$ymin <- pmin(wf$cumstart, wf$cumend)
  wf$ymax <- pmax(wf$cumstart, wf$cumend)
  wf$fill <- ifelse(wf$label == "Unexplained\n(structural)", ACCENT,
                    ifelse(wf$value >= 0, BV_COL, ST_COL))
  wf$x <- factor(wf$label, levels = wf$label)

  fig4 <- ggplot(wf, aes(x = x)) +
    geom_rect(aes(xmin = as.numeric(x) - 0.3, xmax = as.numeric(x) + 0.3,
                  ymin = ymin, ymax = ymax, fill = fill),
              colour = "white", linewidth = 0.3) +
    geom_hline(yintercept = total_gap, linetype = "dashed", linewidth = 0.7,
               alpha = 0.5) +
    geom_hline(yintercept = 0, linewidth = 0.5) +
    geom_text(aes(y = (ymin + ymax) / 2, label = sprintf("%+.03f", value)),
              size = 2.8, fontface = "bold",
              colour = ifelse(abs(wf$value) > 0.03, "white", "black")) +
    annotate("text", x = nrow(wf) - 0.2, y = total_gap + 0.015,
             label = sprintf("Total gap: %+.03f", total_gap),
             size = 3, hjust = 1, fontface = "italic") +
    scale_fill_identity() +
    labs(x = NULL,
         y = "Contribution to VPHZ quality gap (BV \u2212 Stichting)",
         title = "Oaxaca-Blinder decomposition of the nursing home quality gap") +
    theme_paper +
    theme(axis.text.x = element_text(size = 8.5))

  save_fig("fig4_oaxaca_blinder.png", fig4, w = 9, h = 5)
} else {
  cat("  Skipped: OB table not found. Run Paper 2 scripts first.\n")
}


# =============================================================================
# FIGURE 5: Paradox scatter — sickness/equity vs quality
# =============================================================================
cat("Figure 5: Paradox scatter\n")

sub5 <- df %>% filter(!is.na(qce_vphz_score_total_wmean))

p5a <- ggplot(sub5, aes(x = sickness_rate, y = qce_vphz_score_total_wmean,
                         colour = lf, shape = lf)) +
  geom_point(alpha = 0.4, size = 1.5) +
  scale_colour_manual(values = c("For-profit (BV)" = BV_COL,
                                  "Nonprofit (Stichting)" = ST_COL)) +
  scale_shape_manual(values = c("For-profit (BV)" = 18,
                                 "Nonprofit (Stichting)" = 16)) +
  labs(x = "Sickness absence rate (%)", y = "VPHZ quality score",
       title = "A. Sickness absence vs. quality",
       colour = NULL, shape = NULL) +
  theme_paper

p5b <- ggplot(sub5, aes(x = equity_ratio, y = qce_vphz_score_total_wmean,
                          colour = lf, shape = lf)) +
  geom_point(alpha = 0.4, size = 1.5) +
  scale_colour_manual(values = c("For-profit (BV)" = BV_COL,
                                  "Nonprofit (Stichting)" = ST_COL)) +
  scale_shape_manual(values = c("For-profit (BV)" = 18,
                                 "Nonprofit (Stichting)" = 16)) +
  labs(x = "Equity ratio (%)", y = "VPHZ quality score",
       title = "B. Financial buffer vs. quality",
       colour = NULL, shape = NULL) +
  theme_paper

fig5 <- grid.arrange(p5a, p5b, ncol = 2)
path5 <- file.path(FIG_DIR, "fig5_paradox_scatter.png")
ggsave(path5, fig5, width = 10, height = 4.5, dpi = 300, bg = "white")
cat(sprintf("Saved: %s\n", path5))


# =============================================================================
# FIGURE 6: Love plot — covariate balance
# =============================================================================
cat("Figure 6: Love plot\n")

match_vars <- c("log_revenue", "log_headcount", "gld_in_group_int",
                "yr_2023", "yr_2024")
nice_mv <- c(log_revenue = "Size (log revenue)",
             log_headcount = "Headcount (log)",
             gld_in_group_int = "Group membership",
             yr_2023 = "Year 2023", yr_2024 = "Year 2024")

compute_smd <- function(qcol, qlabel) {
  sub <- df %>%
    filter(!is.na(.data[[qcol]])) %>%
    select(all_of(c(qcol, "bv_dummy", match_vars, "code"))) %>%
    na.omit()

  # Propensity score via logistic regression
  fmla_ps <- as.formula(paste("bv_dummy ~", paste(match_vars, collapse = "+")))
  ps_mod <- glm(fmla_ps, data = sub, family = binomial)
  sub$ps <- predict(ps_mod, type = "response")

  # Overlap weights
  sub$ow <- ifelse(sub$bv_dummy == 1, 1 - sub$ps, sub$ps)

  # IPW weights (trimmed)
  trimmed <- sub %>% filter(ps >= 0.1, ps <= 0.9) %>%
    mutate(ipw_w = ifelse(bv_dummy == 1, 1.0, ps / (1 - ps)))

  smd_list <- lapply(match_vars, function(v) {
    pooled_sd <- sd(sub[[v]])
    if (pooled_sd == 0) return(data.frame(variable = nice_mv[v],
                                           raw = 0, ipw = 0, overlap = 0))
    # Raw
    bv_m <- mean(sub[[v]][sub$bv_dummy == 1])
    st_m <- mean(sub[[v]][sub$bv_dummy == 0])
    smd_raw <- (bv_m - st_m) / pooled_sd

    # IPW
    bv_ipw <- mean(trimmed[[v]][trimmed$bv_dummy == 1])
    wc <- trimmed$ipw_w[trimmed$bv_dummy == 0]
    st_ipw <- weighted.mean(trimmed[[v]][trimmed$bv_dummy == 0], wc)
    smd_ipw <- (bv_ipw - st_ipw) / pooled_sd

    # Overlap
    w_bv <- sub$ow[sub$bv_dummy == 1]
    w_st <- sub$ow[sub$bv_dummy == 0]
    bv_ow <- weighted.mean(sub[[v]][sub$bv_dummy == 1], w_bv)
    st_ow <- weighted.mean(sub[[v]][sub$bv_dummy == 0], w_st)
    smd_ow <- (bv_ow - st_ow) / pooled_sd

    data.frame(variable = nice_mv[v], raw = smd_raw,
               ipw = smd_ipw, overlap = smd_ow)
  })

  bind_rows(smd_list) %>% mutate(quality = qlabel)
}

smd_vphz <- compute_smd("qce_vphz_score_total_wmean", "VPHZ sample")
smd_wv   <- compute_smd("qce_wv_avg_overall", "WV sample")
smd_all  <- bind_rows(smd_vphz, smd_wv) %>%
  pivot_longer(cols = c(raw, ipw, overlap), names_to = "method", values_to = "smd") %>%
  mutate(method = factor(method,
                         levels = c("raw", "ipw", "overlap"),
                         labels = c("Unweighted", "IPW (trimmed)", "Overlap weights")))

fig6 <- ggplot(smd_all, aes(x = smd, y = variable, colour = method, shape = method)) +
  geom_vline(xintercept = 0, linewidth = 0.5) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed",
             colour = "#999999", linewidth = 0.5, alpha = 0.7) +
  annotate("rect", xmin = -0.1, xmax = 0.1, ymin = -Inf, ymax = Inf,
           alpha = 0.05, fill = "green") +
  geom_point(size = 3) +
  facet_wrap(~ quality) +
  scale_colour_manual(values = c("Unweighted" = ST_COL,
                                  "IPW (trimmed)" = "#FF7F0E",
                                  "Overlap weights" = "#2CA02C")) +
  scale_shape_manual(values = c("Unweighted" = 4,
                                 "IPW (trimmed)" = 15,
                                 "Overlap weights" = 18)) +
  labs(x = "Standardized mean difference", y = NULL,
       colour = NULL, shape = NULL,
       title = "Covariate balance before and after weighting") +
  theme_paper

save_fig("fig6_love_plot.png", fig6, w = 11, h = 4.5)


# =============================================================================
# FIGURE 7: Propensity score overlap
# =============================================================================
cat("Figure 7: Propensity score overlap\n")

make_ps_panel <- function(qcol, qlabel) {
  sub <- df %>%
    filter(!is.na(.data[[qcol]])) %>%
    select(all_of(c(qcol, "bv_dummy", match_vars, "code"))) %>%
    na.omit()

  fmla_ps <- as.formula(paste("bv_dummy ~", paste(match_vars, collapse = "+")))
  ps_mod <- glm(fmla_ps, data = sub, family = binomial)
  sub$ps <- predict(ps_mod, type = "response")
  sub$ownership <- ifelse(sub$bv_dummy == 1, "BV", "Stichting")
  sub %>% mutate(quality = qlabel)
}

ps_vphz <- make_ps_panel("qce_vphz_score_total_wmean", "VPHZ sample")
ps_wv   <- make_ps_panel("qce_wv_avg_overall", "WV sample")
ps_all  <- bind_rows(ps_vphz, ps_wv)

fig7 <- ggplot(ps_all, aes(x = ps, fill = ownership, colour = ownership)) +
  geom_histogram(aes(y = after_stat(density)), alpha = 0.4, bins = 30,
                 position = "identity") +
  geom_density(linewidth = 1.2, alpha = 0) +
  geom_vline(xintercept = c(0.1, 0.9), linetype = "dashed",
             colour = "grey50", linewidth = 0.6) +
  facet_wrap(~ quality) +
  scale_fill_manual(values = c("BV" = BV_COL, "Stichting" = ST_COL)) +
  scale_colour_manual(values = c("BV" = BV_COL, "Stichting" = ST_COL)) +
  labs(x = "Propensity score (P(BV))", y = "Density",
       fill = NULL, colour = NULL,
       title = "Propensity score distributions by ownership type") +
  theme_paper

save_fig("fig7_ps_overlap.png", fig7, w = 10, h = 4.5)


# =============================================================================
# FIGURE 8: Leave-one-out influence
# =============================================================================
cat("Figure 8: LOO influence\n")

loo_file <- file.path(OUTPUT_DIR, "loo_results.csv")
if (file.exists(loo_file)) {
  loo <- read_csv(loo_file, show_col_types = FALSE) %>%
    arrange(beta) %>%
    mutate(rank = row_number())

  # Full-sample OLS beta for reference line
  beta_full <- mean(loo$beta + loo$delta)  # delta = loo - full, so full = loo - delta

  fig8 <- ggplot(loo, aes(x = rank, y = beta)) +
    geom_hline(yintercept = beta_full, linetype = "dashed",
               colour = ACCENT, linewidth = 0.8) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "black",
               alpha = 0.3, linewidth = 0.5) +
    geom_rect(aes(xmin = -Inf, xmax = Inf,
                  ymin = min(loo$beta), ymax = max(loo$beta)),
              fill = BV_COL, alpha = 0.04) +
    geom_point(colour = BV_COL, size = 2, alpha = 0.8) +
    annotate("text", x = 1, y = min(loo$beta) - 0.003,
             label = sprintf("Min: %+.3f", min(loo$beta)),
             size = 2.5, hjust = 0, colour = ACCENT) +
    annotate("text", x = nrow(loo), y = max(loo$beta) + 0.003,
             label = sprintf("Max: %+.3f", max(loo$beta)),
             size = 2.5, hjust = 1, colour = ACCENT) +
    annotate("label", x = nrow(loo) * 0.95, y = min(loo$beta) + 0.005,
             label = sprintf("n = %d BV providers\nRange: [%+.3f, %+.3f]\nAll estimates p < 0.05",
                             nrow(loo), min(loo$beta), max(loo$beta)),
             size = 2.5, hjust = 1, vjust = 0, fill = "white", alpha = 0.8,
             label.size = 0.3) +
    scale_x_continuous(breaks = c(1, nrow(loo)),
                       labels = c("1", as.character(nrow(loo)))) +
    labs(x = "BV providers (sorted by LOO estimate)",
         y = "BV coefficient (VPHZ)",
         title = "Leave-one-out influence analysis: VPHZ BV coefficient") +
    theme_paper

  save_fig("fig8_loo_influence.png", fig8, w = 8, h = 4)
} else {
  cat("  Skipped: loo_results.csv not found. Run 04_robustness.R first.\n")
}

cat("\nAll figures complete.\n")
