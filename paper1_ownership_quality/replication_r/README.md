# R Replication Package: Paper 1

**"Does Regulated Pricing Neutralize the For-Profit Quality Penalty? Evidence from Dutch Elderly Care"**

Full-length article targeting *Health Policy* (Elsevier).

## Requirements

- R 4.3+
- Packages: `dplyr`, `readr`, `ggplot2`, `sandwich`, `lmtest`, `plm`, `lme4`, `MatchIt`, `sampleSelection`, `margins`, `EValue`

```r
install.packages(c("dplyr", "readr", "ggplot2", "sandwich", "lmtest",
                   "plm", "lme4", "MatchIt", "sampleSelection",
                   "margins", "EValue"))
```

## Quick start

```bash
cd paper1_ownership_quality/replication_r
Rscript 00_master.R
```

Or run individual scripts:

```bash
Rscript 02_descriptives.R
Rscript 03_main_models.R
Rscript 04_robustness.R
Rscript 05_figures.R
```

## Scripts

| Script | Description |
|--------|-------------|
| `00_master.R` | Run all analysis scripts; supports `--from N` to resume |
| `02_descriptives.R` | Table 1 (summary stats), selection probit with marginal effects |
| `03_main_models.R` | 10 specifications: OLS, RE-GLS, CRE/Mundlak, Region FE, Multilevel, PSM-BC, IPW, Overlap, Heckman, OLS-drop-agency |
| `04_robustness.R` | E-values, Oster bounds, permutation test, LOO, balanced-panel CRE, revenue thresholds, BV x year trend, attrition probit |
| `05_figures.R` | All publication figures: quality distributions, forest plot, quantile regression, Oaxaca-Blinder waterfall, paradox scatter, love plot, PS overlap, LOO influence |

## Data

These scripts expect the analysis-ready dataset at `../data/analysis_sample.csv`. This file is not included in the public repository.

To construct the analysis sample, merge the following publicly available sources and filter to BV + Stichting providers with operating revenue >= EUR 2M:

- **DigiMV financial data** (2022-2024): [jaarverantwoordingzorg.nl](https://www.jaarverantwoordingzorg.nl)
- **PREM quality data** (2022-2024): [zorginzicht.nl](https://www.zorginzicht.nl/openbare-data/open-data-verpleeghuiszorg)

### Required variables in `analysis_sample.csv`

| Variable | Description |
|----------|-------------|
| `code` | Provider identifier |
| `year` | Reporting year (2022, 2023, 2024) |
| `bv_dummy` | 1 = BV (for-profit), 0 = Stichting (nonprofit) |
| `vphz_score` | VPHZ overall experience score (0-10) |
| `wv_score` | WV overall experience score (0-10) |
| `log_revenue` | Log of operating revenue |
| `agency_share` | External cost share (outsourced costs / total costs) |
| `sickness_rate` | Sickness absence rate |
| `equity_ratio` | Equity / total assets |
| `group_member` | 1 = part of a care group |
| `region` | Provider region (for regional fixed effects) |
| `has_vphz` | 1 = provider has VPHZ quality data |
| `has_wv` | 1 = provider has WV quality data |

The sample comprises ~1,486 BV + Stichting provider-years from 591 unique providers (2022-2024).

## Key results to verify

| Specification | VPHZ beta(BV) | p-value |
|---------------|-----------|---------|
| CRE / Mundlak (preferred) | +0.259 | 0.002 |
| Pooled OLS | +0.301 | <0.001 |
| RE-GLS | +0.339 | <0.001 |
| PSM bias-corrected NN | +0.396 | 0.025 |
| IPW (trimmed) | +0.344 | <0.001 |
| Overlap weighting | +0.321 | <0.001 |

Sensitivity: E-value = 2.53, Oster delta* = 1.26, permutation p = 0.0016, LOO 54/54 significant.

## Random seed

All stochastic procedures use `set.seed(42)`.

## Note on reproducibility

Results are produced using established R packages (`plm`, `MatchIt`, `sampleSelection`, `EValue`). Minor numerical differences (order 10^-3) between runs may occur in bootstrapped standard errors; point estimates from analytical models are deterministic.
