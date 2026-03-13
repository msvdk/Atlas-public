# R Replication Package: Paper 2

**"Why Do For-Profit Nursing Homes Outperform Nonprofits Under Regulated Pricing? An Oaxaca-Blinder Decomposition of the Quality Gap in Dutch Elderly Care"**

Policy Comment (companion to Paper 1), targeting *Health Policy* (Elsevier).

## Requirements

- R 4.3+
- Packages: `dplyr`, `readr`, `oaxaca`, `quantreg`, `sandwich`, `lmtest`

```r
install.packages(c("dplyr", "readr", "oaxaca", "quantreg", "sandwich", "lmtest"))
```

## Quick start

```bash
cd paper2_oaxaca_drivers/replication_r
Rscript 00_master.R
```

## Scripts

| Script | Description |
|--------|-------------|
| `00_master.R` | Run all analysis scripts in order |
| `02_oaxaca_blinder.R` | Threefold OB decomposition using the `oaxaca` package (Hlavac 2022) |
| `03_supplementary.R` | Within-ownership OLS regressions + quantile regression (`quantreg`) |

## Data

These scripts expect the analysis-ready dataset at `../data/analysis_sample.csv`. This file is not included in the public repository.

To construct the analysis sample, merge the following publicly available sources and filter to BV + Stichting providers with VPHZ quality data:

- **DigiMV financial data** (2022-2024): [jaarverantwoordingzorg.nl](https://www.jaarverantwoordingzorg.nl)
- **PREM quality data** (2022-2024): [zorginzicht.nl](https://www.zorginzicht.nl/openbare-data/open-data-verpleeghuiszorg)

See Paper 1 README for full variable definitions. The Paper 2 sample is the VPHZ subsample (~761 observations from 318 providers).

## Key results to verify

Paper 2 cites from Paper 1 (not re-estimated here):
- CRE beta = +0.259, p = 0.002

Paper 2 produces:
- Total VPHZ gap: +0.412
- Endowments: +0.103 (25%), Coefficients: +0.489 (119%), Interaction: -0.180 (-44%)
- Sickness absence is largest explained component: +0.137 (33% of gap)
- Within-ownership (Stichting): agency share -2.91 (p<0.001), sickness -0.052 (p<0.001)
- Quantile BV coefficient: significant from 10th through 75th percentile

## Methodological references

- Oaxaca R (1973). Male-female wage differentials. *Int Econ Rev*, 14(3):693-709.
- Blinder AS (1973). Wage discrimination. *J Hum Resour*, 8(4):436-455.
- Jann B (2008). The Blinder-Oaxaca decomposition for linear regression models. *Stata J*, 8(4):453-479.
- Hlavac M (2022). oaxaca: Blinder-Oaxaca Decomposition in R. R package.
- Koenker R (2005). *Quantile Regression*. Cambridge University Press.

## Random seed

All stochastic procedures use `set.seed(42)`.

## Note on reproducibility

The decomposition uses the `oaxaca` package (Hlavac 2022), which implements the standard Jann (2008) threefold methodology. Quantile regressions use `quantreg` (Koenker 2005) with clustered bootstrap standard errors. Minor numerical differences (order 10^-3) between runs may occur in bootstrapped quantities.
