# PMLE4SCR <img src="https://www.r-pkg.org/badges/version/PMLE4SCR" align="right"/>

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![CRAN status](https://www.r-pkg.org/badges/version/PMLE4SCR)](https://CRAN.R-project.org/package=PMLE4SCR)

## Overview

**PMLE4SCR** is an R package for fitting copula-based regression models for
semi-competing risks data, where a non-terminal event (e.g., disease relapse)
is subject to dependent censoring by a terminal event (e.g., death), but not
vice versa. The package implements:

- **Two-stage pseudo maximum likelihood estimation (PMLE)** — computationally
  efficient, robust to copula misspecification
- **Simultaneous maximum likelihood estimation (MLE)** — asymptotically
  efficient under correct model specification

Marginal distributions are modeled via semiparametric transformation models
(proportional hazards and proportional odds), and the dependence structure is
captured through a parametric copula with optional covariate-dependent
parameters. Analytic sandwich variance estimators are provided for all
parameters, enabling inference without bootstrap resampling.

## What's New in Version 0.2.0

- Added S3 methods: print, summary, coef, vcov, confint, logLik, plot, predict
- Added kendall_tau() for group-specific Kendall's tau with delta-method
  standard errors and confidence intervals. The intervals are computed on the
  unrestricted linear-predictor scale and transformed back, so they always
  stay inside the range of Kendall's tau
- predict() and plot() compute pointwise confidence intervals for marginal
  survival probabilities on the log(-log) scale, so they stay in [0, 1]. The
  standard errors use the covariance matrix stored in the fitted object (for
  PMLE4SCR, the Stage-2 sandwich covariance that accounts for Stage 1), and
  proportional-odds margins (`Gfun = "PO"`) are supported
- plot() produces marginal survival curves with pointwise confidence intervals
  directly from fitted objects, with a `panel` argument to choose between
  side-by-side, combined (T and D overlaid), or single-curve layouts, and
  an adjustable `linewidth`. Legend entries follow the factor-level order
  of the covariate
- logLik(), AIC() and BIC() count only the finite-dimensional parameters
  (copula parameters and regression coefficients); the nonparametric baseline
  jumps are not counted. For PMLE4SCR the log-likelihood is a pseudo
  log-likelihood, so AIC/BIC are meant for comparing copula families fitted
  to the same data with the same margins
- Added support for intercept-only marginal models (`T.fmla = ~ 1` or
  `D.fmla = ~ 1`), useful for exploratory analysis of the dependence
  structure without covariates
- `fitSPT()` now returns the maximized log-likelihood (`loglik`)
- `MLE4SCR()` now returns the simultaneous MLE for the terminal event margin
  (`betaD`, `dLambdaD`, `thetaD.cov`); version 0.1.0 returned the first-stage
  estimates for these components
- `PMLE4SCR()` and `MLE4SCR()` now check the input data (missing values, 0/1
  event indicators, and the order of the two event times)
- Fixed a convergence issue in `fitSPT()` for intercept-only formulas,
  caused by an R zero-length-sequence indexing edge case
- Centralized copula-family and link-function definitions into
  `copula_register()` and `link_register()` for easier future extension
- Added `colonSCR`, a built-in wide-format dataset derived from
  `survival::colon` for semi-competing risks analysis

## Installation

Install the released version from CRAN:

```r
install.packages("PMLE4SCR")
```

To install the latest development version from GitHub:

```r
# install.packages("devtools")
devtools::install_github("michellezhou2009/PMLE4SCR")
```

## Main Functions

| Function | Description |
|---|---|
| `PMLE4SCR()` | Two-stage pseudo maximum likelihood estimation |
| `MLE4SCR()` | Simultaneous one-stage maximum likelihood estimation |
| `fitSPT()` | Fit a semiparametric transformation model for a single event |
| `predictFitSPT()` | Predict survival probabilities from a `fitSPT` object |
| `kendall_tau()` | Compute Kendall's tau with delta-method standard errors |

## Example Data

`PMLE4SCR` ships with `colonSCR`, a ready-to-use wide-format dataset
derived from `survival::colon`, with cancer recurrence and death as the
non-terminal and terminal events:

```r
data(colonSCR)
head(colonSCR)
```

See `?colonSCR` for column descriptions and the original data source.

## Supported Copula Families

| Family | Parameter range | Kendall's tau |
|---|---|---|
| Clayton | (0, ∞) | α / (α + 2) |
| Gumbel | [1, ∞) | 1 − 1/α |
| Frank | (0, ∞) | integral formula |
| Gaussian | (−1, 1) | (2/π) arcsin(α) |

Note: the Clayton and Frank copula parameters are restricted to α > 0, so only
positive dependence can be fitted with these two families.

## S3 Methods

Fitted objects of class `"PMLE4SCR"` and `"MLE4SCR"` support:

| Method | Description |
|---|---|
| `print()` | Compact parameter table with AIC/BIC |
| `summary()` | Detailed output with significance stars |
| `coef()` | List of coefficient tables for `beta_T`, `beta_D`, and `gamma` |
| `vcov()` | Variance-covariance matrix |
| `confint()` | Confidence intervals at user-specified level |
| `logLik()` | Log-likelihood (enables `AIC()` and `BIC()`; df counts finite-dimensional parameters only) |
| `plot()` | Marginal survival curves with confidence intervals |
| `predict()` | Predicted survival probabilities for new data |
| `kendall_tau()` | Group-specific Kendall's tau with delta-method SE |

## Quick Example

```r
library(PMLE4SCR)

data(BMT, package = "SemiCompRisks")
BMT$g <- factor(BMT$g, levels = c(2, 3, 1),
                labels = c("AML-low", "AML-high", "ALL"))

# Two-stage PMLE with Clayton copula
myfit <- PMLE4SCR(BMT, time = "T2", death = "T1",
                  status_time = "delta2", status_death = "delta1",
                  T.fmla = ~ g, D.fmla = ~ g,
                  copula.family = "Clayton",
                  copula.control = list(formula = ~ g))

# Model summary
summary(myfit)

# Survival curves with 95% confidence intervals
plot(myfit)

# Kendall's tau with confidence intervals
kendall_tau(myfit)

# Model selection
AIC(myfit)
BIC(myfit)

# Simultaneous MLE for comparison
myfit_mle <- MLE4SCR(BMT, time = "T2", death = "T1",
                     status_time = "delta2", status_death = "delta1",
                     T.fmla = ~ g, D.fmla = ~ g,
                     copula.family = "Clayton",
                     copula.control = list(formula = ~ g))

summary(myfit_mle)
```

### Using the built-in colonSCR dataset

```r
data(colonSCR)

myfit2 <- PMLE4SCR(colonSCR, time = "time_1", death = "time_2",
                   status_time = "status_1", status_death = "status_2",
                   T.fmla = ~ rx + age, D.fmla = ~ rx + age,
                   copula.family = "Clayton",
                   copula.control = list(formula = ~ 1))

summary(myfit2)

# Overlay the non-terminal and terminal curves in a single panel
plot(myfit2, panel = "combined")
```

## Reference

Arachchige, S. J., Chen, X., and Zhou, Q. M. (2025). Two-stage pseudo
maximum likelihood estimation of semiparametric copula-based regression
models for semi-competing risks data. *Lifetime Data Analysis*, 31, 52–75.
<https://doi.org/10.1007/s10985-024-09640-z>
