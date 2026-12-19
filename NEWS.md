# PMLE4SCR 0.2.0

## New features

- Fitted models now have classes `"PMLE4SCR"` and `"MLE4SCR"`, with S3 methods
  for `print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `logLik()`,
  `plot()`, and `predict()`.
- New S3 generic `kendall_tau()` computes group-specific Kendall's tau with
  delta-method standard errors and confidence intervals.
- `fitSPT()` now returns the maximized log-likelihood (`loglik`).
- Intercept-only marginal models (`T.fmla = ~ 1` or `D.fmla = ~ 1`) are now
  supported.
- New dataset `colonSCR`, a wide-format version of `survival::colon`.

## Bug fixes

- `MLE4SCR()` now returns the simultaneous MLE for the terminal event margin
  (`betaD`, `dLambdaD`, and `thetaD.cov`). Version 0.1.0 returned the
  first-stage estimates for these components, so their values differ from
  those of version 0.1.0.

## Input checks

- `PMLE4SCR()` and `MLE4SCR()` now stop with an informative error if a
  variable used in the model has missing values, if an event indicator is not
  coded 0/1, if a non-terminal event time exceeds the terminal event time, or
  if `initial` does not have the required length.

# PMLE4SCR 0.1.0

- Initial CRAN release.
