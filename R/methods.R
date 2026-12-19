#' @importFrom stats AIC BIC pnorm qnorm setNames symnum
#' @importFrom stats qnorm pnorm symnum model.matrix median setNames
NULL

# =============================================================================
# print.PMLE4SCR
# =============================================================================

#' Print method for a PMLE4SCR object
#'
#' @description
#' Prints a compact summary of a fitted \code{PMLE4SCR} model, including
#' copula family, sample size, parameter estimates, standard errors,
#' z-statistics, p-values, and model selection criteria (AIC, BIC).
#'
#' @param x an object of class \code{"PMLE4SCR"} returned by \code{\link{PMLE4SCR}}.
#' @param digits number of significant digits to display. Default is 4.
#' @param ... further arguments (currently ignored).
#'
#' @return the input object \code{x}, invisibly.
#'
#' @seealso \code{\link{PMLE4SCR}} to fit the model; \code{\link{summary.PMLE4SCR}}
#'   for a detailed table with significance stars.
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                   status_time = "delta2", status_death = "delta1",
#'                   T.fmla = ~ g, D.fmla = ~ g,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ 1),
#'                   initial = NULL)
#' print(myfit)
#'
#' }
#'
#' @exportS3Method print PMLE4SCR

print.PMLE4SCR = function(x, digits = 4, ...) {

  if (!inherits(x, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")

  cat("Two-Stage Pseudo Maximum Likelihood Estimation\n")
  cat("Copula-Based Semi-Competing Risks Model\n")
  cat(strrep("-", 65), "\n")
  cat("Copula family                  :", x$call$copula.family, sprintf("(link = %s)", x$call$copula.link.name), "\n")
  cat("Copula formula                 :", deparse(x$call$copula.fmla), "\n")
  cat("Non-terminal marginal survival :", x$call$time, deparse(x$call$T.fmla), "\n")
  cat("Terminal marginal survival     :", x$call$death, deparse(x$call$D.fmla), "\n")
  cat("Sample size                    :", x$n_obs, "\n")
  cat(strrep("-", 65), "\n")

  # Copula parameter table
  cat("\nCopula parameter (gamma):\n")
  gam = x$gamma
  p = 2 * pnorm(-abs(gam$est / gam$se))
  gam$z = round(gam$est / gam$se, digits)
  gam$est = round(gam$est, digits)
  gam$se = round(gam$se,  digits)
  gam[["Pr(>|z|)"]] = format(round(p, digits), nsmall = digits)
  print(format(gam, justify = "right"), row.names = FALSE, quote = FALSE)

  # betaT table
  cat("\nNon-terminal marginal coefficients (beta_T):\n")
  if (nrow(x$betaT) == 0) {
    cat("  (intercept-only model)\n")
  } else {
    bT = x$betaT
    p = 2 * pnorm(-abs(bT$est / bT$se))
    bT$z = round(bT$est / bT$se, digits)
    bT$est = round(bT$est, digits)
    bT$se = round(bT$se,  digits)
    bT[["Pr(>|z|)"]] = format(round(p, digits), nsmall = digits)
    print(format(bT, justify = "right"), row.names = FALSE, quote = FALSE)
  }

  # betaD table
  cat("\nTerminal marginal coefficients (beta_D):\n")
  if (nrow(x$betaD) == 0) {
    cat("  (intercept-only model)\n")
  } else {
    bD = x$betaD
    p = 2 * pnorm(-abs(bD$est / bD$se))
    bD$z = round(bD$est / bD$se, digits)
    bD$est = round(bD$est, digits)
    bD$se = round(bD$se,  digits)
    bD[["Pr(>|z|)"]] = format(round(p, digits), nsmall = digits)
    print(format(bD, justify = "right"), row.names = FALSE, quote = FALSE)
  }

  cat(strrep("-", 65), "\n")
  n_par = .n_par_scr(x)

  cat(sprintf("Log-likelihood : %-10s   AIC : %-10s   BIC : %s\n",
              round(x$loglik, digits),
              round(-2 * x$loglik + 2 * n_par, digits),
              round(-2 * x$loglik + log(x$n_obs) * n_par, digits)))

  invisible(x)
}


# =============================================================================
# print.MLE4SCR
# =============================================================================

#' Print method for a MLE4SCR object
#'
#' @description
#' Prints a compact summary of a fitted \code{MLE4SCR} model, including
#' copula family, sample size, parameter estimates, standard errors,
#' z-statistics, p-values, and model selection criteria (AIC, BIC).
#'
#' @param x an object of class \code{"MLE4SCR"} returned by \code{\link{MLE4SCR}}.
#' @param digits number of significant digits to display. Default is 4.
#' @param ... further arguments (currently ignored).
#'
#' @return the input object \code{x}, invisibly.
#'
#' @seealso \code{\link{MLE4SCR}} to fit the model; \code{\link{summary.MLE4SCR}}
#'   for a detailed table with significance stars.
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = MLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' print(myfit)
#'
#'
#' }
#'
#' @exportS3Method print MLE4SCR

print.MLE4SCR = function(x, digits = 4, ...) {

  if (!inherits(x, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")

  cat("Simultaneous Maximum Likelihood Estimation\n")
  cat("Copula-Based Semi-Competing Risks Model\n")
  cat(strrep("-", 65), "\n")
  cat("Copula family                  :", x$call$copula.family, sprintf("(link = %s)", x$call$copula.link.name), "\n")
  cat("Copula formula                 :", deparse(x$call$copula.fmla), "\n")
  cat("Non-terminal marginal survival :", x$call$time, deparse(x$call$T.fmla), "\n")
  cat("Terminal marginal survival     :", x$call$death,
      deparse(x$call$D.fmla), "\n")
  cat("Sample size                    :", x$n_obs, "\n")
  cat(strrep("-", 65), "\n")

  # Copula parameter table
  cat("\nCopula parameter (gamma):\n")
  gam = x$gamma
  p = 2 * pnorm(-abs(gam$est / gam$se))
  gam$z = round(gam$est / gam$se, digits)
  gam$est = round(gam$est, digits)
  gam$se = round(gam$se,  digits)
  gam[["Pr(>|z|)"]] = format(round(p, digits), nsmall = digits)
  print(format(gam, justify = "right"), row.names = FALSE, quote = FALSE)

  # betaT table
  cat("\nNon-terminal marginal coefficients (beta_T):\n")
  if (nrow(x$betaT) == 0) {
    cat("  (intercept-only model)\n")
  } else {
    bT = x$betaT
    p = 2 * pnorm(-abs(bT$est / bT$se))
    bT$z = round(bT$est / bT$se, digits)
    bT$est = round(bT$est, digits)
    bT$se = round(bT$se,  digits)
    bT[["Pr(>|z|)"]] = format(round(p, digits), nsmall = digits)
    print(format(bT, justify = "right"), row.names = FALSE, quote = FALSE)
  }

  # betaD table
  cat("\nTerminal marginal coefficients (beta_D):\n")
  if (nrow(x$betaD) == 0) {
    cat("  (intercept-only model)\n")
  } else {
    bD = x$betaD
    p = 2 * pnorm(-abs(bD$est / bD$se))
    bD$z = round(bD$est / bD$se, digits)
    bD$est = round(bD$est, digits)
    bD$se = round(bD$se,  digits)
    bD[["Pr(>|z|)"]] = format(round(p, digits), nsmall = digits)
    print(format(bD, justify = "right"), row.names = FALSE, quote = FALSE)
  }

  cat(strrep("-", 65), "\n")
  n_par = .n_par_scr(x)

  cat(sprintf("Log-likelihood : %-10s   AIC : %-10s   BIC : %s\n",
              round(x$loglik, digits),
              round(-2 * x$loglik + 2 * n_par, digits),
              round(-2 * x$loglik + log(x$n_obs) * n_par, digits)))

  invisible(x)
}


# =============================================================================
# .zp_stats
# Internal helper: compute z-statistic and two-sided p-value from est/se.
# Shared by .coef_table() (coef()) and .summary_table() (summary()) so the
# same formula isn't duplicated in multiple places.
# =============================================================================

.zp_stats = function(est, se) {
  z = est / se
  p = 2 * pnorm(-abs(z))
  list(z = z, p = p)
}

# =============================================================================
# .add_stars
# Internal helper: significance stars from a vector of p-values.
# =============================================================================

.add_stars = function(p) {
  as.character(symnum(
    p,
    cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
    symbols   = c("***", "**", "*", ".", " "),
    legend    = FALSE))
}

# =============================================================================
# .coef_table
# Internal helper: build a Parameter / Estimate / SE / P-value data frame
# from a para/est/se summary block (object$gamma, object$betaT, object$betaD).
# =============================================================================

.coef_table = function(df, digits = 4) {
  if (nrow(df) == 0) {
    return(data.frame(Parameter = character(0), Estimate = numeric(0),
                      SE = numeric(0), z = numeric(0),
                      `Pr(>|z|)` = character(0), ` ` = character(0),
                      check.names = FALSE))
  }
  zp = .zp_stats(df$est, df$se)
  data.frame(
    Parameter  = df$para,
    Estimate   = round(df$est, digits),
    SE         = round(df$se, digits),
    z          = round(zp$z, digits),
    `Pr(>|z|)` = format(round(zp$p, digits), nsmall = digits),
    ` `        = .add_stars(zp$p),
    check.names = FALSE,
    row.names   = NULL
  )
}


# =============================================================================
# coef.PMLE4SCR
# =============================================================================

#' Extract model coefficients from a PMLE4SCR object
#'
#' @description
#' Extracts the regression coefficients from a fitted \code{PMLE4SCR} model
#' as a list of three data frames: the copula parameter (\code{gamma}),
#' non-terminal event coefficients (\code{beta_T}), and terminal event
#' coefficients (\code{beta_D}). Baseline jump parameters (dLambdaT,
#' dLambdaD) are excluded. Each data frame reports \code{Parameter},
#' \code{Estimate}, \code{SE}, \code{z}, and \code{Pr(>|z|)} with
#' significance stars.
#'
#' @param object an object of class \code{"PMLE4SCR"} returned by
#'   \code{\link{PMLE4SCR}}.
#' @param digits number of significant digits to display. Default is 4.
#' @param ... further arguments (currently ignored).
#'
#' @return a list with three components: \code{beta_T}, \code{beta_D}, and
#'   \code{gamma}. Each is a data frame with columns \code{Parameter},
#'   \code{Estimate}, \code{SE}, \code{z}, and \code{Pr(>|z|)}.
#'
#' @seealso \code{\link{PMLE4SCR}}, \code{\link{confint.PMLE4SCR}},
#' \code{\link{vcov.PMLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g <- factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit <- PMLE4SCR(BMT, time = "T2", death = "T1",
#'                   status_time = "delta2", status_death = "delta1",
#'                   T.fmla = ~ g, D.fmla = ~ g,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ 1),
#'                   initial = NULL)
#' coef(myfit)
#' coef(myfit)$beta_T
#'
#'
#' }
#'
#' @exportS3Method coef PMLE4SCR

coef.PMLE4SCR = function(object, digits = 4, ...) {

  if (!inherits(object, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")

  list(
    beta_T = .coef_table(object$betaT, digits),
    beta_D = .coef_table(object$betaD, digits),
    gamma  = .coef_table(object$gamma, digits)
  )
}

# =============================================================================
# coef.MLE4SCR
# =============================================================================

#' Extract model coefficients from a MLE4SCR object
#'
#' @description
#' Extracts the regression coefficients from a fitted \code{MLE4SCR} model
#' as a list of three data frames: the copula parameter (\code{gamma}),
#' non-terminal event coefficients (\code{beta_T}), and terminal event
#' coefficients (\code{beta_D}). Baseline jump parameters (dLambdaT,
#' dLambdaD) are excluded. Each data frame reports \code{Parameter},
#' \code{Estimate}, \code{SE}, \code{z}, and \code{Pr(>|z|)} with
#' significance stars.
#'
#' @param object an object of class \code{"MLE4SCR"} returned by
#'   \code{\link{MLE4SCR}}.
#' @param digits number of significant digits to display. Default is 4.
#' @param ... further arguments (currently ignored).
#'
#' @return a list with three components: \code{beta_T}, \code{beta_D}, and
#'   \code{gamma}. Each is a data frame with columns \code{Parameter},
#'   \code{Estimate}, \code{SE}, \code{z}, and \code{Pr(>|z|)}.
#'
#' @seealso \code{\link{MLE4SCR}}, \code{\link{confint.MLE4SCR}},
#'   \code{\link{vcov.MLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g <- factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit <- MLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' coef(myfit)
#' coef(myfit)$beta_T
#'
#'
#'
#' }
#'
#' @exportS3Method coef MLE4SCR

coef.MLE4SCR = function(object, digits = 4, ...) {

  if (!inherits(object, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")

  list(
    beta_T = .coef_table(object$betaT, digits),
    beta_D = .coef_table(object$betaD, digits),
    gamma  = .coef_table(object$gamma, digits)
  )
}

# =============================================================================
# logLik.PMLE4SCR
# =============================================================================

#' Log-likelihood for a PMLE4SCR object
#'
#' @description
#' Returns the log-likelihood of a fitted \code{PMLE4SCR} model, with the
#' degrees of freedom and number of observations as attributes, so that
#' \code{AIC} and \code{BIC} can be computed.
#'
#' @param object an object of class \code{"PMLE4SCR"}.
#' @param ... further arguments (currently ignored).
#'
#' @details
#' For \code{PMLE4SCR} the value is a pseudo log-likelihood: the Stage I
#' estimate of the terminal-event margin is plugged in, so standard AIC
#' theory does not apply directly. The degrees of freedom count only the
#' finite-dimensional parameters (copula parameters gamma, betaT and
#' betaD); the nonparametric baseline jumps are not counted. AIC and BIC
#' are meaningful for comparing models fitted to the same data with the
#' same margins and different copula families.
#'
#' @return an object of class \code{"logLik"}.
#'
#' @exportS3Method logLik PMLE4SCR

logLik.PMLE4SCR = function(object, ...) {

  if (!inherits(object, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")

  val = object$loglik
  attr(val, "df")   = .n_par_scr(object)
  attr(val, "nobs") = object$n_obs
  class(val) = "logLik"
  val
}

# =============================================================================
# logLik.MLE4SCR
# =============================================================================

#' Log-likelihood for a MLE4SCR object
#'
#' @description
#' Returns the log-likelihood of a fitted \code{MLE4SCR} model, with the
#' degrees of freedom and number of observations as attributes, so that
#' \code{AIC} and \code{BIC} can be computed.
#'
#' @param object an object of class \code{"MLE4SCR"}.
#' @param ... further arguments (currently ignored).
#'
#' @details
#' The degrees of freedom count only the finite-dimensional parameters
#' (gamma, betaT and betaD); the nonparametric baseline jumps are not
#' counted. AIC and BIC are meaningful for comparing models fitted to the
#' same data with the same margins and different copula families.
#'
#' @return an object of class \code{"logLik"}.
#'
#' @exportS3Method logLik MLE4SCR

logLik.MLE4SCR = function(object, ...) {

  if (!inherits(object, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")

  val = object$loglik
  attr(val, "df")   = .n_par_scr(object)
  attr(val, "nobs") = object$n_obs
  class(val) = "logLik"
  val
}

# =============================================================================
# confint.PMLE4SCR
# =============================================================================

#' Confidence intervals for a PMLE4SCR object
#'
#' @description
#' Computes confidence intervals for the regression coefficients of a fitted
#' \code{PMLE4SCR} model, including copula parameter (gamma), non-terminal
#' event coefficients (betaT), and terminal event coefficients (betaD).
#' Baseline jump parameters (dLambdaT, dLambdaD) are excluded.
#'
#' @param object an object of class \code{"PMLE4SCR"} returned by
#'   \code{\link{PMLE4SCR}}.
#' @param parm an optional character vector specifying which parameters to
#'   include. If \code{NULL} (default), confidence intervals for all
#'   regression coefficients are returned.
#' @param level confidence level. Default is 0.95.
#' @param ... further arguments (currently ignored).
#'
#' @return a matrix with two columns giving the lower and upper confidence
#'   limits for each parameter. The column names indicate the confidence
#'   level (e.g., \code{"2.5 \%"} and \code{"97.5 \%"} for 95\% CI).
#'
#' @seealso \code{\link{PMLE4SCR}}, \code{\link{coef.PMLE4SCR}},
#'   \code{\link{vcov.PMLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                   status_time = "delta2", status_death = "delta1",
#'                   T.fmla = ~ g, D.fmla = ~ g,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ 1),
#'                   initial = NULL)
#' confint(myfit)
#' confint(myfit, level = 0.99)
#' confint(myfit, parm = "beta_T.gAML-high")
#'
#'
#' }
#'
#' @exportS3Method confint PMLE4SCR

confint.PMLE4SCR = function(object, parm = NULL, level = 0.95, ...) {

  if (!inherits(object, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")

  .confint_scr(object, parm, level)
}

# =============================================================================
# confint.MLE4SCR
# =============================================================================

#' Confidence intervals for a MLE4SCR object
#'
#' @description
#' Computes confidence intervals for the regression coefficients of a fitted
#' \code{MLE4SCR} model, including copula parameter (gamma), non-terminal
#' event coefficients (betaT), and terminal event coefficients (betaD).
#' Baseline jump parameters (dLambdaT, dLambdaD) are excluded.
#'
#' @param object an object of class \code{"MLE4SCR"} returned by
#'   \code{\link{MLE4SCR}}.
#' @param parm an optional character vector specifying which parameters to
#'   include. If \code{NULL} (default), confidence intervals for all
#'   regression coefficients are returned.
#' @param level confidence level. Default is 0.95.
#' @param ... further arguments (currently ignored).
#'
#' @return a matrix with two columns giving the lower and upper confidence
#'   limits for each parameter. The column names indicate the confidence
#'   level (e.g., \code{"2.5 \%"} and \code{"97.5 \%"} for 95\% CI).
#'
#'
#' @seealso \code{\link{MLE4SCR}}, \code{\link{coef.MLE4SCR}},
#'   \code{\link{vcov.MLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = MLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' confint(myfit)
#' confint(myfit, level = 0.99)
#' confint(myfit, parm = "beta_T.gAML-high")
#'
#'
#'
#' }
#'
#' @exportS3Method confint MLE4SCR

confint.MLE4SCR = function(object, parm = NULL, level = 0.95, ...) {

  if (!inherits(object, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")

  .confint_scr(object, parm, level)
}


# =============================================================================
# .prefix_names
# Internal helper: paste0(prefix, x), but returns character(0) if x is
# empty (e.g. an intercept-only betaT/betaD) instead of the length-1
# "prefix" string. Avoids paste0()'s recycle0 = TRUE argument, which
# requires R >= 4.0.1 -- this works on any R version.
# =============================================================================

.prefix_names = function(prefix, x) {
  if (length(x) == 0) return(character(0))
  paste0(prefix, x)
}

# =============================================================================
# internal helper
# =============================================================================

.confint_scr = function(object, parm, level) {
  alpha = 1 - level
  z = qnorm(1 - alpha / 2)

  # combine all regression parameters
  est = c(
    setNames(object$gamma$est, paste0("gamma.", object$gamma$para)),
    setNames(object$betaT$est, .prefix_names("beta_T.", object$betaT$para)),
    setNames(object$betaD$est, .prefix_names("beta_D.", object$betaD$para))
  )
  se = c(
    setNames(object$gamma$se, paste0("gamma.", object$gamma$para)),
    setNames(object$betaT$se, .prefix_names("beta_T.", object$betaT$para)),
    setNames(object$betaD$se, .prefix_names("beta_D.", object$betaD$para))
  )

  # filter by parm if specified
  if (!is.null(parm)) {
    est = est[parm]
    se = se[parm]
  }

  ci = cbind(est - z * se, est + z * se)
  colnames(ci) = c(paste0(round(alpha/2 * 100, 1), " %"),
                   paste0(round((1 - alpha/2) * 100, 1), " %"))
  ci
}


# =============================================================================
# summary.PMLE4SCR
# =============================================================================

#' Summary method for a PMLE4SCR object
#'
#' @description
#' Produces a detailed summary of a fitted \code{PMLE4SCR} model, including
#' parameter estimates, standard errors, z-statistics, p-values, and
#' significance stars for the copula parameter (gamma), non-terminal event
#' coefficients (beta_T), and terminal event coefficients (beta_D). For
#' Kendall's tau with delta-method standard errors, use the standalone
#' \code{\link{kendall_tau}} function.
#'
#' @param object an object of class \code{"PMLE4SCR"} returned by
#'   \code{\link{PMLE4SCR}}.
#' @param digits number of significant digits to display. Default is 4.
#' @param ... further arguments (currently ignored).
#'
#' @return an object of class \code{"summary.PMLE4SCR"}, with components
#'   \code{gamma}, \code{betaT}, \code{betaD} (each a data frame with
#'   \code{Parameter}, \code{Estimate}, \code{SE}, \code{z}, and
#'   \code{Pr(>|z|)}), plus \code{loglik}, \code{aic}, and \code{bic}.
#'   Auto-prints via \code{\link{print.summary.PMLE4SCR}} unless assigned.
#'
#' @seealso \code{\link{PMLE4SCR}}, \code{\link{print.PMLE4SCR}},
#'   \code{\link{plot.PMLE4SCR}}, \code{\link{kendall_tau}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                   status_time = "delta2", status_death = "delta1",
#'                   T.fmla = ~ g, D.fmla = ~ g,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ 1),
#'                   initial = NULL)
#' summary(myfit)
#' s = summary(myfit)
#' s$gamma
#'
#'
#' }
#'
#' @exportS3Method summary PMLE4SCR

summary.PMLE4SCR = function(object, digits = 4, ...) {
  if (!inherits(object, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")
  out = .summary_scr(object, digits, method = "Two-Stage Pseudo Maximum Likelihood Estimation")
  class(out) = "summary.PMLE4SCR"
  out
}

# =============================================================================
# summary.MLE4SCR
# =============================================================================

#' Summary method for a MLE4SCR object
#'
#' @description
#' Produces a detailed summary of a fitted \code{MLE4SCR} model, including
#' parameter estimates, standard errors, z-statistics, p-values, and
#' significance stars for the copula parameter (gamma), non-terminal event
#' coefficients (beta_T), and terminal event coefficients (beta_D). For
#' Kendall's tau with delta-method standard errors, use the standalone
#' \code{\link{kendall_tau}} function.
#'
#' @param object an object of class \code{"MLE4SCR"} returned by
#'   \code{\link{MLE4SCR}}.
#' @param digits number of significant digits to display. Default is 4.
#' @param ... further arguments (currently ignored).
#'
#' @return an object of class \code{"summary.MLE4SCR"}, with components
#'   \code{gamma}, \code{betaT}, \code{betaD} (each a data frame with
#'   \code{Parameter}, \code{Estimate}, \code{SE}, \code{z}, and
#'   \code{Pr(>|z|)}), plus \code{loglik}, \code{aic}, and \code{bic}.
#'   Auto-prints via \code{\link{print.summary.MLE4SCR}} unless assigned.
#'
#' @seealso \code{\link{MLE4SCR}}, \code{\link{print.MLE4SCR}},
#'   \code{\link{plot.MLE4SCR}}, \code{\link{kendall_tau}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = MLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' summary(myfit)
#' s = summary(myfit)
#' s$gamma
#'
#'
#' }
#'
#' @exportS3Method summary MLE4SCR

summary.MLE4SCR = function(object, digits = 4, ...) {
  if (!inherits(object, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")
  out = .summary_scr(object, digits, method = "Simultaneous Maximum Likelihood Estimation")
  class(out) = "summary.MLE4SCR"
  out
}

# =============================================================================
# internal helper
# =============================================================================

.summary_scr = function(object, digits, method) {

  n_par = .n_par_scr(object)

  list(
    method = method,
    call   = object$call,
    n_obs  = object$n_obs,
    loglik = object$loglik,
    aic    = -2 * object$loglik + 2 * n_par,
    bic    = -2 * object$loglik + log(object$n_obs) * n_par,
    gamma  = .coef_table(object$gamma, digits),
    betaT  = .coef_table(object$betaT, digits),
    betaD  = .coef_table(object$betaD, digits),
    digits = digits
  )
}


# =============================================================================
# print.summary.PMLE4SCR / print.summary.MLE4SCR
# =============================================================================

#' Print method for a summary.PMLE4SCR object
#'
#' @description
#' Prints a formatted table of parameter estimates, standard errors,
#' z-statistics, p-values, and significance stars for an object returned
#' by \code{\link{summary.PMLE4SCR}}.
#'
#' @param x an object of class \code{"summary.PMLE4SCR"} returned by
#'   \code{\link{summary.PMLE4SCR}}.
#' @param ... further arguments (currently ignored).
#'
#' @return the input object \code{x}, invisibly.
#'
#' @seealso \code{\link{summary.PMLE4SCR}}, \code{\link{print.PMLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                   status_time = "delta2", status_death = "delta1",
#'                   T.fmla = ~ g, D.fmla = ~ g,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ 1),
#'                   initial = NULL)
#' s = summary(myfit)
#' print(s)
#'
#'
#' }
#'
#' @exportS3Method print summary.PMLE4SCR

print.summary.PMLE4SCR = function(x, ...) {
  .print_summary_scr(x)
}

#' Print method for a summary.MLE4SCR object
#'
#' @description
#' Prints a formatted table of parameter estimates, standard errors,
#' z-statistics, p-values, and significance stars for an object returned
#' by \code{\link{summary.MLE4SCR}}.
#'
#' @param x an object of class \code{"summary.MLE4SCR"} returned by
#'   \code{\link{summary.MLE4SCR}}.
#' @param ... further arguments (currently ignored).
#'
#' @return the input object \code{x}, invisibly.
#'
#' @seealso \code{\link{summary.MLE4SCR}}, \code{\link{print.MLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' myfit = MLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' s = summary(myfit)
#' print(s)
#'
#'
#' }
#'
#' @exportS3Method print summary.MLE4SCR

print.summary.MLE4SCR = function(x, ...) {
  .print_summary_scr(x)
}

# =============================================================================
# .print_summary_scr
# Internal helper: shared printing logic for summary.PMLE4SCR /
# summary.MLE4SCR objects. Each table (gamma/betaT/betaD) already has
# Parameter/Estimate/SE/z/Pr(>|z|)/stars from .coef_table() -- just format
# column headers and print.
# =============================================================================

.print_summary_scr = function(x) {

  print_table = function(tbl, label) {
    cat("\n", label, ":\n", sep = "")
    if (nrow(tbl) == 0) {
      cat("  (intercept-only model)\n")
      return(invisible(NULL))
    }
    disp = tbl
    colnames(disp) = c("para", "est", "se", "z", "Pr(>|z|)", "")
    print(format(disp, justify = "right"), row.names = FALSE, quote = FALSE)
  }

  cat("\n", x$method, "\n", sep = "")
  cat("Copula-Based Semi-Competing Risks Model\n")
  cat(strrep("-", 65), "\n")
  cat("Copula family                  :", x$call$copula.family,
      sprintf("(link = %s)", x$call$copula.link.name), "\n")
  cat("Copula formula                 :", deparse(x$call$copula.fmla), "\n")
  cat("Non-terminal marginal survival :", x$call$time,
      deparse(x$call$T.fmla), "\n")
  cat("Terminal marginal survival     :", x$call$death,
      deparse(x$call$D.fmla), "\n")
  cat("Sample size                    :", x$n_obs, "\n")
  cat(strrep("-", 65), "\n")
  cat(sprintf("Log-likelihood : %-10s   AIC : %-10s   BIC : %s\n",
              round(x$loglik, x$digits),
              round(x$aic, x$digits),
              round(x$bic, x$digits)))
  cat(strrep("-", 65), "\n")

  print_table(x$gamma, "Copula parameter (gamma)")
  print_table(x$betaT, "Non-terminal marginal coefficients (beta_T)")
  print_table(x$betaD, "Terminal marginal coefficients (beta_D)")

  cat("\n---\n")
  cat("Signif. codes: 0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  invisible(x)
}

# =============================================================================
# kendall_tau - standalone function for Kendall's tau estimation
# =============================================================================

#' Compute Kendall's tau from a fitted PMLE4SCR or MLE4SCR object
#'
#' @description
#' Computes Kendall's tau with delta-method standard errors and
#' confidence limits. The limits are built on the unrestricted scale of
#' the copula linear predictor \eqn{\eta = \gamma^\top \tilde z}: a Wald
#' interval \eqn{\hat\eta \pm z_{1-\alpha/2}\,\mathrm{SE}(\hat\eta)} is
#' formed and then mapped through the monotone link and tau functions, so
#' the limits always lie in the valid range of tau and are in general
#' asymmetric around the estimate. For a
#' constant copula (\code{formula = ~ 1}), a single tau is returned. For a
#' group-varying copula, tau is evaluated at user-supplied covariate profiles
#' or constructed automatically: all unique combinations of categorical
#' variable levels, with each continuous variable fixed at its median value
#' in the original data. Binary numeric variables (coded as 0/1) are
#' automatically treated as categorical.
#'
#' @param object a fitted object of class \code{"PMLE4SCR"} or \code{"MLE4SCR"}.
#' @param groups an optional data frame whose columns match the variables in
#'   \code{copula.control$formula}. Each row defines one covariate profile
#'   for which tau is evaluated. If \code{NULL} (default), groups are
#'   constructed automatically: all combinations of categorical variable
#'   levels at the median of each continuous variable.
#' @param level confidence level for the confidence interval. Default is 0.95.
#' @param digits number of significant digits. Default is 4.
#' @param ... further arguments (currently ignored).
#'
#' @return a data frame with columns: \code{group}, \code{alpha},
#'   \code{tau}, \code{se}, \code{lower}, \code{upper}. Here \code{se} is
#'   the delta-method standard error of tau, whereas \code{lower} and
#'   \code{upper} are the confidence limits obtained on the \eqn{\eta}
#'   scale and transformed back to the tau scale (hence not equal to
#'   \code{tau} \eqn{\pm} \code{z * se}).
#'
#' @seealso \code{\link{PMLE4SCR}}, \code{\link{MLE4SCR}},
#'   \code{\link{summary.PMLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ g),
#'                  initial = NULL)
#' # automatic groups
#' kendall_tau(myfit)
#' # user-supplied groups
#' grps = data.frame(g = factor(c("AML-low", "AML-high", "ALL"),
#'                              levels = c("AML-low", "AML-high", "ALL")))
#' kendall_tau(myfit, groups = grps)
#'
#'
#'
#' data(colonSCR)
#' myfit2 = PMLE4SCR(colonSCR, time = "time_1", death = "time_2",
#'                   status_time = "status_1", status_death = "status_2",
#'                   T.fmla = ~ rx + age, D.fmla = ~ rx + age,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ 1),
#'                   initial = NULL)
#' kendall_tau(myfit2)
#'
#'
#' }
#'
#' @export

kendall_tau = function(object, ...) UseMethod("kendall_tau")

#' @rdname kendall_tau
#' @export
kendall_tau.PMLE4SCR = function(object, groups = NULL, level = 0.95,
                                digits = 4, ...) {
  .compute_tau(object, groups = groups, level = level, digits = digits)
}

#' @rdname kendall_tau
#' @export
kendall_tau.MLE4SCR = kendall_tau.PMLE4SCR

#' @export
kendall_tau.default = function(object, ...) {
  stop("object must be of class 'PMLE4SCR' or 'MLE4SCR'")
}

# =============================================================================
# .compute_tau - internal helper
# =============================================================================

.compute_tau = function(object, groups = NULL, level = 0.95, digits = 4) {

  z_val   = qnorm(1 - (1 - level) / 2)
  tau_fn  = object$Par2Tau$tau.alpha
  dtau_fn = object$Par2Tau$Dtau.alpha
  h_fn    = object$call$copula.link$h.fun
  hdot_fn = object$call$copula.link$dot.h.fun

  gamma_est = object$gamma$est
  n_gamma   = nrow(object$gamma)
  gamma_cov = object$gamma.cov

  # unrestricted scale eta = gamma' w (the linear predictor of the copula
  # regression), where the estimator is approximately normal, and its two
  # end points are then mapped through eta -> alpha = h(eta) -> tau = g(alpha).
  # For the log, log-1 and tanh links, h maps the real line onto the parameter
  # space. For the identity link (the default for the Frank copula, or an
  # option for the others), h can push alpha outside the domain of the family,
  # so alpha is truncated at the boundary of that domain. Because g(h(.)) is monotone, the min/max below makes the
  # result independent of the direction of the map. The standard error
  # reported in the output is still the delta-method standard error of tau.
  alpha_dom = switch(object$call$copula.family,
                     Clayton  = c(0, Inf),
                     Gumbel   = c(1, Inf),
                     Frank    = c(0, Inf),
                     Gaussian = c(-1, 1),
                     c(-Inf, Inf))
  tau_limits = function(eta_hat, se_eta) {
    alpha_ends = h_fn(eta_hat + c(-1, 1) * z_val * se_eta)
    alpha_ends = pmin(pmax(alpha_ends, alpha_dom[1]), alpha_dom[2])
    tau_ends   = tau_fn(alpha_ends)
    c(lower = min(tau_ends), upper = max(tau_ends))
  }


  # Scenario 1: constant copula
  if (n_gamma == 1) {
    alpha_est = h_fn(gamma_est[1])
    tau_hat   = tau_fn(alpha_est)
    hdot      = hdot_fn(gamma_est[1])
    dtau      = dtau_fn(alpha_est)
    se_tau    = sqrt(as.numeric(dtau^2 * hdot^2 * gamma_cov[1, 1]))
    lim       = tau_limits(gamma_est[1], sqrt(as.numeric(gamma_cov[1, 1])))
    return(data.frame(
      group = "(constant)",
      alpha = round(alpha_est, digits),
      tau   = round(tau_hat,   digits),
      se    = round(se_tau,    digits),
      lower = round(lim[["lower"]], digits),
      upper = round(lim[["upper"]], digits)
    ))
  }

  # Scenario 2: group-varying copula
  copula_fmla = object$call$copula.fmla
  data        = object$data

  # detect binary numeric -> factor
  data = .detect_binary(data, copula_fmla)

  # build groups automatically if not supplied
  if (is.null(groups)) {
    fmla_vars = all.vars(copula_fmla)
    fmla_vars = fmla_vars[fmla_vars %in% colnames(data)]
    is_cat    = sapply(fmla_vars, function(v) is.factor(data[[v]]))
    cat_vars  = fmla_vars[is_cat]
    cont_vars = fmla_vars[!is_cat]

    if (length(cat_vars) == 0) {
      # all continuous: single median profile
      groups = as.data.frame(
        lapply(setNames(fmla_vars, fmla_vars),
               function(v) median(data[[v]], na.rm = TRUE)))
    } else {
      # all combinations of categorical levels
      lvl_list = lapply(cat_vars, function(v) levels(data[[v]]))
      names(lvl_list) = cat_vars
      groups = expand.grid(lvl_list, stringsAsFactors = FALSE)
      for (v in cat_vars)
        groups[[v]] = factor(groups[[v]], levels = levels(data[[v]]))
      for (v in cont_vars)
        groups[[v]] = median(data[[v]], na.rm = TRUE)
    }
  } else {
    # user-supplied groups: detect binary numeric, then validate and
    # relevel every categorical variable to match the levels (and level
    # order) used when the model was fit. Without this, model.matrix()
    # can build dummy columns in the wrong order -- silently pairing the
    # wrong gamma coefficient with the wrong level, with no error -- or
    # with the wrong number of columns, causing a non-conformable
    # arguments error against gamma_est.
    groups = .detect_binary(groups, copula_fmla)

    fmla_vars = all.vars(copula_fmla)
    fmla_vars = fmla_vars[fmla_vars %in% colnames(data)]
    for (v in fmla_vars) {
      if (is.factor(data[[v]])) {
        if (!v %in% colnames(groups))
          stop(sprintf("'groups' is missing variable \"%s\".", v))
        val_chr = as.character(groups[[v]])
        unknown = setdiff(unique(val_chr), levels(data[[v]]))
        if (length(unknown) > 0)
          stop(sprintf(
            "'groups$%s' has unknown level(s): %s. Valid levels: %s",
            v, paste(unknown, collapse = ", "),
            paste(levels(data[[v]]), collapse = ", ")))
        groups[[v]] = factor(val_chr, levels = levels(data[[v]]))
      }
    }
    cont_vars = character(0)
  }

  # build Z matrix via model.matrix
  Wmat = model.matrix(copula_fmla, groups)

  # group labels
  group_names = apply(groups, 1, function(r) {
    parts = vapply(names(r), function(cn) {
      if (cn %in% cont_vars) paste0(cn, " = ", r[[cn]], " (median)")
      else paste0(cn, " = ", r[[cn]])
    }, character(1))
    paste(parts, collapse = ", ")
  })

  tau_rows = lapply(seq_len(nrow(Wmat)), function(k) {
    lp      = as.numeric(Wmat[k, ] %*% gamma_est)
    alpha_k = h_fn(lp)
    tau_k   = tau_fn(alpha_k)
    hdot_k  = hdot_fn(lp)
    dtau_k  = dtau_fn(alpha_k)

    # delta method: gradient = dtau * hdot * W_k
    grad = dtau_k * hdot_k * Wmat[k, ]
    se_k = sqrt(as.numeric(t(grad) %*% gamma_cov %*% grad))

    # interval on the linear-predictor scale, mapped back to tau
    se_eta = sqrt(as.numeric(t(Wmat[k, ]) %*% gamma_cov %*% Wmat[k, ]))
    lim_k  = tau_limits(lp, se_eta)

    data.frame(
      group = group_names[k],
      alpha = round(alpha_k, digits),
      tau   = round(tau_k,   digits),
      se    = round(se_k,    digits),
      lower = round(lim_k[["lower"]], digits),
      upper = round(lim_k[["upper"]], digits)
    )
  })

  if (length(tau_rows) == 0) {
    # 0-row 'groups' (e.g. an empty user-supplied data frame) -- return
    # an empty data frame with the expected columns instead of NULL, so
    # the return type stays consistent (a data.frame) across all inputs.
    return(data.frame(group = character(0), alpha = numeric(0),
                      tau = numeric(0), se = numeric(0),
                      lower = numeric(0), upper = numeric(0)))
  }

  do.call(rbind, tau_rows)
}

# =============================================================================
# .detect_binary - internal helper
# Detect numeric 0/1 variables and coerce to factor
# =============================================================================

.detect_binary = function(data, formula) {
  vars = all.vars(formula)
  vars = vars[vars %in% colnames(data)]
  for (v in vars) {
    col  = data[[v]]
    if (is.numeric(col) && !is.factor(col)) {
      uvals = unique(col[!is.na(col)])
      if (length(uvals) <= 2 && all(uvals %in% c(0, 1)))
        data[[v]] = factor(col, levels = c(0, 1))
    }
  }
  data
}


# =============================================================================
# .check_cols_scr
# Internal helper: check that every variable used in 'fmla' is present in
# 'nd'. Shared by predict() and plot(newdata = ...) so both raise the same
# early, informative error instead of a deep failure inside
# fitSPT()/predictFitSPT().
# =============================================================================

.check_cols_scr = function(nd, fmla) {
  vars = all.vars(fmla)
  missing_vars = setdiff(vars, colnames(nd))
  if (length(missing_vars) > 0)
    stop(sprintf(
      "The following variables are missing from 'newdata': %s",
      paste(missing_vars, collapse = ", ")))
}

# =============================================================================
# .check_levels_scr
# Internal helper: validate AND relevel factor variables in 'nd' to match
# the levels (and level order) used when the model was fit. Releveling is
# essential -- model.matrix() encodes dummy columns based on nd's own
# factor level order, so a mismatched order would silently pair the wrong
# coefficient with the wrong level. Shared by predict() and
# plot(newdata = ...).
# =============================================================================

.check_levels_scr = function(nd, fmla, orig_data) {
  vars = all.vars(fmla)
  vars = vars[vars %in% colnames(orig_data)]
  for (v in vars) {
    if (is.factor(orig_data[[v]])) {
      if (!is.factor(nd[[v]]))
        stop(sprintf(
          "Variable '%s' must be a factor in newdata with levels: %s",
          v, paste(levels(orig_data[[v]]), collapse = ", ")))
      val_chr = as.character(nd[[v]])
      unknown = setdiff(unique(val_chr), levels(orig_data[[v]]))
      if (length(unknown) > 0)
        stop(sprintf(
          "Variable '%s' in newdata has unknown levels: %s",
          v, paste(unknown, collapse = ", ")))
      nd[[v]] = factor(val_chr, levels = levels(orig_data[[v]]))
    }
  }
  nd
}

# =============================================================================
# plot.PMLE4SCR
# =============================================================================

#' Plot method for a PMLE4SCR object
#'
#' @description
#' Plots marginal survival curves with pointwise confidence intervals for the
#' non-terminal event (T) and/or the terminal event (D) from a fitted
#' \code{PMLE4SCR} model. By default, every covariate is fixed at its
#' default value (median for continuous variables, reference level for
#' categorical variables), giving a single baseline curve per panel. Use
#' \code{var} to vary one categorical covariate at a time -- this keeps the
#' plot from becoming crowded when the model has many covariates. The plot
#' is produced using \code{ggplot2} and, for the \code{"side_by_side"} and
#' \code{"combined"} layouts, \code{patchwork}.
#'
#' @param x an object of class \code{"PMLE4SCR"} returned by
#'   \code{\link{PMLE4SCR}}.
#' @param level confidence level for the pointwise confidence interval.
#'   Default is 0.95. The interval is computed on the
#'   \eqn{\log\{-\log S(t)\}} scale and transformed back, so it stays
#'   within \eqn{[0, 1]}.
#' @param var an optional character string naming a single categorical
#'   covariate to vary. It must appear in both \code{T.fmla} and
#'   \code{D.fmla} (otherwise the non-terminal and terminal panels would
#'   not be comparable); an error is raised if it does not. One curve is
#'   drawn per level of \code{var}, with every other covariate held at its
#'   default value (see \code{other}). If \code{var} is not a categorical
#'   variable, a warning is issued and it is instead fixed at its median,
#'   producing a single curve (same as \code{var = NULL}). If \code{NULL}
#'   (default), every covariate is held at its default value, giving a
#'   single baseline curve per panel.
#' @param other an optional one-row data frame overriding the default
#'   value (median for continuous, reference level for categorical) used
#'   for any covariate other than \code{var}, e.g.
#'   \code{other = data.frame(sex = "Male")}. Analogous to \code{newdata}
#'   in \code{\link{predict.PMLE4SCR}}.
#' @param newdata an optional data frame of covariate profiles to plot,
#'   for full manual control. If supplied, it takes precedence over
#'   \code{var}/\code{other} (which are then ignored), and the same
#'   profiles are used for both the non-terminal and terminal curves.
#' @param colors an optional character vector of colors for the group
#'   curves. If \code{NULL} (default), the \code{Set1} palette from
#'   \code{RColorBrewer} is used. If fewer colors are supplied than groups,
#'   colors are recycled with a warning.
#' @param linewidth a single positive numeric value controlling the
#'   thickness of the survival curve lines. Default is \code{0.6}.
#'   Increase for a bolder line, decrease for a thinner one.
#' @param legend.title a character string for the legend title used for the
#'   covariate groups. If \code{NULL} (default), \code{var} is used as the
#'   legend title when supplied, otherwise \code{"Group"}.
#' @param legend.nrow an optional integer specifying the number of rows in
#'   the group legend. Useful when there are many groups.
#' @param legend.ncol an optional integer specifying the number of columns
#'   in the group legend. Useful when there are many groups.
#' @param xlab a character string for the x-axis label. Default is
#'   \code{"Time (Days)"}; change it if time is measured in other units.
#' @param panel a character string controlling which curve(s) are shown and
#'   how they are laid out:
#'   \describe{
#'     \item{\code{"side_by_side"}}{(default) the non-terminal (T) and
#'       terminal (D) curves are drawn as two separate panels placed next
#'       to each other.}
#'     \item{\code{"combined"}}{the non-terminal and terminal curves are
#'       overlaid in a single panel. Covariate groups are distinguished by
#'       color, and the event type (T vs. D) is distinguished by line type
#'       (solid vs. dashed).}
#'     \item{\code{"T"}}{only the non-terminal marginal survival curve is
#'       plotted.}
#'     \item{\code{"D"}}{only the terminal marginal survival curve is
#'       plotted.}
#'   }
#' @param ... further arguments (currently ignored).
#'
#' @return for \code{panel = "side_by_side"}, a \code{patchwork} object
#'   combining two \code{ggplot2} plots; for \code{panel = "combined"}, a
#'   single annotated \code{ggplot2}/\code{patchwork} object; for
#'   \code{panel = "T"} or \code{"D"}, a single \code{ggplot2} object. All
#'   return values can be further customized using standard \code{ggplot2}
#'   (and, where applicable, \code{patchwork}) functions.
#'
#'
#' @seealso \code{\link{PMLE4SCR}} to fit the model; \code{\link{predict.PMLE4SCR}}
#'   for the underlying numeric predictions; \code{\link{summary.PMLE4SCR}}
#'   for the parameter table.
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' # default: single baseline curve per panel, side by side
#' plot(myfit)
#' # vary the 'g' (treatment group) covariate
#' plot(myfit, var = "g")
#' # both curves overlaid in a single panel
#' plot(myfit, var = "g", panel = "combined")
#' # only the non-terminal (T) curve
#' plot(myfit, var = "g", panel = "T")
#' # only the terminal (D) curve, with a thicker line
#' plot(myfit, var = "g", panel = "D", linewidth = 1)
#' # custom colors and legend
#' plot(myfit, var = "g", colors = c("#E41A1C", "#377EB8", "#4DAF4A"),
#'      legend.title = "Treatment", legend.ncol = 1)
#'
#'
#'
#' data(colonSCR)
#' myfit2 = PMLE4SCR(colonSCR, time = "time_1", death = "time_2",
#'                   status_time = "status_1", status_death = "status_2",
#'                   T.fmla = ~ rx + age, D.fmla = ~ rx + age,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ 1),
#'                   initial = NULL)
#' # vary rx, with age fixed at a user-chosen value instead of the median
#' plot(myfit2, var = "rx", other = data.frame(age = 60), panel = "combined")
#'
#' }
#'
#' @exportS3Method plot PMLE4SCR

plot.PMLE4SCR = function(x, level = 0.95,
                         var          = NULL,
                         other        = NULL,
                         newdata      = NULL,
                         colors       = NULL,
                         linewidth    = 0.6,
                         legend.title = NULL,
                         legend.nrow  = NULL,
                         legend.ncol  = NULL,
                         xlab         = "Time (Days)",
                         panel        = c("side_by_side", "combined", "T", "D"),
                         ...) {
  if (!inherits(x, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")
  panel = match.arg(panel)
  .plot_scr(x,
            level        = level,
            method       = "Two-Stage PMLE",
            var          = var,
            other        = other,
            newdata      = newdata,
            colors       = colors,
            xlab         = xlab,
            linewidth    = linewidth,
            legend.title = legend.title,
            legend.nrow  = legend.nrow,
            legend.ncol  = legend.ncol,
            panel        = panel)
}

# =============================================================================
# plot.MLE4SCR
# =============================================================================

#' Plot method for a MLE4SCR object
#'
#' @description
#' Plots marginal survival curves with pointwise confidence intervals for the
#' non-terminal event (T) and/or the terminal event (D) from a fitted
#' \code{MLE4SCR} model. By default, every covariate is fixed at its
#' default value (median for continuous variables, reference level for
#' categorical variables), giving a single baseline curve per panel. Use
#' \code{var} to vary one categorical covariate at a time -- this keeps the
#' plot from becoming crowded when the model has many covariates. The plot
#' is produced using \code{ggplot2} and, for the \code{"side_by_side"} and
#' \code{"combined"} layouts, \code{patchwork}.
#'
#' @param x an object of class \code{"MLE4SCR"} returned by
#'   \code{\link{MLE4SCR}}.
#' @param level confidence level for the pointwise confidence interval.
#'   Default is 0.95. The interval is computed on the
#'   \eqn{\log\{-\log S(t)\}} scale and transformed back, so it stays
#'   within \eqn{[0, 1]}.
#' @param var an optional character string naming a single categorical
#'   covariate to vary. It must appear in both \code{T.fmla} and
#'   \code{D.fmla} (otherwise the non-terminal and terminal panels would
#'   not be comparable); an error is raised if it does not. One curve is
#'   drawn per level of \code{var}, with every other covariate held at its
#'   default value (see \code{other}). If \code{var} is not a categorical
#'   variable, a warning is issued and it is instead fixed at its median,
#'   producing a single curve (same as \code{var = NULL}). If \code{NULL}
#'   (default), every covariate is held at its default value, giving a
#'   single baseline curve per panel.
#' @param other an optional one-row data frame overriding the default
#'   value (median for continuous, reference level for categorical) used
#'   for any covariate other than \code{var}, e.g.
#'   \code{other = data.frame(sex = "Male")}. Analogous to \code{newdata}
#'   in \code{\link{predict.MLE4SCR}}.
#' @param newdata an optional data frame of covariate profiles to plot,
#'   for full manual control. If supplied, it takes precedence over
#'   \code{var}/\code{other} (which are then ignored), and the same
#'   profiles are used for both the non-terminal and terminal curves.
#' @param colors an optional character vector of colors for the group
#'   curves. If \code{NULL} (default), the \code{Set1} palette from
#'   \code{RColorBrewer} is used. If fewer colors are supplied than groups,
#'   colors are recycled with a warning.
#' @param linewidth a single positive numeric value controlling the
#'   thickness of the survival curve lines. Default is \code{0.6}.
#'   Increase for a bolder line, decrease for a thinner one.
#' @param legend.title a character string for the legend title used for the
#'   covariate groups. If \code{NULL} (default), \code{var} is used as the
#'   legend title when supplied, otherwise \code{"Group"}.
#' @param legend.nrow an optional integer specifying the number of rows in
#'   the group legend. Useful when there are many groups.
#' @param legend.ncol an optional integer specifying the number of columns
#'   in the group legend. Useful when there are many groups.
#' @param xlab a character string for the x-axis label. Default is
#'   \code{"Time (Days)"}; change it if time is measured in other units.
#' @param panel a character string controlling which curve(s) are shown and
#'   how they are laid out:
#'   \describe{
#'     \item{\code{"side_by_side"}}{(default) the non-terminal (T) and
#'       terminal (D) curves are drawn as two separate panels placed next
#'       to each other.}
#'     \item{\code{"combined"}}{the non-terminal and terminal curves are
#'       overlaid in a single panel. Covariate groups are distinguished by
#'       color, and the event type (T vs. D) is distinguished by line type
#'       (solid vs. dashed).}
#'     \item{\code{"T"}}{only the non-terminal marginal survival curve is
#'       plotted.}
#'     \item{\code{"D"}}{only the terminal marginal survival curve is
#'       plotted.}
#'   }
#' @param ... further arguments (currently ignored).
#'
#' @return for \code{panel = "side_by_side"}, a \code{patchwork} object
#'   combining two \code{ggplot2} plots; for \code{panel = "combined"}, a
#'   single annotated \code{ggplot2}/\code{patchwork} object; for
#'   \code{panel = "T"} or \code{"D"}, a single \code{ggplot2} object. All
#'   return values can be further customized using standard \code{ggplot2}
#'   (and, where applicable, \code{patchwork}) functions.
#'
#'
#' @seealso \code{\link{MLE4SCR}} to fit the model; \code{\link{predict.MLE4SCR}}
#'   for the underlying numeric predictions; \code{\link{summary.MLE4SCR}}
#'   for the parameter table.
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                labels = c("AML-low", "AML-high", "ALL"))
#' myfit = MLE4SCR(BMT, time = "T2", death = "T1",
#'                 status_time = "delta2", status_death = "delta1",
#'                 T.fmla = ~ g, D.fmla = ~ g,
#'                 copula.family = "Clayton",
#'                 copula.control = list(link = NULL, formula = ~ 1),
#'                 initial = NULL)
#' # default: single baseline curve per panel, side by side
#' plot(myfit)
#' # vary the 'g' (treatment group) covariate
#' plot(myfit, var = "g")
#' plot(myfit, var = "g", panel = "combined")
#' plot(myfit, var = "g", panel = "T")
#' plot(myfit, var = "g", panel = "D", linewidth = 1)
#' plot(myfit, var = "g", colors = c("#E41A1C", "#377EB8", "#4DAF4A"),
#'      legend.title = "Treatment", legend.ncol = 1)
#'
#'
#'
#' data(colonSCR)
#' myfit2 = MLE4SCR(colonSCR, time = "time_1", death = "time_2",
#'                  status_time = "status_1", status_death = "status_2",
#'                  T.fmla = ~ rx + age, D.fmla = ~ rx + age,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' plot(myfit2, var = "rx", other = data.frame(age = 60), panel = "combined")
#'
#' }
#'
#' @exportS3Method plot MLE4SCR

plot.MLE4SCR = function(x, level = 0.95,
                        var          = NULL,
                        other        = NULL,
                        newdata      = NULL,
                        colors       = NULL,
                        linewidth    = 0.6,
                        legend.title = NULL,
                        legend.nrow  = NULL,
                        legend.ncol  = NULL,
                        xlab         = "Time (Days)",
                        panel        = c("side_by_side", "combined", "T", "D"),
                        ...) {
  if (!inherits(x, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")
  panel = match.arg(panel)
  .plot_scr(x,
            level        = level,
            method       = "Simultaneous MLE",
            var          = var,
            other        = other,
            newdata      = newdata,
            colors       = colors,
            xlab         = xlab,
            linewidth    = linewidth,
            legend.title = legend.title,
            legend.nrow  = legend.nrow,
            legend.ncol  = legend.ncol,
            panel        = panel)
}

# =============================================================================
# .spt_margin
# Collect, from a fitted PMLE4SCR / MLE4SCR object, what is needed to
# evaluate one marginal survival function S(t | z) = exp[-G{R(t) exp(beta'z)}]
# and its delta-method variance: G (from the fitSPT objects stored in the fit,
# so "PH" and "PO" both work), the formula, the final estimates of beta and of
# the jumps dR_k, and the covariance matrix of theta = (beta, dR_1..dR_K) as
# stored in the fit. For PMLE4SCR this is the Stage-2 sandwich covariance
# (includes the Stage-1 correction) for T and the Stage-1 sandwich covariance
# for D; for MLE4SCR it is the corresponding block of the joint covariance.
# =============================================================================

.spt_margin = function(object, event = c("T", "D")) {
  event = match.arg(event)
  if (event == "T") {
    list(formula = object$call$T.fmla,
         G.all   = object$fitT$call$G.all,
         beta    = as.vector(object$betaT$est),
         tt      = as.vector(object$dLambdaT$time),
         dR      = as.vector(object$dLambdaT$est),
         Sigma   = as.matrix(object$thetaT.cov))
  } else {
    list(formula = object$call$D.fmla,
         G.all   = object$fitD$call$G.all,
         beta    = as.vector(object$betaD$est),
         tt      = as.vector(object$dLambdaD$time),
         dR      = as.vector(object$dLambdaD$est),
         Sigma   = as.matrix(object$thetaD.cov))
  }
}

# =============================================================================
# .surv_eval
# Marginal survival probabilities and delta-method standard errors for every
# row of 'newdata' at every time in 'times' (ordered by observation, then time).
# Gradient of S(t | z) with respect to theta (up to sign):
#   A = S * G'{R(t) e^{beta'z}} * ( R(t) e^{beta'z} z , e^{beta'z} 1(t >= t_k) )
# and Var{S(t | z)} = A Sigma A'.
# =============================================================================

.surv_eval = function(m, newdata, times) {
  n   = nrow(newdata)
  nt  = length(times)
  idx = rep(seq_len(n), each = nt)
  xk  = rep(times, times = n)

  zk  = model.matrix(m$formula, newdata)[idx, -1, drop = FALSE]
  ez  = exp(as.vector(zk %*% m$beta))
  Rt  = sumI(xk, ">=", m$tt, m$dR)          # R(t) = sum of jumps up to t
  arg = Rt * ez
  S   = exp(- m$G.all$g.fun(arg))
  dg  = m$G.all$dg.fun(arg)

  ind   = 1 * (xk >= matrix(m$tt, nrow = length(xk), ncol = length(m$tt),
                            byrow = TRUE))
  Zpart = if (ncol(zk) > 0L) zk * (Rt * ez) else zk
  A     = cbind(Zpart, ind * ez) * S * dg
  if (ncol(A) != nrow(m$Sigma))
    stop("internal error: dimension of the covariance matrix does not ",
         "match the number of marginal parameters.")
  v = rowSums((A %*% m$Sigma) * A)

  data.frame(obs = idx, time = xk, est = S, se = sqrt(pmax(v, 0)))
}

# =============================================================================
# .surv_ci
# Pointwise limits on the log(-log) scale, transformed back (always in [0, 1]).
# xi = log{-log S}, SE(xi) = SE(S) / {S |log S|} (delta method);
# lower = exp{-exp(xi + z SE)}, upper = exp{-exp(xi - z SE)}.
# Degenerate points (S = 0 or 1, or zero se) get lower = upper = S.
# =============================================================================

.surv_ci = function(S, se, z) {
  lower = S
  upper = S
  ok = is.finite(S) & is.finite(se) & se > 0 & S > 0 & S < 1
  xi = log(- log(S[ok]))
  sx = se[ok] / (S[ok] * abs(log(S[ok])))
  lower[ok] = exp(- exp(xi + z * sx))
  upper[ok] = exp(- exp(xi - z * sx))
  list(lower = lower, upper = upper)
}

# =============================================================================
# .predict_one_event
# Internal helper: predict survival for one event (T or D) only.
# Used by .plot_scr to avoid cross-formula validation in predict().
# =============================================================================

.predict_one_event = function(object, newdata, event = "T", level = 0.95) {

  z_val = qnorm(1 - (1 - level) / 2)

  if (event == "T") {
    fmla        = object$call$T.fmla
    time_pts    = object$unique_times_T
    event_label = "Non-terminal marginal (T)"
  } else {
    fmla        = object$call$D.fmla
    time_pts    = object$unique_times_D
    event_label = "Terminal marginal (D)"
  }

  newdata = .detect_binary(newdata, fmla)

  ev = .surv_eval(.spt_margin(object, event), newdata, time_pts)
  ci = .surv_ci(ev$est, ev$se, z_val)

  res = data.frame(time  = ev$time,
                   surv  = ev$est,
                   se    = ev$se,
                   lower = ci$lower,
                   upper = ci$upper,
                   obs   = ev$obs)

  nd_exp = newdata[ev$obs, , drop = FALSE]
  rownames(nd_exp) = NULL
  out       = cbind(res, nd_exp)
  out$event = event_label
  rownames(out) = NULL
  out
}

# =============================================================================
# .build_var_profile
# Internal helper: build a covariate profile for plot(), varying at most
# one variable ('var') at a time to keep the plot from becoming crowded when
# the model has many covariates.
#
# - If var = NULL: every variable (T.fmla and D.fmla combined) is fixed at
#   its default value (median for continuous, reference/first level for
#   categorical) -> a single-row profile -> one curve per panel.
# - If var is supplied: it must appear in BOTH T.fmla and D.fmla (otherwise
#   the T and D panels would not be comparable) -> error if not.
#   - If var is categorical: one row per level of var, all other variables
#     at their default value -> one curve per level.
#   - If var is not categorical: a warning is issued and var is instead
#     fixed at its median, same as the var = NULL case (single curve).
# - other: an optional one-row data frame (like predict()'s newdata) that
#   overrides the default value for any variable other than var.
# =============================================================================

.build_var_profile = function(object, var = NULL, other = NULL) {

  data   = object$data
  T.fmla = object$call$T.fmla
  D.fmla = object$call$D.fmla

  vars_T   = all.vars(T.fmla)
  vars_D   = all.vars(D.fmla)
  vars_all = union(vars_T, vars_D)

  data = .detect_binary(data, T.fmla)
  data = .detect_binary(data, D.fmla)

  # -- validate 'other' --
  if (!is.null(other)) {
    if (!is.data.frame(other))
      stop("'other' must be a data frame.")
    if (nrow(other) != 1)
      stop("'other' must have exactly one row.")
    unknown = setdiff(colnames(other), vars_all)
    if (length(unknown) > 0)
      stop(sprintf(
        "'other' contains variable(s) not used in T.fmla or D.fmla: %s",
        paste(unknown, collapse = ", ")))
  }

  # coerce a raw value supplied via 'other' to match the fitted variable's
  # type: for categorical variables, re-level as a factor using the levels
  # seen in the fitted data (and validate the level exists); for continuous
  # variables, coerce to numeric.
  .coerce_val = function(v, raw_val) {
    if (is.factor(data[[v]])) {
      lvls = levels(data[[v]])
      val_chr = as.character(raw_val)
      if (!(val_chr %in% lvls))
        stop(sprintf(
          "'other$%s' = \"%s\" is not a valid level. Valid levels: %s",
          v, val_chr, paste(lvls, collapse = ", ")))
      factor(val_chr, levels = lvls)
    } else {
      as.numeric(raw_val)
    }
  }

  # default value for one variable: median if numeric, reference
  # (first) factor level if categorical
  .default_val = function(v) {
    if (is.factor(data[[v]])) {
      factor(levels(data[[v]])[1], levels = levels(data[[v]]))
    } else {
      median(data[[v]], na.rm = TRUE)
    }
  }

  is_cont = function(v) !is.factor(data[[v]])
  .cont_subset = function(v) {
    if (length(v) == 0) return(character(0))
    v[vapply(v, is_cont, logical(1))]
  }

  # ---------------------------------------------------------------------
  # var = NULL: everything at its default -> single-row profile
  # ---------------------------------------------------------------------
  if (is.null(var)) {
    if (length(vars_all) == 0) {
      # both T.fmla and D.fmla are intercept-only -- no covariates at all,
      # but we still need exactly one row for the single baseline curve
      nd = data.frame(.dummy = 1)[, FALSE, drop = FALSE]
    } else {
      nd = as.data.frame(lapply(setNames(vars_all, vars_all), .default_val),
                         stringsAsFactors = FALSE)
    }
    if (!is.null(other))
      for (v in intersect(colnames(other), vars_all))
        nd[[v]] = .coerce_val(v, other[[v]])
    attr(nd, "var")       = NULL
    attr(nd, "cont_vars") = .cont_subset(vars_all)
    return(nd)
  }

  # ---------------------------------------------------------------------
  # var supplied: must be in both T.fmla and D.fmla
  # ---------------------------------------------------------------------
  if (!(var %in% vars_T) || !(var %in% vars_D))
    stop(sprintf(paste0(
      "'var' (\"%s\") must appear in both T.fmla and D.fmla so that the ",
      "non-terminal and terminal panels are comparable.\n",
      "  T.fmla = %s\n  D.fmla = %s"),
      var, deparse(T.fmla), deparse(D.fmla)))

  if (!var %in% colnames(data))
    stop(sprintf("Variable \"%s\" not found in the fitted data.", var))

  other_vars = setdiff(vars_all, var)
  base_vals  = lapply(setNames(other_vars, other_vars), .default_val)

  if (!is.null(other)) {
    if (var %in% colnames(other))
      warning(sprintf(
        "'other' contains \"%s\", which is also 'var'; ignoring that entry.",
        var))
    for (v in intersect(colnames(other), other_vars))
      base_vals[[v]] = .coerce_val(v, other[[v]])
  }

  # -- var not categorical: warn, fall back to single median curve --
  if (!is.factor(data[[var]])) {
    warning(sprintf(paste0(
      "\"%s\" is not a categorical variable; plotting a single curve with ",
      "\"%s\" fixed at its median."), var, var))
    base_vals[[var]] = .default_val(var)
    nd = as.data.frame(base_vals, stringsAsFactors = FALSE)[, vars_all, drop = FALSE]
    attr(nd, "var")       = NULL
    attr(nd, "cont_vars") = .cont_subset(vars_all)
    return(nd)
  }

  # -- var categorical: one row per level --
  lvls = levels(data[[var]])
  nd = do.call(rbind, lapply(lvls, function(l) {
    row = base_vals
    row[[var]] = factor(l, levels = lvls)
    as.data.frame(row, stringsAsFactors = FALSE)
  }))
  nd = nd[, vars_all, drop = FALSE]

  attr(nd, "var")       = var
  attr(nd, "cont_vars") = .cont_subset(other_vars)
  nd
}

# =============================================================================
# .make_group
# Internal helper: build group label string for the plot legend.
#
# - If 'var' is supplied (categorical), the label for each row is just the
#   level of 'var' -- the other covariates are held fixed and don't need to
#   appear in the legend.
# - If 'var' is NULL (default baseline, or a continuous 'var' that fell back
#   to a single curve), there's only one profile -- the label spells out
#   every covariate at its fixed value:
#     - categorical:  "sex = Male"
#     - continuous:   "age = 61 (Median)"
#   If the model has no covariates at all (intercept-only), there's nothing
#   to spell out, and we fall back to "Baseline".
# =============================================================================

.make_group = function(nd, vars = NULL, other = NULL) {
  var    = attr(nd, "var")
  manual = isTRUE(attr(nd, "manual"))

  if (is.null(var)) {
    cont_vars = attr(nd, "cont_vars")
    if (is.null(cont_vars)) cont_vars = character(0)
    cat_vars = setdiff(colnames(nd), cont_vars)

    if (!is.null(vars)) {
      cat_vars  = intersect(cat_vars,  vars)
      cont_vars = intersect(cont_vars, vars)
    }

    if (length(cat_vars) == 0 && length(cont_vars) == 0) {
      # distinguish WHY there's nothing to show: a genuinely intercept-only
      # formula for this event vs. some other edge case (e.g. newdata
      # supplied directly, where we don't know the formula at all)
      if (!is.null(vars) && length(vars) == 0)
        return(rep("Baseline (intercept-only model)", nrow(nd)))
      return(rep("Baseline", nrow(nd)))
    }

    .fmt_num = function(x) {
      x = as.numeric(x)
      if (isTRUE(all.equal(x, round(x)))) as.character(round(x))
      else format(round(x, 1), nsmall = 1)
    }

    user_set = if (!is.null(other)) intersect(colnames(other), cont_vars) else character(0)

    .build_label = function(i) {
      cat_part  = vapply(cat_vars, function(v)
        paste0(v, " = ", as.character(nd[[v]][i])), character(1))
      cont_part = vapply(cont_vars, function(v) {
        if (v %in% user_set) paste0(v, " = ", .fmt_num(nd[[v]][i]))
        else paste0(v, " = ", .fmt_num(nd[[v]][i]), " (Median)")
      }, character(1))
      paste(c(cat_part, cont_part), collapse = ", ")
    }

    if (manual) {
      # user-supplied newdata may have multiple rows -- each row needs its
      # own label reflecting that row's actual covariate values
      return(vapply(seq_len(nrow(nd)), .build_label, character(1)))
    }

    # var = NULL from .build_var_profile(): always exactly one row ->
    # a single baseline label
    return(rep(.build_label(1), nrow(nd)))
  }

  as.character(nd[[var]])
}

# =============================================================================
# .make_note
# Internal helper: build the "Other variables: ..." note.
# - If 'var' is NULL: every covariate is already spelled out in the
#   legend/group label itself, so there's nothing left to call "other" ->
#   always "None".
# - If 'var' is specified: lists covariates OTHER than 'var' (which don't
#   appear in the legend, since the legend only shows var's levels).
# =============================================================================

.make_note = function(var, vars, nd, other = NULL, wrap_width = 45) {
  if (is.null(var)) return("Other variables: None")

  other_vars_needed = setdiff(vars, var)
  if (length(other_vars_needed) == 0) return("Other variables: None")

  cont_vars = attr(nd, "cont_vars")
  if (is.null(cont_vars)) cont_vars = character(0)
  user_set  = if (!is.null(other)) intersect(colnames(other), other_vars_needed) else character(0)

  .fmt_num = function(x) {
    x = as.numeric(x)
    if (isTRUE(all.equal(x, round(x)))) as.character(round(x))
    else format(round(x, 1), nsmall = 1)
  }

  parts = vapply(other_vars_needed, function(v) {
    val_str = if (v %in% cont_vars) .fmt_num(nd[[v]][1]) else as.character(nd[[v]][1])
    if (v %in% cont_vars && !(v %in% user_set))
      paste0(v, " = ", val_str, " (Median)")
    else
      paste0(v, " = ", val_str)
  }, character(1))

  label = paste0("Other variables: ", paste(parts, collapse = ", "))
  paste(strwrap(label, width = wrap_width), collapse = "\n")
}

# =============================================================================
# .plot_scr
# Internal helper: main plot function called by plot.PMLE4SCR and plot.MLE4SCR.
# =============================================================================

.plot_scr = function(object, level = 0.95, method = "",
                     var          = NULL,
                     other        = NULL,
                     newdata      = NULL,
                     colors       = NULL,
                     linewidth    = 0.6,
                     legend.title = NULL,
                     legend.nrow  = NULL,
                     legend.ncol  = NULL,
                     xlab         = "Time (Days)",
                     panel        = "side_by_side") {

  # suppress R CMD check notes for non-standard evaluation of aesthetics
  time <- surv <- lower <- upper <- group <- event <- NULL

  if (!is.numeric(linewidth) || length(linewidth) != 1 || linewidth <= 0)
    stop("'linewidth' must be a single positive numeric value.")

  if (!is.character(xlab) || length(xlab) != 1)
    stop("'xlab' must be a single character string.")

  # -- build the covariate profile: 'newdata' (power-user override) takes
  # precedence over 'var'/'other'; if neither is supplied, everything is
  # fixed at its default (median / reference level) -> a single curve --
  if (!is.null(newdata)) {
    if (!is.null(var) || !is.null(other))
      message("Note: 'newdata' was supplied; 'var' and 'other' are ignored.")
    if (!is.data.frame(newdata))
      stop("'newdata' must be a data frame.")

    # validate columns/levels early, with the same clear errors predict()
    # gives -- otherwise a missing variable or bad level surfaces as a
    # deep, hard-to-debug failure inside fitSPT()/predictFitSPT()
    .check_cols_scr(newdata, object$call$T.fmla)
    .check_cols_scr(newdata, object$call$D.fmla)
    newdata = .detect_binary(newdata, object$call$T.fmla)
    newdata = .detect_binary(newdata, object$call$D.fmla)
    newdata = .check_levels_scr(newdata, object$call$T.fmla, object$data)
    newdata = .check_levels_scr(newdata, object$call$D.fmla, object$data)

    nd = newdata
    attr(nd, "var")       = NULL   # unknown grouping -> .make_group() falls back
    attr(nd, "cont_vars") = character(0)
    attr(nd, "manual")    = TRUE   # user-supplied newdata: may have >1 row,
    # each needing its own group label
  } else {
    nd = .build_var_profile(object, var = var, other = other)
  }

  ndT = nd
  ndD = nd

  # -- legend title: default to the varied variable's name, else "Group" --
  if (is.null(legend.title))
    legend.title = if (!is.null(attr(nd, "var"))) attr(nd, "var") else "Group"

  # -- compute survival predictions --
  predT = .predict_one_event(object, newdata = ndT, event = "T", level = level)
  predD = .predict_one_event(object, newdata = ndD, event = "D", level = level)

  predT$group = rep(.make_group(nd, vars = all.vars(object$call$T.fmla),
                                other = other),
                    each = length(object$unique_times_T))
  predD$group = rep(.make_group(nd, vars = all.vars(object$call$D.fmla),
                                other = other),
                    each = length(object$unique_times_D))

  predT$group = factor(predT$group, levels = unique(predT$group))
  predD$group = factor(predD$group, levels = unique(predD$group))

  noteT = .make_note(attr(nd, "var"), all.vars(object$call$T.fmla), nd,
                     other = other)
  noteD = .make_note(attr(nd, "var"), all.vars(object$call$D.fmla), nd,
                     other = other)

  # -- warnings for readability --
  n_grp_T = length(unique(predT$group))
  n_grp_D = length(unique(predD$group))
  if (n_grp_T > 8)
    warning(sprintf(
      "Non-terminal panel has %d groups. Consider using legend.ncol to improve readability.",
      n_grp_T))
  if (n_grp_D > 8)
    warning(sprintf(
      "Terminal panel has %d groups. Consider using legend.ncol to improve readability.",
      n_grp_D))

  fmla_match = identical(deparse(object$call$T.fmla), deparse(object$call$D.fmla))

  if (!fmla_match && panel == "side_by_side")
    message("Note: T.fmla and D.fmla differ. Each panel uses its own covariate profiles.")

  if (!fmla_match && panel == "combined") {
    is_ic_T = length(all.vars(object$call$T.fmla)) == 0
    is_ic_D = length(all.vars(object$call$D.fmla)) == 0
    both_ic = is_ic_T && is_ic_D

    if (!both_ic) {
      stop(
        "panel = \"combined\" requires T.fmla and D.fmla to be identical ",
        "(or both intercept-only), so that covariate groups correspond ",
        "between the non-terminal and terminal curves.\n",
        "  T.fmla = ", deparse(object$call$T.fmla), "\n",
        "  D.fmla = ", deparse(object$call$D.fmla), "\n",
        "Use panel = \"side_by_side\" (default), or panel = \"T\"/\"D\" ",
        "to view one event's curve at a time.")
    }
  }

  # -- shared building blocks --
  .make_color_scale = function(groups, colors, ltitle) {
    n = length(groups)
    if (!is.null(colors)) {
      if (length(colors) < n)
        warning(sprintf(
          "Only %d color(s) supplied but %d group(s) needed. Colors will be recycled.",
          length(colors), n))
      cols = rep(colors, length.out = n)
      names(cols) = groups
      return(list(
        ggplot2::scale_color_manual(values = cols, name = ltitle),
        ggplot2::scale_fill_manual(values  = cols, name = ltitle)
      ))
    }
    list(
      ggplot2::scale_color_brewer(palette = "Set1", name = ltitle),
      ggplot2::scale_fill_brewer(palette  = "Set1", name = ltitle)
    )
  }

  legend_guide = ggplot2::guides(
    color = ggplot2::guide_legend(nrow = legend.nrow, ncol = legend.ncol, title = legend.title),
    fill  = ggplot2::guide_legend(nrow = legend.nrow, ncol = legend.ncol, title = legend.title)
  )

  base_theme = ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = "bottom",
      legend.title    = ggplot2::element_text(face = "bold"),
      plot.title      = ggplot2::element_text(face = "bold",
                                              size = 13,
                                              hjust = 0.5),
      plot.subtitle   = ggplot2::element_text(face = "bold.italic",
                                              size = 9,
                                              hjust = 0.5),
      plot.caption    = ggplot2::element_text(hjust = 0.5)
    )

  .make_single_plot = function(pred, color_scale, title_lab, subtitle_lab = NULL) {
    ggplot2::ggplot(pred, ggplot2::aes(x = time, y = surv, color = group, fill = group)) +
      ggplot2::geom_step(linewidth = linewidth) +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
      ggplot2::scale_y_continuous(
        limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
      color_scale[[1]] + color_scale[[2]] + legend_guide +
      ggplot2::labs(title = title_lab, subtitle = subtitle_lab,
                    x = xlab, y = "Survival Probability") +
      base_theme
  }

  # ---------------------------------------------------------------------
  # panel = "T": non-terminal marginal survival only
  # ---------------------------------------------------------------------
  if (panel == "T") {
    color_scale_T = .make_color_scale(unique(predT$group), colors, legend.title)
    pT = .make_single_plot(
      predT, color_scale_T,
      paste0("Non-terminal marginal survival (T) - ", method),
      subtitle_lab = noteT)
    return(pT + ggplot2::labs(
      caption = paste0(round(level * 100), "% pointwise confidence interval")))
  }

  # ---------------------------------------------------------------------
  # panel = "D": terminal marginal survival only
  # ---------------------------------------------------------------------
  if (panel == "D") {
    color_scale_D = .make_color_scale(unique(predD$group), colors, legend.title)
    pD = .make_single_plot(
      predD, color_scale_D,
      paste0("Terminal marginal survival (D) - ", method),
      subtitle_lab = noteD)
    return(pD + ggplot2::labs(
      caption = paste0(round(level * 100), "% pointwise confidence interval")))
  }

  # ---------------------------------------------------------------------
  # panel = "combined": non-terminal and terminal curves overlaid in one
  # panel; covariate groups are mapped to color, event type (T vs. D) is
  # mapped to line type.
  # ---------------------------------------------------------------------
  if (panel == "combined") {
    predT$event = "Non-terminal (T)"
    predD$event = "Terminal (D)"
    pred_all = rbind(predT, predD)
    pred_all$event = factor(pred_all$event, levels = c("Non-terminal (T)", "Terminal (D)"))

    n_groups = length(unique(pred_all$group))

    if (n_groups == 1) {
      # only one covariate profile: color represents the event (T vs D)
      # instead of the (single, uninformative) group
      color_scale_ev = .make_color_scale(levels(pred_all$event), colors, "Event")

      is_ic_T = length(all.vars(object$call$T.fmla)) == 0
      is_ic_D = length(all.vars(object$call$D.fmla)) == 0

      subtitle_text = as.character(unique(pred_all$group))
      if (identical(subtitle_text, "Baseline")) {
        # only reachable when newdata was supplied directly, bypassing
        # var/other -- we don't know the formula in that case
        subtitle_text = "Custom covariate profile"
      }

      p_combined = ggplot2::ggplot(
        pred_all,
        ggplot2::aes(x = time, y = surv, color = event, fill = event, linetype = event)) +
        ggplot2::geom_step(linewidth = linewidth) +
        ggplot2::geom_ribbon(
          ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.12, color = NA) +
        ggplot2::scale_y_continuous(
          limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
        ggplot2::scale_linetype_manual(
          values = c("Non-terminal (T)" = "solid", "Terminal (D)" = "dashed"),
          name = "Event") +
        color_scale_ev[[1]] + color_scale_ev[[2]] +
        ggplot2::guides(
          color    = ggplot2::guide_legend(title = "Event"),
          fill     = ggplot2::guide_legend(title = "Event"),
          linetype = ggplot2::guide_legend(title = "Event")
        ) +
        ggplot2::labs(x = xlab, y = "Survival Probability",
                      subtitle = subtitle_text) +
        base_theme
    } else {
      # multiple covariate groups: color represents group, linetype represents event
      color_scale_all = .make_color_scale(unique(pred_all$group), colors, legend.title)

      p_combined = ggplot2::ggplot(
        pred_all,
        ggplot2::aes(x = time, y = surv, color = group, fill = group, linetype = event)) +
        ggplot2::geom_step(linewidth = linewidth) +
        ggplot2::geom_ribbon(
          ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.12, color = NA) +
        ggplot2::scale_y_continuous(
          limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
        ggplot2::scale_linetype_manual(
          values = c("Non-terminal (T)" = "solid", "Terminal (D)" = "dashed"),
          name = "Event") +
        color_scale_all[[1]] + color_scale_all[[2]] +
        ggplot2::guides(
          color    = ggplot2::guide_legend(nrow = legend.nrow, ncol = legend.ncol, title = legend.title),
          fill     = ggplot2::guide_legend(nrow = legend.nrow, ncol = legend.ncol, title = legend.title),
          linetype = ggplot2::guide_legend(title = "Event")
        ) +
        ggplot2::labs(x = xlab, y = "Survival Probability",
                      subtitle = if (identical(noteT, noteD)) noteT
                      else paste0("T: ", noteT, " | D: ", noteD)) +
        base_theme
    }

    p_combined = p_combined + ggplot2::theme(legend.box = "vertical")

    return(p_combined + patchwork::plot_annotation(
      title   = paste("Marginal Survival Curves -", method),
      caption = paste0(round(level * 100), "% pointwise confidence interval"),
      theme   = ggplot2::theme(
        plot.title   = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
        plot.caption = ggplot2::element_text(hjust = 0.5))
    ))
  }

  # ---------------------------------------------------------------------
  # panel = "side_by_side" (default): two separate panels for T and D
  # ---------------------------------------------------------------------
  color_scale_T = .make_color_scale(unique(predT$group), colors, legend.title)
  color_scale_D = .make_color_scale(unique(predD$group), colors, legend.title)
  pT = .make_single_plot(predT, color_scale_T, "Non-terminal marginal survival (T)",
                         subtitle_lab = noteT)
  pD = .make_single_plot(predD, color_scale_D, "Terminal marginal survival (D)",
                         subtitle_lab = noteD)
  same_fmla = identical(deparse(object$call$T.fmla), deparse(object$call$D.fmla))
  if (same_fmla) {
    combined = patchwork::wrap_plots(pT, pD, ncol = 2) +
      patchwork::plot_layout(guides = "collect") &
      ggplot2::theme(legend.position = "bottom")
  } else {
    pT2 = pT + ggplot2::theme(legend.position = "bottom", legend.box.margin = ggplot2::margin(0, 0, 0, 0))
    pD2 = pD + ggplot2::theme(legend.position = "bottom", legend.box.margin = ggplot2::margin(0, 0, 0, 0))
    combined = patchwork::wrap_plots(pT2, pD2, ncol = 2, widths = c(1, 1))
  }

  combined + patchwork::plot_annotation(
    title   = paste("Marginal Survival Curves -", method),
    caption = paste0(round(level * 100), "% pointwise confidence interval"),
    theme   = ggplot2::theme(
      plot.title   = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
      plot.caption = ggplot2::element_text(hjust = 0.5))
  )
}


# =============================================================================
# vcov.PMLE4SCR
# =============================================================================

#' Variance-covariance matrix for a PMLE4SCR object
#'
#' @description
#' Returns the estimated variance-covariance matrices for the regression
#' coefficients of a fitted \code{PMLE4SCR} model.
#'
#' @param object an object of class \code{"PMLE4SCR"} returned by
#'   \code{\link{PMLE4SCR}}.
#' @param ... further arguments (currently ignored).
#'
#' @details
#' Two-stage PMLE estimates the terminal-event coefficients (betaD) in
#' Stage I, and then estimates the copula parameter (gamma) and the
#' non-terminal coefficients (betaT) jointly in Stage II. The returned
#' list has two components:
#' \itemize{
#'   \item \code{stage1}: the covariance of betaD from Stage I;
#'   \item \code{stage2}: the joint covariance of gamma and betaT from
#'     Stage II, including their cross-covariance. It uses the analytic
#'     variance estimator for the two-stage procedure, which corrects for
#'     the estimation uncertainty carried over from Stage I.
#' }
#' The two blocks are marginal covariances. Because the Stage-II
#' estimator depends on the Stage-I estimate, the Stage-I and Stage-II
#' estimators are correlated; this cross-covariance block is not
#' returned.
#'
#' @return for \code{PMLE4SCR}, a list with two components: \code{stage1}
#'   (covariance of betaD, from Stage I) and \code{stage2} (joint
#'   covariance of gamma and betaT, from Stage II). For \code{MLE4SCR}, a
#'   single joint covariance matrix over gamma, betaT, and betaD.
#'
#'
#' @seealso \code{\link{PMLE4SCR}}, \code{\link{coef.PMLE4SCR}},
#'   \code{\link{confint.PMLE4SCR}}
#'
#' @exportS3Method vcov PMLE4SCR

vcov.PMLE4SCR = function(object, ...) {
  if (!inherits(object, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")
  .vcov_scr(object)
}

# =============================================================================
# vcov.MLE4SCR
# =============================================================================

#' Variance-covariance matrix for a MLE4SCR object
#'
#' @description
#' Returns the full joint variance-covariance matrix for the regression
#' coefficients of a fitted \code{MLE4SCR} model. Because MLE estimates
#' gamma, betaT, and betaD simultaneously, the true cross-covariance
#' between all parameters is available and returned as a single matrix.
#'
#' @param object an object of class \code{"MLE4SCR"} returned by
#'   \code{\link{MLE4SCR}}.
#' @param ... further arguments (currently ignored).
#'
#' @return a single joint covariance matrix over gamma, betaT, and betaD.
#'
#'
#' @seealso \code{\link{MLE4SCR}}, \code{\link{coef.MLE4SCR}},
#'   \code{\link{confint.MLE4SCR}}
#'
#' @exportS3Method vcov MLE4SCR

vcov.MLE4SCR = function(object, ...) {
  if (!inherits(object, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")
  .vcov_scr(object)
}
# =============================================================================
# internal helper
# =============================================================================

.vcov_scr = function(object) {

  n_g  = nrow(object$gamma)
  n_bT = nrow(object$betaT)
  n_bD = nrow(object$betaD)

  cov_bD = object$thetaD.cov[seq_len(n_bD), seq_len(n_bD), drop = FALSE]
  nm_bT  = .prefix_names("beta_T.", object$betaT$para)
  nm_bD  = .prefix_names("beta_D.", object$betaD$para)

  # MLE: full joint covariance is stored in object$theta.cov
  if (inherits(object, "MLE4SCR")) {
    idx = c(seq_len(n_g),
            n_g + seq_len(n_bT),
            n_g + n_bT + nrow(object$dLambdaT) + seq_len(n_bD))
    cov_all = object$theta.cov[idx, idx, drop = FALSE]
    nm = c(paste0("gamma.", object$gamma$para), nm_bT, nm_bD)
    rownames(cov_all) = colnames(cov_all) = nm
    return(cov_all)
  }

  # PMLE: gamma and betaT are estimated jointly in Stage 2; their covariance
  # (including the Stage-1 correction for estimating thetaD) is in
  # stage2.theta.cov. stage1 (thetaD) and stage2 are returned as marginal
  # covariance blocks. Because the Stage-2 estimator depends on the Stage-1
  # estimate, the two stages are correlated; this cross-covariance block is
  # not returned.
  idx_gT = c(seq_len(n_g), n_g + seq_len(n_bT))
  cov_gT = object$stage2.theta.cov[idx_gT, idx_gT, drop = FALSE]
  nm_gT = c(paste0("gamma.", object$gamma$para), nm_bT)
  rownames(cov_gT) = colnames(cov_gT) = nm_gT

  cov_D = cov_bD
  rownames(cov_D) = colnames(cov_D) = nm_bD

  list(stage1 = cov_D, stage2 = cov_gT)
}

# =============================================================================
# predict.PMLE4SCR
# =============================================================================

#' Predict method for a PMLE4SCR object
#'
#' @description
#' Computes predicted marginal survival probabilities (or cumulative hazards)
#' with standard errors and confidence intervals for both the non-terminal
#' event (T) and the terminal event (D) at user-specified time points and
#' covariate values. Works analogously to \code{predict.lm}: supply
#' \code{newdata} with covariate values and an optional \code{times} argument.
#' Binary numeric covariates (0/1) in \code{newdata} are automatically
#' converted to factors. Factor level mismatches produce informative errors.
#'
#' @param object an object of class \code{"PMLE4SCR"} returned by
#'   \code{\link{PMLE4SCR}}.
#' @param newdata a data frame containing the covariate values for which
#'   predictions are required. Must contain the same variables used in
#'   \code{T.fmla} and \code{D.fmla}.
#' @param times an optional numeric vector of time points at which survival
#'   probabilities are evaluated. If \code{NULL} (default), the unique
#'   observed event times from the original data are used. Supplying times
#'   beyond the observed range will trigger an extrapolation warning.
#' @param level confidence level for the pointwise confidence interval.
#'   Default is 0.95. The interval is computed for
#'   \eqn{\log\{-\log S(t)\}} and transformed back, so it always lies
#'   within \eqn{[0, 1]} for survival probabilities; for
#'   \code{type = "cumhaz"} the limits are the corresponding transform of
#'   the survival limits.
#' @param type type of prediction: \code{"survival"} (default) for marginal
#'   survival probabilities, or \code{"cumhaz"} for cumulative hazard.
#' @param se.fit logical. If \code{TRUE} (default), standard errors are
#'   included in the output. Set to \code{FALSE} to speed up computation
#'   for large datasets.
#' @param ... further arguments (currently ignored).
#'
#' @return an object of class \code{"predict.SCR"} (inheriting from
#'   \code{"data.frame"}) with columns:
#'   \describe{
#'     \item{\code{obs}}{observation index from \code{newdata}.}
#'     \item{\code{event}}{event type: \code{"Non-terminal marginal (T)"}
#'       or \code{"Terminal marginal (D)"}.}
#'     \item{\code{time}}{evaluation time point.}
#'     \item{covariate columns}{columns from \code{newdata}.}
#'     \item{\code{surv} or \code{cumhaz}}{estimated survival probability
#'       or cumulative hazard.}
#'     \item{\code{se}}{delta-method standard error of the estimate on its
#'       original scale (if \code{se.fit = TRUE}), based on the
#'       sandwich covariance of the fitted marginal model.}
#'     \item{\code{lower}}{lower confidence interval bound.}
#'     \item{\code{upper}}{upper confidence interval bound.}
#'   }
#'
#' @details
#' For the non-terminal event (T), the standard errors use the Stage II
#' sandwich covariance of the two-stage procedure, which accounts for the
#' estimation uncertainty carried over from Stage I. For the terminal event
#' (D), they use the Stage I covariance.
#'
#' @seealso \code{\link{PMLE4SCR}}, \code{\link{plot.PMLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                  status_time = "delta2", status_death = "delta1",
#'                  T.fmla = ~ g, D.fmla = ~ g,
#'                  copula.family = "Clayton",
#'                  copula.control = list(link = NULL, formula = ~ 1),
#'                  initial = NULL)
#' nd = data.frame(g = factor(c("AML-low", "AML-high"),
#'                            levels = c("AML-low", "AML-high", "ALL")))
#' # out-of-sample, custom times
#' predict(myfit, newdata = nd, times = c(100, 200, 300))
#' # in-sample, observed times (default)
#' predict(myfit, newdata = BMT[1:3, ])
#' # cumulative hazard
#' predict(myfit, newdata = nd, times = c(100, 200), type = "cumhaz")
#' # without standard errors
#' predict(myfit, newdata = nd, times = c(100, 200), se.fit = FALSE)
#'
#'
#'
#' }
#'
#' @exportS3Method predict PMLE4SCR

predict.PMLE4SCR = function(object, newdata, times = NULL,
                            level = 0.95, type = "survival",
                            se.fit = TRUE, ...) {
  if (!inherits(object, "PMLE4SCR"))
    stop("object must be of class 'PMLE4SCR'")
  .predict_scr(object, newdata, times, level, type, se.fit,
               method = "Two-Stage PMLE")
}

# =============================================================================
# predict.MLE4SCR
# =============================================================================

#' Predict method for a MLE4SCR object
#'
#' @description
#' Computes predicted marginal survival probabilities (or cumulative hazards)
#' with standard errors and confidence intervals for both the non-terminal
#' event (T) and the terminal event (D) at user-specified time points and
#' covariate values. Works analogously to \code{predict.lm}: supply
#' \code{newdata} with covariate values and an optional \code{times} argument.
#' Binary numeric covariates (0/1) in \code{newdata} are automatically
#' converted to factors. Factor level mismatches produce informative errors.
#'
#' @param object an object of class \code{"MLE4SCR"} returned by
#'   \code{\link{MLE4SCR}}.
#' @param newdata a data frame containing the covariate values for which
#'   predictions are required. Must contain the same variables used in
#'   \code{T.fmla} and \code{D.fmla}.
#' @param times an optional numeric vector of time points at which survival
#'   probabilities are evaluated. If \code{NULL} (default), the unique
#'   observed event times from the original data are used. Supplying times
#'   beyond the observed range will trigger an extrapolation warning.
#' @param level confidence level for the pointwise confidence interval.
#'   Default is 0.95. The interval is computed for
#'   \eqn{\log\{-\log S(t)\}} and transformed back, so it always lies
#'   within \eqn{[0, 1]} for survival probabilities; for
#'   \code{type = "cumhaz"} the limits are the corresponding transform of
#'   the survival limits.
#' @param type type of prediction: \code{"survival"} (default) for marginal
#'   survival probabilities, or \code{"cumhaz"} for cumulative hazard.
#' @param se.fit logical. If \code{TRUE} (default), standard errors are
#'   included in the output. Set to \code{FALSE} to speed up computation
#'   for large datasets.
#' @param ... further arguments (currently ignored).
#'
#' @return an object of class \code{"predict.SCR"} (inheriting from
#'   \code{"data.frame"}) with columns:
#'   \describe{
#'     \item{\code{obs}}{observation index from \code{newdata}.}
#'     \item{\code{event}}{event type: \code{"Non-terminal marginal (T)"}
#'       or \code{"Terminal marginal (D)"}.}
#'     \item{\code{time}}{evaluation time point.}
#'     \item{covariate columns}{columns from \code{newdata}.}
#'     \item{\code{surv} or \code{cumhaz}}{estimated survival probability
#'       or cumulative hazard.}
#'     \item{\code{se}}{delta-method standard error of the estimate on its
#'       original scale (if \code{se.fit = TRUE}), based on the
#'       sandwich covariance of the fitted marginal model.}
#'     \item{\code{lower}}{lower confidence interval bound.}
#'     \item{\code{upper}}{upper confidence interval bound.}
#'   }
#'
#'
#' @seealso \code{\link{MLE4SCR}}, \code{\link{plot.MLE4SCR}}
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                labels = c("AML-low", "AML-high", "ALL"))
#' myfit = MLE4SCR(BMT, time = "T2", death = "T1",
#'                 status_time = "delta2", status_death = "delta1",
#'                 T.fmla = ~ g, D.fmla = ~ g,
#'                 copula.family = "Clayton",
#'                 copula.control = list(link = NULL, formula = ~ 1),
#'                 initial = NULL)
#' nd = data.frame(g = factor(c("AML-low", "AML-high"),
#'                            levels = c("AML-low", "AML-high", "ALL")))
#' predict(myfit, newdata = nd, times = c(100, 200, 300))
#'
#'
#'
#' }
#'
#' @exportS3Method predict MLE4SCR

predict.MLE4SCR = function(object, newdata, times = NULL,
                           level = 0.95, type = "survival",
                           se.fit = TRUE, ...) {
  if (!inherits(object, "MLE4SCR"))
    stop("object must be of class 'MLE4SCR'")
  .predict_scr(object, newdata, times, level, type, se.fit,
               method = "Simultaneous MLE")
}

# =============================================================================
# internal helper
# =============================================================================

.predict_scr = function(object, newdata, times = NULL, level = 0.95,
                        type = "survival", se.fit = TRUE, method) {

  # --- input validation ---
  if (!is.data.frame(newdata))
    stop("'newdata' must be a data frame.")

  if (!type %in% c("survival", "cumhaz"))
    stop("'type' must be either 'survival' or 'cumhaz'.")

  if (!is.null(times)) {
    if (!is.numeric(times))
      stop("'times' must be a numeric vector.")
    if (any(is.na(times)))
      stop("'times' cannot contain NA values.")
    if (any(times < 0))
      stop("'times' must be non-negative.")
  }

  z_val = qnorm(1 - (1 - level) / 2)
  data  = object$data

  # --- check required columns in newdata ---
  .check_cols_scr(newdata, object$call$T.fmla)
  .check_cols_scr(newdata, object$call$D.fmla)

  # --- detect binary numeric -> factor in newdata ---
  newdata = .detect_binary(newdata, object$call$T.fmla)
  newdata = .detect_binary(newdata, object$call$D.fmla)

  # --- validate AND relevel factor levels in newdata against original data ---
  newdata = .check_levels_scr(newdata, object$call$T.fmla, data)
  newdata = .check_levels_scr(newdata, object$call$D.fmla, data)

  # --- time points ---
  times_T = if (is.null(times)) object$unique_times_T else sort(unique(times))
  times_D = if (is.null(times)) object$unique_times_D else sort(unique(times))

  # --- extrapolation warning ---
  if (!is.null(times)) {
    if (any(times > max(object$unique_times_T), na.rm = TRUE))
      warning(sprintf(
        "Some 'times' (max = %g) exceed the observed range for non-terminal event (max = %g). Extrapolation may be unreliable.",
        max(times, na.rm = TRUE), max(object$unique_times_T)))
    if (any(times > max(object$unique_times_D), na.rm = TRUE))
      warning(sprintf(
        "Some 'times' (max = %g) exceed the observed range for terminal event (max = %g). Extrapolation may be unreliable.",
        max(times, na.rm = TRUE), max(object$unique_times_D)))
  }

  # --- helper: predict for one marginal ---
  # SEs: delta method with the covariance matrix stored in the fitted object
  # (see .spt_margin); limits: log(-log) scale (see .surv_ci).
  .pred_one = function(event, time_pts) {
    ev = .surv_eval(.spt_margin(object, event), newdata, time_pts)
    ci = .surv_ci(ev$est, ev$se, z_val)

    if (type == "survival") {
      est   = ev$est
      se_v  = ev$se
      lower = ci$lower
      upper = ci$upper
    } else {
      # cumhaz = -log(survival); limits are the transformed survival limits
      # (the order reverses)
      est   = -log(ev$est)
      se_v  = ev$se / ev$est  # delta method
      lower = -log(ci$upper)
      upper = -log(ci$lower)
    }

    if (se.fit) {
      data.frame(time = ev$time, est = est, se = se_v,
                 lower = lower, upper = upper, obs = ev$obs)
    } else {
      data.frame(time = ev$time, est = est,
                 lower = lower, upper = upper, obs = ev$obs)
    }
  }

  # --- compute predictions ---
  predT       = .pred_one("T", times_T)
  predT$event = "Non-terminal marginal (T)"

  predD       = .pred_one("D", times_D)
  predD$event = "Terminal marginal (D)"

  # --- attach newdata columns ---
  .attach_newdata = function(pred_df, event_label) {
    nd_exp = newdata[pred_df$obs, , drop = FALSE]
    rownames(nd_exp) = NULL
    # rename est column based on type
    est_col = if (type == "survival") "surv" else "cumhaz"
    names(pred_df)[names(pred_df) == "est"] = est_col
    cbind(
      data.frame(obs   = pred_df$obs,
                 event = event_label,
                 time  = pred_df$time),
      nd_exp,
      pred_df[, c(est_col, if (se.fit) "se", "lower", "upper"),
              drop = FALSE]
    )
  }

  outT = .attach_newdata(predT, "Non-terminal marginal (T)")
  outD = .attach_newdata(predD, "Terminal marginal (D)")
  out  = rbind(outT, outD)
  rownames(out) = NULL

  # round numeric columns
  num_cols = sapply(out, is.numeric)
  out[, num_cols] = round(out[, num_cols], 6)

  class(out) = c("predict.SCR", "data.frame")
  attr(out, "type")   = type
  attr(out, "level")  = level
  attr(out, "se.fit") = se.fit
  attr(out, "method") = method
  out
}

# =============================================================================
# print.predict.SCR
# =============================================================================

#' @exportS3Method print predict.SCR

print.predict.SCR = function(x, ...) {
  type   = attr(x, "type")
  level  = attr(x, "level")
  method = attr(x, "method")
  se.fit = attr(x, "se.fit")

  cat("Predicted marginal survival probabilities\n")
  cat("Method :", method, "\n")
  cat("Type   :", type, "\n")
  cat(sprintf("CI     : %.0f%%\n", level * 100))
  cat(strrep("-", 60), "\n")
  print(as.data.frame(x), ...)
  invisible(x)
}


# =============================================================================
# .n_par_scr
# Degrees of freedom used by logLik / AIC / BIC: the finite-dimensional
# parameters only (copula gamma, betaT, betaD). The baseline jumps
# (dLambdaT, dLambdaD) are nonparametric and are not counted.
# =============================================================================

.n_par_scr = function(object) {
  nrow(object$gamma) + nrow(object$betaT) + nrow(object$betaD)
}
