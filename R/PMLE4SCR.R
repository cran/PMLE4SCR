#' Two-stage pseudo maximum likelihood estimation (PMLE) of copula-based regression models for semi-competing risks (SCR) data
#'
#' @description
#' Perform two-stage PMLE to estimate
#' the parameters associated with a copula-based regression models. See
#' \code{\link{colonSCR}} for an example dataset included with this package.
#'
#' @param data a data frame containing variables names specified in \code{time}, \code{death}, \code{status_time}, \code{status_death}, \code{T.fmla}, \code{D.fmla}, and \code{formula} of \code{copula.control}.
#' @param time a character string specifying the variable name in the \code{data} for the time to a non-terminal event.
#' @param death a character string specifying the variable name in the \code{data} for the time to a terminal event.
#' @param status_time a character string specifying the variable name in the \code{data} for the censoring indicator for the non-terminal event (take value 1 if the non-terminal event time is observed, and taking value 0 if it is censored).
#' @param status_death a character string specifying the variable name in the \code{data} for the censoring indicator for the terminal event (take value 1 if the terminal event time is observed, and taking value 0 if it is censored).
#' @param T.fmla an object of class \code{\link[stats]{formula}}: a symbolic description of the regression model to be fitted for the marginal distribution of the non-terminal event time.
#' @param D.fmla an object of class \code{\link[stats]{formula}}: a symbolic description of the regression model to be fitted for the marginal distribution of the terminal event time.
#' @param Gfun a list of two components \code{T} and \code{D}, both character strings specifying the link function in the semiparametric transformation (SPT) regression model for the non-terminal and terminal event times, respectively: "PH" (proportional hazards as the default value) or "PO" (proportional odds).
#' @param copula.family a character string: "Clayton", "Gumbel", "Frank", or "Gaussian" specifying the copula family to be used for the dependence between the bivariate event times.
#'   For numerical stability, the copula parameter \eqn{\alpha} is
#'   restricted during estimation to \eqn{(0, 28]} for Clayton,
#'   \eqn{[1, 17]} for Gumbel, \eqn{[0, 50]} for Frank, and \eqn{(-1, 1)}
#'   for Gaussian. These bounds correspond to Kendall's \eqn{\tau} of
#'   at most about 0.93 (Clayton), 0.94 (Gumbel) and 0.92 (Frank);
#'   estimates close to a bound should be interpreted with caution.
#' @param copula.control a list of two components: \code{link} (a character string: "identity", "log", "log-1", or "tanh", specifying the link function for the regression model of the copula parameter; if \code{link = NULL} (default), the link function will be the default function for the specified copula family: "log" for Clayton, "identity" for Frank, "log-1" for Gumbel, and "tanh" for Gaussian), and \code{formula} (an object of class \code{\link[stats]{formula}}: a symbolic description of the regression model to be fitted for the copula parameter under the specified link function; if \code{formula = ~ 1} (default), the copula parameter is a constant)
#' @param initial a numeric vector of starting values for the regression coefficients \eqn{\gamma} of the copula parameter, one for each column of the design matrix implied by \code{copula.control$formula} (including the intercept). The values are on the scale of the link function, i.e. before the link is applied to obtain the copula parameter \eqn{\alpha}. If \code{initial = NULL} (default), the intercept is set to the value corresponding to Kendall's tau being 0.5 and all other coefficients are set to 0.
#'
#' @import trust rlang VineCopula
#' @importFrom dplyr mutate
#' @importFrom stats model.matrix D integrate
#'
#' @export
#'
#' @return a list of the following components:
#' \describe{
#'  \item{\code{gamma}: }{a data frame containing the estimates and robust standard errors (SE) of the copula parameter or regression coefficients for the copula parameter.}
#'  \item{\code{gamma.cov}: }{a matrix containing the variance or variance-covariance matrix of the copula parameter estimators.}
#'  \item{\code{betaT}: }{a data frame containing the estimates and robust SEs of the regression coefficients for the marginal distribution of the non-terminal event time.}
#'  \item{\code{dLambdaT}: }{a data frame containing the estimates and robust SEs of the jumps of the baseline function for the marginal distribution of the non-terminal event time.}
#'  \item{\code{thetaT.cov}: }{a matrix containing the variance-covariance matrix of the nonterminal marginal parameter estimators.}
#'  \item{\code{betaD}: }{a data frame containing the estimates and robust SEs of the regression coefficients for the marginal distribution of the terminal event time.}
#'  \item{\code{dLambdaD}: }{a data frame containing the estimates and robust SEs of the jumps of the baseline function for the marginal distribution of the terminal event time.}
#'  \item{\code{thetaD.cov}: }{a matrix containing the variance-covariance matrix of the terminal marginal parameter estimators.}
#  \item{\code{naive}}{a list containing naive estimates of \code{betaT}, \code{dLambdaT}, and \code{gamma} by estimating the marginal distribution of the non-terminal event time without the information on the between-event dependence.}
#'  \item{\code{loglik}: }{the pseudo log-likelihood evaluated at the final estimates, used by \code{logLik}, \code{AIC}, and \code{BIC}.}
#'  \item{\code{n_obs}: }{the number of subjects used in the fit.}
#'  \item{\code{call}: }{a list containing the specified values of input arguments \code{time}, \code{death}, \code{status_time}, \code{status_death}, \code{T.fmla}, \code{D.fmla}, \code{copula.family}, and the following two components:}
#'    \describe{
#'      \item{\code{copula.link}: }{a list containing three R functions: "h.fun" (the link function used for the copula parameter), "dot.h.fun" (the first-order derivative of "h.fun"), and "ddot.h.fun" (the second-order derivative of "h.fun").}
#'      \item{\code{copula.fmla}: }{the specified value of \code{formula} of the input argument \code{copula.control}.}
#'    }
#'  \item{\code{Par2Tau}: }{a list containing two R functions: "tau.alpha" (transformation from the copula parameter to Kendall's tau), and "Dtau.alpha" (the first-order derivative of "tau.alpha" function)}
#' }
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g = factor(BMT$g, levels = c(2, 3, 1),
#'                labels = c("AML-low", "AML-high", "ALL"))
#' myfit = PMLE4SCR(BMT, time = "T2", death = "T1",
#'                   status_time = "delta2", status_death = "delta1",
#'                   T.fmla = ~ g, D.fmla = ~ g,
#'                   copula.family = "Clayton",
#'                   copula.control = list(link = NULL, formula = ~ g),
#'                   initial = NULL)
#' myfit$gamma
#' myfit$betaT
#'
#' # Using the built-in colonSCR dataset (derived from survival::colon,
#' # see ?colonSCR for details)
#' data(colonSCR)
#' myfit2 = PMLE4SCR(colonSCR, time = "time_1", death = "time_2",
#'                    status_time = "status_1", status_death = "status_2",
#'                    T.fmla = ~ rx + age, D.fmla = ~ rx + age,
#'                    copula.family = "Clayton",
#'                    copula.control = list(link = NULL, formula = ~ 1),
#'                    initial = NULL)
#' myfit2$gamma
#' myfit2$betaT
#'
#' }
#'
#'
PMLE4SCR = function(data, time, death, status_time, status_death,
                    T.fmla = ~ 1, D.fmla = ~ 1,
                    Gfun = list(T = "PH", D = "PH"),
                    copula.family,
                    copula.control = list(link = NULL, formula = ~ 1),
                    initial = NULL){

  if (!rlang::is_formula(T.fmla))
    stop("Argument \"T.fmla\" needs to be a formula.")
  if (!rlang::is_formula(D.fmla))
    stop("Argument \"D.fmla\" needs to be a formula.")
  link.fun = copula.control$link; copula.fmla = copula.control$formula
  if (!rlang::is_formula(copula.fmla))
    stop("Argument \"formula\" of \"copula.control\" needs to be a formula.")

  data = as.data.frame(data)

  allvars = list(time, death, status_time, status_death)
  allnm = c("time", "death", "status_time", "status_death")
  tmp.index = sapply(allvars, function(x) is.character(x))
  if (any(tmp.index == FALSE))
    stop(paste0("Values of arguments: \"",
                paste0(allnm[which(tmp.index == FALSE)], collapse = ", "),
                "\" needs to be characters."))
  var.nm = unique(c(all.vars(T.fmla), all.vars(D.fmla),
                    all.vars(copula.fmla)))
  allvars = c(unlist(allvars), var.nm);
  allnm = c(allnm, var.nm)
  exists.index = allvars %in% colnames(data)
  if (any(exists.index == FALSE))
    stop(paste0("Variables: ",
                paste0(allvars[exists.index == FALSE], collapse = ", ")),
         " do not exists in the data.")

  used = data[, allvars, drop = FALSE]
  if (anyNA(used))
    stop("Missing values found in: ",
         paste(unique(allvars[colSums(is.na(used)) > 0]), collapse = ", "),
         ". Please remove incomplete rows first, e.g. with complete.cases().")
  if (!all(unlist(data[, c(status_time, status_death)]) %in% c(0, 1)))
    stop("Arguments \"status_time\" and \"status_death\" must be coded 0/1.")
  if (any(data[[time]] > data[[death]]))
    stop("The non-terminal event time (\"time\") must not exceed the ",
         "terminal event time (\"death\") for any subject.")

  # convert character covariates to factors, so that kendall_tau(),
  # predict(), and plot() know their levels, and drop factor levels
  # that do not occur in the data
  for (v in var.nm) {
    x = data[[v]]
    if (is.character(x) || (is.factor(x) && any(table(x) == 0)))
      data[[v]] = factor(x)
  }

  original_data = data

  dat = data[, allvars]; colnames(dat) = allnm
  N = nrow(dat); col.nm = colnames(dat)
  Xi = dat[, "time"]; Ci = dat[, "death"];
  deltaT = dat[, "status_time"]; deltaD = dat[, "status_death"]
  Zmat.T = model.matrix(T.fmla, dat)[ , -1, drop = F]; n.bT = ncol(Zmat.T)
  Zmat.D = model.matrix(D.fmla, dat)[ , -1, drop = F]; n.bD = ncol(Zmat.D)
  Wmat = model.matrix(copula.fmla, dat); n.gamma = ncol(Wmat)
  tk = sort(unique(Xi[deltaT == 1])); n.tk = length(tk)
  dk = sort(unique(Ci[deltaD == 1])); n.dk = length(dk)

  cr = copula_register(copula.family)
  copula.index = cr$copula.index
  copula.lwr   = cr$copula.lwr
  copula.upr   = cr$copula.upr
  tau.alpha    = cr$tau.alpha
  Dtau.alpha   = cr$Dtau.alpha
  link.default = cr$link.default

  if (is.null(link.fun)) link.fun = link.default
  copula.link = link_register(link.fun)

  control = list(copula.lwr = copula.lwr, copula.upr = copula.upr)

  # Stage I of PMLE: estimate the marginal for death ----
  fitD = fitSPT(dat, time = "death", status = "status_death",
                formula = D.fmla, Gfun = Gfun$D)
  betaD = as.vector(fitD$beta$est)
  dLambdaD = as.vector(fitD$dLambda$est)
  Psi.thetaD = do.call(cbind, fitD$Psi.theta)
  Psi.uD = predictFitSPT(fitD, dat)$Psi.surv
  thetaD.est = c(betaD, dLambdaD)
  thetaD.cov = fitD$varcov$robust
  thetaD.se = sqrt(diag(thetaD.cov))

  # Initial value for the marginal of relapse for stage II of PMLE ----
  fitT = fitSPT(dat, time = "time", status = "status_time",
                formula = T.fmla, Gfun = Gfun$T)
  betaT.naive = as.vector(fitT$beta$est)
  dLambdaT.naive  = as.vector(fitT$dLambda$est)
  thetaT.naive = c(betaT.naive, dLambdaT.naive)

  # Naive estimate
  if (!is.null(initial)) {
    if (!is.numeric(initial) || anyNA(initial) || length(initial) != n.gamma)
      stop(sprintf(paste0("'initial' must be a numeric vector of length %d ",
                          "(one starting value per copula regression ",
                          "coefficient, on the link scale)."), n.gamma))
    copula.initial = initial
  } else {
    copula.initial <- copula.link$hinv.fun(
      VineCopula::BiCopTau2Par(copula.index, tau = 0.5))
    if (n.gamma > 1) copula.initial <- c(copula.initial, rep(0, n.gamma - 1))
  }
  # objfun<- function(x){
  #   f = lln.fun(theta = x, thetaT = thetaT.naive, thetaD = thetaD.est,
  #               Xi, Ci, deltaT, deltaD,
  #               Zmat.T, Zmat.D, copula.index, Gfun,
  #               copula.link, Wmat, control)
  #   g = dlln.fun(theta = x, thetaT = thetaT.naive, thetaD = thetaD.est,
  #                Xi, Ci, deltaT, deltaD,
  #                Zmat.T, Zmat.D, copula.index, Gfun,
  #                copula.link, Wmat, control)
  #   B = ddlln.fun(theta = x, thetaT = thetaT.naive, thetaD = thetaD.est,
  #                 Xi, Ci, deltaT, deltaD,
  #                 Zmat.T, Zmat.D, copula.index, Gfun,
  #                 copula.link, Wmat, control)
  #   list(value = f, gradient = g, hessian = B)
  # }
  # est.res <- trust(objfun, copula.initial, 5, 100, iterlim = 300,
  #                  minimize= FALSE, blather = T)
  # if (!est.res$converged)
  #   stop("Error: Maximizing the log-likelihood function for a naive estimate
  #        did not converge.")
  # gamma.naive = est.res$argument
  # para.naive = data.frame(type = "copula", para = colnames(Wmat), time = NA,
  #                         est = gamma.naive)
  # para.naive = rbind(
  #   para.naive,
  #   data.frame(type = "betaT", para = colnames(Zmat.T), time = NA,
  #              est = thetaT.naive[c(1 : n.bT)])
  # )
  # para.naive = rbind(
  #   para.naive,
  #   data.frame(type = "dLambdaT", para = "dLambdaT", time = tk,
  #              est = thetaT.naive[n.bT + c(1 : n.tk)])
  # )

  # PMLE ----
  # PMLE.ini = c(gamma.naive, thetaT.naive)
  PMLE.ini = c(copula.initial, thetaT.naive)
  objfun = function(x){
    f = lln.fun(theta = x, thetaT = NULL, thetaD = thetaD.est,
                Xi, Ci, deltaT, deltaD,
                Zmat.T, Zmat.D, copula.index, Gfun,
                copula.link, Wmat, control)
    g = dlln.fun(theta = x, thetaT = NULL, thetaD = thetaD.est,
                 Xi, Ci, deltaT, deltaD,
                 Zmat.T, Zmat.D, copula.index, Gfun,
                 copula.link, Wmat, control)
    B = ddlln.fun(theta = x, thetaT = NULL, thetaD = thetaD.est,
                  Xi, Ci, deltaT, deltaD,
                  Zmat.T, Zmat.D, copula.index, Gfun,
                  copula.link, Wmat, control)
    list(value = f, gradient = g, hessian = B)
  }

  est.res <- trust(objfun, PMLE.ini, 5, 100, iterlim = 300,
                   minimize= FALSE, blather = T)
  if (!est.res$converged) stop("Error: PMLE did not converge.")
  theta.est = est.res$argument
  Imat = - ddlln.fun(theta = theta.est, thetaT = NULL, thetaD = thetaD.est,
                     Xi, Ci, deltaT, deltaD,
                     Zmat.T, Zmat.D, copula.index, Gfun,
                     copula.link, Wmat, control)
  dll.k = ddll.fun2(theta = theta.est, thetaD = thetaD.est,
                    Xi, Ci, deltaT, deltaD,
                    Zmat.T, Zmat.D, copula.index, Gfun,
                    copula.link, Wmat, control)
  dll.k[is.na(dll.k)] = 0
  Psi =  dll.fun(theta = theta.est, thetaT = NULL, thetaD = thetaD.est,
                 Xi, Ci, deltaT, deltaD,
                 Zmat.T, Zmat.D, copula.index, Gfun,
                 copula.link, Wmat, control)
  Psi[is.na(Psi)] = 0
  Psi.theta = Psi + Psi.uD %*% dll.k / N
  Vmat = crossprod(Psi.theta, Psi.theta) / N
  theta.cov = solve(Imat) %*% Vmat %*% solve(Imat) / N

  gamma.summary = data.frame(
    para = colnames(Wmat),
    est = theta.est[1 : n.gamma],
    se = sqrt(diag(theta.cov))[1 : n.gamma])

  betaT.summary = data.frame(
    para = if (is.null(colnames(Zmat.T))) character(0) else colnames(Zmat.T),
    est = theta.est[n.gamma + seq_len(n.bT)],
    se = sqrt(diag(theta.cov))[n.gamma + seq_len(n.bT)])

  dLambdaT.summary = data.frame(
    time = tk,
    est = theta.est[n.gamma + n.bT + c(1 : n.tk)],
    se = sqrt(diag(theta.cov))[n.gamma + n.bT + c(1 : n.tk)])

  betaD.summary = data.frame(
    para = if (is.null(colnames(Zmat.D))) character(0) else colnames(Zmat.D),
    est = thetaD.est[seq_len(n.bD)],
    se = sqrt(diag(thetaD.cov))[seq_len(n.bD)])

  dLambdaD.summary = data.frame(
    time = dk,
    est = thetaD.est[n.bD + c(1 : n.dk)],
    se = sqrt(diag(thetaD.cov))[n.bD + c(1 : n.dk)])


  gamma.cov = theta.cov[1 : n.gamma, 1 : n.gamma, drop = F]
  thetaT.cov = theta.cov[n.gamma + c(1 : (n.bT + n.tk)),
                         n.gamma + c(1 : (n.bT + n.tk))]

  # Log-likelihood at final estimates
  # lln.fun returns sum(ll)/N internally, so multiply by N to recover full value

  loglik.val = lln.fun(
    theta = theta.est, thetaT = NULL, thetaD = thetaD.est,
    Xi, Ci, deltaT, deltaD,
    Zmat.T, Zmat.D, copula.index, Gfun,
    copula.link, Wmat, control) * N

  out = list(
    gamma      = gamma.summary,
    gamma.cov  = gamma.cov,
    betaT      = betaT.summary,
    dLambdaT   = dLambdaT.summary,
    thetaT.cov = thetaT.cov,
    stage2.theta.cov = theta.cov,
    betaD      = betaD.summary,
    dLambdaD   = dLambdaD.summary,
    thetaD.cov = thetaD.cov,
    loglik     = loglik.val,
    n_obs      = N,
    data       = original_data,
    call = list(
      time          = time,
      death         = death,
      status_time   = status_time,
      status_death  = status_death,
      T.fmla        = T.fmla,
      D.fmla        = D.fmla,
      copula.family = copula.family,
      copula.link   = copula.link,
      copula.link.name = link.fun,
      copula.fmla   = copula.fmla),
    fitT           = fitT,
    fitD           = fitD,
    unique_times_T = tk,
    unique_times_D = dk,
    Par2Tau = list(tau.alpha = tau.alpha, Dtau.alpha = Dtau.alpha))

  class(out) = "PMLE4SCR"
  out
}
