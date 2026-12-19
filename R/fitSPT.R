#' Fit a semi-parametric transformation (SPT) regression model
#'
#' @description
#' Fit a semiparametric transformation regression model, where the unspecified baseline function is estimated via nonparametric maximum likelihood estimation (NPMLE) method. See
#' \code{\link{colonSCR}} for an example dataset included with this package.
#'
#'
#' @param data a data frame containing variables names specified in \code{time}, \code{status}, and \code{formula}.
#' @param time a character string specifying the variable name in the \code{data} for the event time.
#' @param status a character string specifying the variable name in the \code{data} for the censoring indicator (taking value 1 if the time is observed, and taking value 0 when it is censored).
#' @param formula an object of class \code{\link[stats]{formula}}: a symbolic description of the model to be fitted.
#' @param Gfun a character string specifying the link function, \code{Gfun = "PH"} (proportional hazards as default) or \code{Gfun = "PO"} (proportional odds) in the SPT model.
#'
#' @import trust rlang
#' @importFrom dplyr mutate
#' @importFrom stats model.matrix D integrate
#'
#' @export
#'
#' @return a list of the following components:
#' \describe{
#'  \item{\code{beta}}{a data frame containing the estimates, model-based standard errors (SE), and robust SEs for regression coefficients.}
#'  \item{\code{dLambda}}{a data frame containing the estimates, model-based SEs, and robust SEs for the jumps of the baseline function at observed time points.}
#'  \item{\code{Lambda}}{a data frame containing the estimates, model-based SEs, and robust SEs for the baseline function at observed time points.}
#'  \item{\code{varcov}}{a list of two elements: \code{model}, the model-based variance-covariance matrix for all regression and baseline function parameter estimators, and \code{robust}, the robust variance-covariance matrix for parameter estimators.}
#'  \item{\code{Psi.theta}}{a data frame containing the estimated asymptotic expansion of the NPMLE estimator.}
#'  \item{\code{call}}{a list containing the specified values of the input arguments.}
#'  \item{\code{convergence}}{a logical value indicating whether the maximization of the log-likelihood converges or not.}
#'  \item{\code{niter}}{an integer which is the number of iterations for the maximization of the log-likelihood.}
#'  \item{\code{loglik}}{the maximized log-likelihood.}
#' }
#'
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g <- factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' fitSPT(BMT, time = "T1", status = "delta1",
#'        formula = ~ g, Gfun = "PH")$beta
#'
#' # Using the built-in colonSCR dataset (derived from survival::colon,
#' # see ?colonSCR for details) - fitting the terminal (death) margin only
#' data(colonSCR)
#' fitSPT(colonSCR, time = "time_2", status = "status_2",
#'        formula = ~ rx + age, Gfun = "PH")$beta
#'
#' }
#'
fitSPT = function(data, time, status, formula = ~ 1,
                  Gfun = "PH"){

  if (!rlang::is_formula(formula))
    stop("Argument \"formula\" needs to be a formula.")
  allvars = list(time, status); allnm = c("time", "status")
  tmp.index = sapply(allvars, function(x) is.character(x))
  if (any(tmp.index == FALSE))
    stop(paste0("Values of arguments: \"",
                paste0(allnm[which(tmp.index == FALSE)], collapse = ", "),
                "\" needs to be characters."))
  var.nm = all.vars(formula)
  allvars = c(time, status, var.nm)
  exists.index = allvars %in% colnames(data)
  if (any(exists.index == FALSE))
    stop(paste0("Variables: ",
                paste0(allvars[exists.index == FALSE], collapse = ", ")),
         " do not exists in the data.")
  N = nrow(data)

  lln.fun <- function(theta, xi, di, zi, G.all){
    g.fun = G.all$g.fun; dg.fun = G.all$dg.fun;
    n.b = if (is.null(zi)) 0 else ncol(zi); # Update for intercept-only model
    tt = sort(unique(xi[di == 1])); n.tt = length(tt)
    b = if (n.b > 0) theta[seq_len(n.b)] else NULL # Update for intercept-only model
    dLambda = if (n.b > 0) theta[-seq_len(n.b)] else theta # Update for intercept-only model
    if (any(dLambda <= 0)) return(-Inf) else {
      bzi = if (n.b > 0) as.vector(zi %*% b) else rep(0, length(xi))
      log.dLambda = rep(0, length(xi));
      log.dLambda[di == 1] = log(dLambda[match(xi[di == 1], tt)])
      Lambda.xi = sumI(xi, ">=", tt, dLambda)
      sum(di * bzi + log.dLambda + di * log(dg.fun(Lambda.xi * exp(bzi))) -
            g.fun(Lambda.xi * exp(bzi))) # Update for intercept-only model
    }
  }
  dll.fun <- function(theta, xi, di, zi, G.all){
    g.fun = G.all$g.fun; dg.fun = G.all$dg.fun; ddg.fun = G.all$ddg.fun
    n.b = if (is.null(zi)) 0 else ncol(zi); # Update for intercept-only model
    tt = sort(unique(xi[di == 1])); n.tt = length(tt)
    b = if (n.b > 0) theta[seq_len(n.b)] else NULL # Update for intercept-only model
    dLambda = if (n.b > 0) theta[-seq_len(n.b)] else theta # Update for intercept-only model
    if (any(dLambda <=0)) return(NA) else{
      bzi = if (n.b > 0) as.vector(zi %*% b) else rep(0, length(xi))
      Lambda.xi = sumI(xi, ">=", tt, dLambda)
      xi.g.tt = (xi >= matrix(tt, byrow = T, nrow = length(xi), ncol = n.tt))
      dN.tt = (xi == matrix(tt, byrow = T, nrow = length(xi), ncol = n.tt)) * di
      dll.dLambda = (
        di * exp(bzi) * ddg.fun(Lambda.xi * exp(bzi)) /
          dg.fun(Lambda.xi * exp(bzi)) -
          dg.fun(Lambda.xi * exp(bzi)) * exp(bzi)
      ) * xi.g.tt +
        dN.tt / matrix(dLambda, byrow = T, nrow = length(xi), ncol = n.tt)
      if (n.b == 0) return(dll.dLambda)
      dll.b = zi * (
        di + di * Lambda.xi * exp(bzi) * ddg.fun(Lambda.xi * exp(bzi)) /
          dg.fun(Lambda.xi * exp(bzi)) - dg.fun(Lambda.xi * exp(bzi)) *
          Lambda.xi * exp(bzi)
      )
      return(cbind(dll.b, dll.dLambda))
    }
  }
  dlln.fun <- function(theta, xi, di, zi, G.all){
    dll = dll.fun(theta, xi, di, zi, G.all)
    if (any(is.na(dll))) return(rep(-Inf, length(theta))) else {
      return(apply(dll, 2, sum))
    }
  }
  ddlln.fun <- function(theta, xi, di, zi, G.all){
    g.fun = G.all$g.fun; dg.fun = G.all$dg.fun; ddg.fun = G.all$ddg.fun
    dddg.fun = G.all$dddg.fun
    n.b = if (is.null(zi)) 0 else ncol(zi); # Update for intercept-only model
    tt = sort(unique(xi[di == 1])); n.tt = length(tt)
    b = if (n.b > 0) theta[seq_len(n.b)] else NULL # Update for intercept-only model
    dLambda = if (n.b > 0) theta[-seq_len(n.b)] else theta # Update for intercept-only model
    if (any(dLambda <=0))
      return(matrix(-Inf, length(theta), length(theta))) else{
        bzi = if (n.b > 0) as.vector(zi %*% b) else rep(0, length(xi))
        Lambda.xi = sumI(xi, ">=", tt, dLambda)
        xi.g.tt = (xi >= matrix(tt, byrow = T, nrow = length(xi), ncol = n.tt))
        dN.tt = (xi == matrix(tt, byrow = T, nrow = length(xi), ncol = n.tt)) *
          di
        dll.dLambdadLambda = crossprod(
          (di * exp(bzi) ^ 2 *
             (dddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) -
                (ddg.fun(Lambda.xi * exp(bzi)) /
                   dg.fun(Lambda.xi * exp(bzi))) ^ 2) -
             ddg.fun(Lambda.xi * exp(bzi)) * exp(bzi) ^ 2
          ) * xi.g.tt, xi.g.tt)  - diag(apply(dN.tt, 2, sum) / dLambda ^ 2)
        if (n.b == 0) return(dll.dLambdadLambda)
        dll.bb = crossprod(
          (di * Lambda.xi * exp(bzi) * ddg.fun(Lambda.xi * exp(bzi)) /
             dg.fun(Lambda.xi * exp(bzi)) +
             di * Lambda.xi ^ 2 * exp(bzi) ^ 2 *
             (dddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) -
                (ddg.fun(Lambda.xi * exp(bzi)) /
                   dg.fun(Lambda.xi * exp(bzi))) ^ 2) -
             ddg.fun(Lambda.xi * exp(bzi)) * Lambda.xi ^ 2 * exp(bzi) ^ 2 -
             dg.fun(Lambda.xi * exp(bzi)) * Lambda.xi * exp(bzi)) *
            zi, zi)
        dll.dLambdab = crossprod(
          (di * exp(bzi) *
             ddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) +
             di * exp(bzi) ^ 2 * Lambda.xi *
             (dddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) -
                (ddg.fun(Lambda.xi * exp(bzi)) /
                   dg.fun(Lambda.xi * exp(bzi))) ^ 2) -
             exp(bzi) * dg.fun(Lambda.xi * exp(bzi)) -
             exp(bzi) ^ 2 * Lambda.xi * ddg.fun(Lambda.xi * exp(bzi))) * xi.g.tt
          , zi)
        return(rbind(
          cbind(dll.bb, t(dll.dLambdab)),
          cbind(dll.dLambdab, dll.dLambdadLambda)
        ))
      }
  }

  xi = data[, colnames(data) == time]
  di = data[, colnames(data) == status]
  zi = model.matrix(formula, data)[, - 1, drop = FALSE]
  if (ncol(zi) == 0) zi = NULL  # intercept-only formula: no regression part
  n.b = if (is.null(zi)) 0 else ncol(zi)
  b.idx = seq_len(n.b)  # empty integer(0) when n.b = 0; safe unlike 1:n.b
  tt = sort(unique(xi[di == 1])); n.tt = length(tt)
  b.ini = rep(0, n.b); dLambda.ini = rep(0.1, n.tt)
  G.all = G.funs(Gfun)
  theta.ini  = c(b.ini, dLambda.ini)

  objfun<- function(x){
    f = lln.fun(theta = x, xi, di, zi, G.all)
    g = dlln.fun(theta = x,xi, di, zi, G.all)
    B = ddlln.fun(theta = x, xi, di, zi, G.all)
    list(value = f, gradient = g, hessian = B)
  }
  usedtime <- system.time({
    res <- trust::trust(objfun, theta.ini, 1, 1000, iterlim = 500,
                        minimize= FALSE, blather = T)})
  if (!res$converged) {
    stop("MLE did not converge.")
  } else {
    theta.est = res$argument
    b.est = theta.est[b.idx]
    dLambda.est = if (n.b > 0) theta.est[-b.idx] else theta.est
    Imat = - ddlln.fun(theta.est, xi, di, zi, G.all) / N
    dll = dll.fun(theta.est, xi, di, zi, G.all)
    Psi.theta = dll %*% solve(Imat)
    theta.cov.model = solve(Imat) / N
    theta.cov.robust = crossprod(Psi.theta, Psi.theta) / (N ^ 2)
    beta.summary = data.frame(
      est = b.est, se = sqrt(diag(theta.cov.model)[b.idx]),
      robust = sqrt(diag(theta.cov.robust)[b.idx])
    ); rownames(beta.summary) = colnames(zi)
    dLambda.se.idx = if (n.b > 0) -b.idx else seq_along(theta.est)
    dLambda.summary = data.frame(
      time = tt, est = dLambda.est,
      se = sqrt(diag(theta.cov.model)[dLambda.se.idx]),
      robust = sqrt(diag(theta.cov.robust)[dLambda.se.idx])
    );
    Psi.beta = Psi.theta[ , b.idx, drop = F]
    Psi.dLambda = if (n.b > 0) Psi.theta[, -b.idx, drop = F] else Psi.theta
    Psi.Lambda = t(apply(Psi.dLambda, 1, cumsum))

    tmp = matrix(1, nrow = n.tt, ncol = n.tt)
    tmp[upper.tri(tmp, diag = FALSE)] = 0
    dLambda.block = theta.cov.model[dLambda.se.idx, dLambda.se.idx, drop = F]
    Lambda.summary = data.frame(
      time = tt, est = cumsum(dLambda.est),
      se =
        sqrt(diag(tmp %*% dLambda.block %*% t(tmp))),
      robust = sqrt(apply(Psi.Lambda ^ 2, 2, sum)) / N
    )
    return(list(
      call = list(time = time, status = status, G.all = G.all, formula = formula),
      beta = beta.summary, dLambda = dLambda.summary, Lambda = Lambda.summary,
      varcov = list(model = theta.cov.model, robust = theta.cov.robust),
      Psi.theta = list(beta = Psi.beta, dLambda = Psi.dLambda,
                       Lambda = Psi.Lambda),
      loglik = lln.fun(theta.est, xi, di, zi, G.all),
      convergence = res$converged, niter = res$iterations))
  }
}


#' Survival estimation under semi-parametric transformation regression model (SPT) for a given data
#'
#' @description
#' Computes survival probability estimates for new data using a fitted
#' \code{fitSPT} object.
#'
#'
#' @param obj an object of \code{\link[PMLE4SCR]{fitSPT}}.
#' @param newdata a data frame containing the same variables in the \code{formula} of \code{\link[PMLE4SCR]{fitSPT}}.
#'
#'
#'
#' @export
#'
#'
#' @return a list of the following components:
#' \describe{
#'  \item{\code{surv}}{a data frame containing the estimate, model-based standard error (SE), and robust SE for the survival probabilities for a given data.}
#'  \item{\code{Psi.surv}}{a data frame containing the estimated asymptotic expansion of the estimator of the survival probabilities.}
#' }
#' @examples
#' \donttest{
#' data(BMT, package = "SemiCompRisks")
#' BMT$g <- factor(BMT$g, levels = c(2, 3, 1),
#'                 labels = c("AML-low", "AML-high", "ALL"))
#' fit <- fitSPT(BMT, time = "T1", status = "delta1",
#'               formula = ~ g, Gfun = "PH")
#' predictFitSPT(fit, BMT)$surv
#'
#' # Using the built-in colonSCR dataset
#' data(colonSCR)
#' fit2 <- fitSPT(colonSCR, time = "time_2", status = "status_2",
#'                formula = ~ rx + age, Gfun = "PH")
#' predictFitSPT(fit2, colonSCR)$surv
#'
#' }
#'
#'
predictFitSPT= function(obj, newdata){
  time = obj$call$time; status = obj$call$status
  formula = obj$call$formula
  g.fun = obj$call$G.all$g.fun; dg.fun = obj$call$G.all$dg.fun
  b = as.vector(obj$beta$est)
  tt = as.vector(obj$dLambda$time)
  dLambda = as.vector(obj$dLambda$est)
  xk = newdata[ , colnames(newdata) == time]
  dk = newdata[ , colnames(newdata) == status]
  zk = model.matrix(formula, newdata)[ , -1, drop = F]
  bzk = as.vector(zk %*% b)
  Lambda.xk = sumI(xk, ">=", tt, dLambda)
  uk = exp( - g.fun(Lambda.xk * exp(bzk)))
  xk.g.tt = 1 * (xk >= matrix(tt, byrow = T,
                              nrow = length(xk), ncol = length(tt)))
  Psi.theta = cbind(obj$Psi.theta$beta, obj$Psi.theta$dLambda)
  A = cbind(zk * Lambda.xk * exp(bzk), xk.g.tt * exp(bzk)) *
    uk * dg.fun(Lambda.xk * exp(bzk))
  se.uk = sqrt(diag(A %*% obj$varcov$model %*% t(A)))
  Psi.uk = - Psi.theta %*% t(A)
  robust.se.uk = sqrt(apply(Psi.uk ^ 2, 2, sum)) / nrow(Psi.uk)

  list(surv = data.frame(fit = uk, se = se.uk, robust = robust.se.uk),
       Psi.surv = Psi.uk)
}
