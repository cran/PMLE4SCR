#' Copula family register
#'
#' @description
#' Internal helper function that centralizes all copula-family-specific
#' quantities used throughout the package: the copula index used by the
#' internal log-likelihood/gradient/Hessian functions (\code{lln.fun},
#' \code{dll.fun}, \code{ddlln.fun}), the valid range of the copula
#' parameter, the Kendall's tau <-> copula parameter relationship
#' (\code{tau.alpha}) and its derivative (\code{Dtau.alpha}), and the
#' default link function for the copula parameter's regression model.
#'
#' Adding support for a new copula family only requires adding one new
#' entry here; no other file needs to change.
#'
#' @param copula.family a character string: \code{"Clayton"},
#'   \code{"Gumbel"}, \code{"Frank"}, or \code{"Gaussian"}.
#'
#' @return a list with components:
#' \describe{
#'   \item{\code{copula.index}}{an integer code identifying the copula
#'     family to the internal likelihood functions.}
#'   \item{\code{copula.lwr}, \code{copula.upr}}{the lower and upper bound
#'     of the valid range for the copula parameter (on its original
#'     scale, before the link function).}
#'   \item{\code{tau.alpha}}{a function converting the copula parameter to
#'     Kendall's tau.}
#'   \item{\code{Dtau.alpha}}{the first-order derivative of
#'     \code{tau.alpha}, used for delta-method standard errors.}
#'   \item{\code{link.default}}{a character string giving the default
#'     link function name for this copula family, used when
#'     \code{copula.control$link = NULL}.}
#' }
#'
#' @keywords internal

copula_register = function(copula.family) {
  switch(
    copula.family,
    "Clayton" = {
      copula.index = 3; copula.lwr = 0; copula.upr = 28
      tau.alpha = function(alpha) alpha / (alpha + 2)
      Dtau.alpha = function(alpha){}
      body(Dtau.alpha) = D(expression(alpha / (alpha + 2)), "alpha")
      link.default = "log"
    },
    "Frank" = {
      copula.index = 5; copula.lwr = 0; copula.upr = 50
      # For |alpha| < 0.1 the integral formulas lose accuracy (they divide by
      # alpha^2 and alpha^3), so a Taylor series is used there:
      #   tau(a)  = a/9 - a^3/900 + a^5/52920 - ...
      #   tau'(a) = 1/9 - a^2/300 + a^4/10584 - ...
      tau.alpha = function(alpha){
        fun0 = function(t) t / (exp(t) - 1)
        sapply(alpha, function(a){
          if (abs(a) < 0.1)
            return(a / 9 - a ^ 3 / 900 + a ^ 5 / 52920)
          1 - 4 / a + (4 / a ^ 2) *
            integrate(fun0, lower = 0, upper = a)$value
        })
      }
      Dtau.alpha = function(alpha){
        fun0 = function(t) t / (exp(t) - 1)
        sapply(alpha, function(a){
          if (abs(a) < 0.1)
            return(1 / 9 - a ^ 2 / 300 + a ^ 4 / 10584)
          4 / a ^ 2 + 4 / (a * (exp(a) - 1)) -
            (8 / a ^ 3) * integrate(fun0, lower = 0, upper = a)$value
        })
      }
      link.default = "identity"
    },
    "Gumbel" = {
      copula.index = 4; copula.lwr = 1; copula.upr = 17
      tau.alpha = function(alpha) 1 - 1 / alpha
      Dtau.alpha = function(alpha) 1 / (alpha ^ 2)
      link.default = "log-1"
    },
    "Gaussian" = {
      copula.index = 1; copula.lwr = -1; copula.upr = 1
      tau.alpha = function(alpha) 2 * asin(alpha) / pi
      Dtau.alpha = function(alpha) 2 / (pi * sqrt(1 - alpha ^ 2))
      link.default = "tanh"
    },
    stop(sprintf(
      "Unknown copula.family: \"%s\". Must be one of \"Clayton\", \"Gumbel\", \"Frank\", or \"Gaussian\".",
      copula.family))
  )

  list(
    copula.index = copula.index,
    copula.lwr   = copula.lwr,
    copula.upr   = copula.upr,
    tau.alpha    = tau.alpha,
    Dtau.alpha   = Dtau.alpha,
    link.default = link.default
  )
}

#' Link function register
#'
#' @description
#' Internal helper function that centralizes all link-function-specific
#' quantities used to model the copula parameter's regression model: the
#' link function itself (\code{h.fun}), its inverse (\code{hinv.fun}, used
#' to set initial values), and its first- and second-order derivatives
#' (\code{dot.h.fun}, \code{ddot.h.fun}), used in the score and
#' information-matrix calculations.
#'
#' Adding support for a new link function only requires adding one new
#' entry here; no other file needs to change.
#'
#' @param link.fun a character string: \code{"identity"}, \code{"log"},
#'   \code{"log-1"}, or \code{"tanh"}.
#'
#' @return a list with components \code{h.fun}, \code{hinv.fun},
#'   \code{dot.h.fun}, and \code{ddot.h.fun}, each a function of a single
#'   numeric argument.
#'
#' @keywords internal

link_register = function(link.fun) {
  switch(
    link.fun,
    "identity" = list(
      h.fun      = function(x) {x},
      hinv.fun   = function(x) {x},
      dot.h.fun  = function(x) {rep(1, length(x))},
      ddot.h.fun = function(x) {rep(0, length(x))}
    ),
    "log" = list(
      h.fun      = function(x) {exp(x)},
      hinv.fun   = function(x) {log(x)},
      dot.h.fun  = function(x) {exp(x)},
      ddot.h.fun = function(x) {exp(x)}
    ),
    "log-1" = list(
      h.fun      = function(x) {exp(x) + 1},
      hinv.fun   = function(x) {log(x - 1)},
      dot.h.fun  = function(x) {exp(x)},
      ddot.h.fun = function(x) {exp(x)}
    ),
    "tanh" = list(
      h.fun      = function(x) {tanh(x)},
      hinv.fun   = function(x) {(log(1 + x) - log(1 - x)) / 2},
      dot.h.fun  = function(x) {1 - tanh(x) ^ 2},
      ddot.h.fun = function(x) {- 2 * tanh(x) * (1 - tanh(x) ^ 2)}
    ),
    stop(sprintf(
      "Unknown link.fun: \"%s\". Must be one of \"identity\", \"log\", \"log-1\", or \"tanh\".",
      link.fun))
  )
}
