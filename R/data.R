#' Chemotherapy for Stage B/C Colon Cancer (Wide Format for Semi-Competing
#' Risks Analysis)
#'
#' @description
#' A wide-format restructuring of the \code{colon} dataset from the
#' \pkg{survival} package, prepared for semi-competing risks analysis
#' with \code{\link{PMLE4SCR}} and \code{\link{MLE4SCR}}. These are data
#' from one of the first successful trials of adjuvant chemotherapy for
#' colon cancer. Levamisole is a low-toxicity compound previously used to
#' treat worm infestations in animals; 5-FU is a moderately toxic
#' chemotherapy agent.
#'
#' The original \code{colon} data have two records per patient: one for
#' the recurrence event and one for the death event, distinguished by the
#' \code{etype} variable (\code{etype = 1}: recurrence; \code{etype = 2}:
#' death). \code{colonSCR} restructures this into one row per patient,
#' with separate time and status columns for each event, which is the
#' format required by \code{\link{PMLE4SCR}} and \code{\link{MLE4SCR}}.
#' Patients with a missing time for either event are excluded (see
#' Details).
#'
#' @format A data frame with 929 rows (patients) and the following 16
#'   columns:
#' \describe{
#'   \item{\code{id}}{patient identifier.}
#'   \item{\code{rx}}{treatment, a factor with levels \code{"Obs"}
#'     (observation, no chemotherapy), \code{"Lev"} (levamisole alone),
#'     and \code{"Lev+5FU"} (levamisole plus fluorouracil), with
#'     \code{"Obs"} set as the reference level.}
#'   \item{\code{sex}}{patient sex, a factor with levels \code{"Female"}
#'     and \code{"Male"}, derived from the original numeric coding
#'     (\code{1 = male}) in \code{survival::colon}.}
#'   \item{\code{age}}{age in years at randomization.}
#'   \item{\code{obstruct}}{obstruction of the colon by the tumor, a
#'     factor with levels \code{"No"} and \code{"Yes"}.}
#'   \item{\code{perfor}}{perforation of the colon, a factor with levels
#'     \code{"No"} and \code{"Yes"}.}
#'   \item{\code{adhere}}{adherence of the tumor to nearby organs, a
#'     factor with levels \code{"No"} and \code{"Yes"}.}
#'   \item{\code{nodes}}{number of lymph nodes with detectable cancer
#'     (numeric; contains missing values, see Details).}
#'   \item{\code{differ}}{differentiation of the tumor, an ordered factor
#'     with levels \code{"Well"} < \code{"Moderate"} < \code{"Poor"}
#'     (contains missing values, see Details).}
#'   \item{\code{extent}}{extent of local tumor spread, an ordered
#'     factor with levels \code{"Submucosa"} < \code{"Muscle"} <
#'     \code{"Serosa"} < \code{"Contiguous structures"}.}
#'   \item{\code{surg}}{time from surgery to registration, a factor with
#'     levels \code{"Short"} and \code{"Long"}.}
#'   \item{\code{node4}}{more than 4 positive lymph nodes, a factor with
#'     levels \code{"No"} and \code{"Yes"}. See Note for a known
#'     inconsistency between \code{nodes} and \code{node4}.}
#'   \item{\code{time_1}}{time in days to recurrence or censoring; the
#'     non-terminal event time (corresponds to \code{etype = 1} in
#'     \code{survival::colon}).}
#'   \item{\code{status_1}}{recurrence censoring indicator: \code{1} if
#'     recurrence was observed, \code{0} if censored.}
#'   \item{\code{time_2}}{time in days to death or censoring; the
#'     terminal event time (corresponds to \code{etype = 2} in
#'     \code{survival::colon}).}
#'   \item{\code{status_2}}{death censoring indicator: \code{1} if death
#'     was observed, \code{0} if censored.}
#' }
#'
#' @details
#' The column suffixes \code{_1} and \code{_2} are inherited directly
#' from the \code{etype} coding used in \code{survival::colon}
#' (\code{1 = recurrence}, \code{2 = death}) and are kept unchanged
#' rather than renamed (e.g., to \code{T1}/\code{T2}), so that the
#' correspondence between the wide-format columns here and the original
#' long-format \code{colon} data remains unambiguous.
#'
#' When fitting a model with \code{\link{PMLE4SCR}} or
#' \code{\link{MLE4SCR}}, the non-terminal event (recurrence) corresponds
#' to \code{time = "time_1"}, \code{status_time = "status_1"}, and the
#' terminal event (death) corresponds to \code{death = "time_2"},
#' \code{status_death = "status_2"}.
#'
#' \code{nodes} has 18 missing values and \code{differ} has 23 missing
#' values in this data set. If either variable is included as a
#' covariate in \code{T.fmla}, \code{D.fmla}, or the copula formula,
#' \code{\link{PMLE4SCR}} and \code{\link{MLE4SCR}} stop with an error;
#' remove the incomplete rows first, e.g., with
#' \code{\link[stats]{complete.cases}}.
#'
#' \code{colonSCR} was constructed from \code{survival::colon} by:
#' \enumerate{
#'   \item selecting the identifier, treatment, and baseline covariate
#'     columns (\code{id}, \code{rx}, \code{sex}, \code{age},
#'     \code{obstruct}, \code{perfor}, \code{adhere}, \code{nodes},
#'     \code{differ}, \code{extent}, \code{surg}, \code{node4}) along
#'     with \code{time}, \code{status}, and \code{etype};
#'   \item pivoting from long format (two rows per patient, one per
#'     event type) to wide format (one row per patient), using
#'     \code{etype} to generate the \code{time_1}/\code{status_1} and
#'     \code{time_2}/\code{status_2} columns;
#'   \item excluding patients with a missing time for either event
#'     after pivoting;
#'   \item converting all binary and categorical covariates to factors
#'     with explicit, clinically meaningful reference levels and labels.
#' }
#'
#' @note
#' As noted in the documentation for \code{survival::colon}, there is a
#' known inconsistency between \code{nodes} and \code{node4} in the
#' original data (revealed by cross-tabulating the two variables). It is
#' not clear which of the two is correct, and this has not been
#' corrected here; both variables are retained as-is.
#'
#' @source
#' Derived from the \code{colon} dataset distributed with the
#' \pkg{survival} package (\code{survival::colon}).
#' The study is originally described in Laurie et al. (1989); the main
#' report is Moertel et al. (1990); \code{colon} (and therefore
#' \code{colonSCR}) corresponds most closely to the final report in
#' Moertel et al. (1995).
#'
#' @references
#' Laurie, J.A., Moertel, C.G., Fleming, T.R., Wieand, H.S., Leigh, J.E.,
#' Rubin, J., McCormack, G.W., Gerstner, J.B., Krook, J.E., and Malliard,
#' J. (1989). Surgical adjuvant therapy of large-bowel carcinoma: An
#' evaluation of levamisole and the combination of levamisole and
#' fluorouracil. \emph{Journal of Clinical Oncology}, 7, 1447-1456.
#'
#' Moertel, C.G., Fleming, T.R., MacDonald, J.S., Haller, D.G., Laurie,
#' J.A., Goodman, P.J., Ungerleider, J.S., Emerson, W.A., Tormey, D.C.,
#' Glick, J.H., Veeder, M.H., and Maillard, J.A. (1990). Levamisole and
#' fluorouracil for adjuvant therapy of resected colon carcinoma.
#' \emph{New England Journal of Medicine}, 322, 352-358.
#'
#' Moertel, C.G., Fleming, T.R., MacDonald, J.S., Haller, D.G., Laurie,
#' J.A., Tangen, C.M., Ungerleider, J.S., Emerson, W.A., Tormey, D.C.,
#' Glick, J.H., Veeder, M.H., and Maillard, J.A. (1995). Fluorouracil
#' plus levamisole as effective adjuvant therapy after resection of
#' stage III colon carcinoma: a final report. \emph{Annals of Internal
#' Medicine}, 122, 321-326.
#'
#' Therneau, T. (2024). \emph{A Package for Survival Analysis in R}.
#' R package version, \pkg{survival}.
#' \url{https://CRAN.R-project.org/package=survival}
#'
#' @examples
#' data(colonSCR)
#' str(colonSCR)
#' summary(colonSCR)
#'
#' \donttest{
#' fit <- PMLE4SCR(colonSCR, time = "time_1", death = "time_2",
#'                 status_time = "status_1", status_death = "status_2",
#'                 T.fmla = ~ rx + age, D.fmla = ~ rx + age,
#'                 copula.family = "Clayton",
#'                 copula.control = list(link = NULL, formula = ~ 1),
#'                 initial = NULL)
#' print(fit)
#' }
#'
#' @docType data
#' @keywords datasets
#' @name colonSCR
"colonSCR"
