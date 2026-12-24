#' Simulated Repeated-Outcome Inverse-Gaussian Data
#'
#' Simulated repeated-observation data with time-varying and time-invariant
#' covariates, generated from the \code{IG-Gamma} model fitted by
#' \code{\link{IGcov_MLE}}. \code{ig_data} holds 1,000 subjects;
#' \code{ig_data_sample} is a random subset of 300 subjects for quick examples
#' and tests.
#'
#' Each row is one observation. The true parameters used to generate the data
#' are \eqn{\lambda = 80} (Inverse-Gaussian shape), \eqn{q = 5} (Gamma mixture
#' shape), \eqn{\gamma = 160} (Gamma mixture rate), and regression coefficients
#' \code{-0.8} (\code{x_tvc}, per unit), \code{-0.3} (\code{group} B versus A),
#' \code{0.3} (\code{segment} II versus I), and \code{-0.4} (\code{segment} III
#' versus I).
#'
#' @format A data frame with one row per observation and 5 variables:
#' \describe{
#'   \item{Id}{Subject identifier.}
#'   \item{Value}{Strictly positive outcome value.}
#'   \item{x_tvc}{Time-varying numeric covariate between 0 and 1.}
#'   \item{group}{Time-invariant 2-level factor (\code{"A"}, \code{"B"}),
#'     repeated across each subject's rows.}
#'   \item{segment}{Time-invariant 3-level factor (\code{"I"}, \code{"II"},
#'     \code{"III"}), repeated across each subject's rows.}
#' }
#' @source Simulated; see \code{data-raw/ig_data.R}.
#' @examples
#' head(ig_data_sample)
"ig_data"

#' @rdname ig_data
"ig_data_sample"
