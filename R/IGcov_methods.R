#' Print a Fitted Inverse-Gaussian Mixture Model
#'
#' @param x A fitted model of class \code{"IGcov"} from \code{\link{IGcov_MLE}}.
#' @param digits Number of significant digits to print. Default \code{4}.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @examples
#' fit <- IGcov_MLE(Value ~ 1, data = ig_data_sample, subject = "Id")
#' print(fit, digits = 3)
#' @export
print.IGcov <- function(x, digits = 4, ...) {
  lvl <- format(100 * x$level, trim = TRUE)
  tab <- cbind(Estimate     = x$par,
               `Std. Error` = x$par_stderr,
               Lower        = x$par_lower,
               Upper        = x$par_upper)
  colnames(tab)[3:4] <- paste0(c("Lower ", "Upper "), lvl, "%")

  label <- switch(x$mixing,
    gamma = "IG-Gamma",
    sbtn2 = "IG-SBTN2",
    sbtn3 = "IG-SBTN3",
    sbtn1 = "IG-SBTN1",
    x$mixing
  )
  cat("Inverse-Gaussian mixture model (", label, ")\n\n", sep = "")
  print(signif(tab, digits))
  if (!is.null(x$a0)) {
    cat(sprintf("\nDerived a_0 = mu_0 / tau_0: %.4g (SE = %.4g)\n",
                x$a0["estimate"], x$a0["se"]))
  }
  cat("\nNegative log-likelihood: ", format(x$value, digits = digits + 4), "\n",
      sep = "")
  cat("Convergence code: ", x$convergence, "\n", sep = "")
  invisible(x)
}
