#' Roberts & Solow's (2003) "Optimal Linear Estimation" model
#'
#' @description
#' Equations from Roberts & Solow 2003 (Equations 12-18 from Solow 2005).
#' Estimates a p-value for testing competing hypotheses of
#' extinction/non-extinction, and a \eqn{1 - \alpha} confidence interval and
#' point estimate on the time of extinction.
#'
#' @param records sighting records in `ccon` format (see
#' \code{\link{convert_dodo}} for details).
#' @param alpha desired significance level (defaults to \eqn{\alpha = 0.05}) of
#' the \eqn{1 - \alpha} confidence interval.
#' @param conf.int what kind of confidence interval to present. Valid options
#' are `"two-sided"` (the default) or `"one-sided"`.
#' @param k number of most recent sighting records to use (defaults to 10, or
#' all available records if fewer than 10 remain after removing tied final
#' sightings (if `record.check = "remove"`)).
#' @param test.time end of the observation period, typically the present day
#' (defaults to the current year).
#' @param record.check what to do with duplicated final sighting times (a
#' violation of an assumption of the model). Two options: `"error"` (default,
#' throws an error) and `"remove"` (duplicates are removed from the data).
#' @param ... Additional internal arguments used by other model functions. Not
#' intended for direct use.
#'
#' @returns a `list` object with the original parameters and the p-value, point
#' estimate, and confidence interval included as elements. The confidence
#' interval is a two-element numeric vector called `conf.int`.
#'
#' @note
#' All sighting records are assumed to be certain.
#'
#' @references
#' **Key Reference**
#'
#' Roberts, D. L., & Solow, A. R. (2003). Flightless birds: when did the dodo
#' become extinct? *Nature*, 426(6964), 245. \doi{10.1038/426245a}
#'
#' **Other References**
#'
#' Solow, A. R. (2005). Inferring extinction from a sighting record.
#' *Mathematical Biosciences*, 195(1), 47-55. \doi{10.1016/j.mbs.2005.02.001}
#'
#' Rivadeneira, M. M., Hunt, G., & Roy, K. (2009). The use of sighting records
#' to infer species extinctions: an evaluation of different methods. *Ecology*,
#' 90(5), 1291-1300. \doi{10.1890/08-0316.1}
#'
#' Clements, C. F., Collen, B., Blackburn, T. M., & Petchey, O. L. (2014).
#' Effects of recent environmental change on accuracy of inferences of
#' extinction status. *Conservation Biology*, 28(4), 971-981.
#' \doi{10.1111/cobi.12329}
#'
#' @examples
#' # Run the Dodo analysis from Roberts & Solow 2003
#' RS03F1(dodos, test.time = 2002)
#' \dontrun{
#' # Run an example analysis using the Slender-billed Curlew data
#' RS03F1(curlew$ccon, test.time = 2022)
#' }
#'
#' @export

RS03F1 <- function(records, alpha = 0.05, conf.int = "two-sided",
                   k = NULL,
                   test.time = as.numeric(format(Sys.Date(), "%Y")),
                   record.check = "error", ...) {
  # Allow for estimate only output (for faster BR19F3 evaluation)
  estimate.only <- isTRUE(list(...)$estimate.only)

  # Check whether records are in valid format (no duplicated sighting times)
  format_valid <- sum(records == max(records)) == 1

  # If record format is not valid, apply fix as specified in function call
  if (format_valid == FALSE) {
    if (record.check == "error") {
      # If record.check = "error", throw an error
      stop("at least two sightings occur at the same time")
    } else if (record.check == "remove") {
      # If record.check = "remove", remove duplicated sightings
      warning(paste0(
        sum(records == max(records)) - 1,
        " duplicated sightings have been removed"
      ))
      records <- records[!duplicated(records, fromLast = TRUE) |
        records != max(records)]
    } else {
      stop(
        "at least two sightings occur at the same time:",
        "specify a valid solution using the record.check argument"
      )
    }
  }

  # Sort records
  records <- sort(records)

  # Determine number of records
  n <- length(records)

  if (is.null(k)) {
    k <- min(10, n)
  }
  k <- min(k, n)
  if (k < 3) {
    stop("at least 3 records are required")
  }

  # Set up function components
  sights <- sort(records, decreasing = TRUE)[1:k]
  v <- (1 / (k - 1)) *
    sum(log((sights[1] - sights[k]) / (sights[1] - sights[2:(k - 1)])))
  if (!is.finite(v) || v <= 0) {
    stop("invalid shape parameter: check for tied record times")
  }
  lambda <- outer(1:k, 1:k, myfun, v = v)
  lambda <- ifelse(lower.tri(lambda), lambda, t(lambda))
  z <- solve(lambda, rep(1, k))
  a <- z / sum(z)

  # Calculate model estimates
  estimate <- sum(t(a) %*% sights)
  if (estimate.only) {
    return(as.numeric(estimate))
  }

  if (conf.int == "two-sided") {
    SL <- (-log(1 - alpha / 2) / length(sights))^-v
    SU <- (-log(alpha / 2) / length(sights))^-v
  } else if (conf.int == "one-sided") {
    SL <- (-log(1 - 0) / length(sights))^-v
    SU <- (-log(alpha) / length(sights))^-v
  } else {
    stop(
      "invalid value for `conf.int`, should be either one-sided or",
      "two-sided"
    )
  }
  conf.int.lower <- max(sights) + ((max(sights) - min(sights)) / (SL - 1))
  conf.int.upper <- max(sights) + ((max(sights) - min(sights)) / (SU - 1))
  if (!is.finite(conf.int.lower) || !is.finite(conf.int.upper) ||
    conf.int.lower >= conf.int.upper) {
    warning("confidence interval estimation failed")
  }

  p.value <- exp(-k * ((test.time - sights[1]) / (test.time - sights[k]))^
    (1 / v))

  # Output
  output <- list(
    records = records,
    alpha = alpha,
    k = k,
    test.time = test.time,
    p.value = p.value,
    estimate = estimate,
    conf.int = c(conf.int.lower, conf.int.upper)
  )

  return(output)
}

#' @title myfun from sExtinct package
#'
#' @description
#' Helper function. Modified myfun function from sExtinct package. For RS03F1().
#'
#' @param i a number.
#' @param j a number.
#' @param v a number.
#'
#' @returns a number.
#'
#' @references
#' **Key Reference**
#'
#' Clements, C. F., Collen, B., Blackburn, T. M., & Petchey, O. L. (2014).
#' Effects of recent environmental change on accuracy of inferences of
#' extinction status. *Conservation Biology*, 28(4), 971-981.
#' \doi{10.1111/cobi.12329}
#'
#' **Other References**
#'
#' Roberts, D. L., & Solow, A. R. (2003). Flightless birds: when did the dodo
#' become extinct? *Nature*, 426(6964), 245. \doi{10.1038/426245a}
#'
#' @noRd

myfun <- function(i, j, v) {
  return(exp((lgamma(2 * v + i) + lgamma(v + j)) - (lgamma(v + i) + lgamma(j))))
}
