#' Plot the prior and posterior distributions of extinction time
#'
#' Compares the prior distribution of extinction time, \eqn{\tau_E}, with its
#' posterior distribution. The final displayed interval represents persistence
#' through that interval rather than extinction occurring exactly at that time.
#'
#' @param fit A fitted `dodo` model of class `dodo_fit` containing posterior
#' samples in `fit$samples`, observed records in `fit$records`, the initial
#' and truncation times in `fit$init.time` and `fit$trun.time`, and the
#' required prior parameters in `fit$priors`.
#' @param prior.col Colour used for the prior distribution.
#' @param posterior.col Colour used for the posterior distribution.
#' @param offset Horizontal separation between the prior and posterior lines. By
#' default, the prior lines are left of the posterior lines; negative offsets
#' will reverse this.
#' @param xlab,ylab Axis labels.
#' @param ... Additional arguments passed to [graphics::plot()].
#'
#' @return Invisibly returns a data frame containing the plotted prior and
#' posterior probabilities. The final row represents persistence through
#' `year - 1`, rather than extinction occurring exactly at `year`.
#'
#' @export
visualise_tau_E <- function(fit, prior.col = "red", posterior.col = "blue",
                            offset = 0.1, xlab = "Year", ylab = "Probability",
                            ...) {
  if (!inherits(fit, "dodo_fit")) {
    stop("`fit` must be a `dodo_fit` object.")
  }

  if (is.null(fit$samples)) {
    stop("`fit` must contain posterior samples in `fit$samples`.")
  }

  if (!inherits(fit$samples, "mcmc.list")) {
    stop("`fit$samples` must be a `coda::mcmc.list` object.")
  }

  if (!"tau_E" %in% coda::varnames(fit$samples)) {
    stop("`fit$samples` must contain a parameter named \"tau_E\".")
  }

  tau_E <- as.numeric(as.matrix(fit$samples)[, "tau_E"])

  if (!length(tau_E) || anyNA(tau_E) || any(!is.finite(tau_E))) {
    stop("Posterior samples of `tau_E` must all be finite and non-missing.")
  }

  if (is.null(fit$records)) {
    stop("`fit` must contain observed records in `fit$records`.")
  }

  y_c <- if (is.data.frame(fit$records)) {
    if (!"certain" %in% names(fit$records)) {
      stop("Data-frame `fit$records` must contain a `certain` column.")
    }

    fit$records$certain
  } else {
    fit$records
  }

  if (!is.numeric(y_c) || !length(y_c) || anyNA(y_c) || any(!is.finite(y_c))) {
    stop("The certain-record series must contain finite numeric values.")
  }

  record_indices <- which(y_c > 0)

  if (!length(record_indices)) {
    stop("The record series must contain at least one positive certain record.")
  }

  if (length(fit$init.time) != 1L || !is.numeric(fit$init.time) ||
    !is.finite(fit$init.time)) {
    stop("`fit$init.time` must be a single finite number.")
  }

  t_m <- max(record_indices) + fit$init.time - 1

  trun.time <- fit$trun.time

  if (length(trun.time) != 1L || !is.numeric(trun.time) ||
    !is.finite(trun.time)) {
    stop("`fit$trun.time` must be a single finite number.")
  }

  L <- trun.time - t_m

  if (L < 0 || L != floor(L)) {
    stop(
      "`fit$trun.time` must define a non-negative integer lag from ",
      "the final certain record."
    )
  }

  L <- as.integer(L)
  l <- 0:L
  years <- t_m + l

  if (is.null(fit$priors$g) || !is.numeric(fit$priors$g) ||
    length(fit$priors$g) != 1L || !is.finite(fit$priors$g) ||
    fit$priors$g < 0) {
    stop(
      "`fit$priors$g` must be a single finite non-negative number."
    )
  }

  if (is.null(fit$priors$theta_max) || !is.numeric(fit$priors$theta_max) ||
    length(fit$priors$theta_max) != 2L || anyNA(fit$priors$theta_max) ||
    any(!is.finite(fit$priors$theta_max)) || any(fit$priors$theta_max <= 0)) {
    stop(
      "`fit$priors$theta_max` must contain two positive finite numbers."
    )
  }

  prior <- tau_L_marginal_truncated(
    L = L, g = fit$priors$g,
    a = fit$priors$theta_max[1], b = fit$priors$theta_max[2]
  )

  posterior_l <- tau_E - t_m

  if (any(posterior_l < 0)) {
    stop("Some posterior `tau_E` samples occur before the final certain record.")
  }

  if (any(posterior_l > L)) {
    stop("Some posterior `tau_E` samples occur after `fit$trun.time`.")
  }

  if (any(posterior_l != floor(posterior_l))) {
    stop("Posterior extinction-time lags must take integer values.")
  }

  posterior_l <- as.integer(posterior_l)

  posterior <- tabulate(posterior_l + 1L, nbins = L + 1L) / length(posterior_l)

  ymax <- max(c(prior, posterior))

  graphics::plot(
    x = range(c(years - offset, years + offset)), y = c(0, ymax), type = "n",
    xlab = xlab, ylab = ylab, main = "Distributions of Extinction Time", ...
  )
  graphics::segments(
    x0 = years - offset, y0 = 0, x1 = years - offset, y1 = prior,
    col = prior.col, lwd = 2
  )
  graphics::segments(
    x0 = years + offset, y0 = 0, x1 = years + offset, y1 = posterior,
    col = posterior.col, lwd = 2
  )
  graphics::legend(
    "topright",
    legend = c("Prior", "Posterior"),
    col = c(prior.col, posterior.col), lwd = 2, bty = "n"
  )

  return(
    invisible(
      data.frame(
        l = l, year = years, prior = unname(prior), posterior = posterior
      )
    )
  )
}

theta_l <- function(theta_max, g, l) {
  theta_max * (1 - (1 - 1 / (g + 1))^(l + 1))
}

tau_L <- function(l, theta_max, g) {
  theta <- theta_l(theta_max = theta_max, g = g, l = 0:l)

  if (l == 0) {
    return(theta[1])
  }

  return(theta[l + 1] * prod(1 - theta[1:l]))
}

tau_L_marginal <- function(l, g, a, b, rel.tol = 1e-8) {
  stats::integrate(
    function(theta_max) {
      vapply(
        theta_max, function(th) {
          tau_L(l = l, theta_max = th, g = g)
        },
        numeric(1)
      ) * stats::dbeta(theta_max, a, b)
    },
    lower = 0, upper = 1, rel.tol = rel.tol
  )$value
}

tau_L_marginal_truncated <- function(L, g, a, b, rel.tol = 1e-8) {
  if (length(L) != 1L || !is.finite(L) || L < 0 || L != floor(L)) {
    stop("`L` must be a single non-negative integer.")
  }

  L <- as.integer(L)

  if (L == 0L) {
    probs <- 1
  } else {
    probs <- numeric(L + 1L)

    probs[seq_len(L)] <- vapply(
      0:(L - 1L), function(l) {
        tau_L_marginal(l = l, g = g, a = a, b = b, rel.tol = rel.tol)
      },
      numeric(1)
    )

    probs[L + 1L] <- 1 - sum(probs[seq_len(L)])

    if (probs[L + 1L] < 0) {
      stop(
        "Numerical integration produced prior probabilities summing ",
        "to more than one before the terminal state."
      )
    }
  }

  names(probs) <- 0:L
  probs
}
