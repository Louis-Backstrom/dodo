#' @title Backstrom et al.'s (2026) "Certain-only Constant-effort" model
#'
#' @description
#' Model 1 from Backstrom et al. 2026. Estimates a posterior probability that
#' the species is extant at the test time, and a point estimate and configurable
#' \eqn{1 - \alpha} credible interval on the time of extinction.
#'
#' @param records sighting records in `cdis` format (see
#' \code{\link{convert_dodo}} for details).
#' @param alpha desired threshold level (defaults to \eqn{\alpha = 0.05}) of
#' the \eqn{1 - \alpha} credible interval.
#' @param ci.type method used to calculate the \eqn{1 - \alpha} credible
#' interval for extinction time. One of `"one-sided"`, `"two-sided"`, or
#' `"hpdi"`. `"one-sided"` returns the posterior minimum and the
#' \eqn{1 - \alpha} quantile; `"two-sided"` returns equal-tailed quantiles at
#' \eqn{\alpha / 2} and \eqn{1 - \alpha / 2}; and `"hpdi"` returns the
#' highest posterior density interval calculated using
#' [coda::HPDinterval()]. Defaults to `"one-sided"`.
#' @param init.time start of the observation period.
#' @param test.time time point to retrospectively calculate extinction
#' probability at. Defaults to the end of the observation period, \eqn{T}. If
#' `test.time` is after \eqn{T}, the posterior allocation of extinction
#' probability between \eqn{T} and `test.time` is entirely prior-driven.
#' @param priors `list` with three elements: `theta_max`, `g`, and `lambda`.
#' Both `theta_max` and `lambda` are `numeric` vectors of length two, `g` is a
#' single `numeric`. The two elements in `theta_max` are the shape parameters
#' for the Beta hyperprior on \eqn{\theta_{max}}. They default to (1, 10). `g`
#' is the delay parameter for the lagged extinction hazard. It defaults to 10;
#' a value of 0 recovers the constant-hazard geometric prior for extinction
#' time. The two elements in `lambda` are the shape and rate parameters for the
#' Gamma prior on \eqn{\lambda}. They default to (1, 1).
#' @param n.chains number of MCMC chains to run. Defaults to 4.
#' @param n.iter number of iterations in each chain. Defaults to 110,000.
#' @param n.burnin number of iterations to discard as burn-in. Defaults to
#' 10,000.
#' @param n.thin thinning rate. Defaults to 10.
#' @param do.diagnostics diagnostics from `coda` to calculate and assess
#' automatically. Defaults to
#' `c("gelman.diag", "effectiveSize", "geweke.diag")`. Additional available
#' diagnostics are `"heidel.diag"` and `"raftery.diag"`. Set to `FALSE` or
#' `NULL` to disable diagnostics.
#'
#' @returns a `dodo_fit` object with the original data, parameters, posterior
#' samples, final sampled time, prior truncation time, and the p(extant), point
#' estimate, and credible interval included as elements.
#'
#' @note
#' All sighting records are assumed to be certain and sampling effort is assumed
#' to be constant.
#'
#' Extinction times up to `max(last.time, test.time)` are represented
#' explicitly, where `last.time` is the final sampled time, i.e. \eqn{T}. All
#' prior probability associated with extinction during or after
#' `trun.time = max(last.time, test.time) + 1` is assigned to a single terminal
#' state represented numerically by `trun.time`. This category therefore
#' represents persistence through `trun.time - 1`, rather than extinction
#' occurring exactly during `trun.time`. Consequently, the prior probabilities
#' of extinction on or before `trun.time - 1` and persistence beyond
#' `trun.time - 1` are unchanged from the unbounded extinction time prior.
#'
#' The posterior probability of being extant through `test.time` is calculated
#' from all posterior extinction time states greater than `test.time`. If
#' `test.time` is after `last.time`, the likelihood is constant from
#' `last.time` onward, so the posterior allocation of extinction probability
#' after `last.time`, conditional on persistence through `last.time`, is
#' determined entirely by the extinction time prior.
#'
#' @references
#' **Key Reference**
#'
#' Backstrom, L. J. et al. (in prep).
#'
#' @seealso [BA26B2()], [BA26B3()], [BA26B4()]
#'
#' @examples
#' \dontrun{
#' # Run an example analysis using the Slender-billed Curlew data
#' BA26B1(curlew$cdis, init.time = 1817, test.time = 2022)
#' }
#'
#' @export

BA26B1 <- function(records, alpha = 0.05, ci.type = "one-sided",
                   init.time, test.time = init.time + length(records) - 1,
                   priors = list(theta_max = c(1, 10), g = 10, lambda = c(1, 1)),
                   n.chains = 4, n.iter = 11e4, n.burnin = 1e4, n.thin = 10,
                   do.diagnostics = default_diagnostics) {
  # Check if rjags is installed
  if (!requireNamespace("rjags", quietly = TRUE)) {
    stop("package 'rjags' is required but could not be found")
  }

  # Check that scalar arguments are in a valid format
  if (!is.numeric(alpha) || length(alpha) != 1L ||
    !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number in (0, 1)")
  }

  if (!is.numeric(init.time) || length(init.time) != 1L ||
    !is.finite(init.time)) {
    stop("init.time must be a single finite number")
  }

  if (!is.numeric(test.time) || length(test.time) != 1L ||
    !is.finite(test.time)) {
    stop("test.time must be a single finite number")
  }

  if (test.time - init.time != floor(test.time - init.time)) {
    stop(
      "test.time and init.time must define an integer number of intervals"
    )
  }

  # Check that records are in a valid format
  if (!is.numeric(records) || anyNA(records) || any(!is.finite(records)) ||
    any(records < 0) || any(records != floor(records))) {
    stop("records must contain only finite, non-negative integer counts")
  }

  if (length(records) < 2L) {
    stop("records must contain at least two sampling intervals")
  }

  if (!any(records > 0)) {
    stop("records must contain at least one positive count")
  }

  records <- as.integer(records)

  # Check that extinction time priors are in a valid format
  if (is.null(priors$theta_max) || !is.numeric(priors$theta_max) ||
    length(priors$theta_max) != 2L || anyNA(priors$theta_max) ||
    any(!is.finite(priors$theta_max)) || any(priors$theta_max <= 0)) {
    stop("priors$theta_max must be a finite positive vector of length 2")
  }

  if (is.null(priors$g) || !is.numeric(priors$g) ||
    length(priors$g) != 1L || !is.finite(priors$g) ||
    priors$g < 0) {
    stop("priors$g must be a single finite non-negative number")
  }

  # Check that sighting rate prior is in a valid format
  if (is.null(priors$lambda) || !is.numeric(priors$lambda) ||
    length(priors$lambda) != 2L || anyNA(priors$lambda) ||
    any(!is.finite(priors$lambda)) || any(priors$lambda <= 0)) {
    stop("priors$lambda must be a finite positive vector of length 2")
  }

  # Calculate key values
  bigT <- length(records)
  t_m <- max(which(records > 0))
  total_records <- sum(records)

  last.time <- init.time + bigT - 1
  trun.time <- max(last.time, test.time) + 1
  trun.lag <- trun.time - init.time - t_m + 1

  if (test.time > last.time) {
    warning(
      paste0(
        "test.time (", test.time, ") is after the final sampled time T (",
        last.time, "). The likelihood is constant for extinction times after",
        " T, so the posterior allocation of extinction probability between T ",
        "and test.time is entirely prior-driven."
      ),
      call. = FALSE
    )
  }

  if (!is.finite(trun.lag) || trun.lag != floor(trun.lag)) {
    stop(
      "the truncation endpoint must align with the sampling intervals"
    )
  }

  if (trun.lag < 0) {
    stop(
      "the truncation endpoint precedes the earliest possible extinction time"
    )
  }

  trun.lag <- as.integer(trun.lag)
  n_cat <- trun.lag + 1L

  # Specify model and parameters
  data_list <- list(
    zeros = 0L,
    init_time = init.time,
    bigT = bigT,
    t_m = t_m,
    total_records = total_records,
    n_cat = n_cat,
    g = priors$g,
    theta_max_a = priors$theta_max[1],
    theta_max_b = priors$theta_max[2],
    lambda_a = priors$lambda[1],
    lambda_b = priors$lambda[2]
  )

  model_string <- "
    model {
      # 1. Priors
      theta_max ~ dbeta(theta_max_a, theta_max_b)

      ## 1.1. Extinction time prior
      surv[1] <- 1

      for (k in 1:n_cat) {
        lag[k] <- k - 1

        theta_lag[k] <- theta_max * (1 - pow(1 - 1 / (g + 1), lag[k] + 1))

        p_tau[k] <- surv[k] * theta_lag[k]
        surv[k + 1] <- surv[k] * (1 - theta_lag[k])

        is_end[k] <- equals(k, n_cat)

        p_tau_final[k] <- (1 - is_end[k]) * p_tau[k] + is_end[k] * surv[k]
      }

      tau_cat ~ dcat(p_tau_final[1:n_cat])

      tau_L <- tau_cat - 1
      tau_E0 <- t_m + tau_L

      # 2. Likelihood
      in_window <- step(bigT - tau_E0)
      n_extant <- in_window * tau_E0 + (1 - in_window) * bigT

      nll <- (lambda_a + total_records) * log(lambda_b + n_extant)
      zeros ~ dpois(nll)

      tau_E <- init_time + tau_E0 - 1
    }
  "

  # Set up random seeds for JAGS that respect set.seed() etc.
  jags_seeds <- sample.int(.Machine$integer.max, n.chains, replace = FALSE)

  inits_list <- lapply(seq_len(n.chains), function(chain) {
    list(
      theta_max = stats::runif(1, 0.01, 0.99),
      tau_cat = sample.int(n_cat, 1L),
      .RNG.name = "base::Mersenne-Twister",
      .RNG.seed = jags_seeds[chain]
    )
  })

  model_file <- tempfile(fileext = ".txt")
  writeLines(model_string, con = model_file)
  on.exit(unlink(model_file), add = TRUE)

  # Run MCMC sampling
  invisible(utils::capture.output({
    jags_model <- rjags::jags.model(
      file = model_file, data = data_list, inits = inits_list,
      n.chains = n.chains, n.adapt = n.burnin
    )
    stats::update(jags_model, n.iter = n.burnin)
    samples <- rjags::coda.samples(jags_model, variable.names = c(
      "tau_E", "tau_E0", "theta_max"
    ), n.iter = n.iter, thin = n.thin)
  }))

  # Reconstruct lambda from its exact conditional posterior
  samples <- coda::mcmc.list(
    lapply(samples, function(chain) {
      chain_matrix <- as.matrix(chain)

      n_extant <- pmin(chain_matrix[, "tau_E0"], bigT)

      lambda <- stats::rgamma(
        n = nrow(chain_matrix),
        shape = priors$lambda[1] + total_records,
        rate = priors$lambda[2] + n_extant
      )

      output_matrix <- cbind(
        tau_E = chain_matrix[, "tau_E"],
        lambda = lambda,
        theta_max = chain_matrix[, "theta_max"]
      )

      chain_parameters <- coda::mcpar(chain)

      coda::mcmc(output_matrix,
        start = chain_parameters[1],
        end = chain_parameters[2], thin = chain_parameters[3]
      )
    })
  )

  # Extract posteriors
  posterior <- as.data.frame(as.matrix(samples))

  # Calculate p(extant)
  p.extant <- mean(posterior$tau_E > test.time)

  # Calculate point estimate
  estimate <- as.numeric(stats::quantile(posterior$tau_E, 0.5, type = 1))

  if (estimate == trun.time) {
    estimate <- NA_real_
  }

  # Calculate credible interval
  cred.int <- calculate_credible_interval(
    samples = samples, parameter = "tau_E", t_m = init.time + t_m - 1,
    alpha = alpha, ci.type = ci.type
  )

  if (cred.int[["upper"]] == trun.time) {
    cred.int[["upper"]] <- NA_real_
  }

  # Run diagnostics
  diagnostics <- run_diagnostics(
    samples = samples,
    do.diagnostics = do.diagnostics
  )

  # Output
  output <- list(
    records = records,
    alpha = alpha,
    ci.type = ci.type,
    init.time = init.time,
    last.time = last.time,
    test.time = test.time,
    trun.time = trun.time,
    priors = priors,
    samples = samples,
    p.extant = p.extant,
    estimate = estimate,
    cred.int = cred.int,
    diagnostics = diagnostics
  )

  return(dodo_fit(output, model = "BA26B1"))
}
