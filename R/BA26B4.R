#' @title Backstrom et al.'s (2026) "Uncertain Variable-effort" model
#'
#' @description
#' Model 4 from Backstrom et al. 2026. Estimates a posterior probability that
#' the species is extant at the test time, and a point estimate and configurable
#' \eqn{1 - \alpha} credible interval on the time of extinction.
#'
#' @param records sighting records in `udis` format (see
#' \code{\link{convert_dodo}} for details).
#' @param effort a `data.frame` of effort data, with the same number of rows as
#' `records` and as many columns as there are effort variables.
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
#' @param scale.effort whether or not to scale, but not centre, each effort
#' covariate before model fitting. Defaults to `TRUE`, in which case each
#' covariate is divided by its standard deviation. Scaling can improve MCMC
#' mixing and the numerical stability of the JAGS sampler while preserving
#' meaningful zeros.
#' @param variable.selection logical. If TRUE (default), Kuo-Mallick
#' variable selection is used to account for uncertainty in which effort
#' covariates influence sighting rates. If FALSE, all effort covariates are
#' included in the model. If only a single effort covariate is supplied and
#' variable.selection = TRUE, a warning is issued and variable selection is
#' automatically disabled.
#' @param priors `list` with six elements: `theta_max`, `g`, `rate_v`,
#' `rate_i`, `inclusion_v`, and `inclusion_i`. `theta_max`, `rate_v`, and
#' `rate_i` are `numeric` vectors; `inclusion_v` and `inclusion_i` are either
#' `NULL` or `numeric` vectors; and `g` is a single `numeric`. The two elements
#' of `theta_max` are the shape parameters for the Beta hyperprior on
#' \eqn{\theta_{max}} and default to (1, 10). `g` is the delay parameter for
#' the lagged extinction hazard and defaults to 10; a value of 0 recovers the
#' constant-hazard geometric prior. `rate_v` and `rate_i` specify the rates of
#' the exponential priors on the non-negative valid- and invalid-sighting
#' effort coefficients, respectively. Each must have length one or
#' `ncol(effort)` and defaults to 10, corresponding to a prior mean and
#' standard deviation of 0.1. `inclusion_v` and `inclusion_i` specify the prior
#' probabilities that each effort covariate is included in the valid- and
#' invalid-sighting submodels. If variable.selection = TRUE and inclusion_v or
#' inclusion_i is NULL, each inclusion probability defaults to 1 / ncol(effort).
#' If variable.selection = FALSE, all effort covariates are forced into both
#' submodels and inclusion priors are ignored.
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
#' This model incorporates both sighting uncertainty and variable survey effort.
#' The expected valid- and invalid-sighting rates are non-negative additive
#' functions of the effort covariates. A single all-one column may be supplied
#' to represent an intercept in both sighting submodels. If no intercept is
#' supplied, intervals in which every effort covariate is zero must also have
#' zero certain and uncertain sighting counts.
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
#' If variable.selection = TRUE, uncertainty in the effort covariates included
#' in the valid- and invalid-sighting submodels is represented using separate
#' binary inclusion indicators. Extinction time summaries are therefore averaged
#' over the effort models visited by the MCMC sampler.
#'
#' @references
#' **Key Reference**
#'
#' Backstrom, L. J. et al. (in prep).
#'
#' @seealso [BA26B1()], [BA26B2()], [BA26B3()]
#'
#' @examples
#' \dontrun{
#' # Run an example analysis using the Slender-billed Curlew data
#' BA26B4(
#'   curlew$udis,
#'   effort = curlew_effort, init.time = 1817,
#'   test.time = 2022, variable.selection = FALSE
#' )
#' }
#'
#' @export

BA26B4 <- function(records, effort, alpha = 0.05, ci.type = "one-sided",
                   init.time, test.time = init.time + nrow(records) - 1,
                   scale.effort = TRUE, variable.selection = TRUE,
                   priors = list(
                     theta_max = c(1, 10), g = 10,
                     rate_v = 10, rate_i = 10,
                     inclusion_v = NULL, inclusion_i = NULL
                   ),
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

  if (!is.logical(scale.effort) || length(scale.effort) != 1L ||
    is.na(scale.effort)) {
    stop("scale.effort must be TRUE or FALSE")
  }

  if (!is.logical(variable.selection) || length(variable.selection) != 1L ||
    is.na(variable.selection)) {
    stop("variable.selection must be TRUE or FALSE")
  }

  # Check that records are in a valid format
  if (!is.data.frame(records) ||
    !all(c("certain", "uncertain") %in% names(records))) {
    stop("records must contain columns named 'certain' and 'uncertain'")
  }

  if (!is.numeric(records$certain) || !is.numeric(records$uncertain) ||
    anyNA(records$certain) || anyNA(records$uncertain) ||
    any(!is.finite(records$certain)) ||
    any(!is.finite(records$uncertain)) ||
    any(records$certain < 0) || any(records$uncertain < 0) ||
    any(records$certain != floor(records$certain)) ||
    any(records$uncertain != floor(records$uncertain))) {
    stop("records must contain only finite, non-negative integer counts")
  }

  if (nrow(records) < 2L) {
    stop("records must contain at least two sampling intervals")
  }

  if (!any(records$certain > 0)) {
    stop("records must contain at least one positive certain count")
  }

  records$certain <- as.integer(records$certain)
  records$uncertain <- as.integer(records$uncertain)

  # Check that extinction time priors are in a valid format
  if (is.null(priors$theta_max) || !is.numeric(priors$theta_max) ||
    length(priors$theta_max) != 2L || anyNA(priors$theta_max) ||
    any(!is.finite(priors$theta_max)) || any(priors$theta_max <= 0)) {
    stop("priors$theta_max must be a finite positive vector of length 2")
  }

  if (is.null(priors$g) || !is.numeric(priors$g) || length(priors$g) != 1L ||
    !is.finite(priors$g) || priors$g < 0) {
    stop("priors$g must be a single finite non-negative number")
  }

  # Check that effort data are in a valid format
  effort <- as.matrix(effort)

  if (!is.numeric(effort) || anyNA(effort) || any(!is.finite(effort))) {
    stop("effort must contain only finite numeric values")
  }

  if (ncol(effort) < 1L) {
    stop("effort must contain at least one variable")
  }

  if (nrow(effort) != nrow(records)) {
    stop("effort must have one row per record")
  }

  if (any(effort < 0)) {
    stop("effort variables must be non-negative")
  }

  if (is.null(colnames(effort))) {
    colnames(effort) <- paste0("effort", seq_len(ncol(effort)))
  }

  if (anyDuplicated(colnames(effort))) {
    stop("effort variable names must be unique")
  }

  effort_original <- effort

  if (variable.selection == TRUE && ncol(effort) == 1L) {
    warning(
      paste(
        "variable.selection = TRUE but only one effort covariate was supplied;",
        "selection has been disabled and the covariate will be forced into",
        "both sighting submodels"
      )
    )
    variable.selection <- FALSE
  }

  # Check that effort coefficient priors are in a valid format
  if (is.null(priors$rate_v) || !is.numeric(priors$rate_v) ||
    anyNA(priors$rate_v) || any(!is.finite(priors$rate_v)) ||
    any(priors$rate_v <= 0)) {
    stop("priors$rate_v must contain finite positive values")
  }

  if (is.null(priors$rate_i) || !is.numeric(priors$rate_i) ||
    anyNA(priors$rate_i) || any(!is.finite(priors$rate_i)) ||
    any(priors$rate_i <= 0)) {
    stop("priors$rate_i must contain finite positive values")
  }

  if (!length(priors$rate_v) %in% c(1L, ncol(effort))) {
    stop("priors$rate_v must have length 1 or ncol(effort)")
  }

  if (!length(priors$rate_i) %in% c(1L, ncol(effort))) {
    stop("priors$rate_i must have length 1 or ncol(effort)")
  }

  if (length(priors$rate_v) == 1L) {
    rate_v <- rep(priors$rate_v, ncol(effort))
  } else {
    rate_v <- priors$rate_v
  }

  if (length(priors$rate_i) == 1L) {
    rate_i <- rep(priors$rate_i, ncol(effort))
  } else {
    rate_i <- priors$rate_i
  }

  names(rate_v) <- colnames(effort)
  names(rate_i) <- colnames(effort)

  # Check that effort variable inclusion priors are in a valid format
  if (variable.selection == TRUE) {
    if (is.null(priors$inclusion_v)) {
      inclusion_prob_v <- rep(1 / ncol(effort), ncol(effort))
    } else {
      if (!is.numeric(priors$inclusion_v) || anyNA(priors$inclusion_v) ||
        any(!is.finite(priors$inclusion_v)) ||
        any(priors$inclusion_v <= 0) || any(priors$inclusion_v > 1)) {
        stop("priors$inclusion_v must contain values in (0, 1]")
      }

      if (!length(priors$inclusion_v) %in% c(1L, ncol(effort))) {
        stop("priors$inclusion_v must have length 1 or ncol(effort)")
      }

      if (length(priors$inclusion_v) == 1L) {
        inclusion_prob_v <- rep(priors$inclusion_v, ncol(effort))
      } else {
        inclusion_prob_v <- priors$inclusion_v
      }
    }
  } else {
    inclusion_prob_v <- rep(1, ncol(effort))
  }

  if (variable.selection == TRUE) {
    if (is.null(priors$inclusion_i)) {
      inclusion_prob_i <- rep(1 / ncol(effort), ncol(effort))
    } else {
      if (!is.numeric(priors$inclusion_i) || anyNA(priors$inclusion_i) ||
        any(!is.finite(priors$inclusion_i)) ||
        any(priors$inclusion_i <= 0) || any(priors$inclusion_i > 1)) {
        stop("priors$inclusion_i must contain values in (0, 1]")
      }

      if (!length(priors$inclusion_i) %in% c(1L, ncol(effort))) {
        stop("priors$inclusion_i must have length 1 or ncol(effort)")
      }

      if (length(priors$inclusion_i) == 1L) {
        inclusion_prob_i <- rep(priors$inclusion_i, ncol(effort))
      } else {
        inclusion_prob_i <- priors$inclusion_i
      }
    }
  } else {
    inclusion_prob_i <- rep(1, ncol(effort))
  }

  names(inclusion_prob_v) <- colnames(effort)
  names(inclusion_prob_i) <- colnames(effort)

  # Identify intercept columns
  intercept_cols <- which(apply(effort == 1, MARGIN = 2, FUN = all))

  if (length(intercept_cols) > 1L) {
    stop(
      paste0(
        "Multiple intercept columns identified: ",
        paste(intercept_cols, collapse = ", "),
        "; effort may contain at most one intercept column"
      )
    )
  }

  # Scale effort data without centring
  effort_scale <- rep(1, ncol(effort))
  names(effort_scale) <- colnames(effort)

  if (scale.effort == TRUE) {
    if (length(intercept_cols) == 1L) {
      warning(
        sprintf(
          "Column identified as an intercept: %s; it is not scaled",
          intercept_cols
        ),
        call. = FALSE
      )
    }

    effort_scale <- apply(effort, MARGIN = 2, FUN = stats::sd)

    if (length(intercept_cols) == 1L) {
      effort_scale[intercept_cols] <- 1
    }

    if (any(!is.finite(effort_scale)) || any(effort_scale <= 0)) {
      stop(
        paste(
          "Cannot scale effort covariates;",
          "all non-intercept variables must have finite, non-zero variance"
        )
      )
    }

    effort <- sweep(
      effort,
      MARGIN = 2,
      STATS = effort_scale,
      FUN = "/"
    )
  }

  # Check compatibility with the zero-effort model assumption
  zero_effort <- rowSums(effort) == 0
  positive_sightings <- records$certain > 0 |
    records$uncertain > 0

  if (any(zero_effort & positive_sightings)) {
    bad_rows <- which(zero_effort & positive_sightings)

    stop(
      paste0(
        "Non-zero sighting counts occur in interval(s) with zero effort: ",
        paste(bad_rows, collapse = ", ")
      )
    )
  }

  y_c <- records$certain
  y_u <- records$uncertain

  # Calculate key values
  bigT <- nrow(records)
  t_m <- max(which(y_c > 0))
  positive_c <- which(y_c > 0)
  n_positive_c <- length(positive_c)
  y_positive_c <- y_c[positive_c]
  x_positive_c <- effort[positive_c, , drop = FALSE]
  positive_u <- which(y_u > 0)
  n_positive_u <- length(positive_u)
  n_positive_u_model <- max(1L, n_positive_u)
  if (n_positive_u > 0L) {
    y_positive_u <- y_u[positive_u]
    x_positive_u <- effort[positive_u, , drop = FALSE]
    t_positive_u <- positive_u
    active_u <- rep(1L, n_positive_u)
  } else {
    y_positive_u <- 0L
    x_positive_u <- matrix(0,
      nrow = 1L, ncol = ncol(effort),
      dimnames = list(NULL, colnames(effort))
    )
    t_positive_u <- 1L
    active_u <- 0L
  }
  x_zero_c <- effort
  x_zero_c[positive_c, ] <- 0
  x_zero_c_cum <- apply(x_zero_c, MARGIN = 2, FUN = cumsum)
  x_zero_c_cum <- matrix(x_zero_c_cum,
    nrow = bigT, ncol = ncol(effort),
    dimnames = list(NULL, colnames(effort))
  )
  x_zero_u <- effort
  if (n_positive_u > 0L) {
    x_zero_u[positive_u, ] <- 0
  }
  x_zero_u_cum <- apply(x_zero_u, MARGIN = 2, FUN = cumsum)

  x_zero_u_cum <- matrix(x_zero_u_cum,
    nrow = bigT, ncol = ncol(effort),
    dimnames = list(NULL, colnames(effort))
  )
  x_zero_u_total <- colSums(x_zero_u)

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
    zeros_c = 0L,
    zeros_u = 0L,
    init_time = init.time,
    y_positive_c = y_positive_c,
    x_positive_c = x_positive_c,
    n_positive_c = n_positive_c,
    y_positive_u = y_positive_u,
    x_positive_u = x_positive_u,
    t_positive_u = t_positive_u,
    active_u = active_u,
    n_positive_u_model = n_positive_u_model,
    x_zero_c_cum = x_zero_c_cum,
    x_zero_u_cum = x_zero_u_cum,
    x_zero_u_total = x_zero_u_total,
    p = ncol(effort),
    bigT = bigT,
    t_m = t_m,
    n_cat = n_cat,
    g = priors$g,
    theta_max_a = priors$theta_max[1],
    theta_max_b = priors$theta_max[2],
    rate_v = rate_v,
    rate_i = rate_i,
    inclusion_prob_v = inclusion_prob_v,
    inclusion_prob_i = inclusion_prob_i
  )

  model_string <- "
    model {
      # 1. Priors
      theta_max ~ dbeta(theta_max_a, theta_max_b)

      pi_e ~ dunif(0, 1)

      for (m in 1:p) {
        included_v[m] ~ dbern(inclusion_prob_v[m])
        included_i[m] ~ dbern(inclusion_prob_i[m])

        beta_raw[m] ~ dexp(rate_v[m])
        gamma_raw[m] ~ dexp(rate_i[m])

        beta[m] <- included_v[m] * beta_raw[m]
        gamma[m] <- included_i[m] * gamma_raw[m]
      }

      n_included_v <- sum(included_v[1:p])
      n_included_i <- sum(included_i[1:p])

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
      for (r in 1:n_positive_c) {
        lambda_positive_c[r] <- inprod(beta[1:p], x_positive_c[r, 1:p])
        mu_positive_c[r] <- lambda_positive_c[r] * pi_e
        y_positive_c[r] ~ dpois(mu_positive_c[r])
      }

      for (r in 1:n_positive_u_model) {
        extant_positive_u[r] <- step(tau_E0 - t_positive_u[r] + 0.5)
        lambda_positive_v_u[r] <- inprod(beta[1:p], x_positive_u[r, 1:p])
        lambda_positive_i_u[r] <- inprod(gamma[1:p], x_positive_u[r, 1:p])
        mu_positive_u[r] <- active_u[r] * (extant_positive_u[r] *
          lambda_positive_v_u[r] * (1 - pi_e) + lambda_positive_i_u[r])
        y_positive_u[r] ~ dpois(mu_positive_u[r])
      }

      in_window <- step(bigT - tau_E0)
      n_extant <- in_window * tau_E0 + (1 - in_window) * bigT

      mu_zero_c <- pi_e * inprod(beta[1:p], x_zero_c_cum[n_extant, 1:p])
      mu_zero_u_v <- (1 - pi_e) * inprod(beta[1:p], x_zero_u_cum[n_extant, 1:p])
      mu_zero_u_i <- inprod(gamma[1:p], x_zero_u_total[1:p])
      mu_zero_u <- mu_zero_u_v + mu_zero_u_i

      zeros_c ~ dpois(mu_zero_c)
      zeros_u ~ dpois(mu_zero_u)

      tau_E <- init_time + tau_E0 - 1
    }
  "

  # Set up random seeds for JAGS that respect set.seed() etc.
  jags_seeds <- sample.int(.Machine$integer.max, n.chains, replace = FALSE)

  inits_list <- lapply(seq_len(n.chains), function(chain) {
    list(
      theta_max = stats::runif(1, 0.01, 0.99),
      tau_cat = sample.int(n_cat, 1L),
      pi_e = stats::runif(1, 0.01, 0.99),
      included_v = rep(1L, ncol(effort)),
      included_i = rep(1L, ncol(effort)),
      beta_raw = pmax(stats::rexp(ncol(effort), rate = rate_v), 1e-6),
      gamma_raw = pmax(stats::rexp(ncol(effort), rate = rate_i), 1e-6),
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
    variables <- c("tau_E", "pi_e", "theta_max", "beta", "gamma")

    if (variable.selection == TRUE) {
      variables <- c(
        variables, "beta_raw", "gamma_raw",
        "included_v", "included_i", "n_included_v", "n_included_i"
      )
    }

    samples <- rjags::coda.samples(
      jags_model,
      variable.names = variables,
      n.iter = n.iter,
      thin = n.thin
    )
  }))

  # Replace parameter indices with effort variable names
  parameter_names <- c("beta", "gamma")

  if (variable.selection == TRUE) {
    parameter_names <- c(
      parameter_names,
      "beta_raw", "included_v",
      "gamma_raw", "included_i"
    )
  }

  samples <- coda::mcmc.list(lapply(samples, function(chain) {
    for (parameter in parameter_names) {
      old_names <- paste0(
        parameter, "[", seq_len(ncol(effort_original)), "]"
      )
      new_names <- paste0(
        parameter, "[", colnames(effort_original), "]"
      )

      matched <- match(old_names, colnames(chain), nomatch = 0L)
      found <- matched > 0L

      colnames(chain)[matched[found]] <- new_names[found]
    }

    return(chain)
  }))

  # Extract posteriors
  posterior <- as.data.frame(as.matrix(samples))

  # Calculate posterior inclusion probabilities
  if (variable.selection == TRUE) {
    included_columns_v <- grep(
      "^included_v($|\\[)",
      colnames(posterior),
      value = TRUE
    )

    included_columns_i <- grep(
      "^included_i($|\\[)",
      colnames(posterior),
      value = TRUE
    )

    if (length(included_columns_v) != ncol(effort)) {
      stop("could not identify all valid sighting inclusion samples")
    }

    if (length(included_columns_i) != ncol(effort)) {
      stop("could not identify all invalid sighting inclusion samples")
    }

    posterior_inclusion_v <- colMeans(
      posterior[, included_columns_v, drop = FALSE]
    )

    posterior_inclusion_i <- colMeans(
      posterior[, included_columns_i, drop = FALSE]
    )

    names(posterior_inclusion_v) <- colnames(effort_original)
    names(posterior_inclusion_i) <- colnames(effort_original)

    low_inclusion_v <- posterior_inclusion_v < 0.5 * inclusion_prob_v
    low_inclusion_i <- posterior_inclusion_i < 0.5 * inclusion_prob_i
    low_inclusion <- c(low_inclusion_v, low_inclusion_i)

    if (any(low_inclusion)) {
      posterior_inclusion <- c(
        stats::setNames(
          posterior_inclusion_v,
          paste0(names(posterior_inclusion_v), " [v]")
        ),
        stats::setNames(
          posterior_inclusion_i,
          paste0(names(posterior_inclusion_i), " [i]")
        )
      )

      inclusion_prob <- c(inclusion_prob_v, inclusion_prob_i)
      inclusion_prob <- c(inclusion_prob_v, inclusion_prob_i)

      warning(
        paste0(
          "Posterior inclusion probability is less than half its prior ",
          "probability for: ",
          paste(
            sprintf(
              "%s (prior = %.3f, posterior = %.3f)",
              names(posterior_inclusion)[low_inclusion],
              inclusion_prob[low_inclusion],
              posterior_inclusion[low_inclusion]
            ),
            collapse = ", "
          )
        ),
        call. = FALSE
      )
    }

    # Calculate posterior model probabilities
    included_samples_v <- posterior[, included_columns_v, drop = FALSE]
    included_samples_i <- posterior[, included_columns_i, drop = FALSE]

    model_id_v <- apply(included_samples_v, 1, FUN = paste0, collapse = "")
    model_id_i <- apply(included_samples_i, 1, FUN = paste0, collapse = "")

    model_id <- paste0("valid:", model_id_v, "|invalid:", model_id_i)

    posterior_models <- sort(
      prop.table(table(model_id)),
      decreasing = TRUE
    )

    model_variables <- vapply(
      names(posterior_models),
      function(x) {
        parts <- strsplit(
          x,
          split = "\\|",
          fixed = FALSE
        )[[1]]

        valid_id <- sub("valid:", "", parts[1], fixed = TRUE)
        invalid_id <- sub("invalid:", "", parts[2], fixed = TRUE)

        selected_v <- strsplit(valid_id, split = "")[[1]] == "1"
        selected_i <- strsplit(invalid_id, split = "")[[1]] == "1"

        valid_names <- paste(
          colnames(effort_original)[selected_v],
          collapse = " + "
        )

        invalid_names <- paste(
          colnames(effort_original)[selected_i],
          collapse = " + "
        )

        paste0("valid: ", valid_names, " | invalid: ", invalid_names)
      },
      character(1)
    )

    names(posterior_models) <- model_variables
  } else {
    posterior_inclusion_v <- stats::setNames(
      rep(1, ncol(effort_original)),
      colnames(effort_original)
    )

    posterior_inclusion_i <- stats::setNames(
      rep(1, ncol(effort_original)),
      colnames(effort_original)
    )

    posterior_models <- structure(
      1,
      names = paste0(
        "valid: ",
        paste(colnames(effort_original), collapse = " + "),
        " | invalid: ",
        paste(colnames(effort_original), collapse = " + ")
      )
    )
  }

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
    effort = effort_original,
    effort.model = effort,
    effort.scale = effort_scale,
    inclusion.prob.v = inclusion_prob_v,
    inclusion.prob.i = inclusion_prob_i,
    alpha = alpha,
    ci.type = ci.type,
    init.time = init.time,
    last.time = last.time,
    test.time = test.time,
    trun.time = trun.time,
    scale.effort = scale.effort,
    priors = priors,
    samples = samples,
    posterior.inclusion.v = posterior_inclusion_v,
    posterior.inclusion.i = posterior_inclusion_i,
    posterior.models = posterior_models,
    p.extant = p.extant,
    estimate = estimate,
    cred.int = cred.int,
    diagnostics = diagnostics
  )

  return(dodo_fit(output, model = "BA26B4"))
}
