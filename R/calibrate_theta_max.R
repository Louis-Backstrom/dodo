#' @title Calibrate the Beta hyperprior on \eqn{\theta_{max}}
#'
#' @description
#' Calibrates the Beta hyperprior on \eqn{\theta_{max}} for [BA26B1()] by
#' simulation. Candidate hyperpriors are assessed in terms of statistical power
#' under simulated extinction and Type I error under simulated persistence.
#'
#' For each candidate prior and sighting rate bound, the function estimates:
#'
#' \itemize{
#'   \item power as the proportion of simulated extinct species classified as
#'   extinct; and
#'   \item Type I error as the proportion of simulated extant species
#'   incorrectly classified as extinct.
#' }
#'
#' A candidate prior is considered admissible when its estimated Type I error
#' is no greater than `alpha`. Among admissible candidates, the prior with the
#' greatest estimated power is selected. Ties are resolved by preferring the
#' lower Type I error and then the smaller value of the second Beta shape
#' parameter.
#'
#' @param records sighting records in `cdis` format (see
#' \code{\link{convert_dodo}} for details).
#' @param alpha desired Type I error rate and threshold used to classify a
#' species as extinct. A fit is classified as extinct when `p.extant < alpha`.
#' Defaults to 0.05.
#' @param theta_max named `list` containing `a` and `b`, the candidate first and
#' second shape parameters of the Beta hyperprior on \eqn{\theta_{max}}.
#' All combinations of `a` and `b` are evaluated. Defaults to
#' `list(a = 1, b = seq(1, 25, by = 3))`.
#' @param g delay parameter for the lagged extinction hazard. Defaults to 10.
#' @param lambda positive `numeric` vector of length two containing the shape
#' and rate parameters of the Gamma prior on the sighting rate \eqn{\lambda}.
#' Defaults to `c(1, 1)`.
#' @param extinction.time final interval during which sightings may be
#' generated for an extinct species. Defaults to 100.
#' @param time.since.extinction optional non-negative integer specifying the
#' number of sampling intervals after simulated extinction at which power is
#' calculated. If `NULL`, the test time is determined using the observed number
#' of intervals since the last sighting, and extinct simulations are retained
#' only when this places the test time at or after `extinction.time`. If
#' supplied, power is calculated at `extinction.time + time.since.extinction`.
#' Defaults to `NULL`.
#' @param n.simulations number of retained simulations for each combination of
#' scenario and sighting rate bound. Defaults to 1,000.
#' @param rate.bounds optional positive `numeric` vector giving the sighting
#' rates used in the simulations. If `NULL`, the lower bound is the mean count
#' over the complete observation period and the upper bound is the mean count
#' up to and including the last observed sighting.
#' @param rate.names names for `rate.bounds`. Defaults to `c("lower", "upper")`.
#' @param n.threads number of parallel worker processes. When `n.threads = 1`,
#' calculations are run sequentially and the `future` package is not required.
#' Values greater than one use a `future::multisession` plan. Defaults to 1.
#' @param n.chains number of MCMC chains fitted by [BA26B1()]. Defaults to 4.
#' @param n.iter number of iterations in each chain. Defaults to 110,000.
#' @param n.burnin number of iterations to discard as burn-in. Defaults to
#' 10,000.
#' @param n.thin thinning rate. Defaults to 10.
#' @param ... additional arguments passed to [BA26B1()]. Arguments controlling
#' the records, priors, MCMC settings, or diagnostics should not be supplied
#' through `...`.
#'
#' @returns
#' A `dodo_theta_max_calibration` object containing:
#'
#' \describe{
#'   \item{settings}{A `list` containing the calibration settings, including
#'   the Type I error threshold, candidate prior values, simulation settings,
#'   and MCMC settings.}
#'   \item{estimates}{A `data.frame` containing the estimated power and Type I
#'   error for each candidate Beta hyperprior and sighting-rate bound, together
#'   with the numbers of successful fits, errors, and warnings.}
#'   \item{recommendation}{The candidate Beta hyperprior that maximises
#'   worst-case power while maintaining estimated Type I error at or below
#'   `alpha` for every sighting-rate bound. A zero-row `data.frame` is returned
#'   if no candidate is admissible.}
#'   \item{diagnostics}{A `data.frame` containing the numbers of attempted and
#'   successful fits, errors, and warnings for the extinct and extant
#'   simulation scenarios.}
#'   \item{problems}{A `data.frame` containing details of individual fits that
#'   produced an error or a non-diagnostic warning.}
#' }
#'
#' @details
#' The same simulated datasets are fitted under every candidate prior. This
#' ensures that differences between candidates are attributable to the prior
#' rather than to different simulated datasets.
#'
#' When `time.since.extinction = NULL`, extinct datasets are simulated for
#' `extinction.time` intervals and extended by the observed number of intervals
#' since the last sighting. The test time is the simulated last-sighting time
#' plus the observed time since the last sighting. Simulations are retained
#' only when this test time is at or after `extinction.time`, and simulation
#' continues until exactly `n.simulations` datasets have been retained for each
#' sighting-rate bound.
#'
#' When `time.since.extinction` is supplied, power is instead calculated at
#' exactly `time.since.extinction` intervals after simulated extinction. The
#' test time is `extinction.time + time.since.extinction`, and no conditioning
#' on simulated last-sighting time is applied.
#'
#' If more than one value is supplied for `theta_max$a`, all combinations of
#' `a` and `b` are evaluated and a warning is issued. Calibration will usually
#' hold `a` constant at 1 and vary `b`.
#'
#' Fits that produce errors are recorded rather than terminating the
#' calibration. Power and Type I error are calculated from successful fits
#' only. A result is `NA` when no fit succeeds for a given combination.
#'
#' A candidate prior is admissible when its estimated Type I error is no greater
#' than `alpha` at every sighting-rate bound. Among admissible candidates, the
#' prior with the greatest minimum power across rate bounds is selected. Ties
#' are resolved using mean power, maximum Type I error, the second Beta shape
#' parameter, and then the first Beta shape parameter.
#'
#' @note
#' This function may require a large number of MCMC fits. For example, the
#' default of two sighting rate bounds, nine candidate priors, and 1,000
#' simulations per scenario requires 36,000 calls to [BA26B1()].
#'
#' MCMC diagnostics are disabled during calibration because the purpose is to
#' compare classification behaviour across a large number of simulated
#' datasets. Warnings and fitting errors are nevertheless captured and
#' summarised.
#'
#' @references
#' Backstrom, L. J. et al. (in prep).
#'
#' @seealso [BA26B1()]
#'
#' @examples
#' \dontrun{
#' set.seed(1234)
#'
#' calibration <- calibrate_theta_max(
#'   records = greenbul$cdis,
#'   alpha = 0.05,
#'   theta_max = list(a = 1, b = seq(1, 25, by = 3)),
#'   extinction.time = 100,
#'   n.simulations = 1000,
#'   n.threads = 6,
#'   n.chains = 1,
#'   n.iter = 1100,
#'   n.burnin = 100,
#'   n.thin = 10
#' )
#'
#' calibration
#' plot(calibration)
#' }
#'
#' @export
calibrate_theta_max <- function(
  records, alpha = 0.05, theta_max = list(a = 1, b = seq(1, 25, by = 3)),
  g = 10, lambda = c(1, 1), extinction.time = 100, time.since.extinction = NULL,
  n.simulations = 1e3, rate.bounds = NULL, rate.names = c("lower", "upper"),
  n.threads = 1, n.chains = 4, n.iter = 11e4, n.burnin = 1e4, n.thin = 10, ...
) {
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
  if (!is.list(theta_max) || is.null(theta_max$a) || is.null(theta_max$b)) {
    stop("theta_max must be a list containing elements a and b")
  }

  if (!is.numeric(theta_max$a) || length(theta_max$a) < 1L ||
    anyNA(theta_max$a) || any(!is.finite(theta_max$a)) ||
    any(theta_max$a <= 0)) {
    stop("theta_max$a must contain finite positive numbers")
  }

  if (!is.numeric(theta_max$b) || length(theta_max$b) < 1L ||
    anyNA(theta_max$b) || any(!is.finite(theta_max$b)) ||
    any(theta_max$b <= 0)) {
    stop("theta_max$b must contain finite positive numbers")
  }

  if (length(theta_max$a) != 1L) {
    warning(
      paste0(
        "theta_max$a contains more than one value. All combinations of ",
        "theta_max$a and theta_max$b will be evaluated."
      ),
      call. = FALSE
    )
  }

  theta_max$a <- unique(as.numeric(theta_max$a))
  theta_max$b <- unique(as.numeric(theta_max$b))

  if (!is.numeric(g) || length(g) != 1L || !is.finite(g) || g < 0) {
    stop("g must be a single finite non-negative number")
  }

  if (!is.numeric(lambda) || length(lambda) != 2L || anyNA(lambda) ||
    any(!is.finite(lambda)) || any(lambda <= 0)) {
    stop("lambda must be a finite positive vector of length 2")
  }

  # Check alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
    alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number in (0, 1)")
  }

  # Check simulation parameters
  if (!is.numeric(extinction.time) || length(extinction.time) != 1L ||
    !is.finite(extinction.time) || extinction.time < 1 ||
    extinction.time != floor(extinction.time)) {
    stop("extinction.time must be a single positive integer")
  }

  extinction.time <- as.integer(extinction.time)

  if (!is.null(time.since.extinction)) {
    if (!is.numeric(time.since.extinction) ||
      length(time.since.extinction) != 1L ||
      !is.finite(time.since.extinction) || time.since.extinction < 0 ||
      time.since.extinction != floor(time.since.extinction)) {
      stop(
        "time.since.extinction must be NULL or a single non-negative integer"
      )
    }

    time.since.extinction <- as.integer(time.since.extinction)
  }

  if (!is.numeric(n.simulations) || length(n.simulations) != 1L ||
    !is.finite(n.simulations) || n.simulations < 1 ||
    n.simulations != floor(n.simulations)) {
    stop("n.simulations must be a single positive integer")
  }

  n.simulations <- as.integer(n.simulations)

  if (!is.character(rate.names) || length(rate.names) < 1L ||
    anyNA(rate.names) || any(!nzchar(rate.names)) ||
    anyDuplicated(rate.names)) {
    stop("rate.names must contain unique, non-empty character labels")
  }

  # Check MCMC parameters
  integer_arguments <- list(
    n.threads = n.threads, n.chains = n.chains, n.iter = n.iter,
    n.burnin = n.burnin, n.thin = n.thin
  )

  for (argument_name in names(integer_arguments)) {
    argument <- integer_arguments[[argument_name]]

    if (!is.numeric(argument) || length(argument) != 1L ||
      !is.finite(argument) || argument < 1 || argument != floor(argument)) {
      stop(argument_name, " must be a single positive integer")
    }
  }

  n.threads <- as.integer(n.threads)
  n.chains <- as.integer(n.chains)
  n.iter <- as.integer(n.iter)
  n.burnin <- as.integer(n.burnin)
  n.thin <- as.integer(n.thin)

  if (n.threads > 1L && !requireNamespace("future", quietly = TRUE)) {
    stop("package 'future' is required when n.threads is greater than 1")
  }

  if (n.threads > 1L) {
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::multisession, workers = n.threads)
  }

  # Calculate observed data properties
  last_observed <- max(which(records > 0))
  end_time <- length(records)

  time_since_last_sighting <- end_time - last_observed

  # Derive or check sighting rate bounds
  if (is.null(rate.bounds)) {
    rate.bounds <- c(mean(records), mean(records[seq_len(last_observed)]))

    if (length(rate.names) != 2L) {
      stop("rate.names must have length 2 when rate.bounds is NULL")
    }
  } else {
    if (!is.numeric(rate.bounds) || length(rate.bounds) != length(rate.names) ||
      anyNA(rate.bounds) || any(!is.finite(rate.bounds)) ||
      any(rate.bounds <= 0)) {
      stop(
        paste0(
          "rate.bounds must contain one positive finite number for ",
          "each element of rate.names"
        )
      )
    }

    rate.bounds <- as.numeric(rate.bounds)
  }

  if (any(rate.bounds <= 0)) {
    stop(
      paste0(
        "the calculated sighting rate bounds must be positive; ",
        "supply explicit positive values using rate.bounds"
      )
    )
  }

  rates <- data.frame(
    rate.name = rate.names, sighting.rate = as.numeric(rate.bounds),
    stringsAsFactors = FALSE
  )

  # Construct candidate prior grid
  candidates <- expand.grid(
    theta_max.a = theta_max$a, theta_max.b = theta_max$b,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )

  candidates <- candidates[
    order(candidates$theta_max.a, candidates$theta_max.b), ,
    drop = FALSE
  ]

  rownames(candidates) <- NULL

  # Capture additional arguments once
  additional_arguments <- list(...)

  controlled_arguments <- c(
    "records", "alpha", "init.time", "test.time", "priors",
    "n.chains", "n.iter", "n.burnin", "n.thin", "do.diagnostics"
  )

  duplicated_arguments <- intersect(
    names(additional_arguments), controlled_arguments
  )

  if (length(duplicated_arguments) > 0L) {
    stop(
      paste0(
        "the following arguments are controlled by ",
        "calibrate_theta_max and must not be supplied through ...: ",
        paste(duplicated_arguments, collapse = ", ")
      )
    )
  }

  # Produce deterministic independent seeds for every operation
  n.rates <- nrow(rates)
  n.candidates <- nrow(candidates)

  n.extinct.jobs <- n.rates * n.simulations * n.candidates
  n.extant.jobs <- n.rates * n.simulations * n.candidates


  # Run an indexed operation sequentially or using a small number of futures
  run_indexed <- function(n, fun, seeds) {
    if (length(seeds) != n) {
      stop("internal error: incorrect number of random seeds")
    }

    if (n.threads == 1L) {
      return(lapply(seq_len(n), function(i) {
        set.seed(seeds[i])
        fun(i)
      }))
    }

    groups <- split(seq_len(n), rep_len(seq_len(min(n.threads, n)), n))

    futures <- lapply(groups, function(indices) {
      future::future(
        {
          lapply(indices, function(i) {
            set.seed(seeds[i])
            fun(i)
          })
        },
        seed = TRUE
      )
    })

    unlist(lapply(futures, future::value), recursive = FALSE)
  }

  # Convert simulated counts to cdis
  simulate_cdis <- function(duration, sighting.rate, trailing.zeros = 0L) {
    repeat {
      counts <- stats::rpois(duration, sighting.rate)

      if (any(counts > 0L)) {
        return(c(counts, rep.int(0L, trailing.zeros)))
      }
    }
  }

  # Simulate one retained extinct dataset
  simulate_extinct <- function(sighting.rate) {
    if (!is.null(time.since.extinction)) {
      test.time <- extinction.time + time.since.extinction

      simulated <- simulate_cdis(
        duration = extinction.time, sighting.rate = sighting.rate,
        trailing.zeros = time.since.extinction
      )

      return(list(records = simulated, test.time = test.time))
    }

    repeat {
      simulated <- simulate_cdis(
        duration = extinction.time, sighting.rate = sighting.rate,
        trailing.zeros = time_since_last_sighting
      )

      last.sighting <- max(which(simulated > 0L))
      test.time <- last.sighting + time_since_last_sighting

      if (test.time >= extinction.time) {
        return(list(
          records = simulated[seq_len(test.time)], test.time = test.time
        ))
      }
    }
  }

  # Simulate one extant dataset
  simulate_extant <- function(sighting.rate) {
    simulate_cdis(duration = end_time, sighting.rate = sighting.rate)
  }

  # Simulate datasets separately for each rate
  extinct_data <- vector("list", nrow(rates) * n.simulations)
  extant_data <- vector("list", nrow(rates) * n.simulations)

  extinct_position <- 0L
  extant_position <- 0L

  for (rate_index in seq_len(nrow(rates))) {
    extinct_simulations <- lapply(
      seq_len(n.simulations),
      function(i) {
        simulate_extinct(rates$sighting.rate[rate_index])
      }
    )

    extant_simulations <- lapply(
      seq_len(n.simulations),
      function(i) {
        simulate_extant(rates$sighting.rate[rate_index])
      }
    )

    for (iteration in seq_len(n.simulations)) {
      extinct_position <- extinct_position + 1L
      extant_position <- extant_position + 1L

      extinct_data[[extinct_position]] <- list(
        iteration = iteration, rate.index = rate_index,
        records = extinct_simulations[[iteration]]$records,
        test.time = extinct_simulations[[iteration]]$test.time
      )

      extant_data[[extant_position]] <- list(
        iteration = iteration, rate.index = rate_index,
        records = extant_simulations[[iteration]]
      )
    }
  }

  # Fit model to one simulated dataset under one candidate prior
  fit_one <- function(records, test.time, theta_max.a, theta_max.b) {
    warning_messages <- character()
    error_message <- NA_character_

    fit <- tryCatch(
      withCallingHandlers(
        BA26B1(
          records = records, alpha = alpha, init.time = 1,
          test.time = test.time,
          priors = list(
            theta_max = c(theta_max.a, theta_max.b),
            g = g, lambda = lambda
          ),
          n.chains = n.chains, n.iter = n.iter, n.burnin = n.burnin,
          n.thin = n.thin, do.diagnostics = FALSE,
          ...
        ),
        warning = function(w) {
          message <- conditionMessage(w)

          if (message != paste(
            "No diagnostic tests run.",
            "Consider checking convergence manually."
          )) {
            warning_messages <<- c(warning_messages, message)
          }

          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        error_message <<- conditionMessage(e)
        NULL
      }
    )

    if (is.null(fit)) {
      return(list(
        isextinct = NA, warning = length(warning_messages) > 0L, error = TRUE,
        warning.msg = if (length(warning_messages)) {
          paste(unique(warning_messages), collapse = " | ")
        } else {
          NA_character_
        },
        error.msg = error_message
      ))
    }

    list(
      isextinct = fit$p.extant < alpha,
      warning = length(warning_messages) > 0L, error = FALSE,
      warning.msg = if (length(warning_messages)) {
        paste(unique(warning_messages), collapse = " | ")
      } else {
        NA_character_
      },
      error.msg = NA_character_
    )
  }

  # Create fitting jobs without replicating the simulated records
  n.extinct.data <- length(extinct_data)
  n.extant.data <- length(extant_data)
  n.candidates <- nrow(candidates)

  extinct_fit_seeds <- sample.int(
    .Machine$integer.max, n.extinct.jobs,
    replace = TRUE
  )

  extant_fit_seeds <- sample.int(
    .Machine$integer.max, n.extant.jobs,
    replace = TRUE
  )

  extinct_fit_list <- run_indexed(
    n = n.extinct.jobs,
    seeds = extinct_fit_seeds,
    fun = function(job_index) {
      data_index <- ((job_index - 1L) %% n.extinct.data) + 1L
      candidate_index <- ((job_index - 1L) %/% n.extinct.data) + 1L

      simulation <- extinct_data[[data_index]]
      candidate <- candidates[candidate_index, ]

      fit <- fit_one(
        records = simulation$records, test.time = simulation$test.time,
        theta_max.a = candidate$theta_max.a, theta_max.b = candidate$theta_max.b
      )

      data.frame(
        scenario = "extinct", iteration = simulation$iteration,
        rate.name = rates$rate.name[simulation$rate.index],
        theta_max.a = candidate$theta_max.a,
        theta_max.b = candidate$theta_max.b,
        isextinct = fit$isextinct, warning = fit$warning, error = fit$error,
        warning.msg = fit$warning.msg, error.msg = fit$error.msg,
        stringsAsFactors = FALSE
      )
    }
  )

  extant_fit_list <- run_indexed(
    n = n.extant.jobs,
    seeds = extant_fit_seeds,
    fun = function(job_index) {
      data_index <- ((job_index - 1L) %% n.extant.data) + 1L
      candidate_index <- ((job_index - 1L) %/% n.extant.data) + 1L

      simulation <- extant_data[[data_index]]
      candidate <- candidates[candidate_index, ]

      fit <- fit_one(
        records = simulation$records, test.time = end_time,
        theta_max.a = candidate$theta_max.a, theta_max.b = candidate$theta_max.b
      )

      data.frame(
        scenario = "extant", iteration = simulation$iteration,
        rate.name = rates$rate.name[simulation$rate.index],
        theta_max.a = candidate$theta_max.a,
        theta_max.b = candidate$theta_max.b,
        isextinct = fit$isextinct, warning = fit$warning, error = fit$error,
        warning.msg = fit$warning.msg, error.msg = fit$error.msg,
        stringsAsFactors = FALSE
      )
    }
  )

  extinct_results <- do.call(rbind, extinct_fit_list)
  extant_results <- do.call(rbind, extant_fit_list)

  rownames(extinct_results) <- NULL
  rownames(extant_results) <- NULL

  problem_columns <- c(
    "scenario", "iteration", "rate.name", "theta_max.a", "theta_max.b",
    "warning.msg", "error.msg"
  )

  problems <- rbind(
    extinct_results[
      extinct_results$error | extinct_results$warning,
      problem_columns,
      drop = FALSE
    ],
    extant_results[
      extant_results$error | extant_results$warning,
      problem_columns,
      drop = FALSE
    ]
  )

  rownames(problems) <- NULL

  # Summarise one set of fitting results
  summarise_results <- function(data, value.name) {
    groups <- interaction(
      data$rate.name, data$theta_max.a, data$theta_max.b,
      drop = TRUE
    )

    summaries <- lapply(split(data, groups), function(group) {
      successful <- !is.na(group$isextinct)

      estimate <- if (any(successful)) {
        mean(group$isextinct[successful])
      } else {
        NA_real_
      }

      output <- data.frame(
        theta_max.a = group$theta_max.a[1L],
        theta_max.b = group$theta_max.b[1L],
        rate.name = group$rate.name[1L], estimate = estimate,
        n.successful = sum(successful), n.errors = sum(group$error),
        n.warnings = sum(group$warning), stringsAsFactors = FALSE
      )

      names(output)[4L] <- value.name
      output
    })

    output <- do.call(rbind, summaries)
    rownames(output) <- NULL
    output
  }

  power <- summarise_results(extinct_results, value.name = "power")

  type_1_error <- summarise_results(extant_results, value.name = "type.1.error")

  # Combine power and Type I error summaries
  tradeoff <- merge(
    power, type_1_error,
    by = c("theta_max.a", "theta_max.b", "rate.name"),
    suffixes = c(".power", ".type1"), sort = FALSE
  )

  tradeoff$sighting.rate <- rates$sighting.rate[
    match(tradeoff$rate.name, rates$rate.name)
  ]

  tradeoff$admissible <- !is.na(tradeoff$type.1.error) &
    tradeoff$type.1.error <= alpha

  tradeoff <- tradeoff[
    order(
      match(tradeoff$rate.name, rate.names), tradeoff$theta_max.a,
      tradeoff$theta_max.b
    ), ,
    drop = FALSE
  ]

  rownames(tradeoff) <- NULL

  # Select a candidate that is admissible for every rate bound
  candidate_groups <- split(
    tradeoff,
    interaction(
      tradeoff$theta_max.a, tradeoff$theta_max.b,
      drop = TRUE, lex.order = TRUE
    )
  )

  candidate_summary <- do.call(
    rbind,
    lapply(candidate_groups, function(group) {
      complete <- nrow(group) == nrow(rates)

      admissible <- complete && all(!is.na(group$power)) &&
        all(!is.na(group$type.1.error)) && all(group$type.1.error <= alpha)

      data.frame(
        theta_max.a = group$theta_max.a[1L],
        theta_max.b = group$theta_max.b[1L],
        admissible = admissible,
        minimum.power = if (admissible) {
          min(group$power)
        } else {
          NA_real_
        },
        mean.power = if (admissible) {
          mean(group$power)
        } else {
          NA_real_
        },
        maximum.type.1.error = if (admissible) {
          max(group$type.1.error)
        } else {
          NA_real_
        }
      )
    })
  )

  admissible_candidates <- candidate_summary[
    candidate_summary$admissible, ,
    drop = FALSE
  ]

  if (nrow(admissible_candidates) == 0L) {
    recommendation <- NULL

    warning(
      paste0(
        "no candidate theta_max prior maintained Type I error ",
        "at or below alpha for every sighting rate bound"
      ),
      call. = FALSE
    )
  } else {
    admissible_candidates <- admissible_candidates[
      order(
        -admissible_candidates$minimum.power, -admissible_candidates$mean.power,
        admissible_candidates$maximum.type.1.error,
        admissible_candidates$theta_max.b, admissible_candidates$theta_max.a
      ), ,
      drop = FALSE
    ]

    recommendation <- admissible_candidates[1L, , drop = FALSE]
    rownames(recommendation) <- NULL
  }

  # Overall fitting diagnostics
  diagnostics <- data.frame(
    scenario = c("extinct", "extant"),
    fits = c(nrow(extinct_results), nrow(extant_results)),
    successful = c(
      sum(!is.na(extinct_results$isextinct)),
      sum(!is.na(extant_results$isextinct))
    ),
    errors = c(sum(extinct_results$error), sum(extant_results$error)),
    warnings = c(sum(extinct_results$warning), sum(extant_results$warning)),
    stringsAsFactors = FALSE
  )

  total_errors <- sum(diagnostics$errors)
  total_warnings <- sum(diagnostics$warnings)

  if (total_errors > 0L) {
    warning(
      total_errors,
      " model fits failed; see diagnostics and problems for details",
      call. = FALSE
    )
  }

  if (total_warnings > 0L) {
    warning(
      total_warnings,
      " model fits produced warnings; see diagnostics and problems for details",
      call. = FALSE
    )
  }

  zero_success <- tradeoff$n.successful.power == 0L |
    tradeoff$n.successful.type1 == 0L

  if (any(zero_success)) {
    warning(
      sum(zero_success),
      paste0(
        " candidate and rate combinations had no successful fits for ",
        "at least one simulation scenario; their corresponding estimates ",
        "are NA"
      ),
      call. = FALSE
    )
  }

  output <- list(
    settings = list(
      alpha = alpha, theta_max = theta_max, g = g, lambda = lambda,
      extinction.time = extinction.time,
      time.since.extinction = time.since.extinction,
      time.since.last.sighting = time_since_last_sighting,
      n.simulations = n.simulations, n.threads = n.threads,
      n.chains = n.chains, n.iter = n.iter, n.burnin = n.burnin, n.thin = n.thin
    ),
    estimates = tradeoff, recommendation = recommendation,
    diagnostics = diagnostics, problems = problems
  )

  class(output) <- c("dodo_theta_max_calibration", "list")
  return(output)
}

#' @export
print.dodo_theta_max_calibration <- function(x, ...) {
  cat(" Calibration of theta_max \n")
  cat("--------------------------\n")

  n.candidates <- length(unique(interaction(
    x$estimates$theta_max.a, x$estimates$theta_max.b,
    drop = TRUE
  )))

  cat(sprintf(
    "%-13s %s\n", "Target error:",
    format(x$settings$alpha)
  ))
  cat(sprintf(
    "%-13s %s\n", "Simulations:",
    format(x$settings$n.simulations)
  ))
  cat(sprintf(
    "%-13s %s\n", "Candidates:",
    n.candidates
  ))
  cat(sprintf(
    "%-13s %s\n\n", "Bounds:",
    length(unique(x$estimates$rate.name))
  ))

  if (is.null(x$recommendation)) {
    cat("No candidates recommended!\n")
    cat("Consider checking a larger\n")
    cat("range of theta_max values.\n")

    return(invisible(x))
  }

  recommendation <- x$recommendation

  cat(sprintf(
    "%-13s %s\n", "Recommended:",
    paste0(
      "Beta(", recommendation$theta_max.a, ", ",
      recommendation$theta_max.b, ")"
    )
  ))
  cat(sprintf(
    "%-13s %s\n", "Min. power:",
    format(recommendation$minimum.power, digits = 3)
  ))
  cat(sprintf(
    "%-13s %s\n", "Max. error:",
    format(recommendation$maximum.type.1.error, digits = 3)
  ))

  invisible(x)
}

#' @export
plot.dodo_theta_max_calibration <- function(x, rate.names = NULL, ...) {
  estimates <- x$estimates

  if (!is.null(rate.names)) {
    if (!is.character(rate.names) ||
      any(!rate.names %in% estimates$rate.name)) {
      stop("rate.names must identify rate bounds present in x")
    }

    estimates <- estimates[estimates$rate.name %in% rate.names, , drop = FALSE]
  }

  complete <- !is.na(estimates$power) &
    !is.na(estimates$type.1.error)

  estimates <- estimates[complete, , drop = FALSE]

  if (nrow(estimates) == 0L) {
    stop("x contains no complete power and Type I error estimates")
  }

  rates <- unique(estimates$rate.name)
  colours <- seq_along(rates)
  names(colours) <- rates

  graphics::plot(
    estimates$power, estimates$type.1.error,
    xlim = c(0, 1), ylim = c(0, 1),
    xlab = "Power", ylab = "Type I Error Rate",
    main = expression(bold(theta[max] ~ "Prior Calibration")),
    col = colours[estimates$rate.name], pch = 16,
    ...
  )

  graphics::abline(h = x$settings$alpha, lty = 2, col = "grey50")

  for (rate.name in rates) {
    group <- estimates[estimates$rate.name == rate.name, , drop = FALSE]
    group <- group[order(group$theta_max.a, group$theta_max.b), , drop = FALSE]

    if (length(unique(group$theta_max.a)) == 1L) {
      graphics::lines(group$power, group$type.1.error, col = colours[rate.name])
    }
  }

  graphics::text(
    estimates$power, estimates$type.1.error,
    labels = estimates$theta_max.b,
    pos = 4, cex = 0.7, col = colours[estimates$rate.name]
  )

  graphics::legend(
    "topright",
    legend = rates, col = colours[rates], lty = 1, pch = 16,
    title = "Sighting Rate", bty = "n"
  )

  invisible(x)
}
