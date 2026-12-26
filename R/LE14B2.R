#' @title Lee et al.'s (2014) "Variable reliability" model
#'
#' @description
#' The model from Lee et al. 2014, incorporating uncertain sightings. Estimates
#' a posterior probability that the species is extant at the end of the
#' observation period, and a point estimate and configurable \eqn{1 - \alpha}
#' credible interval on the time of extinction, conditional on extinction
#' occurring before the end of the observation period.
#'
#' @param records sighting records in `ubin` format (see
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
#' @param n.chains number of MCMC chains to run. Defaults to 4.
#' @param n.iter number of iterations in each chain. Defaults to 15,000.
#' @param n.burnin number of iterations to discard as burn-in. Defaults to
#' 5,000.
#' @param n.thin thinning rate. Defaults to 10.
#'
#' @returns a `dodo_fit` object with the original parameters and the p(extant),
#' point estimate, and credible interval included as elements. The credible
#' interval is a two-element numeric vector called `cred.int`.
#'
#' @note
#' Sampling effort is assumed to be constant. Uses JAGS instead of BUGS.
#'
#' @references
#' **Key Reference**
#'
#' Lee, T. E., McCarthy, M. A., Wintle, B. A., Bode, M., Roberts, D. L., &
#' Burgman, M. A. (2014). Inferring extinctions from sighting records of
#' variable reliability. *Journal of Applied Ecology*, 51(1), 251-258.
#' \doi{10.1111/1365-2664.12144}
#'
#' @examples
#' \dontrun{
#' # Run the example analysis from Lee et al. 2014
#' LE14B2(lee_s1, init.time = 1)
#' # Run an example analysis using the Slender-billed Curlew data
#' LE14B2(curlew$ubin, init.time = 1817)
#' }
#'
#' @export

LE14B2 <- function(records, alpha = 0.05, ci.type = "one-sided", init.time,
                   n.chains = 4, n.iter = 15000, n.burnin = 5000, n.thin = 10) {
  # Check if rjags is installed
  if (!requireNamespace("rjags", quietly = TRUE)) {
    stop("package 'rjags' is required but could not be found")
  }
  if (!requireNamespace("coda", quietly = TRUE)) {
    stop("package 'coda' is required but could not be found")
  }

  # Convert records into model format
  data <- list(
    y_cum = c(0, cumsum(records$certain)),
    z_cum = c(0, cumsum(records$uncertain)),
    y_total = sum(records$certain),
    z_total = sum(records$uncertain),
    T = nrow(records),
    zeros = 0
  )

  # JAGS model
  model <- "
  model {
    te ~ stats::dunif(0, T)
    m[1] ~ stats::dunif(0, 100)
    f[1] <- 0
    m[2] ~ stats::dunif(0, 100)
    f[2] ~ stats::dunif(0, 100)
    Extant ~ dbern(0.5)

    p1_extant <- max(1.0E-6, min(1 - 1.0E-6, 1 - exp(-m[1])))
    p1_extinct <- 1.0E-6
    p2_extant <- max(1.0E-6, min(1 - 1.0E-6, 1 - exp(-m[2] - f[2])))
    p2_extinct <- max(1.0E-6, min(1 - 1.0E-6, 1 - exp(-f[2])))

    k <- Extant * T + (1 - Extant) * trunc(te)

    y_extant <- y_cum[k + 1]
    z_extant <- z_cum[k + 1]
    y_extinct <- y_total - y_extant
    z_extinct <- z_total - z_extant

    loglik <- y_extant * log(p1_extant) + (k - y_extant) * log(1 - p1_extant) +
      y_extinct * log(p1_extinct) + (T - k - y_extinct) * log(1 - p1_extinct) +
      z_extant * log(p2_extant) + (k - z_extant) * log(1 - p2_extant) +
      z_extinct * log(p2_extinct) + (T - k - z_extinct) * log(1 - p2_extinct)

    zeros ~ dpois(-loglik)
  }
  "

  # Set up random seeds for JAGS that respect set.seed() etc.
  jags_seeds <- sample.int(.Machine$integer.max, n.chains, replace = FALSE)

  inits_list <- lapply(seq_len(n.chains), function(chain) {
    list(
      .RNG.name = "base::Mersenne-Twister",
      .RNG.seed = jags_seeds[chain]
    )
  })

  # Initialize and compile model
  invisible(utils::capture.output({
    jags_model <- rjags::jags.model(
      textConnection(model),
      data = data,
      inits = inits_list,
      n.chains = n.chains,
      quiet = TRUE
    )

    # Burn-in
    stats::update(jags_model, n.iter = n.burnin)

    # Specify parameters
    parameters <- c("te", "m", "f", "Extant")

    # Sample from posterior
    samples <- rjags::coda.samples(
      model = jags_model,
      variable.names = parameters,
      n.iter = n.iter - n.burnin,
      thin = n.thin
    )
  }))

  # Convert to matrix
  sims <- as.matrix(samples)

  # Extract posteriors (only keep te estimates for samples where Extant == 0)
  p.extant <- mean(sims[, "Extant"])
  te <- sims[sims[, "Extant"] == 0, "te"]
  estimate <- mean(te) + init.time - 1

  # Calculate credible interval
  cred.int <- calculate_credible_interval(
    samples = samples,
    parameter = "te",
    t_m = max(which(records$certain == 1)),
    alpha = alpha,
    ci.type = ci.type
  ) + init.time - 1

  # Output
  output <- list(
    records = records,
    alpha = alpha,
    ci.type = ci.type,
    init.time = init.time,
    n.chains = n.chains,
    n.iter = n.iter,
    n.burnin = n.burnin,
    n.thin = n.thin,
    p.extant = p.extant,
    estimate = estimate,
    cred.int = cred.int
  )

  return(dodo_fit(output, model = "LE14B2"))
}
