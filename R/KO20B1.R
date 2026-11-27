#' @title Kodikara et al.'s (2020) "Certain-only" model
#'
#' @description
#' Model 1 from Kodikara et al. 2020. Estimates a posterior probability that
#' the species is extant at the test time, and a point estimate and configurable
#' \eqn{1 - \alpha} credible interval on the time of extinction.
#'
#' @param records sighting records in `cbin` format (see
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
#' probability at. Defaults to the end of the observation period.
#' @param n.chains number of MCMC chains to run. Defaults to 4.
#' @param n.iter number of iterations in each chain. Defaults to 110,000.
#' @param n.burnin number of iterations to discard as burn-in. Defaults to
#' 10,000.
#' @param n.thin thinning rate. Defaults to 10.
#'
#' @returns a `dodo_fit` object with the original parameters and the p(extant),
#' point estimate, and credible interval included as elements. The credible
#' interval is a two-element numeric vector called `cred.int`.
#'
#' @note
#' All sighting records are assumed to be certain and sampling effort is assumed
#' to be constant.
#'
#' @references
#' **Key Reference**
#'
#' Kodikara, S., Demirhan, H., Wang, Y., Solow, A., & Stone, L. (2020).
#' Inferring extinction year using a Bayesian approach. *Methods in Ecology*
#' *and Evolution*, 11(8), 964-973. \doi{10.1111/2041-210x.13408}
#'
#' @seealso [KO20B2()]
#'
#' @examples
#' \dontrun{
#' # Run the Ivory-billed Woodpecker analysis from Kodikara et al. 2020
#' KO20B1(woodpecker$cbin, init.time = 1897, test.time = 2010)
#' # Run an example analysis using the Slender-billed Curlew data
#' KO20B1(curlew$cbin, init.time = 1817, test.time = 2022)
#' }
#'
#' @export

KO20B1 <- function(records, alpha = 0.05, ci.type = "one-sided", init.time,
                   test.time = init.time + length(records) - 1, n.chains = 4,
                   n.iter = 11e4, n.burnin = 1e4, n.thin = 10) {
  # Check if rjags is installed
  if (!requireNamespace("rjags", quietly = TRUE)) {
    stop("package 'rjags' is required but could not be found")
  }

  # Run MCMC function from Kodikara et al. 2020
  invisible(utils::capture.output({
    posterior <- coda::mcmc.list(coda::mcmc.list(
      posterior_cer_mcmc(records,
        n.chains = n.chains, n.iter = n.iter,
        n.burnin = n.burnin, n.thin = n.thin
      )
    ))
  }))

  # Extract posteriors
  posterior <- as.data.frame(as.matrix(posterior))
  posterior$time <- posterior$tau + init.time - 1

  # Calculate p(extant)
  p.extant <- mean(posterior$time > test.time)

  # Calculate point estimate
  estimate <- stats::median(posterior$time)

  # Calculate credible interval
  cred.int <- calculate_credible_interval(
    samples = posterior,
    parameter = "time",
    t_m = init.time + max(which(records == 1)),
    alpha = alpha,
    ci.type = ci.type
  )

  # Output
  output <- list(
    records = records,
    alpha = alpha,
    ci.type = ci.type,
    init.time = init.time,
    test.time = test.time,
    p.extant = p.extant,
    estimate = estimate,
    cred.int = cred.int
  )

  return(dodo_fit(output, model = "KO20B1"))
}

#' @title Model 1 function from Kodikara et al. 2020
#'
#' @description
#' Helper function. From provided code.
#'
#' @param y_c vector of 0/1 sighting dates.
#'
#' @returns an `mcmc` object.
#'
#' @references
#' **Key Reference**
#'
#' Kodikara, S., Demirhan, H., Wang, Y., Solow, A., & Stone, L. (2020).
#' Inferring extinction year using a Bayesian approach. *Methods in Ecology*
#' *and Evolution*, 11(8), 964-973. \doi{10.1111/2041-210x.13408}
#'
#' @noRd

posterior_cer_mcmc <- function(y_c, n.chains = 4,
                               n.iter = 11e4, n.burnin = 1e4, n.thin = 10) {
  # Check if rjags is installed
  if (!requireNamespace("rjags", quietly = TRUE)) {
    stop("package 'rjags' is required but could not be found")
  }

  set.seed(1234)

  Tt <- length(y_c)
  n <- sum(y_c)
  t_n <- 0
  i <- 1
  # while (sum(y_c[i:Tt]) > 0) {
  #   t_n <- i
  #   i <- i + 1
  # }
  t_n <- max(which(y_c == 1))

  lik <- c()

  dataList <- list(
    t_n = t_n,
    Tt = Tt,
    n = n,
    lik = lik
  )

  modelStringm1 <- paste0(
    "
    data {

      C <- 1000000000
      ones <- 1

    }

    model {

      for (t in 1:t_n) {
        lik[t] <- 1e-100
      }

      for (t in (t_n + 1):Tt) {
        lik[t] <- (p ^ n) * (1 - p) ^ (t - 1 - n)
      }

      lik[Tt + 1] <- (p ^ n) * (1 - p) ^ (Tt - n)

      x <- step(Tt - tau) * tau + step(tau - Tt - 1) * (Tt + 1)
      likelihood <- lik[x]

      spy <- likelihood / C
      ones ~ dbern(spy)

      tau_0 ~ dnegbin(theta, 1)
      tau <- tau_0 + 1
      theta ~ dunif(0, 1)
      p ~ dunif(0, 1)

    }
    "
  )

  # Set up random seeds for JAGS that respect set.seed() etc.
  jags_seeds <- sample.int(.Machine$integer.max, n.chains, replace = FALSE)

  inits_list <- lapply(seq_len(n.chains), function(chain) {
    list(
      .RNG.name = "base::Mersenne-Twister",
      .RNG.seed = jags_seeds[chain]
    )
  })

  model_file <- tempfile(fileext = ".txt")
  writeLines(modelStringm1, con = model_file)

  jagsModelm1 <- rjags::jags.model(
    file = model_file, data = dataList, inits = inits_list,
    n.chains = n.chains, n.adapt = n.burnin
  )
  stats::update(jagsModelm1, n.iter = n.burnin)
  codaSamplesm1 <- rjags::coda.samples(jagsModelm1, variable.names = c(
    "tau", "p", "theta"
  ), n.iter = n.iter, thin = n.thin)

  unlink(model_file)

  return(coda::mcmc(codaSamplesm1))
}
