#' @title Kodikara et al.'s (2020) "Uncertain" model
#'
#' @description
#' Model 2 from Kodikara et al. 2020. Estimates a posterior probability that
#' the species is extant at the test time, and a point estimate and configurable
#' \eqn{1 - \alpha} credible interval on the time of extinction.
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
#' @param test.time time point to retrospectively calculate extinction
#' probability at. Defaults to the end of the observation period.
#' @param record.check what to do with uncertain sightings that occur in the
#' same time interval as a certain sighting (a violation of an assumption of
#' the model). Two options: `"error"` (default, throws an error) and `"remove"`
#' (problematic uncertain sightings are removed from the data).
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
#' Sampling effort is assumed to be constant.
#'
#' @references
#' **Key Reference**
#'
#' Kodikara, S., Demirhan, H., Wang, Y., Solow, A., & Stone, L. (2020).
#' Inferring extinction year using a Bayesian approach. *Methods in Ecology*
#' *and Evolution*, 11(8), 964-973. \doi{10.1111/2041-210x.13408}
#'
#' @seealso [KO20B1()]
#'
#' @examples
#' \dontrun{
#' # Run the Ivory-billed Woodpecker analysis from Kodikara et al. 2020
#' KO20B2(woodpecker$ubin, init.time = 1897, test.time = 2010)
#' # Run an example analysis using the Slender-billed Curlew data
#' KO20B2(
#'   curlew$ubin,
#'   init.time = 1817,
#'   test.time = 2022,
#'   record.check = "remove"
#' )
#' }
#'
#' @export

KO20B2 <- function(records, alpha = 0.05, ci.type = "one-sided", init.time,
                   test.time = init.time + nrow(records) - 1,
                   record.check = "error", n.chains = 4, n.iter = 11e4,
                   n.burnin = 1e4, n.thin = 10) {
  # Check if rjags is installed
  if (!requireNamespace("rjags", quietly = TRUE)) {
    stop("package 'rjags' is required but could not be found")
  }

  # Check whether records are in valid format (uncertain sightings do not occur
  # in the same interval as certain sightings)
  format_valid <- all(records$certain * records$uncertain == 0)

  # If record format is not valid, apply fix as specified in function call
  if (format_valid == FALSE) {
    if (record.check == "error") {
      # If record.check = "error", throw an error
      stop("at least one uncertain sighting co-occurs with a certain sighting")
    } else if (record.check == "remove") {
      # If record.check = "remove", remove all early uncertain sightings

      warning(paste0(
        sum(records$certain * records$uncertain),
        " uncertain sightings have been removed"
      ))
      records$uncertain <- records$uncertain * !records$certain
    } else {
      stop(
        "at least one uncertain sighting co-occurs with a certain sighting:",
        "specify a valid solution using the record.check argument"
      )
    }
  }

  # Run MCMC function from Kodikara et al. 2020
  invisible(utils::capture.output({
    posterior <- coda::mcmc.list(coda::mcmc.list(
      posterior_cer_uncer_mcmc(records[, 1], records[, 2],
        n.chains = n.chains,
        n.iter = n.iter, n.burnin = n.burnin,
        n.thin = n.thin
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
    t_m = init.time + max(which(records[, 1] == 1)),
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

  return(dodo_fit(output, model = "KO20B2"))
}

# Declare certain as a known global variable (column in records data.frame):
utils::globalVariables("certain")

#' @title Model 2 function from Kodikara et al. 2020
#'
#' @description
#' Helper function. From provided code.
#'
#' @param y_c vector of 0/1 certain sighting dates.
#' @param y_u vector of 0/1 uncertain sighting dates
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

posterior_cer_uncer_mcmc <- function(y_c, y_u, n.chains = 4, n.iter = 11e4,
                                     n.burnin = 1e4, n.thin = 10) {
  # Check if rjags is installed
  if (!requireNamespace("rjags", quietly = TRUE)) {
    stop("package 'rjags' is required but could not be found")
  }

  n_c <- sum(y_c)
  n_u <- sum(y_u)
  Tt <- length(y_c)

  t_n <- 0
  i <- 1
  # while (sum(y_c[i:Tt]) > 0) {
  #   t_n <- i
  #   i <- i + 1
  # }
  t_n <- max(which(y_c == 1))

  n_u_tau <- c()

  for (i in 1:Tt) {
    n_u_tau[i] <- sum(y_u[1:i])
  }

  lik <- c()

  dataList <- list(
    t_n = t_n,
    Tt = Tt,
    nc = n_c,
    n_u = n_u,
    n_u_tau = n_u_tau,
    lik = lik
  )

  model_string <- "
    data {
      # Ones trick setup
      C <- 1000000000
      ones <- 1
    }

    model {
      # 1. Priors
      ones ~ dbern(spy)

      tau_0 ~ dnegbin(theta, 1)
      tau <- tau_0 + 1
      theta ~ stats::dunif(0, 1)

      pu <- puv * (1 - pui) + pui * (1 - puv) + puv * pui
      pui ~ stats::dunif(0, 1)
      puv ~ stats::dunif(0, 1)
      pc ~ stats::dunif(0, 1)

      # 2. Likelihood
      for (t in 1:t_n) {
        lik[t] <- 1e-100
      }

      for (t in (t_n + 1):Tt) {
        lik[t] <-
          (pc ^ nc) *
          (((1 - pc) * pu) ^ n_u_tau[t - 1]) *
          (((1 - pc) * (1 - pu)) ^ (t - 1 - nc - n_u_tau[t - 1])) *
          (pui ^ (n_u - n_u_tau[t - 1])) *
          ((1 - pui) ^ (Tt - (t - 1) - (n_u - n_u_tau[t - 1])))
      }

      lik[Tt + 1] <-
        (pc ^ nc) *
        (((1 - pc) * pu) ^ n_u) *
        (((1 - pc) * (1 - pu)) ^ (Tt - nc - n_u))

      x <- step(Tt - tau) * tau + step(tau - Tt - 1) * (Tt + 1)
      likelihood <- lik[x]

      spy <- likelihood / C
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

  model_file <- tempfile(fileext = ".txt")
  writeLines(model_string, con = model_file)

  jagsModelm2 <- rjags::jags.model(
    file = model_file, data = dataList, inits = inits_list,
    n.chains = n.chains, n.adapt = n.burnin
  )
  stats::update(jagsModelm2, n.iter = n.burnin)
  codaSamplesm2 <- rjags::coda.samples(jagsModelm2, variable.names = c(
    "tau", "pc", "pui", "puv", "theta"
  ), n.iter = n.iter, thin = n.thin)

  unlink(model_file)

  return(coda::mcmc(codaSamplesm2))
}
