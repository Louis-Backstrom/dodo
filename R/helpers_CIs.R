calculate_credible_interval <- function(
  samples,
  parameter = "tau_E",
  alpha,
  ci.type = c("one-sided", "two-sided", "hpdi")
) {
  ci.type <- match.arg(ci.type)

  posterior <- as.numeric(as.matrix(samples)[, parameter])

  interval <- switch(ci.type,
    "one-sided" = stats::quantile(posterior, c(0, 1 - alpha)),
    "two-sided" = stats::quantile(posterior, c(0.5 * alpha, 1 - 0.5 * alpha)),
    "hpdi" = as.numeric(
      coda::HPDinterval(
        coda::as.mcmc(posterior),
        prob = 1 - alpha
      )[1, c("lower", "upper")]
    )
  )

  return(stats::setNames(interval, c("lower", "upper")))
}
