calculate_credible_interval <- function(
  samples,
  parameter = "tau_E",
  t_m = NULL,
  alpha,
  ci.type = c("one-sided", "two-sided", "hpdi")
) {
  ci.type <- match.arg(ci.type)

  if (ci.type == "one-sided") {
    if (is.null(t_m) || length(t_m) != 1L || !is.finite(t_m)) {
      stop(
        "`t_m` must be a single finite number when ",
        "`ci.type = \"one-sided\"`."
      )
    }
  }

  posterior <- as.numeric(as.matrix(samples)[, parameter])

  interval <- switch(ci.type,
    "one-sided" = c(t_m, stats::quantile(posterior, 1 - alpha)),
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
