#' @title Convert basic sightings spreadsheet into all `dodo` formats
#'
#' @description
#' Converts a sightings spreadsheet into all the data formats used in `dodo`
#' models.
#'
#' @param x sightings spreadsheet to be converted. Must be a `data.frame` with
#' all of the requisite columns included. See Table S1 in Buchanan et al. (2025)
#' for an example.
#' @param init.time start of the observation period.
#' @param test.time end of the observation period, typically the present day
#' (defaults to the current year).
#' @param threshold cutoff certainty value for which sightings to consider
#' certain (for binary certain/uncertain models). Defaults to `0.9`.
#' @param unique how to deduplicate the dataset (to mitigate nonidependence
#' issues). If `FALSE`, no records are deduplicated. If `TRUE`, records are
#' deduplicated using all columns except `time` and the three certainty columns,
#' with the most recent record retained within each group. Alternatively, a
#' character vector giving the columns to use for deduplication can be supplied.
#' Defaults to `TRUE`.
#' @param aggregate what function to use when aggregating records into `iucn`
#' format. Default is `"pci_prod"`, which returns \eqn{1 - \prod(1 - x)} where
#' \eqn{x} is the vector of certainty values for each time step. Other sensible
#' functions include `"min"`, `"mean"`, or `"max"`.
#' @param time name of the column with time values.
#' @param certainty name of the column with certainty values.
#' @param certainty_lower name of the column with certainty lower bound values.
#' @param certainty_upper name of the column with certainty upper bound values.
#'
#' @returns a `list` object with 12 elements: the original parameters
#' `init.time`, `test.time`, `threshold`, and `unique`, and the 8 converted
#' datasets.
#'
#' @section Data Formats:
#' **`ccon`**: *continuous certain sightings*. The simplest format, a vector of
#' all the (certain) sighting times of the taxon of interest. See e.g.
#' \code{\link{SO93F1}}.
#'
#' **`cbin`**: *binary certain sightings*. A vector of 0/1 (certain) sighting
#' states at all discrete (integer) time intervals between `init.time` and
#' `test.time` for the taxon of interest. Similar to `ccon`, but note that
#' multiple records in an interval collapse to 1. See e.g. \code{\link{CB14B1}}.
#'
#' **`cdis`**: *discrete certain sightings*. A vector of (certain) sighting
#' counts at all discrete (integer) time intervals between `init.time` and
#' `test.time` for the taxon of interest. Similar to `cbin`, but note that
#' multiple records in an interval *do not* collapse to 1. See e.g.
#' \code{\link{BU95F1}}.
#'
#' **`ucon`**: *continuous uncertain sightings*. A `data.frame` of all the
#' sighting times of the taxon of interest, with certainty scores between 0 and
#' 1 associated with each record. See e.g. \code{\link{JR14F1}}.
#'
#' **`ubin`**: *binary uncertain sightings*. A `data.frame` with two columns,
#' the first being the vector of 0/1 certain sighting states at all discrete
#' (integer) time intervals between `init.time` and `test.time` for the taxon
#' of interest, and the second being the equivalent vector for uncertain
#' sightings. See e.g. \code{\link{KO20B2}}.
#'
#' **`udis`**: *discrete uncertain sightings*. A `data.frame` with two columns,
#' the first being the vector of counts of certain sightings at all discrete
#' (integer) time intervals between `init.time` and `test.time` for the taxon
#' of interest, and the second being the equivalent vector for uncertain
#' sightings. See e.g. \code{\link{BA26B2}}.
#'
#' **`umcb`**: *multi-class binary uncertain sightings*. A `data.frame` of 0/1
#' sighting states at all discrete (integer) time intervals between `init.time`
#' and `test.time` for the taxon of interest. Sightings are split up into
#' classes based on their `certainty` score. See e.g. \code{\link{TH13B1}}.
#'
#' **`iucn`**: *IUCN-format sightings*. A `data.frame` of sighting certainty
#' (\eqn{p(ci)}) bounds (lower and upper) at all discrete (integer) time
#' intervals between `init.time` and `test.time` for the taxon of interest. If
#' there are multiple sightings in a single time interval, they are assumed
#' to be independent of one another and the overall \eqn{p(ci)} score for that
#' period is defined as \eqn{1 - \prod 1 - p(ci)}.
#' See e.g. \code{\link{TH17I1}}.
#'
#' @examples
#' # Convert the raw Slender-billed Curlew data
#' convert_dodo(
#'   x = curlew_raw, init.time = 1817, test.time = 2022, threshold = 0.9,
#'   unique = TRUE, aggregate = "pci_prod", time = "year", certainty = "p_ci",
#'   certainty_lower = "p_ci_min", certainty_upper = "p_ci_max"
#' )
#'
#' @export

convert_dodo <- function(x, init.time,
                         test.time = as.numeric(format(Sys.Date(), "%Y")),
                         threshold = 0.9, unique = TRUE, aggregate = "pci_prod",
                         time, certainty, certainty_lower, certainty_upper) {
  # Check if x is a data.frame
  if (!identical(class(x), "data.frame")) {
    stop("sightings spreadsheet must be a `data.frame` object")
  }

  # Remove any sightings before init.time or after test.time
  x <- x[x[[time]] >= init.time, ]
  x <- x[x[[time]] <= test.time, ]

  # Remove duplicates
  if (!identical(unique, FALSE)) {
    if (identical(unique, TRUE)) {
      unique_cols <- setdiff(names(x), time)
    } else if (is.character(unique)) {
      unique_cols <- unique
    } else {
      stop("`unique` must be `TRUE`, `FALSE`, or a character vector")
    }

    if (!all(unique_cols %in% names(x))) {
      stop(
        "columns specified in `unique` not found in `x`: ",
        paste(setdiff(unique_cols, names(x)), collapse = ", ")
      )
    }

    certainty_cols <- c(certainty, certainty_lower, certainty_upper)

    if (
      setequal(names(x), c(time, certainty_cols)) &&
        setequal(unique_cols, certainty_cols)
    ) {
      warning(
        "The dataset contains no columns other than `time` and the three ",
        "certainty columns. Sightings with identical certainty values will be ",
        "treated as duplicates, with only the most recent retained. ",
        "This may be unintended."
      )
    }

    x <- x[order(x[[time]], decreasing = TRUE), ]
    x <- x[!duplicated(x[unique_cols]), ]
    x <- x[order(x[[time]]), ]
  }

  # Continuous certain sightings
  x_ccon <- sort(x[x[[certainty]] >= threshold, time])

  # Binary certain sightings from init.time to test.time
  x_cbin <- as.integer(init.time:test.time %in% x_ccon)

  # Discrete certain sightings from init.time to test.time
  x_cdis <- as.integer(table(factor(x_ccon, levels = init.time:test.time)))

  # Continuous uncertain sightings from init.time to test.time
  x_ucon <- x[, c(time, certainty)]
  names(x_ucon) <- c("time", "certainty")
  x_ucon <- sort_by(x_ucon, ~time)
  row.names(x_ucon) <- NULL

  # Binary uncertain sightings from init.time to test.time
  x_ubin <- data.frame(
    certain = x_cbin,
    uncertain = as.integer(init.time:test.time %in% sort(
      x[x[[certainty]] < threshold, time]
    ))
  )

  # Discrete uncertain sightings from init.time to test.time
  x_udis <- data.frame(
    certain = x_cdis,
    uncertain = as.integer(table(factor(
      sort(
        x[x[[certainty]] < threshold, time]
      ),
      levels = init.time:test.time
    )))
  )

  # Multi-class binary uncertain sightings from init.time to test.time
  x_umcb <- data.frame(time = init.time:test.time)
  for (certainty_class in sort(unique(x[[certainty]]), decreasing = TRUE)) {
    counts <- table(factor(
      x[x[[certainty]] == certainty_class, time],
      levels = init.time:test.time
    ))
    x_umcb[paste0("records_", certainty_class)] <- as.integer(counts > 0)
  }

  # Helper function for IUCN records
  pci_prod <- function(x) {
    return(1 - prod(1 - x))
  }

  # IUCN format records from init.time to test.time
  x_iucn <- data.frame(time = init.time:test.time)
  x_iucn$record <- x_iucn$time %in% x[[time]]
  x_iucn <- merge(x_iucn, aggregate(
    x[, c(certainty, certainty_lower, certainty_upper)],
    by = x[time], FUN = aggregate
  ),
  by.x = "time", by.y = time, all.x = TRUE
  )
  x_iucn[is.na(x_iucn)] <- 0
  names(x_iucn) <- c(
    "time", "record", "certainty",
    "certainty_lower", "certainty_upper"
  )

  # Output
  output <- list(
    init.time = init.time,
    test.time = test.time,
    threshold = threshold,
    unique = unique,
    ccon = x_ccon,
    cbin = x_cbin,
    cdis = x_cdis,
    ucon = x_ucon,
    ubin = x_ubin,
    udis = x_udis,
    umcb = x_umcb,
    iucn = x_iucn
  )

  return(output)
}
