# Parsing of time durations (tolerances) and nominal periods (composites).

duration_units <- c(
  s = 1 / 86400, sec = 1 / 86400, secs = 1 / 86400,
  second = 1 / 86400, seconds = 1 / 86400,
  min = 1 / 1440, mins = 1 / 1440, minute = 1 / 1440, minutes = 1 / 1440,
  h = 1 / 24, hour = 1 / 24, hours = 1 / 24,
  d = 1, day = 1, days = 1,
  w = 7, week = 7, weeks = 7
)

period_units <- c(
  day = "day", days = "day", week = "week", weeks = "week",
  month = "month", months = "month", year = "year", years = "year"
)

#' Parse a time duration
#'
#' @section Syntax:
#' ```
#' days <- parse_duration(x)
#' ```
#'
#' @description
#' `days <- parse_duration(x)` converts a duration such as `"5 days"`,
#' `"12 hours"` or a plain number (interpreted as days) to a number of days.
#' It is used for time tolerances, e.g. `tolerance = list(time = "5 days")`.
#' Calendar units (months, years) are not allowed because their length
#' varies; they are only used for dataset periods (registry field
#' `period`).
#'
#' @param x A single non-negative number (days), a `difftime`, or a string
#'   `"<number> <unit>"` with unit seconds, minutes, hours, days or weeks
#'   (singular, plural and short forms such as `"h"` or `"d"`).
#' @param arg Argument name used in error messages.
#' @param call Calling environment used in error messages.
#'
#' @return A single number of days.
#' @export
#' @examples
#' # Time window of +-12 hours around a sampling date.
#' half_width <- parse_duration("12 hours")
#' t0 <- as.POSIXct("2020-07-01 10:00", tz = "UTC")
#' t0 + c(-1, 1) * half_width * 86400
#'
#' parse_duration("2 weeks")
parse_duration <- function(x, arg = rlang::caller_arg(x),
                           call = rlang::caller_env()) {
  if (inherits(x, "difftime") && length(x) == 1 && !is.na(x)) {
    x <- as.numeric(x, units = "days")
  }
  if (is.numeric(x) && length(x) == 1 && !is.na(x)) {
    if (x < 0) {
      cli::cli_abort("{.arg {arg}} must not be negative.", call = call)
    }
    return(as.numeric(x))
  }
  parts <- split_amount(x, arg, call)
  unit <- tolower(parts$unit)
  if (!unit %in% names(duration_units)) {
    cli::cli_abort(c(
      "Unknown duration unit {.val {unit}} in {.arg {arg}}.",
      "i" = "Use seconds, minutes, hours, days or weeks, e.g. {.val 5 days}."
    ), call = call)
  }
  parts$n * duration_units[[unit]]
}

# Nominal period of a dataset time step, e.g. "8 days" or "1 month".
# Returns list(n = <number>, unit = "day"|"week"|"month"|"year").
parse_period <- function(x, arg = rlang::caller_arg(x),
                         call = rlang::caller_env()) {
  parts <- split_amount(x, arg, call)
  unit <- tolower(parts$unit)
  if (!unit %in% names(period_units)) {
    cli::cli_abort(c(
      "Unknown period unit {.val {unit}} in {.arg {arg}}.",
      "i" = "Use days, weeks, months or years, e.g. {.val 8 days}."
    ), call = call)
  }
  if (parts$n <= 0) {
    cli::cli_abort("{.arg {arg}} must be positive.", call = call)
  }
  list(n = parts$n, unit = period_units[[unit]])
}

split_amount <- function(x, arg, call) {
  if (!rlang::is_string(x)) {
    cli::cli_abort(
      "{.arg {arg}} must be a number or a string like {.val 5 days}.",
      call = call
    )
  }
  m <- regmatches(x, regexec("^\\s*([0-9]*\\.?[0-9]+)\\s*([A-Za-z]+)\\s*$", x))
  m <- m[[1]]
  if (length(m) != 3) {
    cli::cli_abort(c(
      "Could not parse {.arg {arg}}: {.val {x}}.",
      "i" = "Expected {.val <number> <unit>}, e.g. {.val 5 days}."
    ), call = call)
  }
  list(n = as.numeric(m[2]), unit = m[3])
}
