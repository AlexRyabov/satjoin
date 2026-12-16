# Quality control of the match between metadata and satellite data.

#' Get the match table of add_remote()
#'
#' @section Syntax:
#' ```
#' m <- get_match(meta)
#' m <- get_match(meta, alias)
#' ```
#'
#' @description
#' `m <- get_match(meta)` returns the match table that [add_remote()]
#' attached to `meta`; if several datasets were added, their tables are
#' bound together (one `alias` column tells them apart).
#'
#' `m <- get_match(meta, alias)` returns the table of one dataset.
#'
#' The table is kept as an attribute. Its `row_id` are the rows of `meta`
#' when [add_remote()] was called: if `meta` was filtered, reordered or its
#' coordinate columns edited since, `get_match()` warns that the table is
#' stale. Some operations (e.g. `rbind()`) drop the attribute; use
#' `add_remote(..., return = "both")` to keep the table separately.
#'
#' @param meta The result of [add_remote()].
#' @param alias Dataset alias (a string).
#' @return A tibble, see [add_remote()].
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' meta <- data.frame(lat = c(79, 79.5), lon = c(-2, 0),
#'                    date = c("2011-07-15", "2011-08-03"))
#' meta <- add_remote(meta, ds)
#' m <- get_match(meta, "MODIS_LOCAL")
#' m[, c("row_id", "file_id", "sat_lat", "sat_lon", "dist_km", "status")]
get_match <- function(meta, alias = NULL) {
  all <- attr(meta, "dd_match")
  if (is.null(all) || length(all) == 0) {
    cli::cli_abort(c(
      "{.arg meta} has no match table.",
      "i" = "It is attached by {.fn add_remote}; some data frame operations \\
             drop it. Use {.code add_remote(..., return = \"both\")} to keep \\
             it separately."
    ))
  }
  if (!is.null(alias) &&
      (!rlang::is_string(alias) || !alias %in% base::names(all))) {
    cli::cli_abort(c(
      "No match table for {.val {alias}}.",
      "i" = "Available: {.val {base::names(all)}}."
    ))
  }
  aliases <- alias %||% base::names(all)
  stale <- aliases[vapply(aliases, function(a) {
    match_stale(meta, attr(all[[a]], "dd_info"))
  }, logical(1))]
  if (length(stale) > 0) {
    cli::cli_warn(c(
      "{.arg meta} changed since {.fn add_remote} for {.val {stale}}: the \\
       match table is stale.",
      "i" = "Its {.field row_id} refers to the rows at the time of \\
             {.fn add_remote} (rows were filtered, reordered or edited \\
             since). Call {.fn add_remote} again, or keep the table with \\
             {.code return = \"both\"}."
    ))
  }
  if (length(aliases) == 1) all[[aliases]] else dplyr::bind_rows(all)
}

#' Check the match between metadata and satellite data
#'
#' @section Syntax:
#' ```
#' chk <- check_match(x)
#' chk <- check_match(x, alias)
#' chk <- check_match(x, max_dist_km = 10, max_dt_days = 3)
#' ```
#'
#' @description
#' `chk <- check_match(x)` summarises a match table (or the result of
#' [add_remote()]): how many rows got a value and why the others did not,
#' how far (km and days) the satellite values are from the samples, and
#' which rows look wrong: a time or (for lon/lat grids) position distance
#' larger than the window (`outside_time_window`, `outside_space_window`;
#' this should never happen and indicates a bug) or a value outside the
#' dataset's `valid_range` (`out_of_valid_range`; in the units after
#' `units_convert`; one range for all variables or one per variable).
#'
#' `chk <- check_match(x, alias)` checks one dataset of a result with
#' several.
#'
#' `chk <- check_match(x, max_dist_km = 10, max_dt_days = 3)` also lists
#' the rows whose value comes from farther away than these limits.
#'
#' @param x A match table from [get_match()] or `add_remote(return =
#'   "both")$match`, or the result of [add_remote()].
#' @param alias Dataset alias, when `x` holds several.
#' @param max_dist_km,max_dt_days Optional limits for the distance in km
#'   and the absolute time distance in days.
#' @return A `dd_check` list with `status` (counts per variable and
#'   status), `deviation` (quantiles of `dist_km` and `|dt_days|` of the
#'   values used) and `problems` (one row per used match row and problem:
#'   `row_id`, `var`, `problem`, `value`, `dist_km`, `dt_days`). Printing
#'   it gives a short report.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a",
#'                     valid_range = c(0, 1))
#' meta <- data.frame(lat = c(79, 79.5, 80.2), lon = c(-2, 0, 8),
#'                    date = c("2011-07-15", "2011-08-03", "2011-07-20"))
#' meta <- add_remote(meta, ds, tolerance = list(lat = 0.1, lon = 0.3),
#'                  method = "mean")
#' chk <- check_match(meta, max_dist_km = 5)
#' chk
#' chk$problems
check_match <- function(x, alias = NULL, max_dist_km = NULL,
                        max_dt_days = NULL) {
  m <- match_table(x, alias)
  info <- attr(m, "dd_info") %||% list()
  for (lim in c("max_dist_km", "max_dt_days")) {
    val <- get(lim)
    if (!is.null(val) && !is_number(val)) {
      cli::cli_abort("{.arg {lim}} must be a single number.")
    }
  }
  status <- dplyr::count(m, .data$var, .data$status, name = "n")
  used <- m[m$used %in% TRUE, , drop = FALSE]
  qs <- c(0, 0.5, 0.95, 1)
  deviation <- tibble::tibble(
    stat = c("min", "median", "p95", "max"),
    dist_km = if (nrow(used) > 0) unname(stats::quantile(
      used$dist_km, qs, na.rm = TRUE)) else NA_real_,
    abs_dt_days = if (nrow(used) > 0) unname(stats::quantile(
      abs(used$dt_days), qs, na.rm = TRUE)) else NA_real_
  )
  probs <- list()
  flag <- function(hit, problem) {
    hit <- hit %in% TRUE
    if (any(hit)) {
      probs[[length(probs) + 1]] <<- tibble::tibble(
        row_id = used$row_id[hit], var = used$var[hit], problem = problem,
        value = used$value[hit], dist_km = used$dist_km[hit],
        dt_days = used$dt_days[hit]
      )
    }
  }
  tol_t <- info$tolerance$time
  if (!is.null(tol_t)) {
    flag(abs(used$dt_days) > tol_t + 1e-9, "outside_time_window")
  }
  # Spatial window: the cells used have their centre within the tolerance
  # or contain the point, so |dlat|, |dlon| <= max(tol, cell / 2).
  res <- info$res
  if (!is.null(res) && isFALSE(info$projected) &&
      is.null(info$tolerance$km)) {
    lim_lon <- max(info$tolerance$lon %||% 0, res[1] / 2) + 1e-6 * res[1]
    lim_lat <- max(info$tolerance$lat %||% 0, res[2] / 2) + 1e-6 * res[2]
    flag(abs(used$dlon) > lim_lon | abs(used$dlat) > lim_lat,
         "outside_space_window")
  }
  # Window in km: add_insitu() (distance to the profile) or add_remote()
  # (cells within km of the point, or the cell containing it).
  if (!is.null(info$tolerance$km)) {
    lim_km <- info$tolerance$km
    if (!is.null(res)) {
      half_cell <- if (isTRUE(info$projected)) sqrt(sum(res^2)) / 2000 else
        sqrt(sum(res^2)) / 2 * km_per_degree
      lim_km <- max(lim_km, half_cell)
    }
    flag(used$dist_km > lim_km + 1e-6, "outside_space_window")
  }
  if (!is.null(info$valid_range)) {
    lo <- hi <- rep(NA_real_, nrow(used))
    for (v in unique(used$var)) {
      vr <- var_valid_range(info$valid_range, v)
      if (is.null(vr)) next
      lo[used$var == v] <- vr[1]
      hi[used$var == v] <- vr[2]
    }
    flag(used$value < lo | used$value > hi, "out_of_valid_range")
  }
  if (!is.null(max_dist_km)) flag(used$dist_km > max_dist_km, "dist_gt_max")
  if (!is.null(max_dt_days)) {
    flag(abs(used$dt_days) > max_dt_days, "dt_gt_max")
  }
  problems <- if (length(probs) > 0) dplyr::bind_rows(probs) else
    tibble::tibble(row_id = integer(), var = character(),
                   problem = character(), value = numeric(),
                   dist_km = numeric(), dt_days = numeric())
  structure(list(status = status, deviation = deviation,
                 problems = problems, alias = info$alias),
            class = "dd_check")
}

#' @export
print.dd_check <- function(x, ...) {
  title <- if (is.null(x$alias)) "Match check" else
    paste("Match check:", x$alias)
  cli::cli_text("{.strong {title}}")
  for (v in unique(x$status$var)) {
    s <- x$status[x$status$var == v, ]
    parts <- paste0(s$status, " ", s$n)
    cli::cli_text("{.field {v}}: {paste(parts, collapse = ', ')}")
  }
  d <- x$deviation
  cli::cli_text("Distance km (median / p95 / max): \\
                 {format_num(d$dist_km[2:4])}")
  cli::cli_text("|dt| days (median / p95 / max): \\
                 {format_num(d$abs_dt_days[2:4])}")
  if (nrow(x$problems) == 0) {
    cli::cli_alert_success("No problems found.")
  } else {
    tab <- table(x$problems$problem)
    for (p in base::names(tab)) {
      cli::cli_alert_warning("{p}: {tab[[p]]} row{?s}")
    }
  }
  invisible(x)
}

format_num <- function(x) {
  paste(formatC(x, digits = 3, format = "g"), collapse = " / ")
}

#' Plot the match between metadata and satellite data
#'
#' @section Syntax:
#' ```
#' plot_match(x)
#' plot_match(x, alias)
#' ```
#'
#' @description
#' `plot_match(x)` draws two panels for the values used: a map with a
#' segment from each sample (dot) to the satellite cell (or mean position
#' of the cells) that gave its value, coloured by the time distance; and
#' the time distance against the sample time. Shifts such as a confused
#' longitude convention or the wrong month show up at once.
#'
#' `plot_match(x, alias)` plots one dataset of a result with several.
#'
#' @inheritParams check_match
#' @return The match table, invisibly.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' meta <- data.frame(lat = c(79, 79.5, 80), lon = c(-2, 0, 4),
#'                    date = c("2011-07-15", "2011-08-03", "2011-07-20"))
#' meta <- add_remote(meta, ds, tolerance = list(lat = 0.2, lon = 0.5),
#'                  method = "mean")
#' plot_match(meta)
plot_match <- function(x, alias = NULL) {
  m <- match_table(x, alias)
  used <- m[m$used %in% TRUE, , drop = FALSE]
  if (nrow(used) == 0) {
    cli::cli_warn("No values to plot.")
    return(invisible(m))
  }
  dt <- used$dt_days
  rng <- range(dt, na.rm = TRUE)
  pal <- grDevices::hcl.colors(9, "Blue-Red 3")
  idx <- if (diff(rng) > 0) {
    1 + round((dt - rng[1]) / diff(rng) * 8)
  } else {
    rep(5, length(dt))
  }
  col <- pal[idx]
  old <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(old))
  graphics::plot(c(used$meta_lon, used$sat_lon),
                 c(used$meta_lat, used$sat_lat), type = "n",
                 xlab = "Longitude", ylab = "Latitude",
                 main = "Sample -> satellite")
  graphics::segments(used$meta_lon, used$meta_lat, used$sat_lon,
                     used$sat_lat, col = col)
  graphics::points(used$meta_lon, used$meta_lat, pch = 20, cex = 0.6)
  graphics::points(used$sat_lon, used$sat_lat, pch = 3, cex = 0.6,
                   col = col)
  graphics::plot(used$meta_time, dt, pch = 20, col = col,
                 xlab = "Sample time", ylab = "dt (days)",
                 main = "Time distance")
  graphics::abline(h = 0, lty = 3)
  invisible(m)
}

# Match table from a match table or an add_remote() result.
match_table <- function(x, alias = NULL, call = rlang::caller_env()) {
  if (is.data.frame(x) && all(c("status", "value", "dt_days") %in%
                                base::names(x)) &&
      is.null(attr(x, "dd_match"))) {
    m <- x
    if (!is.null(alias) && "alias" %in% base::names(m)) {
      m <- m[m$alias == alias, , drop = FALSE]
    }
    return(m)
  }
  if (is.data.frame(x)) {
    all <- attr(x, "dd_match")
    if (is.null(alias) && length(all) > 1) {
      cli::cli_abort(c(
        "{.arg x} holds match tables of several datasets.",
        "i" = "Choose one with {.arg alias}: {.val {base::names(all)}}."
      ), call = call)
    }
    return(get_match(x, alias))
  }
  cli::cli_abort("{.arg x} must be a match table or the result of \\
                  {.fn add_remote}.", call = call)
}

# Valid range of one variable: `valid_range` is [min, max] for all
# variables, or a list {variable: [min, max]} (NULL for unlisted ones).
var_valid_range <- function(valid_range, var) {
  if (is.list(valid_range)) valid_range[[var]] else valid_range
}
