# Matching windows (tolerances) per axis.

# Combine user tolerances with the dataset defaults. Returns a named list of
# numbers: time in days; lat/lon in degrees or x/y in grid units; depth in
# metres when the dataset has a depth axis. Axes not given anywhere are 0
# (time: the step whose period contains the point; space: the cell that
# contains the point).
resolve_tolerance <- function(tolerance, ds, call = rlang::caller_env()) {
  if (is.null(tolerance)) tolerance <- list()
  if (is.numeric(tolerance) && !is.null(names(tolerance))) {
    tolerance <- as.list(tolerance)
  }
  if (!is.list(tolerance) || (length(tolerance) > 0 &&
                              is.null(names(tolerance)))) {
    cli::cli_abort(c(
      "{.arg tolerance} must be a named list.",
      "i" = "E.g. {.code tolerance = list(lat = 0.25, lon = 0.25, \\
             time = \"5 days\")}."
    ), call = call)
  }
  axes <- spatial_axes(ds)
  allowed <- c(axes, "time", if ("depth" %in% names(ds[["dims"]])) "depth")
  bad <- setdiff(names(tolerance), allowed)
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "Unknown axis in {.arg tolerance}: {.val {bad}}.",
      "i" = "Dataset {.val {ds$alias}} uses {.val {allowed}}."
    ), call = call)
  }
  defaults <- ds[["default_tolerance"]] %||% list()
  out <- list()
  for (ax in allowed) {
    val <- tolerance[[ax]] %||% defaults[[ax]] %||% 0
    out[[ax]] <- if (ax == "time") {
      parse_duration(val, arg = "tolerance$time", call = call)
    } else {
      if (!is.numeric(val) || length(val) != 1 || is.na(val) || val < 0) {
        cli::cli_abort(
          "{.code tolerance${ax}} must be a single non-negative number.",
          call = call
        )
      }
      as.numeric(val)
    }
  }
  out
}

# "lat"/"lon" for geographic grids, "x"/"y" for projected grids.
spatial_axes <- function(ds) {
  dims <- names(ds[["dims"]])
  if (all(c("lat", "lon") %in% dims)) c("lat", "lon") else c("x", "y")
}
