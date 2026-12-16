# Planning: which catalog step (file) serves which point, and which region
# has to be read from each file.

#' Plan which files serve which points
#'
#' @section Syntax:
#' ```
#' plan <- plan_requests(points, catalog, ds)
#' plan <- plan_requests(points, catalog, ds, tolerance = tolerance)
#' plan <- plan_requests(points, catalog, ds, method = "mean")
#' plan <- plan_requests(points, catalog, ds, fallback = TRUE)
#' plan <- plan_requests(points, catalog, ds, method = "gauss", sigma_km = 10)
#' ```
#'
#' @description
#' `plan <- plan_requests(points, catalog, ds)` assigns each point (unique
#' station position and time) to the catalog step whose period contains the
#' point's time, using the dataset's default tolerances.
#'
#' `plan <- plan_requests(points, catalog, ds, tolerance = tolerance)` uses
#' a time window of +-`tolerance$time` around each point: every step whose
#' period `[time_start, time_end)` overlaps the window is a candidate. The
#' spatial tolerances (`lat`/`lon` in degrees, or `x`/`y` in grid units)
#' widen the region read from each file. `tolerance$km` gives the spatial
#' window as a radius in km instead (converted to degrees at the latitude
#' of each point).
#'
#' `plan <- plan_requests(points, catalog, ds, method = "mean")` keeps all
#' candidate steps of a point (values are averaged later). With the default
#' `method = "closest"` only one step per point is selected: the one with
#' the smallest time distance to its period (0 when the point lies inside
#' the period); ties go to the step whose centre is nearer, then to the
#' earlier step.
#'
#' `plan <- plan_requests(points, catalog, ds, fallback = TRUE)` (closest
#' only) also plans the other steps in the time window, so that
#' [extract_values()] can take the next nearest step when the nearest one
#' has no value at the point (clouds, ice). All those files are read.
#'
#' `plan <- plan_requests(points, catalog, ds, method = "gauss", sigma_km = 10)`
#' plans a Gaussian average (see [add_remote()]): like `"mean"`, with a
#' window of radius `tolerance$km`, by default 3 * `sigma_km`.
#'
#' @param points Unique points: a data frame with `point_id`, `lat`, `lon`
#'   and `time` (POSIXct), as made from the metadata.
#' @param catalog Catalog from [list_times()].
#' @param ds The dataset, from [get_dataset()] or [local_dataset()].
#' @param tolerance Named list of half-widths, e.g.
#'   `list(lat = 0.25, lon = 0.25, time = "5 days")`. Missing axes use
#'   `ds$default_tolerance`, otherwise 0.
#' @param method `"closest"`, `"mean"`, `"median"` or `"gauss"`.
#' @param fallback For `"closest"`: also read the other steps in the time
#'   window, in order of closeness, when the nearest has no value.
#' @param sigma_km For `"gauss"`: standard deviation of the Gaussian
#'   weights in km.
#'
#' @return A `dd_plan` list with
#'   * `assign`: one row per point and candidate step: `point_id`,
#'     `step` (row of `catalog`), `file_id`, `dt_days` (signed days from the
#'     point time to the nearest edge of the period, 0 inside),
#'     `dt_center_days`, `rank` (1 = closest step of the point) and
#'     `selected` (step used: rank 1 for closest, all for mean/median).
#'     Points without any step have one row with `step = NA`.
#'   * `files`: one row per catalog step to read (selected steps, plus
#'     all candidates with `fallback = TRUE`): `step`, `file_id`,
#'     `n_points` and the region to read (`lon_min`, `lon_max`, `lat_min`,
#'     `lat_max`, or `x_min` ... for projected grids).
#'   * `tolerance`: the resolved tolerances (time in days); `method`,
#'     `fallback`.
#'   * `catalog`: the catalog the step numbers refer to; fetch files from
#'     `plan$catalog[step, ]`, not from a newly listed catalog.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' points <- data.frame(
#'   point_id = 1:3, lat = c(79, 79.5, 80), lon = c(-2, 0, 4),
#'   time = as.POSIXct(c("2011-07-15", "2011-07-31 18:00", "2011-09-03"),
#'                     tz = "UTC")
#' )
#' plan <- plan_requests(points, list_times(ds), ds,
#'                       tolerance = list(time = "5 days"))
#' # Which file serves which point:
#' plan$assign[plan$assign$selected, c("point_id", "file_id", "dt_days")]
#' # Region to read from each file:
#' plan$files
plan_requests <- function(points, catalog, ds, tolerance = NULL,
                          method = c("closest", "mean", "median", "gauss"),
                          fallback = FALSE, sigma_km = NULL) {
  method <- rlang::arg_match(method)
  if (!rlang::is_bool(fallback)) {
    cli::cli_abort("{.arg fallback} must be {.code TRUE} or {.code FALSE}.")
  }
  fallback <- fallback && method == "closest"
  check_points(points)
  if (!is.data.frame(catalog) ||
      !all(c("time_start", "time_end", "time_center", "file_id") %in%
             names(catalog))) {
    cli::cli_abort("{.arg catalog} must come from {.fn list_times}.")
  }
  sigma_km <- check_sigma(sigma_km, method)
  tol <- resolve_tolerance(tolerance, ds, sigma_km)
  if (!is.null(sigma_km)) warn_short_window(tol$km, sigma_km)

  assign <- assign_steps(points, catalog, tol$time, method)
  read <- (assign$selected | fallback) & !is.na(assign$step)
  files <- file_regions(points, assign[read, , drop = FALSE], catalog, ds,
                        tol)
  if (method != "closest") warn_overlap(assign[read, , drop = FALSE],
                                        catalog, ds)

  structure(list(assign = assign, files = files, tolerance = tol,
                 method = method, fallback = fallback, catalog = catalog),
            class = "dd_plan")
}

check_points <- function(points, call = rlang::caller_env()) {
  need <- c("point_id", "lat", "lon", "time")
  if (!is.data.frame(points) || !all(need %in% names(points))) {
    cli::cli_abort("{.arg points} must have columns {.val {need}}.",
                   call = call)
  }
  if (!inherits(points$time, "POSIXct")) {
    cli::cli_abort("{.code points$time} must be POSIXct.", call = call)
  }
  if (anyDuplicated(points$point_id)) {
    cli::cli_abort("{.code points$point_id} must be unique.", call = call)
  }
  invisible(points)
}

# Signed distance in days from time t to the half-open interval [s, e):
# 0 inside, negative when the period lies before t, positive after.
interval_dt_days <- function(t, s, e) {
  t <- as.numeric(t)
  s <- as.numeric(s)
  e <- as.numeric(e)
  out <- ifelse(t < s, s - t, ifelse(t >= e, e - t, 0))
  out / 86400
}

# One data frame per point, then rbind: fine for thousands of points; can be
# vectorised (sort + findInterval) if it becomes a bottleneck.
assign_steps <- function(points, catalog, tol_days, method) {
  tol_s <- tol_days * 86400
  ts <- as.numeric(catalog$time_start)
  te <- as.numeric(catalog$time_end)
  tc <- as.numeric(catalog$time_center)
  if (nrow(points) == 0) {
    return(tibble::tibble(point_id = points$point_id[0],
                          step = integer(), file_id = character(),
                          dt_days = numeric(), dt_center_days = numeric(),
                          rank = integer(), selected = logical()))
  }
  rows <- lapply(seq_len(nrow(points)), function(i) {
    t <- as.numeric(points$time[i])
    # Overlap of [t - tol, t + tol] with [start, end).
    cand <- which(ts <= t + tol_s & te > t - tol_s)
    if (length(cand) == 0) {
      return(data.frame(point_id = points$point_id[i], step = NA_integer_,
                        file_id = NA_character_, dt_days = NA_real_,
                        dt_center_days = NA_real_, rank = 1L,
                        selected = TRUE))
    }
    dt <- interval_dt_days(t, ts[cand], te[cand])
    dtc <- (tc[cand] - t) / 86400
    rank <- integer(length(cand))
    # A time at the end of a period [start, end) has dt = 0 but lies in the
    # next period: prefer the period that contains it (date-only times at
    # midnight on daily data are exactly between two days).
    inside <- t >= ts[cand] & t < te[cand]
    rank[order(abs(dt), !inside, abs(dtc), ts[cand])] <- seq_along(cand)
    sel <- if (method == "closest") rank == 1L else rep(TRUE, length(cand))
    data.frame(point_id = points$point_id[i], step = cand,
               file_id = catalog$file_id[cand], dt_days = dt,
               dt_center_days = dtc, rank = rank, selected = sel)
  })
  tibble::as_tibble(do.call(rbind, rows))
}

# Region to read from each needed step: covers all assigned points plus the
# spatial tolerance.
file_regions <- function(points, used, catalog, ds, tol) {
  projected <- identical(spatial_axes(ds), c("x", "y"))
  if (nrow(used) == 0) {
    cols <- if (projected) c("x_min", "x_max", "y_min", "y_max") else
      c("lon_min", "lon_max", "lat_min", "lat_max")
    out <- tibble::tibble(step = integer(), file_id = character(),
                          n_points = integer())
    for (cl in cols) out[[cl]] <- numeric()
    return(out)
  }
  if (projected) {
    crs <- ds[["crs"]]
    xy <- project_points(points$lon, points$lat, crs)
    points$x <- xy$x
    points$y <- xy$y
  }
  steps <- sort(unique(used$step))
  rows <- lapply(steps, function(st) {
    ids <- used$point_id[used$step == st]
    p <- points[match(ids, points$point_id), , drop = FALSE]
    hw <- point_halfwidths(tol, p$lat, projected, p$lon, ds[["crs"]])
    region <- if (projected) {
      c(x_min = min(p$x - hw$x), x_max = max(p$x + hw$x),
        y_min = min(p$y - hw$y), y_max = max(p$y + hw$y))
    } else {
      # A km window is wider in longitude towards the pole: use the widest.
      lw <- lon_cover(p$lon, max(hw$x))
      c(lon_min = lw[1], lon_max = lw[2],
        lat_min = max(-90, min(p$lat - hw$y)),
        lat_max = min(90, max(p$lat + hw$y)))
    }
    tibble::as_tibble(c(list(step = st, file_id = catalog$file_id[st],
                             n_points = length(ids)), as.list(region)))
  })
  do.call(rbind, rows)
}

# Smallest longitude window (in -180..180, lo > hi = across 180 degrees)
# that covers all `lon` plus +-tol. Uses the largest gap between points on
# the circle.
lon_cover <- function(lon, tol) {
  lon <- sort(unique(lon_to_180(lon)))
  if (length(lon) == 1) {
    lo <- lon
    hi <- lon
  } else {
    gaps <- c(diff(lon), lon[1] + 360 - lon[length(lon)])
    k <- which.max(gaps)
    if (k == length(lon)) {
      lo <- lon[1]
      hi <- lon[length(lon)]
    } else {
      lo <- lon[k + 1]
      hi <- lon[k]
    }
  }
  width <- (hi - lo) %% 360 + 2 * tol
  if (width >= 360) return(c(-180, 180))
  c(wrap_lon(lo - tol), wrap_lon(hi + tol))
}

#' @export
print.dd_plan <- function(x, ...) {
  a <- x$assign
  n_pts <- length(unique(a$point_id))
  n_none <- sum(is.na(a$step))
  cli::cli_text("Plan ({x$method}): {n_pts} point{?s}, \\
                 {nrow(x$files)} file{?s} to read, \\
                 {n_none} point{?s} without data in the time window.")
  invisible(x)
}

# mean/median pool the cells of all files in the window. When the periods
# of these files overlap (e.g. weekly windows moved by one day, AWI
# CS2SMOS) the files share most of their input data, so n_cells and sd
# count near-copies of the same values.
warn_overlap <- function(assign, catalog, ds) {
  steps <- split(assign$step, assign$point_id)
  overlap <- vapply(steps, function(k) {
    if (length(k) < 2) return(FALSE)
    k <- k[order(catalog$time_start[k])]
    any(catalog$time_start[k][-1] < catalog$time_end[k][-length(k)])
  }, logical(1))
  if (any(overlap)) {
    cli::cli_warn(c(
      "The periods of {.val {ds$alias}} overlap, so mean/median pool files \\
       that share most of their data.",
      "i" = "The value is fine, but {.code _n} and {.code _sd} overstate \\
             the number of independent values. Use {.code method = \\
             \"closest\"} for such datasets."
    ))
  }
  invisible(any(overlap))
}
