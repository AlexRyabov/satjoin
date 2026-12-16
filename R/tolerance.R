# Matching windows (tolerances) per axis.

# Mean length of one degree of latitude in km (sphere of radius 6371 km, as
# in haversine_km()).
km_per_degree <- 6371 * pi / 180

# Combine user tolerances with the dataset defaults. Returns a named list of
# numbers: time in days; lat/lon in degrees or x/y in grid units; depth in
# metres when the dataset has a depth axis. Axes not given anywhere are 0
# (time: the step whose period contains the point; space: the cell that
# contains the point).
#
# The spatial window can instead be a radius in km (`km`): then `km` is in
# the result, `lat` (or x/y) hold its size in grid units and lon is NA (it
# depends on the latitude of each point, see lon_halfwidth()). `km` and
# lat/lon (x/y) cannot be combined; a user-given window replaces the
# dataset default of the other kind. With `sigma_km` (method "gauss") the
# radius defaults to 3 * sigma_km and `sigma_km` is kept in the result.
resolve_tolerance <- function(tolerance, ds, sigma_km = NULL,
                              call = rlang::caller_env()) {
  if (is.null(tolerance)) tolerance <- list()
  if (is.numeric(tolerance) && !is.null(names(tolerance))) {
    tolerance <- as.list(tolerance)
  }
  if (!is.list(tolerance) || (length(tolerance) > 0 &&
                              is.null(names(tolerance)))) {
    cli::cli_abort(c(
      "{.arg tolerance} must be a named list.",
      "i" = "E.g. {.code tolerance = list(lat = 0.25, lon = 0.25, \\
             time = \"5 days\")} or {.code list(km = 10, time = \\
             \"5 days\")}."
    ), call = call)
  }
  axes <- spatial_axes(ds)
  allowed <- c(axes, "km", "time",
               if ("depth" %in% names(ds[["dims"]])) "depth")
  bad <- setdiff(names(tolerance), allowed)
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "Unknown axis in {.arg tolerance}: {.val {bad}}.",
      "i" = "Dataset {.val {ds$alias}} uses {.val {allowed}}."
    ), call = call)
  }
  if ("km" %in% names(tolerance) && any(axes %in% names(tolerance))) {
    cli::cli_abort(c(
      "{.arg tolerance} gives both {.val km} and {.val {intersect(axes, \\
       names(tolerance))}}.",
      "i" = "Give the spatial window either as a radius in km or as \\
             half-widths in {.val {axes}}."
    ), call = call)
  }
  defaults <- ds[["default_tolerance"]] %||% list()
  user_km <- "km" %in% names(tolerance)
  user_axes <- any(axes %in% names(tolerance))
  use_km <- user_km || (!user_axes && (!is.null(sigma_km) ||
                                         !is.null(defaults[["km"]])))
  if (use_km) defaults[axes] <- NULL else defaults[["km"]] <- NULL
  if (!is.null(sigma_km) && !user_km) {
    defaults[["km"]] <- if (user_axes) NULL else 3 * sigma_km
  }
  out <- list()
  for (ax in setdiff(allowed, if (use_km) axes else "km")) {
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
  if (use_km) {
    # Grid units of the window: degrees (lon per point) or metres.
    if (identical(axes, c("lat", "lon"))) {
      out$lat <- out$km / km_per_degree
      out$lon <- NA_real_
    } else {
      out$x <- out$y <- out$km * 1000
    }
  }
  if (!is.null(sigma_km)) {
    out$sigma_km <- sigma_km
    if (is.null(out$km)) {
      cli::cli_abort(c(
        "{.code method = \"gauss\"} needs the spatial window in km.",
        "i" = "Use {.code tolerance = list(km = ...)} (default \\
               3 * {.arg sigma_km}) instead of {.val {axes}}."
      ), call = call)
    }
  }
  out
}

# Half-width in degrees of longitude of a km window at latitude `lat`.
lon_halfwidth <- function(km, lat) {
  cosl <- cos(lat * pi / 180)
  ifelse(cosl * 180 * km_per_degree <= km, 180,
         pmin(180, km / (km_per_degree * pmax(cosl, 1e-12))))
}

# Spatial half-widths per point in grid units: list(x, y) vectors.
# For a km window on a projected grid the box is measured: the circle of
# radius km around each point (16 points on the sphere) is projected, and
# the box covers it with a 5% margin; projections stretch distances away
# from their latitude of true scale. Cells are then cut to the circle by
# the great-circle distance.
point_halfwidths <- function(tol, lat, projected, lon = NULL, crs = NULL) {
  n <- length(lat)
  if (projected) {
    if (is.null(tol$km) || is.null(lon) || is.null(crs) || n == 0) {
      return(list(x = rep(tol$x, n), y = rep(tol$y, n)))
    }
    return(projected_halfwidths(tol$km, lat, lon, crs))
  }
  if (!is.null(tol$km)) {
    return(list(x = lon_halfwidth(tol$km, lat), y = rep(tol$lat, n)))
  }
  list(x = rep(tol$lon, n), y = rep(tol$lat, n))
}

projected_halfwidths <- function(km, lat, lon, crs) {
  ok <- !is.na(lat) & !is.na(lon)
  hx <- hy <- rep(km * 1000, length(lat))
  if (!any(ok) || km == 0) return(list(x = hx, y = hy))
  bearing <- seq(0, 2 * pi, length.out = 17)[-17]
  k <- which(ok)
  circ <- destination_points(rep(lat[k], each = 16), rep(lon[k], each = 16),
                             rep(bearing, length(k)), km)
  cxy <- project_points(circ$lon, circ$lat, crs)
  pxy <- project_points(lon[k], lat[k], crs)
  dx <- abs(cxy$x - rep(pxy$x, each = 16))
  dy <- abs(cxy$y - rep(pxy$y, each = 16))
  grp <- rep(seq_along(k), each = 16)
  hx[k] <- 1.05 * pmax(tapply(dx, grp, max), km * 1000)
  hy[k] <- 1.05 * pmax(tapply(dy, grp, max), km * 1000)
  list(x = hx, y = hy)
}

# Points at distance `km` from (lat, lon) in direction `bearing` (radians)
# on the sphere of radius 6371 km.
destination_points <- function(lat, lon, bearing, km) {
  rad <- pi / 180
  a <- km / 6371
  p1 <- lat * rad
  l1 <- lon * rad
  p2 <- asin(sin(p1) * cos(a) + cos(p1) * sin(a) * cos(bearing))
  l2 <- l1 + atan2(sin(bearing) * sin(a) * cos(p1),
                   cos(a) - sin(p1) * sin(p2))
  list(lat = p2 / rad, lon = lon_to_180(l2 / rad))
}

check_sigma <- function(sigma_km, method, call = rlang::caller_env()) {
  if (method == "gauss") {
    if (is.null(sigma_km) || !is.numeric(sigma_km) ||
        length(sigma_km) != 1 || is.na(sigma_km) || sigma_km <= 0) {
      cli::cli_abort(c(
        "{.code method = \"gauss\"} needs {.arg sigma_km}, a positive \\
         number (km).",
        "i" = "E.g. {.code method = \"gauss\", sigma_km = 10}."
      ), call = call)
    }
    return(as.numeric(sigma_km))
  }
  if (!is.null(sigma_km)) {
    cli::cli_abort("{.arg sigma_km} is only used with \\
                    {.code method = \"gauss\"}.", call = call)
  }
  NULL
}

# The truncated Gaussian keeps ~99% of its weight within 3 sigma (in 2-D
# 1 - exp(-4.5)).
warn_short_window <- function(km, sigma_km) {
  if (km < 3 * sigma_km - 1e-9) {
    cli::cli_warn(c(
      "The window ({km} km) is shorter than 3 * {.arg sigma_km} \\
       ({3 * sigma_km} km): the Gaussian is cut noticeably.",
      "i" = "Leave {.code tolerance$km} out for the default \\
             3 * {.arg sigma_km}."
    ))
  }
  invisible()
}

# Gaussian weights of distances `d` (km).
gauss_weight <- function(d, sigma_km) exp(-d^2 / (2 * sigma_km^2))

# "lat"/"lon" for geographic grids, "x"/"y" for projected grids.
spatial_axes <- function(ds) {
  dims <- names(ds[["dims"]])
  if (all(c("lat", "lon") %in% dims)) c("lat", "lon") else c("x", "y")
}
