# Coordinate helpers: longitude conventions, dateline-aware windows,
# projection of points to and from projected grids, distances.

#' Convert longitude conventions
#'
#' @section Syntax:
#' ```
#' lon180 <- lon_to_180(lon)
#' lon360 <- lon_to_360(lon)
#' ```
#'
#' @description
#' `lon180 <- lon_to_180(lon)` maps longitudes to `[-180, 180)`, the
#' convention used inside the package.
#'
#' `lon360 <- lon_to_360(lon)` maps longitudes to `[0, 360)`, as needed for
#' datasets with `lon_range: [0, 360]`.
#'
#' `NA` stays `NA`.
#'
#' @param lon Numeric vector of longitudes in degrees.
#' @return Numeric vector of the same length.
#' @export
#' @examples
#' # Station longitudes west of Greenwich, as a 0-360 dataset expects them.
#' lon <- c(-5.5, -2, 4)
#' lon360 <- lon_to_360(lon)
#' lon360
#' # ...and back.
#' lon_to_180(lon360)
lon_to_180 <- function(lon) {
  check_numeric(lon)
  ((lon + 180) %% 360) - 180
}

#' @rdname lon_to_180
#' @export
lon_to_360 <- function(lon) {
  check_numeric(lon)
  lon %% 360
}

# Convert longitudes to the convention of a dataset, given its `lon_range`
# (c(-180, 180) or c(0, 360)); NULL means -180..180.
lon_to_dataset <- function(lon, lon_range = NULL) {
  if (!is.null(lon_range) && identical(as.numeric(lon_range), c(0, 360))) {
    lon_to_360(lon)
  } else {
    lon_to_180(lon)
  }
}

# Signed shortest difference b - a in degrees, in (-180, 180].
lon_diff <- function(a, b) {
  d <- (b - a) %% 360
  ifelse(d > 180, d - 360, d)
}

# TRUE where lon lies in the window [lo, hi] going eastwards from lo to hi.
# Works across the dateline: lon_between(179.5, 179, -179) is TRUE.
# Vectorised over lon, lo and hi.
lon_between <- function(lon, lo, hi) {
  width <- (hi - lo) %% 360
  res <- ((lon - lo) %% 360) <= width
  full <- rep_len((hi - lo) >= 360, length(res))
  res[full & !is.na(lon)] <- TRUE
  res
}

# Longitude window of +-half_width around lon, in [-180, 180) convention.
# Returns c(lo, hi); lo > hi means the window crosses the dateline.
lon_window <- function(lon, half_width) {
  if (half_width >= 180) return(c(-180, 180))
  c(wrap_lon(lon - half_width), wrap_lon(lon + half_width))
}

# Wrap longitudes into [-180, 180], keeping +180 as 180 (unlike
# lon_to_180(), which maps 180 to -180). Used for window edges so that a
# window ending exactly at 180 does not look like it crosses the dateline.
wrap_lon <- function(x) {
  ifelse(x > 180, x - 360, ifelse(x < -180, x + 360, x))
}

#' Project points to and from a grid CRS
#'
#' @section Syntax:
#' ```
#' xy <- project_points(lon, lat, crs)
#' ll <- unproject_points(x, y, crs)
#' ```
#'
#' @description
#' `xy <- project_points(lon, lat, crs)` converts longitude/latitude (WGS84)
#' to the coordinates of a projected grid, e.g. the polar stereographic sea
#' ice grids (`"EPSG:3413"`, `"EPSG:3411"`).
#'
#' `ll <- unproject_points(x, y, crs)` converts grid coordinates back to
#' longitude/latitude.
#'
#' `NA` input gives `NA` output.
#'
#' @param lon,lat Numeric vectors of equal length (degrees).
#' @param x,y Numeric vectors of equal length (grid units, usually metres).
#' @param crs CRS of the grid as accepted by PROJ, e.g. `"EPSG:3413"`.
#' @return A data frame with columns `x`, `y` (or `lon`, `lat`).
#' @export
#' @examples
#' # Fram Strait stations on the NSIDC polar stereographic grid.
#' xy <- project_points(lon = c(-2.5, 4.25), lat = c(79, 78.75),
#'                      crs = "EPSG:3413")
#' xy
#' # Distance between the two stations on the grid, in km.
#' sqrt(diff(xy$x)^2 + diff(xy$y)^2) / 1000
#' ll <- unproject_points(xy$x, xy$y, "EPSG:3413")
#' ll
project_points <- function(lon, lat, crs) {
  out <- transform_points(lon, lat, from = "EPSG:4326", to = crs)
  data.frame(x = out[, 1], y = out[, 2])
}

#' @rdname project_points
#' @export
unproject_points <- function(x, y, crs) {
  out <- transform_points(x, y, from = crs, to = "EPSG:4326",
                          arg_a = "x", arg_b = "y")
  data.frame(lon = out[, 1], lat = out[, 2])
}

transform_points <- function(a, b, from, to, arg_a = "lon", arg_b = "lat",
                             call = rlang::caller_env()) {
  check_numeric(a, arg = arg_a, call = call)
  check_numeric(b, arg = arg_b, call = call)
  if (length(a) != length(b)) {
    cli::cli_abort("Coordinate vectors must have the same length.",
                   call = call)
  }
  if (!rlang::is_string(from) || !rlang::is_string(to)) {
    cli::cli_abort("{.arg crs} must be a single string.", call = call)
  }
  out <- matrix(NA_real_, nrow = length(a), ncol = 2)
  ok <- !is.na(a) & !is.na(b)
  if (any(ok)) {
    res <- tryCatch(
      sf::sf_project(from = from, to = to, pts = cbind(a[ok], b[ok]),
                     keep = TRUE, warn = FALSE),
      error = function(e) {
        cli::cli_abort(
          c("Could not transform coordinates from {.val {from}} to \\
             {.val {to}}.",
            "x" = conditionMessage(e)),
          call = call
        )
      }
    )
    res[!is.finite(res)] <- NA_real_
    out[ok, ] <- res
  }
  out
}

# Great-circle distance in km (haversine, mean Earth radius 6371 km).
haversine_km <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180
  dlat <- (lat2 - lat1) * rad
  dlon <- (lon2 - lon1) * rad
  a <- sin(dlat / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(dlon / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

check_numeric <- function(x, arg = rlang::caller_arg(x),
                          call = rlang::caller_env()) {
  if (!is.numeric(x)) {
    cli::cli_abort("{.arg {arg}} must be numeric.", call = call)
  }
  invisible(x)
}
