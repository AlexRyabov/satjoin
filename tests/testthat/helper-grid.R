# Synthetic gridded test data with values known analytically.

# Default value: depends on lat, lon and day number since 2000-01-01, so the
# expected value of any cell and any time step can be computed exactly.
grid_fun <- function(lat, lon, day) lat + 10 * lon + 0.1 * day

day_number <- function(date) as.numeric(as.Date(date) - as.Date("2000-01-01"))

# Build a SpatRaster with cell centres `lon` x `lat`.
grid_raster <- function(lon, lat, value, crs = "EPSG:4326") {
  dx <- unique(round(diff(lon), 10))
  dy <- unique(round(diff(lat), 10))
  stopifnot(length(dx) == 1, length(dy) == 1)
  r <- terra::rast(
    nrows = length(lat), ncols = length(lon),
    xmin = min(lon) - dx / 2, xmax = max(lon) + dx / 2,
    ymin = min(lat) - dy / 2, ymax = max(lat) + dy / 2,
    crs = crs
  )
  # terra fills row by row from the top (largest lat).
  g <- expand.grid(lon = lon, lat = rev(lat))
  terra::values(r) <- value(g$lat, g$lon)
  r
}

# Write one NetCDF file per time step into `dir`, named like NASA L3m files:
# <prefix>.<YYYYMMDD>_<YYYYMMDD>.L3m.<tag>.<var>.nc (end date inclusive).
# `period` is "1 day", "8 days", "1 month" ... `na` is a data frame of
# lat/lon cell centres set to NA. `value_lon` maps grid lon to the lon used
# in `fun` (e.g. lon_to_180 for 0-360 grids).
make_test_grid <- function(dir, starts, period = "8 days",
                           lon = seq(-9.75, 9.75, by = 0.5),
                           lat = seq(75.25, 81.75, by = 0.5),
                           var = "sst", fun = grid_fun, na = NULL,
                           value_lon = identity, prefix = "TEST",
                           tag = "8D", one_date = FALSE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  per <- parse_period(period)
  paths <- character()
  for (s in as.character(starts)) {
    start <- as.POSIXct(s, tz = "UTC")
    end_excl <- add_period(start, per)
    last_day <- format(end_excl - 86400, "%Y%m%d")
    day <- day_number(s)
    r <- grid_raster(lon, lat, function(la, lo) {
      v <- fun(la, value_lon(lo), day)
      if (!is.null(na)) {
        hit <- paste(la, lo) %in% paste(na$lat, na$lon)
        v[hit] <- NA
      }
      v
    })
    names(r) <- var
    stamp <- format(start, "%Y%m%d")
    name <- if (one_date) {
      sprintf("%s.%s.L3m.%s.%s.nc", prefix, stamp, tag, var)
    } else {
      sprintf("%s.%s_%s.L3m.%s.%s.nc", prefix, stamp, last_day, tag, var)
    }
    path <- file.path(dir, name)
    terra::writeCDF(r, path, varname = var, overwrite = TRUE)
    paths <- c(paths, path)
  }
  invisible(paths)
}

# One NetCDF file with a time axis (one layer per start date).
make_test_cube <- function(path, starts, lon = seq(-9.75, 9.75, by = 0.5),
                           lat = seq(75.25, 81.75, by = 0.5), var = "sst",
                           fun = grid_fun) {
  layers <- lapply(as.character(starts), function(s) {
    grid_raster(lon, lat, function(la, lo) fun(la, lo, day_number(s)))
  })
  r <- terra::rast(layers)
  terra::time(r) <- as.POSIXct(as.character(starts), tz = "UTC")
  terra::writeCDF(r, path, varname = var, overwrite = TRUE)
  invisible(path)
}

# Values of all cells of a SpatRaster with their centre coordinates.
cell_table <- function(r) {
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  data.frame(lon = xy[, 1], lat = xy[, 2], value = terra::values(r)[, 1])
}

utc <- function(x) as.POSIXct(x, tz = "UTC")

# A dd_grid of one in-memory raster (no file), for match tests.
memory_grid <- function(r, vars = names(r), depth = NA_real_,
                        start = "2020-07-01", days = 8, alias = "MEM") {
  s <- utc(start)
  step <- catalog_rows(s, s + days * 86400, "memory.nc")
  new_grid(list(r), step, alias, vars,
           if (length(depth) == length(vars)) depth else
             rep(NA_real_, length(vars)))
}

# Dataset definition for in-memory grids.
memory_ds <- function(variables = "sst", ...) {
  new_dataset("MEM", list(source = "local", path = ".",
                          variables = variables,
                          dims = list(lat = "lat", lon = "lon",
                                      time = "time"), ...))
}

std_grid <- function(day = day_number("2020-07-01"), fun = grid_fun,
                     lon = seq(-9.75, 9.75, by = 0.5),
                     lat = seq(75.25, 81.75, by = 0.5)) {
  r <- grid_raster(lon, lat, function(la, lo) fun(la, lo, day))
  names(r) <- "sst"
  r
}

pts <- function(lat, lon, time = "2020-07-03", ...) {
  tibble::tibble(point_id = seq_along(lat), lat = lat, lon = lon,
                 time = utc(time), ...)
}

local_add_setup <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  starts <- c("2020-07-01", "2020-07-09", "2020-07-17")
  paths <- make_test_grid(dir, starts)
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst",
                      valid_range = c(0, 840))
  meta <- data.frame(
    id = c("a", "b", "b2", "c", "bad", "d"),
    Lat = c(79.25, 78.75, 78.75, 77.25, NA, 80.25),
    Lon = c(2.25, -1.25, -1.25, 0.25, 1, 5.25),
    Date = c("2020-07-03", "2020-07-12", "2020-07-12", "2019-01-01",
             "2020-07-03", "2020-07-20"),
    stringsAsFactors = FALSE
  )
  list(dir = dir, paths = paths, ds = ds, meta = meta,
       by = c(lat = "Lat", lon = "Lon", time = "Date"),
       days = day_number(starts))
}
