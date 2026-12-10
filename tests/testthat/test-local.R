# Local source: catalog from file names / time axis and cropping.

local_test_ds <- function(dir, ...) {
  local_dataset("TEST_LOCAL", path = dir, variables = "sst", ...)
}

test_that("8-day file names give half-open periods", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, c("2011-07-04", "2011-07-12", "2011-06-26"))
  cat <- list_times(local_test_ds(dir))
  expect_equal(nrow(cat), 3)
  expect_equal(format(cat$time_start, "%Y-%m-%d"),
               c("2011-06-26", "2011-07-04", "2011-07-12"))
  expect_equal(format(cat$time_end, "%Y-%m-%d"),
               c("2011-07-04", "2011-07-12", "2011-07-20"))
  expect_equal(format(cat$time_center, "%Y-%m-%d %H"),
               c("2011-06-30 00", "2011-07-08 00", "2011-07-16 00"))
  expect_true(all(is.na(cat$layer)))
  expect_true(all(is.na(cat$url)))
  expect_match(cat$file_id[1], "^TEST\\.20110626_20110703")
})

test_that("monthly periods follow the calendar (incl. leap years)", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, c("2012-02-01", "2011-02-01", "2011-12-01"),
                 period = "1 month", tag = "MO")
  cat <- list_times(local_test_ds(dir))
  expect_equal(format(cat$time_end, "%Y-%m-%d"),
               c("2011-03-01", "2012-01-01", "2012-03-01"))
  expect_equal(as.numeric(difftime(cat$time_end, cat$time_start,
                                   units = "days")), c(28, 31, 29))
})

test_that("one-date file names use the dataset period", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, c("2020-07-01", "2020-07-02"), period = "1 day",
                 one_date = TRUE)
  expect_error(list_times(local_test_ds(dir)), "period")
  cat <- list_times(local_test_ds(dir, period = "1 day"))
  expect_equal(format(cat$time_end, "%Y-%m-%d"),
               c("2020-07-02", "2020-07-03"))
})

test_that("time axis inside one file gives one row per layer", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "cube.nc")
  make_test_cube(f, c("2020-07-01", "2020-07-09", "2020-07-17"))
  ds <- local_test_ds(dir, period = "8 days",
                      catalog = list(type = "local", time_from = "axis"))
  cat <- list_times(ds)
  expect_equal(cat$layer, 1:3)
  expect_equal(cat$file_id, paste0("cube.nc#", 1:3))
  expect_equal(format(cat$time_start, "%Y-%m-%d"),
               c("2020-07-01", "2020-07-09", "2020-07-17"))
  expect_equal(format(cat$time_end[3], "%Y-%m-%d"), "2020-07-25")

  g <- fetch_grid(ds, cat[2, ], c(lon_min = 0, lon_max = 1,
                                  lat_min = 79, lat_max = 80))
  tab <- cell_table(g$pieces[[1]])
  expect_equal(tab$value,
               grid_fun(tab$lat, tab$lon, day_number("2020-07-09")),
               tolerance = 1e-6)
})

test_that("files without dates or time axis give clear errors", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2020-07-01")
  file.rename(list.files(dir, full.names = TRUE), file.path(dir, "nodate.nc"))
  expect_error(list_times(local_test_ds(dir)), "Could not find a date")
  ds <- local_test_ds(dir, period = "1 day",
                      catalog = list(type = "local", time_from = "axis"))
  expect_error(list_times(ds), "no time axis")
  expect_error(list_times(local_test_ds(file.path(dir, "missing"))),
               "does not exist")
  expect_warning(cat <- list_times(local_test_ds(withr::local_tempdir())),
                 "No files")
  expect_equal(nrow(cat), 0)
})

test_that("time_range keeps steps whose period overlaps it", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, c("2011-07-04", "2011-07-12", "2011-07-20"))
  ds <- local_test_ds(dir)
  # 07-12 is the exclusive end of the first period: first step excluded.
  cat <- list_times(ds, c("2011-07-12", "2011-07-12"))
  expect_equal(format(cat$time_start, "%Y-%m-%d"), "2011-07-12")
  cat <- list_times(ds, c("2011-07-11 23:00", "2011-07-20"))
  expect_equal(nrow(cat), 3)
  expect_equal(nrow(list_times(ds, c("2012-01-01", "2012-02-01"))), 0)
  expect_error(list_times(ds, c("2011-08-01", "2011-07-01")), "increasing")
})

test_that("fetch_grid() crops with known values and keeps NA cells", {
  dir <- withr::local_tempdir()
  na <- data.frame(lat = 79.25, lon = 0.25)
  make_test_grid(dir, "2011-07-04", na = na)
  ds <- local_test_ds(dir)
  step <- list_times(ds)
  g <- fetch_grid(ds, step, c(lon_min = 0.1, lon_max = 0.9,
                              lat_min = 79.1, lat_max = 79.9))
  expect_s3_class(g, "dd_grid")
  expect_length(g$pieces, 1)
  tab <- cell_table(g$pieces[[1]])
  # snap = "out": all cells touching the window are kept.
  expect_setequal(unique(tab$lon), c(0.25, 0.75))
  expect_setequal(unique(tab$lat), c(79.25, 79.75))
  ok <- !(tab$lat == 79.25 & tab$lon == 0.25)
  # NetCDF stores float32: compare with a matching tolerance.
  expect_equal(tab$value[ok],
               grid_fun(tab$lat, tab$lon, day_number("2011-07-04"))[ok],
               tolerance = 1e-6)
  expect_true(is.na(tab$value[!ok]))
  # Window outside the grid gives no pieces.
  g0 <- fetch_grid(ds, step, c(lon_min = 50, lon_max = 51,
                               lat_min = 79, lat_max = 80))
  expect_length(g0$pieces, 0)
})

test_that("window across 0 degrees on a 0-360 grid comes in two pieces", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2011-07-04", lon = seq(0.5, 359.5, by = 1),
                 lat = seq(78.5, 80.5, by = 1), value_lon = lon_to_180)
  ds <- local_test_ds(dir, lon_range = c(0, 360))
  g <- fetch_grid(ds, list_times(ds), c(lon_min = -2.2, lon_max = 1.5,
                                        lat_min = 79.2, lat_max = 79.8))
  expect_length(g$pieces, 2)
  tab <- do.call(rbind, lapply(g$pieces, cell_table))
  expect_setequal(lon_to_180(tab$lon), c(-2.5, -1.5, -0.5, 0.5, 1.5))
  expect_equal(tab$value,
               grid_fun(tab$lat, lon_to_180(tab$lon),
                        day_number("2011-07-04")),
               tolerance = 1e-6)
})

test_that("window across 180 degrees on a -180..180 grid is split", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2011-07-04", lon = seq(-179.5, 179.5, by = 1),
                 lat = seq(10.5, 12.5, by = 1))
  ds <- local_test_ds(dir)
  g <- fetch_grid(ds, list_times(ds), c(lon_min = 178.2, lon_max = -178.8,
                                        lat_min = 11, lat_max = 12))
  expect_length(g$pieces, 2)
  lons <- unlist(lapply(g$pieces, function(p) cell_table(p)$lon))
  expect_setequal(unique(lons), c(178.5, 179.5, -179.5, -178.5))
})

test_that("projected grids are cropped in grid units", {
  dir <- withr::local_tempdir()
  ds <- local_test_ds(dir, crs = "EPSG:3413",
                      dims = list(x = "x", y = "y", time = "time"))
  r <- grid_raster(seq(-487500, 487500, by = 25000),
                   seq(-487500, 487500, by = 25000),
                   function(y, x) x + y, crs = "EPSG:3413")
  names(r) <- "sst"
  # GDAL warns that easting/northing are not lon/lat axes; expected here.
  path <- file.path(dir, "ICE.20200701_20200701.nc")
  suppressWarnings(terra::writeCDF(r, path,
                                   varname = "sst", overwrite = TRUE))
  g <- fetch_grid(ds, list_times(ds), c(x_min = 0, x_max = 50000,
                                        y_min = -50000, y_max = 0))
  tab <- cell_table(g$pieces[[1]])
  expect_setequal(unique(tab$lon), c(12500, 37500))
  expect_setequal(unique(tab$lat), c(-37500, -12500))
  expect_equal(tab$value, tab$lon + tab$lat, tolerance = 1e-6)
})

test_that("projected axes in km are converted to metres (xy_units: km)", {
  dir <- withr::local_tempdir()
  km <- seq(-487.5, 487.5, by = 25)
  r <- grid_raster(km, km, function(y, x) x + y, crs = "EPSG:6931")
  names(r) <- "sit"
  path <- file.path(dir, "SIT.20200701_20200701.nc")
  suppressWarnings(terra::writeCDF(r, path, varname = "sit",
                                   overwrite = TRUE))
  ds <- local_dataset("TEST_KM", path = dir, variables = "sit",
                      crs = "EPSG:6931", xy_units = "km",
                      dims = list(x = "x", y = "y", time = "time"))
  g <- fetch_grid(ds, list_times(ds), c(x_min = 0, x_max = 50000,
                                        y_min = -50000, y_max = 0))
  tab <- cell_table(g$pieces[[1]])
  expect_setequal(unique(tab$lon), c(12500, 37500))
  expect_equal(tab$value, (tab$lon + tab$lat) / 1000, tolerance = 1e-6)
  # Metres stay metres.
  m <- terra::rast(terra::ext(-5e6, 5e6, -5e6, 5e6), ncols = 4, nrows = 4)
  expect_equal(as.vector(terra::ext(xy_to_metres(m, ds))),
               as.vector(terra::ext(m)))
  expect_match(paste(validate_dataset("X", list(
    source = "local", path = ".", variables = "a", xy_units = "mm",
    dims = list(x = "x", y = "y", time = "t"), crs = "EPSG:6931"
  )), collapse = " "), "xy_units")
})

test_that("fetch_grid() validates its inputs", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2011-07-04")
  ds <- local_test_ds(dir)
  step <- list_times(ds)
  bb <- c(lon_min = 0, lon_max = 1, lat_min = 79, lat_max = 80)
  expect_error(fetch_grid(list(), step, bb), "get_dataset")
  expect_error(fetch_grid(ds, rbind(step, step), bb), "one row")
  expect_error(fetch_grid(ds, step, bb, vars = "chl"), "Unknown variable")
  expect_error(fetch_grid(ds, step, c(1, 2, 3, 4)), "named numeric")
  # Names in any order are accepted.
  expect_no_error(fetch_grid(ds, step, bb[c(3, 1, 4, 2)]))
  expect_error(fetch_grid(ds, step, c(lon_min = 0, lon_max = 1,
                                      lat_min = 80, lat_max = 79)),
               "lat_min")
  ds_bad <- ds
  ds_bad$variables <- c("sst", "nothere")
  expect_error(fetch_grid(ds_bad, step, bb, vars = "nothere"), "not found")
})

test_that("real MODIS chlorophyll files: catalog and values", {
  dir <- system.file("extdata", "modis", package = "satjoin")
  ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
  cat <- list_times(ds)
  expect_equal(format(cat$time_start, "%Y-%m-%d"),
               c("2011-07-01", "2011-08-01"))
  expect_equal(format(cat$time_end, "%Y-%m-%d"),
               c("2011-08-01", "2011-09-01"))
  g <- fetch_grid(ds, cat[1, ], c(lon_min = -10, lon_max = 15,
                                  lat_min = 78, lat_max = 81))
  r <- g$pieces[[1]]
  expect_equal(dim(r)[1:2], c(72, 600))
  v <- terra::values(r)[, 1]
  ok <- v[!is.na(v)]
  expect_true(length(ok) > 0)
  expect_true(all(ok > 0 & ok < 100))
})

test_that("terra reads MODIS L3m exactly like ncdf4", {
  skip_if_not_installed("ncdf4")
  f <- list.files(system.file("extdata", "modis", package = "satjoin"),
                  full.names = TRUE)[1]
  r <- open_layer(f, "chlor_a")
  nc <- ncdf4::nc_open(f)
  on.exit(ncdf4::nc_close(nc))
  lat <- as.vector(ncdf4::ncvar_get(nc, "lat"))
  lon <- as.vector(ncdf4::ncvar_get(nc, "lon"))
  z <- ncdf4::ncvar_get(nc, "chlor_a") # [lon, lat]
  set.seed(42)
  pts <- cbind(runif(300, min(lon), max(lon)), runif(300, min(lat), max(lat)))
  cells <- terra::cellFromXY(r, pts)
  v_terra <- terra::values(r)[cells, 1]
  xy <- terra::xyFromCell(r, cells)
  il <- vapply(pts[, 1], function(x) which.min(abs(lon - x)), integer(1))
  ia <- vapply(pts[, 2], function(y) which.min(abs(lat - y)), integer(1))
  v_nc <- z[cbind(il, ia)]
  expect_equal(is.na(v_terra), is.na(v_nc))
  expect_equal(v_terra[!is.na(v_terra)], v_nc[!is.na(v_nc)],
               tolerance = 1e-6)
  # Cell centres agree to float32 precision (~1e-5 degrees).
  expect_lt(max(abs(xy[, 1] - lon[il])), 1e-4)
  expect_lt(max(abs(xy[, 2] - lat[ia])), 1e-4)
})

test_that("real MODIS SST file: value and quality layers together", {
  dir <- test_path("fixtures", "modis_sst")
  ds <- local_dataset("SST_LOCAL", path = dir,
                      variables = c("sst", "qual_sst"))
  cat <- list_times(ds)
  expect_equal(format(cat$time_end, "%Y-%m-%d"), "2009-03-01")
  g <- fetch_grid(ds, cat, c(lon_min = -10, lon_max = 15,
                             lat_min = 78, lat_max = 81))
  r <- g$pieces[[1]]
  expect_equal(names(r), c("sst", "qual_sst"))
  sst <- terra::values(r[["sst"]])[, 1]
  q <- terra::values(r[["qual_sst"]])[, 1]
  expect_true(all(sst[!is.na(sst)] > -2 & sst[!is.na(sst)] < 10))
  expect_true(all(q[!is.na(q)] %in% 0:5))
})

test_that("add_period() handles days, weeks, months and years", {
  t <- as.POSIXct(c("2011-01-31", "2012-02-29"), tz = "UTC")
  expect_equal(format(add_period(t, list(n = 1, unit = "day"))),
               c("2011-02-01", "2012-03-01"))
  expect_equal(format(add_period(t[1], list(n = 2, unit = "week"))),
               "2011-02-14")
  expect_equal(format(add_period(as.POSIXct("2011-07-01", tz = "UTC"),
                                 list(n = 1, unit = "month"))), "2011-08-01")
  expect_equal(format(add_period(t[2], list(n = 1, unit = "year"))),
               "2013-03-01")
  expect_error(add_period(t, list(n = 1.5, unit = "month")), "whole")
  expect_error(add_period(t[1], list(n = 1, unit = "month")), "1st")
})

test_that("multi-layer file read as one step gives a clear error", {
  dir <- withr::local_tempdir()
  make_test_cube(file.path(dir, "TEST.20200701_20200708.nc"),
                 c("2020-07-01", "2020-07-02"))
  ds <- local_test_ds(dir)
  step <- list_times(ds)
  expect_error(fetch_grid(ds, step, c(lon_min = 0, lon_max = 1,
                                      lat_min = 79, lat_max = 80)),
               "time_from: axis")
})

test_that("lon_range from the registry decides the grid convention", {
  # Regional 0-360 grid that lies entirely below 180 degrees east:
  # 170..180, a window at -175..-170 (= 185..190) must not hit it.
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2011-07-04", lon = seq(170.5, 179.5, by = 1),
                 lat = seq(10.5, 12.5, by = 1))
  ds360 <- local_test_ds(dir, lon_range = c(0, 360))
  step <- list_times(ds360)
  g <- fetch_grid(ds360, step, c(lon_min = 172, lon_max = 174,
                                 lat_min = 11, lat_max = 12))
  expect_setequal(unique(cell_table(g$pieces[[1]])$lon), c(172.5, 173.5))
  g2 <- fetch_grid(ds360, step, c(lon_min = -175, lon_max = -170,
                                  lat_min = 11, lat_max = 12))
  expect_length(g2$pieces, 0)
  # Same window through 180 on a 0-360 grid: one piece 179..181 is
  # clipped to the grid.
  g3 <- fetch_grid(ds360, step, c(lon_min = 178.2, lon_max = -178,
                                  lat_min = 11, lat_max = 12))
  expect_length(g3$pieces, 1)
  expect_setequal(unique(cell_table(g3$pieces[[1]])$lon), c(178.5, 179.5))
})

test_that("default date regex ignores longer digit runs", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2011-07-04")
  f <- list.files(dir, full.names = TRUE)
  file.rename(f, file.path(dir, paste0("ID123456789.", basename(f))))
  cat <- list_times(local_test_ds(dir))
  expect_equal(format(cat$time_start, "%Y-%m-%d"), "2011-07-04")
})

test_that("recursive listing uses relative paths as unique file ids", {
  dir <- withr::local_tempdir()
  make_test_grid(file.path(dir, "a"), "2011-07-04")
  make_test_grid(file.path(dir, "b"), "2011-07-12", prefix = "TEST")
  file.rename(list.files(file.path(dir, "b"), full.names = TRUE),
              file.path(dir, "b",
                        basename(list.files(file.path(dir, "a")))))
  ds <- local_test_ds(dir, catalog = list(type = "local", recursive = TRUE))
  cat <- list_times(ds)
  expect_equal(nrow(cat), 2)
  expect_false(anyDuplicated(cat$file_id) > 0)
  expect_true(all(grepl("^[ab]/TEST", cat$file_id)))
})

test_that("zero-size windows still return the cell containing the point", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2011-07-04")
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  g <- fetch_grid(ds, list_times(ds), c(lon_min = 0.3, lon_max = 0.3,
                                        lat_min = 79.6, lat_max = 79.6))
  tab <- cell_table(g$pieces[[1]])
  expect_equal(nrow(tab), 1)
  expect_equal(c(tab$lon, tab$lat), c(0.25, 79.75))
})
