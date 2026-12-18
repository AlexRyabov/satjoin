# Matching points to grids (match_points) and assembling several files
# (extract_values). Grids are synthetic with values known analytically:
# grid_fun(lat, lon, day) = lat + 10 * lon + 0.1 * day.

day0 <- day_number("2020-07-01")

test_that("closest with zero tolerance takes the cell containing the point", {
  g <- memory_grid(std_grid())
  m <- match_points(pts(c(79.1, 76.6), c(2.2, -8.9)), g, memory_ds())
  expect_equal(m$sat_lat, c(79.25, 76.75))
  expect_equal(m$sat_lon, c(2.25, -8.75))
  expect_equal(m$value, grid_fun(m$sat_lat, m$sat_lon, day0))
  expect_equal(m$n_cells, c(1L, 1L))
  expect_equal(m$status, c("ok", "ok"))
  expect_equal(m$dist_km, haversine_km(m$meta_lat, m$meta_lon, m$sat_lat,
                                       m$sat_lon))
  expect_equal(m$dlat, m$sat_lat - m$meta_lat)
  expect_equal(m$dt_days, c(0, 0))
  expect_equal(m$file_id, c("memory.nc", "memory.nc"))
})

test_that("mean and median over a window equal the centre value", {
  g <- memory_grid(std_grid())
  p <- pts(79.25, 2.25)
  ds <- memory_ds()
  m <- match_points(p, g, ds, list(lat = 0.5, lon = 0.5), "mean")
  expect_equal(m$n_cells, 9L)
  expect_equal(m$value, grid_fun(79.25, 2.25, day0))
  expect_equal(c(m$sat_lat, m$sat_lon), c(79.25, 2.25))
  md <- match_points(p, g, ds, list(lat = 0.5, lon = 0.5), "median")
  expect_equal(md$value, m$value)
  # Window edges: a centre exactly on the edge is inside, just beyond is not.
  m1 <- match_points(p, g, ds, list(lat = 0.49, lon = 0.49), "mean")
  expect_equal(m1$n_cells, 1L)
  m2 <- match_points(p, g, ds, list(lat = 0.5, lon = 0), "mean")
  expect_equal(m2$n_cells, 3L)
  m3 <- match_points(p, g, ds, list(lat = 1, lon = 0.5), "mean")
  expect_equal(m3$n_cells, 15L)
  expect_equal(m3$value, grid_fun(79.25, 2.25, day0))
})

test_that("dataset default tolerance is used when none is given", {
  g <- memory_grid(std_grid())
  ds <- memory_ds(default_tolerance = list(lat = 0.5, lon = 0.5))
  m <- match_points(pts(79.25, 2.25), g, ds, method = "mean")
  expect_equal(m$n_cells, 9L)
})

test_that("points outside the grid get out_of_grid", {
  g <- memory_grid(std_grid())
  ds <- memory_ds()
  m <- match_points(pts(c(60, 82.1, 82.1), c(0, 2.25, 2.25)), g, ds,
                    list(lat = 0.5, lon = 0))
  expect_equal(m$status, c("out_of_grid", "ok", "ok"))
  expect_true(is.na(m$value[1]))
  expect_equal(m$n_cells[1], 0L)
  expect_equal(m$sat_lat[2], 81.75)
  m0 <- match_points(pts(82.1, 2.25), g, ds)
  expect_equal(m0$status, "out_of_grid")
})

test_that("empty cells: all_na, nearest valid neighbour, mean without NA", {
  na <- data.frame(lat = 79.25, lon = 2.25)
  r <- std_grid(fun = function(la, lo, d) {
    v <- grid_fun(la, lo, d)
    v[la == 79.25 & lo == 2.25] <- NA
    v
  })
  g <- memory_grid(r)
  ds <- memory_ds()
  p <- pts(79.25, 2.25)
  m0 <- match_points(p, g, ds)
  expect_equal(m0$status, "all_na")
  expect_equal(c(m0$n_cells, m0$n_na), c(1L, 1L))
  expect_true(is.na(m0$value))
  m1 <- match_points(p, g, ds, list(lat = 0.5, lon = 0.5))
  expect_equal(m1$status, "ok")
  # At 79 N half a degree of longitude is much shorter than of latitude.
  expect_equal(m1$dlat, 0)
  expect_equal(abs(m1$dlon), 0.5)
  expect_equal(m1$value, grid_fun(m1$sat_lat, m1$sat_lon, day0))
  mm <- match_points(p, g, ds, list(lat = 0.5, lon = 0.5), "mean")
  expect_equal(c(mm$n_cells, mm$n_na), c(9L, 1L))
  expect_equal(mm$value, grid_fun(79.25, 2.25, day0))
})

test_that("window across 0 degrees on a 0-360 grid uses both pieces", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2020-07-01", lon = seq(0.25, 359.75, by = 0.5),
                 lat = seq(78.25, 80.75, by = 0.5), value_lon = lon_to_180)
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst",
                      lon_range = c(0, 360))
  p <- pts(79.25, -0.25)
  tol <- list(lat = 0, lon = 0.5)
  plan <- plan_requests(p, list_times(ds), ds, tol, "mean")
  ex <- extract_values(plan, p, ds)
  expect_equal(ex$values$n_cells, 3L)
  expect_equal(ex$values$value, grid_fun(79.25, -0.25, day0),
               tolerance = 1e-6)
  expect_equal(ex$match$sat_lon, -0.25)
  # Closest on the 0-360 grid reports longitudes in -180..180.
  plan <- plan_requests(pts(79.25, -0.3), list_times(ds), ds)
  ex <- extract_values(plan, pts(79.25, -0.3), ds)
  expect_equal(ex$match$sat_lon, -0.25)
})

test_that("projected grids are matched in grid units", {
  crs <- "EPSG:3413"
  x <- seq(-487500, 487500, by = 25000)
  y <- seq(-987500, -12500, by = 25000)
  f <- function(yy, xx) xx / 1000 + yy / 1e4
  r <- grid_raster(x, y, f, crs = crs)
  names(r) <- "ice"
  g <- memory_grid(r)
  ds <- new_dataset("PROJ", list(source = "local", path = ".",
                                 variables = "ice", crs = crs,
                                 dims = list(x = "x", y = "y",
                                             time = "time")))
  # A point 3 km off the centre of cell (112500, -512500).
  ll <- unproject_points(112500 + 3000, -512500 - 2000, crs)
  p <- pts(ll$lat, ll$lon)
  m <- match_points(p, g, ds)
  expect_equal(m$value, f(-512500, 112500))
  centre <- unproject_points(112500, -512500, crs)
  expect_equal(c(m$sat_lat, m$sat_lon), c(centre$lat, centre$lon))
  expect_lt(m$dist_km, 5)
  # Window of +-25 km around the point: centres 3 km and 22 km away in x,
  # 2 km and 23 km in y are inside, 28 km and 27 km are not.
  mm <- match_points(p, g, ds, list(x = 25000, y = 25000), "mean")
  expect_equal(mm$n_cells, 4L)
  expect_equal(mm$value, f(-512500 - 12500, 112500 + 12500))
  # Around the cell centre the window holds 3 x 3 cells.
  pc <- pts(centre$lat, centre$lon)
  mc <- match_points(pc, g, ds, list(x = 25000, y = 25000), "mean")
  expect_equal(mc$n_cells, 9L)
  expect_equal(mc$value, f(-512500, 112500))
})

test_that("depth levels: nearest level, interval mean, surface default", {
  r0 <- std_grid()
  r <- c(r0, r0 + 10, r0 + 50)
  g <- memory_grid(r, vars = rep("temp", 3), depth = c(0, 10, 50))
  ds <- new_dataset("DEPTH", list(source = "local", path = ".",
                                  variables = "temp",
                                  dims = list(lat = "lat", lon = "lon",
                                              time = "time",
                                              depth = "depth")))
  base <- grid_fun(79.25, 2.25, day0)
  m <- match_points(pts(79.25, 2.25, depth = 12), g, ds)
  expect_equal(c(m$sat_depth, m$ddepth, m$value), c(10, -2, base + 10))
  expect_equal(m$meta_depth, 12)
  m <- match_points(pts(79.25, 2.25, depth = 12), g, ds,
                    list(depth = 40), "mean")
  expect_equal(c(m$sat_depth, m$value), c(20, base + 20))
  m <- match_points(pts(79.25, 2.25, depth_min = 5, depth_max = 60), g, ds,
                    method = "mean")
  expect_equal(c(m$sat_depth, m$value, m$ddepth), c(30, base + 30, 0))
  expect_equal(c(m$meta_depth_min, m$meta_depth_max), c(5, 60))
  m <- match_points(pts(79.25, 2.25), g, ds)
  expect_equal(c(m$sat_depth, m$value), c(0, base))
})

test_that("depth levels are read from local NetCDF files", {
  skip_if_not_installed("ncdf4")
  dir <- withr::local_tempdir()
  path <- file.path(dir, "T.20200701_20200708.L3m.8D.temp.nc")
  lon <- seq(0.5, 3.5, 1)
  lat <- seq(78.5, 80.5, 1)
  dep <- c(0, 10, 50)
  dims <- list(ncdf4::ncdim_def("lon", "degrees_east", lon),
               ncdf4::ncdim_def("lat", "degrees_north", lat),
               ncdf4::ncdim_def("depth", "m", dep))
  v <- ncdf4::ncvar_def("temp", "C", dims, NA)
  nc <- ncdf4::nc_create(path, v)
  arr <- outer(outer(lon, 10 * lat, "+"), 100 * dep, "+")
  ncdf4::ncvar_put(nc, v, arr)
  ncdf4::nc_close(nc)
  ds <- local_dataset("DEPTH_LOCAL", path = dir, variables = "temp",
                      dims = list(lat = "lat", lon = "lon", time = "time",
                                  depth = "depth"))
  g <- fetch_grid(ds, list_times(ds), c(lon_min = 0, lon_max = 4,
                                        lat_min = 78, lat_max = 81))
  expect_equal(g$layer_depth, dep)
  m <- match_points(pts(79.5, 1.5, depth = 45), g, ds)
  expect_equal(m$value, 1.5 + 795 + 5000)
})

test_that("quality flags mask cells", {
  r <- std_grid()
  q <- r * 0
  # Flag 3 on the centre cell and its northern neighbour.
  q[terra::cellFromXY(q, cbind(2.25, c(79.25, 79.75)))] <- 3
  names(q) <- "qual"
  g <- memory_grid(c(r, q), vars = c("sst", "qual"))
  ds <- memory_ds(quality = list(sst = list(flag = "qual", max = 1)))
  p <- pts(79.25, 2.25)
  m <- match_points(p, g, ds)
  expect_equal(c(m$status, m$n_flagged, m$n_na), c("all_na", "1", "0"))
  mm <- match_points(p, g, ds, list(lat = 0.5, lon = 0.5), "mean")
  expect_equal(c(mm$n_cells, mm$n_flagged), c(9L, 2L))
  expect_equal(mm$value, mean(grid_fun(rep(c(78.75, 79.25, 79.75), 3),
                                       rep(c(1.75, 2.25, 2.75), each = 3),
                                       day0)[-c(5, 6)]))
  # Threshold from the argument, and masking switched off.
  expect_equal(match_points(p, g, ds, quality = list(sst = 3))$status, "ok")
  expect_equal(match_points(p, g, ds, quality = FALSE)$status, "ok")
  ds2 <- memory_ds()
  m2 <- match_points(p, g, ds2, vars = "sst",
                     quality = list(sst = list(flag = "qual", max = 0)))
  expect_equal(m2$status, "all_na")
  expect_error(match_points(p, g, ds2, quality = list(sst = 1)),
               "No quality flag")
  expect_error(match_points(p, memory_grid(r), ds), "not in")
  expect_error(match_points(p, g, ds, quality = list(chl = 1)),
               "not extracted")
})

test_that("units_convert is applied to values", {
  g <- memory_grid(std_grid())
  ds <- memory_ds(units_convert = list(sst = "K_to_C"))
  m <- match_points(pts(79.25, 2.25), g, ds)
  expect_equal(m$value, grid_fun(79.25, 2.25, day0) - 273.15)
})

test_that("real MODIS SST file: values and qual_sst mask agree with terra", {
  dir <- test_path("fixtures", "modis_sst")
  # qual_sst: 0 = best ... 2 in this file; keep only 0.
  ds <- local_dataset("SST_LOCAL", path = dir, variables = "sst",
                      quality = list(sst = list(flag = "qual_sst",
                                                max = 0)))
  step <- list_times(ds)
  # Open each subdataset by name: terra >= 1.9 opens only `palette` from
  # the whole file and only the first of several `subds`.
  f <- file.path(dir, step$file_id)
  r <- c(terra::rast(f, subds = "sst"), terra::rast(f, subds = "qual_sst"))
  # Points at cells with a value (the file is mostly empty: polar night).
  ok_cells <- which(!is.na(terra::values(r$sst)))
  set.seed(1)
  xy <- terra::xyFromCell(r, sample(ok_cells, 40))
  p <- pts(c(xy[, 2] + 0.01, 79.5), c(xy[, 1] - 0.01, 0), "2009-02-10")
  g <- fetch_grid(ds, step, c(lon_min = -10, lon_max = 15, lat_min = 78,
                              lat_max = 81), c("sst", "qual_sst"))
  ref <- terra::extract(r, cbind(p$lon, p$lat))
  m <- match_points(p, g, ds, quality = FALSE)
  expect_equal(m$value, ref$sst, tolerance = 1e-6)
  mq <- match_points(p, g, ds)
  keep <- !is.na(ref$sst) & ref$qual_sst <= 0
  expect_true(any(keep) && any(!keep[!is.na(ref$sst)]))
  expect_equal(mq$value, ifelse(keep, ref$sst, NA_real_), tolerance = 1e-6)
  expect_equal(mq$n_flagged, as.integer(!is.na(ref$sst) & !keep))
})

test_that("extract_values: closest, pooled mean, no_file and fetch_error", {
  dir <- withr::local_tempdir()
  starts <- c("2020-07-01", "2020-07-09", "2020-07-17")
  paths <- make_test_grid(dir, starts)
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  cat <- list_times(ds)
  p <- pts(c(79.25, 78.75, 77.25), c(2.25, -1.25, 0.25),
           c("2020-07-08 12:00", "2019-01-01 00:00", "2020-07-20 00:00"))
  tol <- list(time = "2 days")
  d <- day_number(starts)

  ex <- extract_values(plan_requests(p, cat, ds, tol), p, ds)
  v <- ex$values
  expect_equal(v$status, c("ok", "no_file", "ok"))
  expect_equal(v$value[1], grid_fun(79.25, 2.25, d[1]), tolerance = 1e-6)
  expect_equal(v$n_files, c(1L, 0L, 1L))
  expect_equal(nrow(ex$match), 3)

  exm <- extract_values(plan_requests(p, cat, ds, tol, "mean"), p, ds)
  expect_equal(exm$values$value[1], grid_fun(79.25, 2.25, mean(d[1:2])),
               tolerance = 1e-6)
  expect_equal(exm$values$n_files, c(2L, 0L, 1L))
  m1 <- exm$match[exm$match$point_id == 1, ]
  expect_equal(m1$file_id, basename(paths[1:2]))
  expect_equal(m1$dt_days, c(0, 0.5))
  expect_equal(exm$match$status[exm$match$point_id == 2], "no_file")

  # A broken file: its points get fetch_error, others are not affected.
  plan <- plan_requests(p, cat, ds, tol, "mean")
  writeLines("not a netcdf file", paths[3])
  expect_warning(exb <- extract_values(plan, p, ds), "Could not read 1 file")
  expect_equal(exb$values$status, c("ok", "no_file", "fetch_error"))
  expect_false(is.na(exb$match$note[exb$match$point_id == 3]))
  expect_s3_class(exb, "dd_extract")
  expect_message(print(exb), "1 of 3")
})

test_that("extract_values: mixed statuses combine in priority order", {
  expect_equal(combine_status(c("all_na", "ok")), "ok")
  expect_equal(combine_status(c("all_na", "fetch_error")), "fetch_error")
  expect_equal(combine_status(c("out_of_grid", "all_na")), "all_na")
  expect_equal(combine_status("no_file"), "no_file")
})

test_that("extract_values checks its inputs", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2020-07-01")
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  p <- pts(79.25, 2.25)
  plan <- plan_requests(p, list_times(ds), ds)
  expect_error(extract_values(list(), p, ds), "plan_requests")
  expect_error(extract_values(plan, p, ds, vars = "chl"), "Unknown")
  expect_error(extract_values(plan, pts(c(1, 2), c(1, 2))[2, ], ds),
               "other")
})

test_that("unique_points keeps depths apart for depth datasets", {
  std <- tibble::tibble(row_id = 1:3, lat = 79, lon = 2,
                        time = utc("2020-07-01"), depth = c(5, 5, 20),
                        input_ok = TRUE)
  expect_equal(nrow(unique_points(std)$points), 1)
  u <- unique_points(std, depth = TRUE)
  expect_equal(u$points$depth, c(5, 20))
  expect_equal(u$point_id, c(1L, 1L, 2L))
})

test_that("only fetch errors become fetch_error; other errors propagate", {
  fetch_source.boomdata <- function(source, ds, step, bbox, vars) {
    fetch_abort("Download of {.val {step$file_id}} failed.")
  }
  fetch_source.boombug <- function(source, ds, step, bbox, vars) {
    stop("a bug in a fetch method")
  }
  ns <- asNamespace("satjoin")
  registerS3method("fetch_source", "boomdata", fetch_source.boomdata,
                   envir = ns)
  registerS3method("fetch_source", "boombug", fetch_source.boombug,
                   envir = ns)
  s <- utc("2020-07-01")
  cat <- catalog_rows(s, s + 8 * 86400, "f1.nc")
  p <- pts(79.25, 2.25)
  ds <- memory_ds()
  plan <- plan_requests(p, cat, ds)
  ds$source <- "boomdata"
  expect_warning(ex <- extract_values(plan, p, ds), "Could not read")
  expect_equal(ex$values$status, "fetch_error")
  expect_match(ex$match$note, "Download of")
  ds$source <- "boombug"
  expect_error(extract_values(plan, p, ds), "a bug in a fetch method")
})

test_that("values show when part of the time window is missing", {
  dir <- withr::local_tempdir()
  paths <- make_test_grid(dir, c("2020-07-01", "2020-07-09"))
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  p <- pts(79.25, 2.25, "2020-07-08 12:00")
  plan <- plan_requests(p, list_times(ds), ds, list(time = 2), "mean")
  writeLines("broken", paths[2])
  expect_warning(ex <- extract_values(plan, p, ds))
  expect_equal(ex$values$status, "ok")
  expect_equal(c(ex$values$n_files, ex$values$n_files_planned), c(1L, 2L))
  expect_equal(ex$values$value, grid_fun(79.25, 2.25, day0),
               tolerance = 1e-6)
})

test_that("closest: depth interval ties and the cell containing the point", {
  r0 <- std_grid()
  g <- memory_grid(c(r0, r0 + 10, r0 + 50), vars = rep("temp", 3),
                   depth = c(0, 10, 50))
  ds <- new_dataset("DEPTH", list(source = "local", path = ".",
                                  variables = "temp",
                                  dims = list(lat = "lat", lon = "lon",
                                              time = "time",
                                              depth = "depth")))
  one <- function(dmin, dmax) {
    match_points(pts(79.25, 2.25, depth_min = dmin, depth_max = dmax), g,
                 ds)$sat_depth
  }
  expect_equal(one(5, 60), 50)   # middle 32.5: 50 is nearer than 10
  expect_equal(one(0, 15), 10)   # middle 7.5
  expect_equal(one(0, 10), 0)    # 0 and 10 tie: the shallower level

  # Wide, flat cells at 79 N: the centre of the northern neighbour is
  # nearer than the centre of the cell that contains the point.
  lon <- seq(-10, 10, by = 4)
  lat <- seq(78.05, 79.95, by = 0.1)
  r <- grid_raster(lon, lat, function(la, lo) grid_fun(la, lo, day0))
  names(r) <- "sst"
  p <- pts(79.05 + 0.049, 2 + 1.9)
  own <- haversine_km(p$lat, p$lon, 79.05, 2)
  north <- haversine_km(p$lat, p$lon, 79.15, 2)
  expect_lt(north, own)
  m <- match_points(p, memory_grid(r), memory_ds(),
                    list(lat = 0.2, lon = 4))
  expect_equal(c(m$sat_lat, m$sat_lon), c(79.05, 2))
})

test_that("values n_cells counts the valid cells used", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, "2020-07-01")
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  p <- pts(79.25, 2.25)
  plan <- plan_requests(p, list_times(ds), ds, list(lat = 0.5, lon = 0.5))
  ex <- extract_values(plan, p, ds)
  expect_equal(c(ex$values$n_cells, ex$values$n_files_planned), c(9L, 1L))
})

test_that("categorical layers (flag_values) give their stored numbers", {
  r <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 78,
                   ymax = 80, vals = c(1, 2, 2, 1))
  names(r) <- "z"
  levels(r) <- data.frame(id = 1:2, label = c("ice", "land"))
  expect_true(terra::is.factor(r))
  g <- new_grid(list(r), step = NULL, alias = "T", layer_var = "z")
  expect_false(any(terra::is.factor(g$pieces[[1]])))
  expect_equal(as.vector(terra::values(g$pieces[[1]])), c(1, 2, 2, 1))
})
