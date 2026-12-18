# Copernicus Marine source against a fake STAC item and a local Zarr store
# (see helper-copernicus.R).

test_that("the test Zarr store is read by GDAL as one layer per day", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  store <- make_test_zarr(withr::local_tempdir())
  r <- terra::rast(sprintf('ZARR:"%s":/CHL', store))
  expect_equal(terra::nlyr(r), 3)
  expect_equal(as.vector(terra::ext(r)), c(xmin = -10.25, xmax = 10.25,
                                           ymin = 75.875, ymax = 82.125))
})

test_that("catalog: days from the STAC time axis, layer = Zarr index", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  log <- local_fake_stac(fake_stac_item("https://s3.example.org/a.zarr",
                                        n = 4))
  cat <- list_times(copernicus_test_ds())
  expect_equal(cat$time_start, utc(c("2020-07-01", "2020-07-02",
                                     "2020-07-03", "2020-07-04")))
  expect_equal(cat$time_end - cat$time_start,
               as.difftime(rep(1, 4), units = "days"))
  expect_equal(cat$layer, 1:4)
  expect_equal(cat$file_id[2], "test_dataset_P1D_202611#2")
  expect_equal(unique(cat$url), "https://s3.example.org/a.zarr")
  expect_equal(log$urls[1], paste0(
    "https://stac.marine.copernicus.eu/metadata/TEST_PRODUCT_009_123/",
    "test_dataset_P1D_202611/dataset.stac.json"
  ))
  # cached: no new request
  n <- length(log$urls)
  list_times(copernicus_test_ds())
  expect_equal(length(log$urls), n)
})

test_that("catalog: STAC step as period, steps before valid start dropped", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  local_fake_stac(fake_stac_item("x.zarr", n = 5, valid_start = 2))
  cat <- list_times(copernicus_test_ds())
  expect_equal(cat$layer, 3:5)
  expect_equal(cat$time_start[1], utc("2020-07-03"))
  expect_equal(iso_period("P8D"), "8 days")
  expect_equal(iso_period("P1M"), "1 months")
  expect_error(iso_period("PT1H"), "Unknown Copernicus time step")
})

test_that("catalog: missing data store and HTTP errors are explained", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  item <- fake_stac_item("x.zarr")
  item$assets <- list(native = list(href = "x"))
  local_fake_stac(item)
  expect_error(list_times(copernicus_test_ds(), refresh = TRUE),
               "has no \"timeChunked\" data store")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  local_fake_stac(item, status = 404)
  expect_error(list_times(copernicus_test_ds()), "product")
})

test_that("fetch_grid reads one day and window from the Zarr store, cached", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  store <- make_test_zarr(withr::local_tempdir())
  local_fake_stac(fake_stac_item(store))
  ds <- copernicus_test_ds()
  step <- list_times(ds)[2, ]
  bbox <- c(lon_min = -2.1, lon_max = 3.1, lat_min = 78.1, lat_max = 79.4)
  g <- fetch_grid(ds, step, bbox)
  r <- g$pieces[[1]]
  expect_equal(g$layer_var, "CHL")
  # cell centre lon 0, lat 79: 0 + 100 * 79 + 1000 * 1
  v <- terra::extract(r, cbind(0, 79))[1, 1]
  expect_equal(v, 8900)
  expect_true(terra::xmin(r) <= -2.1 && terra::xmax(r) >= 3.1)
  expect_lt(terra::ncell(r), 200)

  # The subset is cached: it is read again without the store.
  unlink(store, recursive = TRUE)
  g2 <- fetch_grid(ds, step, bbox)
  expect_equal(terra::values(g2$pieces[[1]]), terra::values(r))
})

test_that("add_remote matches points against the Zarr store", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  store <- make_test_zarr(withr::local_tempdir())
  local_fake_stac(fake_stac_item(store))
  ds <- copernicus_test_ds()
  meta <- data.frame(lat = c(79, 80.5, 79), lon = c(0, -5, 0),
                     date = c("2020-07-01", "2020-07-03", "2021-01-01"))
  out <- suppressWarnings(add_remote(meta, ds, return = "both"))
  expect_equal(out$data$COPERN_TEST_CHL[1:2], c(7900, 10045))
  expect_true(is.na(out$data$COPERN_TEST_CHL[3]))
  expect_equal(out$match$status[1:2], c("ok", "ok"))
})

test_that("a projected store without a stored CRS gets the registry crs", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  store <- make_test_zarr(withr::local_tempdir(), var = "sic",
                          projected = TRUE)
  local_fake_stac(fake_stac_item(store))
  crs <- paste("+proj=stere +lat_0=90 +lat_ts=70 +lon_0=-45 +a=6378273",
               "+b=6356889.449 +units=m")
  ds <- copernicus_test_ds(variables = "sic", crs = crs,
                           dims = list("y" = "yc", "x" = "xc",
                                       time = "time"))
  step <- list_times(ds)[3, ]
  g <- fetch_grid(ds, step, c(x_min = -150000, x_max = 250000,
                              y_min = -50000, y_max = 150000))
  r <- g$pieces[[1]]
  expect_true(terra::same.crs(r, crs))
  # x = 100 km, y = 0 km, day index 2
  expect_equal(terra::extract(r, cbind(100000, 0))[1, 1], 100 + 2000)
})

test_that("a time step missing from the store is a fetch error", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  store <- make_test_zarr(withr::local_tempdir(), n = 2)
  local_fake_stac(fake_stac_item(store, n = 3))
  ds <- copernicus_test_ds()
  step <- list_times(ds)[3, ]
  bbox <- c(lon_min = -1, lon_max = 1, lat_min = 78, lat_max = 79)
  expect_error(fetch_grid(ds, step, bbox), "not in the data store",
               class = "dd_fetch_error")
  step$url <- file.path(dirname(store), "missing.zarr")
  step$layer <- 1L
  expect_error(fetch_grid(ds, step, bbox), "Could not open",
               class = "dd_fetch_error")
})

test_that("layers are matched by date, not by index (shifted store)", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  # The store starts one day earlier than the catalog (sliding window or
  # reprocessing): catalog layer 1 (2020-07-01) is store layer 2.
  store <- make_test_zarr(withr::local_tempdir(), start = "2020-06-30",
                          n = 4)
  local_fake_stac(fake_stac_item(store))
  ds <- copernicus_test_ds()
  step <- list_times(ds)[1, ]
  expect_equal(step$layer, 1L)
  g <- fetch_grid(ds, step, c(lon_min = -1, lon_max = 1, lat_min = 78.5,
                              lat_max = 79.5))
  expect_equal(terra::extract(g$pieces[[1]], cbind(0, 79))[1, 1], 8900)

  # A day the store does not have (it starts later) is a fetch error.
  late <- make_test_zarr(withr::local_tempdir(), start = "2020-07-05")
  step$url <- late
  expect_error(fetch_grid(ds, step, c(lon_min = -1, lon_max = 1,
                                      lat_min = 78, lat_max = 79)),
               "2020-07-01 00:00 is not in the data store",
               class = "dd_fetch_error")
})

test_that("refresh and clear_cache forget the stores opened this session", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  store <- make_test_zarr(withr::local_tempdir(), n = 2)
  local_fake_stac(fake_stac_item(store, n = 3))
  ds <- copernicus_test_ds()
  step <- list_times(ds)[3, ]
  bbox <- c(lon_min = -1, lon_max = 1, lat_min = 78, lat_max = 79)
  expect_error(fetch_grid(ds, step, bbox), "not in the data store")
  # The provider adds the day: found after refresh, not before.
  unlink(store, recursive = TRUE)
  make_test_zarr(dirname(store), n = 3)
  expect_error(fetch_grid(ds, step, bbox), "not in the data store")
  list_times(ds, refresh = TRUE)
  expect_s3_class(fetch_grid(ds, step, bbox), "dd_grid")
  zarr_layer(store, "CHL", 1L, ds)
  expect_gt(length(ls(zarr_session)), 0)
  suppressMessages(clear_cache("COPERN_TEST"))
  expect_length(ls(zarr_session), 0)
})

test_that("a store with a depth axis gives one layer per depth level", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  store <- make_test_zarr_depth(withr::local_tempdir())
  local_fake_stac(fake_stac_item(store, n = 2))
  ds <- copernicus_test_ds(
    variables = "chl",
    dims = list(lat = "latitude", lon = "longitude", time = "time",
                depth = "depth")
  )
  step <- list_times(ds)[2, ]
  bbox <- c(lon_min = -1, lon_max = 1, lat_min = 78.5, lat_max = 79.5)
  g <- fetch_grid(ds, step, bbox)
  expect_equal(g$layer_var, rep("chl", 3))
  expect_equal(g$layer_depth, c(0.5, 10, 50))
  v <- unlist(terra::extract(g$pieces[[1]], cbind(0, 79))[1, ])
  expect_equal(unname(v), c(8900, 18900, 28900))
  # cached with its depths
  g2 <- fetch_grid(ds, step, bbox)
  expect_equal(g2$layer_depth, g$layer_depth)

  meta <- data.frame(lat = c(79, 79, 79), lon = c(0, 0, 0),
                     date = c("2020-07-02", "2020-07-02", "2020-07-01"),
                     depth = c(NA, 12, 45))
  out <- add_remote(meta, ds, tolerance = list(depth = 5),
                  by = c(lat = "lat", lon = "lon", time = "date",
                         depth = "depth"))
  expect_equal(out$COPERN_TEST_chl, c(8900, 18900, 27900))

  # Without depth metadata the depth axis cannot be read.
  ds2 <- ds
  ds2$dims$depth <- "level"
  suppressMessages(clear_cache("COPERN_TEST"))
  expect_error(fetch_grid(ds2, step, bbox), "depth axis",
               class = "dd_fetch_error")
})

test_that("an elevation axis (negative down) becomes positive depth", {
  skip_if_not(any(terra::gdal(drivers = TRUE)$name == "Zarr"),
              "GDAL without the Zarr driver")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  # deepest first, as in the Copernicus model stores
  store <- make_test_zarr_depth(withr::local_tempdir(),
                                depths = c(-50, -10, -0.5))
  local_fake_stac(fake_stac_item(store, n = 2))
  ds <- copernicus_test_ds(
    variables = "chl",
    dims = list(lat = "latitude", lon = "longitude", time = "time",
                depth = "depth")
  )
  step <- list_times(ds)[2, ]
  g <- fetch_grid(ds, step, c(lon_min = -1, lon_max = 1, lat_min = 78.5,
                              lat_max = 79.5))
  expect_equal(g$layer_depth, c(0.5, 10, 50))
  v <- unlist(terra::extract(g$pieces[[1]], cbind(0, 79))[1, ])
  expect_equal(unname(v), c(28900, 18900, 8900))
  meta <- data.frame(lat = 79, lon = 0, date = "2020-07-02")
  expect_equal(add_remote(meta, ds)$COPERN_TEST_chl, 28900)
})

test_that("cf_time converts CF time units", {
  expect_equal(cf_time(c(0, 1.5), "days since 1970-01-01"),
               utc("1970-01-01") + c(0, 1.5 * 86400))
  expect_equal(cf_time(1593561600, "seconds since 1970-01-01 00:00:00"),
               utc("2020-07-01"))
  expect_equal(cf_time(24, " hours since 1950-01-01T00:00:00Z"),
               utc("1950-01-02"))
  expect_error(cf_time(1, "days"), "Not a CF time unit")
  expect_error(cf_time(1, "fortnights since 1970-01-01"), "Unknown")
})

test_that("registry: copernicus needs product, real aliases are valid", {
  path <- local_registry("
C_TEST:
  source: copernicus
  dataset_id: abc
  variables: [CHL]
  dims: {lat: latitude, lon: longitude, time: time}
")
  withr::local_options(satjoin.config = path)
  expect_error(get_dataset("C_TEST"), "product")
  withr::local_options(satjoin.config = NULL)
  for (a in c("COPERN_ARC_SIC_NRT_1D", "COPERN_ARC_SIC_MY_1D", "COPERN_ARC_SST_1D",
              "COPERN_ARC_CHL_L3_1D", "COPERN_ARC_BGC_MODEL_MY_1D")) {
    ds <- get_dataset(a)
    expect_equal(ds$source, "copernicus")
    expect_true(nzchar(ds$product))
  }
})
