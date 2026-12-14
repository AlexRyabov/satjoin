# ERDDAP source against a fake server (see helper-erddap.R).

times8 <- c("2020-07-01T00:00:00Z", "2020-07-09T00:00:00Z",
            "2020-07-17T00:00:00Z")

test_that("ERDDAP info is parsed: axis order, spacing sign, ranges", {
  info <- parse_erddap_info(paste(fake_erddap_info(extra = "altitude"),
                                  collapse = "\n"))
  expect_equal(info$axes$name, c("time", "altitude", "latitude",
                                 "longitude"))
  expect_equal(info$axes$spacing[3], -0.5)
  expect_equal(info$axes$spacing[4], 0.5)
  expect_equal(c(info$axes$min[3], info$axes$max[3]), c(75.25, 81.75))
  expect_equal(info$var_axes$sst, c("time", "altitude", "latitude",
                                    "longitude"))
  expect_error(parse_erddap_info("a,b\n1,2"), "Unexpected")
})

test_that("ERDDAP catalog: periods from the time stamps, cached", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  nc <- make_test_grid(withr::local_tempdir(), "2020-07-01")
  log <- local_fake_erddap(nc, times8)
  ds <- erddap_test_ds()
  cat <- list_times(ds)
  expect_equal(cat$time_start, utc(c("2020-07-01", "2020-07-09",
                                     "2020-07-17")))
  expect_equal(cat$time_end - cat$time_start,
               as.difftime(rep(8, 3), units = "days"))
  expect_equal(cat$file_id, times8)
  expect_match(log$urls[1], "info/testSST8day/index.csv", fixed = TRUE)
  expect_match(log$urls[2], "griddap/testSST8day.csv0\\?time$")
  n <- length(log$urls)
  list_times(ds, c("2020-07-02", "2020-07-10"))
  expect_equal(length(log$urls), n)

  centred <- erddap_catalog(parse_erddap_times(
    "2020-07-05T00:00:00Z\n2020-07-13T00:00:00Z"
  ), erddap_test_ds(catalog = list(type = "erddap", stamp = "center")))
  expect_equal(centred$time_start, utc(c("2020-07-01", "2020-07-09")))
  monthly <- erddap_catalog(parse_erddap_times(
    "2020-01-16T12:00:00Z\n2020-02-15T12:00:00Z"
  ), erddap_test_ds(period = "1 month",
                    catalog = list(type = "erddap", stamp = "center")))
  expect_equal(monthly$time_start, utc(c("2020-01-01", "2020-02-01")))
  expect_equal(monthly$time_end, utc(c("2020-02-01", "2020-03-01")))
  daily <- erddap_catalog(parse_erddap_times("2020-07-01T09:00:00Z"),
                          erddap_test_ds(period = "1 day",
                                         catalog = list(type = "erddap",
                                                        stamp = "day")))
  expect_equal(daily$time_start, utc("2020-07-01"))
  # Short last composite of a year (MODIS 27-31 Dec, stamped like 8 days):
  # its period ends where the next one starts.
  year_end <- erddap_catalog(parse_erddap_times(paste(
    "2020-12-23T00:00:00Z", "2020-12-31T00:00:00Z", "2021-01-05T00:00:00Z",
    sep = "\n"
  )), erddap_test_ds(catalog = list(type = "erddap", stamp = "center")))
  expect_equal(year_end$time_start, utc(c("2020-12-19", "2020-12-27",
                                          "2021-01-01")))
  expect_equal(year_end$time_end, utc(c("2020-12-27", "2021-01-01",
                                        "2021-01-09")))
  expect_error(parse_erddap_times("1.5e9"), "time format")
})

test_that("griddap subset URLs: order, descending axes, widening, clamping", {
  info <- parse_erddap_info(paste(fake_erddap_info(extra = "altitude"),
                                  collapse = "\n"))
  ds <- erddap_test_ds()
  step <- tibble::tibble(file_id = "2020-07-01T00:00:00Z")
  u <- erddap_subset_urls(ds, info, step,
                          c(lon_min = -2, lon_max = 3, lat_min = 79,
                            lat_max = 80), "sst")
  expect_length(u, 1)
  q <- utils::URLdecode(sub(".*\\.nc\\?", "", u))
  expect_equal(q, paste0("sst[(2020-07-01T00:00:00Z)][0][(80.5):(78.5)]",
                         "[(-2.5):(3.5)]"))
  # Clamped to the axis range; a window outside the grid gives no request.
  u2 <- erddap_subset_urls(ds, info, step,
                           c(lon_min = 9, lon_max = 12, lat_min = 81,
                             lat_max = 85), "sst")
  q2 <- utils::URLdecode(sub(".*\\.nc\\?", "", u2))
  expect_match(q2, "[(81.75):(80.5)][(8.5):(9.75)]", fixed = TRUE)
  expect_length(erddap_subset_urls(ds, info, step,
                                   c(lon_min = 50, lon_max = 60,
                                     lat_min = 79, lat_max = 80), "sst"), 0)
  # Across 0 degrees on a 0-360 dataset: two requests.
  info360 <- parse_erddap_info(paste(fake_erddap_info(
    lon = seq(0.25, 359.75, by = 0.5)), collapse = "\n"))
  u3 <- erddap_subset_urls(erddap_test_ds(lon_range = c(0, 360)), info360,
                           step, c(lon_min = -1, lon_max = 1, lat_min = 79,
                                   lat_max = 80), "sst")
  expect_length(u3, 2)
  expect_match(utils::URLdecode(u3[1]), "[(358.5):(359.75)]", fixed = TRUE)
  expect_match(utils::URLdecode(u3[2]), "[(0.25):(1.5)]", fixed = TRUE)
  # An extra axis with several values must be mapped in dims.
  info_d <- parse_erddap_info(paste(sub(
    "nValues=1,", "nValues=5,", fake_erddap_info(extra = "depth")
  ), collapse = "\n"))
  expect_error(erddap_subset_urls(ds, info_d, step,
                                  c(lon_min = 0, lon_max = 1, lat_min = 79,
                                    lat_max = 80), "sst"), "not in")
  expect_error(erddap_subset_urls(ds, info, step,
                                  c(lon_min = 0, lon_max = 1, lat_min = 79,
                                    lat_max = 80), "chl"), "not in ERDDAP")
})

test_that("add_remote with ERDDAP: values, file cache, fetch errors", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  nc <- make_test_grid(withr::local_tempdir(), "2020-07-01")
  log <- local_fake_erddap(nc, times8)
  ds <- erddap_test_ds()
  meta <- data.frame(lat = c(79.25, 80.25), lon = c(2.25, -3.75),
                     date = c("2020-07-03", "2020-07-05"))
  out <- add_remote(meta, ds, return = "both")
  d0 <- day_number("2020-07-01")
  expect_equal(out$data$ERD_TEST_sst,
               grid_fun(meta$lat, meta$lon, d0), tolerance = 1e-6)
  expect_equal(out$match$status, c("ok", "ok"))
  n_nc <- sum(grepl("\\.nc\\?", log$urls))
  expect_equal(n_nc, 1)
  # Second run: the subset comes from the cache.
  add_remote(meta, ds)
  expect_equal(sum(grepl("\\.nc\\?", log$urls)), n_nc)
  expect_length(list.files(file.path(getOption("satjoin.cache"),
                                     "ERD_TEST", "files")), 1)
})

test_that("ERDDAP server errors become fetch_error with the reason", {
  withr::local_options(satjoin.cache = withr::local_tempdir(),
                       satjoin.tries = 1)
  nc <- make_test_grid(withr::local_tempdir(), "2020-07-01")
  local_fake_erddap(nc, times8, fail_nc = TRUE)
  meta <- data.frame(lat = 79.25, lon = 2.25, date = "2020-07-03")
  expect_warning(out <- add_remote(meta, erddap_test_ds(), return = "both"),
                 "Could not read")
  expect_equal(out$match$status, "fetch_error")
  expect_match(out$match$note, "HTTP 500")
  expect_match(out$match$note, "Internal error")
  expect_length(list.files(file.path(getOption("satjoin.cache"),
                                     "ERD_TEST", "files")), 0)
})

test_that("catalog refresh also refreshes ERDDAP metadata", {
  withr::local_options(satjoin.cache = withr::local_tempdir(),
                       satjoin.tries = 1)
  nc <- make_test_grid(withr::local_tempdir(), "2020-07-01")
  log <- local_fake_erddap(nc, times8)
  ds <- erddap_test_ds()
  list_times(ds)
  n_info <- function() sum(grepl("/info/", log$urls))
  expect_equal(n_info(), 1)
  list_times(ds)
  expect_equal(n_info(), 1)
  list_times(ds, refresh = TRUE)
  expect_equal(n_info(), 2)
  httr2::local_mocked_responses(function(req) httr2::response(404))
  expect_error(list_times(ds, refresh = TRUE), "ERD_TEST")
})

test_that("clear_cache removes downloads and catalog of one alias", {
  root <- withr::local_tempdir()
  withr::local_options(satjoin.cache = root)
  nc <- make_test_grid(withr::local_tempdir(), "2020-07-01")
  local_fake_erddap(nc, times8)
  meta <- data.frame(lat = 79.25, lon = 2.25, date = "2020-07-03")
  add_remote(meta, erddap_test_ds())
  dir <- file.path(root, "ERD_TEST")
  expect_length(list.files(file.path(dir, "files")), 1)
  expect_message(removed <- clear_cache("ERD_TEST", "files"), "Deleted 1")
  expect_length(removed, 1)
  expect_true(file.exists(file.path(dir, "catalog.rds")))
  clear_cache("ERD_TEST")
  expect_false(file.exists(file.path(dir, "catalog.rds")))
  expect_length(clear_cache("NOT_CACHED"), 0)
})
