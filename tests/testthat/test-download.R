# Whole-file downloads (source "download") with url_template and listing
# catalogs, against mocked servers. The files are synthetic polar
# stereographic grids (EPSG:3413) around Fram Strait.

ice_x <- seq(612500, 1087500, by = 25000)
ice_y <- seq(-1087500, -512500, by = 25000)
ice_fun <- function(y, x, day) (x + 2 * y) / 1e5 + 0.01 * day

# One NetCDF file per date in `dir`; returns the paths named by date.
make_ice_files <- function(dir, dates, var = "z") {
  paths <- vapply(as.character(dates), function(d) {
    r <- grid_raster(ice_x, ice_y, function(y, x) {
      ice_fun(y, x, day_number(d))
    }, crs = "EPSG:3413")
    names(r) <- var
    path <- file.path(dir, paste0("ice-", gsub("-", "", d), ".nc"))
    # GDAL warns that easting/northing are not lon/lat axes; expected here.
    suppressWarnings(terra::writeCDF(r, path, varname = var,
                                     overwrite = TRUE))
    path
  }, character(1))
  paths
}

ice_ds <- function(...) {
  entry <- list(
    source = "download",
    catalog = list(
      type = "url_template",
      templates = list(
        list(url = "https://ice.example.org/a/{%Y}/ice-{%Y%m%d}.nc",
             from = "2011-09-28", to = "2011-10-04"),
        list(url = "https://ice.example.org/b/{%Y}/ice-{%Y%m%d}.nc",
             from = "2012-07-02", to = "2012-07-10")
      )
    ),
    variables = "z", dims = list(y = "y", x = "x", time = "time"),
    crs = "EPSG:3413", period = "1 day",
    default_tolerance = list(y = 12500, x = 12500, time = "0.5 days")
  )
  ds <- new_dataset("ICE_TEST", utils::modifyList(entry, list(...)))
  expect_length(validate_dataset("ICE_TEST", unclass(ds)), 0)
  ds
}

# Mocked file server: serves files[[basename(url)]], 404 for others.
local_file_server <- function(files, env = parent.frame()) {
  log <- new.env()
  log$urls <- character()
  httr2::local_mocked_responses(function(req) {
    log$urls <- c(log$urls, req$url)
    f <- unname(files[basename(req$url)])
    if (is.na(f)) {
      return(httr2::response(404, body = charToRaw("Not Found")))
    }
    httr2::response(200, body = readBin(f, "raw", file.info(f)$size))
  }, env = env)
  log
}

test_that("templates are filled with strftime formats", {
  t <- utc(c("2012-07-02", "2013-01-31"))
  expect_equal(fill_template("x/{%Y}/f-{%Y%m%d}_{%j}.nc", t),
               c("x/2012/f-20120702_184.nc", "x/2013/f-20130131_031.nc"))
  expect_equal(fill_template("no-dates.nc", t), rep("no-dates.nc", 2))
  tp <- list(from = "2011-01-30", to = "2011-05-02", months = c(1, 5))
  expect_equal(template_times(tp, parse_period("1 day"), NULL),
               utc(c("2011-01-30", "2011-01-31", "2011-05-01",
                     "2011-05-02")))
  expect_equal(template_times(list(from = "2011-01-01", to = "2011-03-15"),
                              parse_period("1 month"), NULL),
               utc(c("2011-01-01", "2011-02-01", "2011-03-01")))
  open_end <- template_times(list(from = format(Sys.Date() - 2)),
                             parse_period("1 day"), NULL)
  expect_length(open_end, 3)
})

test_that("url_template catalog: one row per date, gap between templates", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  ds <- ice_ds()
  cat <- list_times(ds)
  expect_equal(nrow(cat), 7 + 9)
  expect_equal(cat$file_id[1], "ice-20110928.nc")
  expect_equal(cat$url[8], "https://ice.example.org/b/2012/ice-20120702.nc")
  expect_equal(cat$time_end - cat$time_start,
               as.difftime(rep(1, 16), units = "days"))
  # Generated locally: no catalog cache.
  expect_false(file.exists(file.path(cache_dir("ICE_TEST"), "catalog.rds")))
  expect_equal(nrow(list_times(ds, c("2012-01-01", "2012-07-03"))), 2)
})

test_that("registry validation of download sources and templates", {
  bad <- function(...) {
    entry <- list(source = "download", variables = "z",
                  dims = list(y = "y", x = "x", time = "time"),
                  crs = "EPSG:3413", period = "1 day", ...)
    paste(validate_dataset("ICE_BAD", entry), collapse = "\n")
  }
  expect_match(bad(), "url_template or listing")
  expect_match(bad(catalog = list(type = "url_template",
                                  url = "a/{%Y}.nc")), "`from`")
  expect_match(bad(catalog = list(type = "url_template", url = "a/{Y}.nc",
                                  from = "2020-01-01")), "strftime")
  expect_match(bad(catalog = list(type = "url_template", url = "a/{%Y}.nc",
                                  from = "2020-01-01", to = "2019-01-01")),
               "not before")
  expect_match(bad(catalog = list(type = "listing", url = "a/{%Y}/",
                                  from = "2020-01-01", months = 13)),
               "months")
  expect_match(bad(catalog = list(type = "url_template",
                                  templates = list(url = "a"))),
               "list of")
  entry <- list(source = "download", variables = "z",
                dims = list(y = "y", x = "x", time = "time"),
                crs = "EPSG:3413",
                catalog = list(type = "url_template", url = "a/{%Y}.nc",
                               from = "2020-01-01"))
  expect_match(paste(validate_dataset("ICE_BAD", entry), collapse = " "),
               "`period` is required")
  reg <- load_datasets()
  expect_true(all(c("UB_AMSR_ASI_SIC_1D", "AWI_CS2SMOS_SIT_7D") %in% names(reg)))
  ub <- list_times(reg$UB_AMSR_ASI_SIC_1D, c("2011-10-03", "2012-07-03"))
  expect_equal(ub$file_id, c("asi-n6250-20111003-v5.4.nc",
                             "asi-n6250-20111004-v5.4.nc",
                             "asi-AMSR2-n6250-20120702-v5.4.nc",
                             "asi-AMSR2-n6250-20120703-v5.4.nc"))
})

test_that("files are downloaded once, cropped and matched by projection", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  files <- make_ice_files(withr::local_tempdir(),
                          c("2011-10-01", "2012-07-03"))
  names(files) <- basename(files)
  log <- local_file_server(files)
  ds <- ice_ds()
  meta <- data.frame(lat = c(79, 78.5, 80), lon = c(0, -5, 6),
                     date = c("2011-10-01", "2012-07-03", "2012-07-03"))
  out <- add_remote(meta, ds, return = "both")
  xy <- project_points(meta$lon, meta$lat, "EPSG:3413")
  cx <- ice_x[vapply(xy$x, function(v) which.min(abs(ice_x - v)),
                     integer(1))]
  cy <- ice_y[vapply(xy$y, function(v) which.min(abs(ice_y - v)),
                     integer(1))]
  expect_equal(out$data$ICE_TEST_z,
               ice_fun(cy, cx, day_number(meta$date)), tolerance = 1e-5)
  expect_equal(sum(grepl("ice-", log$urls)), 2)
  cached <- list.files(file.path(cache_dir("ICE_TEST"), "files"))
  expect_setequal(cached, c("ice-20111001.nc", "ice-20120703.nc"))
  # Second run: files come from the cache.
  n <- length(log$urls)
  add_remote(meta, ds)
  expect_equal(length(log$urls), n)
})

test_that("a file missing on the server is no_file; fallback uses the next", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  files <- make_ice_files(withr::local_tempdir(), "2012-07-04")
  names(files) <- basename(files)
  log <- local_file_server(files)
  ds <- ice_ds()
  meta <- data.frame(lat = 79, lon = 0, date = "2012-07-05")
  tol <- list(x = 12500, y = 12500, time = "1 day")
  # The only planned file is missing: a warning about the URL template.
  expect_warning(out <- add_remote(meta, ds, tolerance = tol,
                                 return = "both"), "URL template")
  expect_true(is.na(out$data$ICE_TEST_z))
  expect_equal(get_match(out$data)$status[1], "no_file")
  expect_match(get_match(out$data)$note[1], "not found")
  expect_message(
    fb <- add_remote(meta, ds, tolerance = tol, fallback = TRUE,
                   return = "both"),
    "2 of 3 files not found"
  )
  expect_false(is.na(fb$data$ICE_TEST_z))
  used <- fb$match[fb$match$used, ]
  expect_equal(used$file_id, "ice-20120704.nc")
  # A server error is a fetch error with a warning, not no_file.
  httr2::local_mocked_responses(function(req) {
    httr2::response(503, body = charToRaw("busy"))
  })
  withr::local_options(satjoin.tries = 1)
  expect_warning(err <- add_remote(meta, ds, tolerance = tol,
                                 return = "both"), "fetch_error")
  expect_equal(unique(err$match$status), "fetch_error")
})

test_that("listing catalog: FTP name lists and HTTP index pages", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  listings <- list(
    "ftp://ftp.example.org/nh/2011/01/" = paste(
      "W_XX-ESA,SMOS_CS2,NH_25KM_EASE2_20101229_20110104_r_v206_01_l4sit.nc",
      "W_XX-ESA,SMOS_CS2,NH_25KM_EASE2_20101230_20110105_r_v206_01_l4sit.nc",
      "readme.txt", sep = "\n"),
    "ftp://ftp.example.org/nh/2011/04/" = paste(
      "W_XX-ESA,SMOS_CS2,NH_25KM_EASE2_20110424_20110430_r_v206_01_l4sit.nc",
      sep = "\n")
  )
  log <- new.env()
  log$urls <- character()
  log$opts <- list()
  httr2::local_mocked_responses(function(req) {
    log$urls <- c(log$urls, req$url)
    log$opts[[req$url]] <- req$options
    body <- listings[[req$url]]
    if (is.null(body)) {
      return(httr2::response(404, body = charToRaw("")))
    }
    httr2::response(200, body = charToRaw(body))
  })
  ds <- new_dataset("SIT_TEST", list(
    source = "download",
    catalog = list(type = "listing",
                   url = "ftp://ftp.example.org/nh/{%Y}/{%m}/",
                   from = "2011-01-01", to = "2011-10-31",
                   months = c(1, 2, 3, 4, 10), pattern = "_l4sit\\.nc$"),
    variables = "analysis_sea_ice_thickness",
    dims = list(y = "yc", x = "xc", time = "time"),
    crs = "EPSG:6931"
  ))
  expect_length(validate_dataset("SIT_TEST", unclass(ds)), 0)
  # Only the folders near the requested range (one month margin).
  expect_message(jan <- list_times(ds, c("2011-01-02", "2011-01-03")),
                 "Listing 2 folders")
  expect_equal(basename(log$urls), c("01", "02"))
  expect_equal(nrow(jan), 2)
  expect_true(isTRUE(log$opts[[1]]$dirlistonly))
  # The rest on a full listing: 03, 04 and 10; summer months skipped.
  expect_message(cat <- list_times(ds), "Listing 3 folders")
  expect_equal(length(log$urls), 5)
  expect_equal(nrow(cat), 3)
  expect_equal(cat$time_start, utc(c("2010-12-29", "2010-12-30",
                                     "2011-04-24")))
  expect_equal(cat$time_end, utc(c("2011-01-05", "2011-01-06",
                                   "2011-05-01")))
  expect_match(cat$url[1], "^ftp://ftp.example.org/nh/2011/01/W_XX-ESA")
  # The listing is cached per folder; old folders are complete.
  list_times(ds)
  expect_equal(length(log$urls), 5)
  expect_true(file.exists(file.path(cache_dir("SIT_TEST"), "listing.rds")))
  expect_message(list_times(ds, c("2011-04-10", "2011-04-12"),
                            refresh = TRUE), "Listing 2 folders")
  expect_equal(basename(log$urls[-(1:5)]), c("03", "04"))
  expect_message(clear_cache("SIT_TEST", "catalog"), "Deleted 1")
  expect_false(file.exists(file.path(cache_dir("SIT_TEST"), "listing.rds")))

  html <- paste0('<html><a href="?C=N;O=D">Name</a> <a href="../">Up</a> ',
                 '<a href="f_20200101.nc">f</a> <a href="sub/">s</a> ',
                 '<a href="f%2020200102.nc">g</a></html>')
  httr2::local_mocked_responses(function(req) {
    httr2::response(200, body = charToRaw(html))
  })
  expect_equal(list_remote_dir("https://x.org/d"),
               c("f_20200101.nc", "f 20200102.nc"))
  httr2::local_mocked_responses(function(req) {
    httr2::response(500, body = charToRaw("oops"))
  })
  withr::local_options(satjoin.tries = 1)
  expect_error(list_remote_dir("https://x.org/d"), class = "dd_http_error")
})

test_that("FTP 'file not found' failures count as missing files", {
  e <- structure(class = c("httr2_failure", "error", "condition"),
                 list(message = "Failed to perform HTTP request.",
                      parent = simpleError("Remote file not found")))
  expect_true(is_missing_file(e))
  e$parent <- simpleError("The file does not exist")
  expect_true(is_missing_file(e))
  e$parent <- simpleError("Server denied you to change to the given directory")
  expect_true(is_missing_file(e))
  e$parent <- simpleError("Could not resolve host")
  expect_false(is_missing_file(e))
})
