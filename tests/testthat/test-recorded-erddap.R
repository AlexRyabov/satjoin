# Real ERDDAP responses recorded with httptest2 (tests/testthat/fixtures/
# http/<name>/). Offline, the recorded responses are replayed. To record
# again: delete the folder and run this file once with network access to
# coastwatch.pfeg.noaa.gov and DD_ONLINE_TESTS=true.
# The server prefix is stored as "cw/" to keep file paths under 100
# characters (portable tar files).

erddap_prefix <- "https://coastwatch.pfeg.noaa.gov/erddap/"

with_recorded <- function(name, code) {
  skip_if_not_installed("httptest2")
  dir <- test_path("fixtures", "http", name)
  if (!dir.exists(dir) &&
      !identical(Sys.getenv("DD_ONLINE_TESTS"), "true")) {
    skip(paste("No recorded responses in", dir))
  }
  # Recorded .R responses call find_mock_file() unqualified.
  suppressPackageStartupMessages(library(httptest2))
  # httptest2 applies the redactor to the request (mock file name, both
  # when recording and when replaying) and to the response (saved body).
  httptest2::set_redactor(function(x) {
    if (inherits(x, "httr2_request") || inherits(x$body, "httr2_path")) {
      # Requests, and downloaded (binary .nc) bodies: rewrite the URL only.
      x$url <- sub(erddap_prefix, "https://cw/", x$url, fixed = TRUE)
      x
    } else {
      httptest2::gsub_response(x, erddap_prefix, "https://cw/",
                               fixed = TRUE)
    }
  })
  on.exit(httptest2::set_redactor(NULL), add = TRUE)
  httptest2::with_mock_dir(dir, code)
}

# add_remote(closest, tolerance 0) against ERDDAP's own nearest-node value
# (griddap .csv for one point), both from the same recording.
check_nearest <- function(alias, meta, projected = FALSE,
                          registry = load_datasets()) {
  withr::local_options(satjoin.cache = withr::local_tempdir(),
                       satjoin.tries = 1)
  ds <- get_dataset(alias, registry)
  tol <- if (projected) list(x = 0, y = 0, time = 0) else
    list(lat = 0, lon = 0, time = 0)
  res <- add_remote(meta, ds, tolerance = tol, return = "both")
  m <- res$match
  expect_true(any(m$status == "ok"))
  for (i in which(m$status == "ok")) {
    k <- m$row_id[i]
    ref <- if (projected) {
      xy <- project_points(meta$lon[k], meta$lat[k], ds$crs)
      erddap_xy_value(ds, ds$variables[1], m$file_id[i], xy$y, xy$x)
    } else {
      erddap_point_value(ds, ds$variables[1], m$file_id[i], meta$lat[k],
                         meta$lon[k])
    }
    expect_equal(m$value[i], ref, tolerance = 1e-4,
                 label = paste(alias, "row", k))
  }
  invisible(res)
}

test_that("ERDDAP_MUR_SST_1D: recorded catalog, subset and nearest-node values", {
  with_recorded("mur", {
    meta <- data.frame(lat = c(79.03, 78.71), lon = c(2.04, -3.13),
                       date = c("2020-07-10", "2020-07-10"))
    res <- check_nearest("ERDDAP_MUR_SST_1D", meta)
    expect_equal(res$match$file_id[1], "2020-07-10T09:00:00Z")
  })
})

test_that("ERDDAP_MODIS_AQUA_CHL_8D: recorded 8-day composites, centre stamps", {
  with_recorded("chl", {
    # Cloud-free points (others are all_na at tolerance 0).
    meta <- data.frame(lat = c(80.02, 80.02), lon = c(7.48, 4.98),
                       date = c("2020-07-07", "2020-08-08"))
    res <- check_nearest("ERDDAP_MODIS_AQUA_CHL_8D", meta)
    m <- res$match
    stamp <- as.POSIXct(m$file_id, format = "%Y-%m-%dT%H:%M:%OSZ",
                        tz = "UTC")
    expect_true(all(stamp > m$file_time_start & stamp < m$file_time_end))
  })
})

test_that("ERDDAP_OCCCI_CHL_8D: recorded 8-day periods, start stamps", {
  with_recorded("oc", {
    meta <- data.frame(lat = c(80.02, 80.02), lon = c(7.48, 4.98),
                       date = c("2020-07-07", "2020-08-08"))
    res <- check_nearest("ERDDAP_OCCCI_CHL_8D", meta)
    m <- res$match
    stamp <- as.POSIXct(m$file_id, format = "%Y-%m-%dT%H:%M:%OSZ",
                        tz = "UTC")
    expect_equal(stamp, m$file_time_start)
  })
})

test_that("Kd490 daily aliases: recorded days, noon and start stamps", {
  with_recorded("kd1d", {
    # Off the cell edges (4 km grid nodes at 1/48 + k/24 deg), so the
    # nearest node is unique.
    meta <- data.frame(lat = c(78.51, 79.01), lon = c(5.01, 2.01),
                       date = c("2020-07-05", "2020-07-06"))
    day <- as.POSIXct(c("2020-07-05", "2020-07-06"), tz = "UTC")
    # MODIS stamps the day at noon, OC-CCI at 00:00; both cover one day.
    for (alias in c("ERDDAP_MODIS_AQUA_KD490_1D", "ERDDAP_OCCCI_KD490_1D")) {
      m <- check_nearest(alias, meta)$match
      expect_equal(m$file_time_start, day)
      expect_equal(m$file_time_end, day + 86400)
      expect_equal(m$sat_time, day + 43200)
      expect_true(all(m$dt_days == 0))
    }
  })
})

test_that("projected ERDDAP grid (EPSG:3411): recorded NSIDC CDR responses", {
  with_recorded("nsidc", {
    meta <- data.frame(lat = c(79.5, 78.2, 80.6, 77.9),
                       lon = c(-6, -2.5, 4, 11),
                       date = c("2020-03-10", "2020-03-10", "2020-07-10",
                                "2020-07-10"))
    reg <- load_datasets(test_path("fixtures", "registry-nsidc.yml"))
    check_nearest("ERDDAP_NSIDC_CDR_SIC_1D", meta, projected = TRUE,
                  registry = reg)
  })
})

test_that("recorded responses are all successful (no saved errors)", {
  dir <- test_path("fixtures", "http")
  skip_if_not(dir.exists(dir))
  mocks <- list.files(dir, pattern = "\\.R$", recursive = TRUE,
                      full.names = TRUE)
  # Plain .csv bodies are 200 by construction; .R mocks store the status.
  status <- vapply(mocks, function(f) {
    txt <- readLines(f, warn = FALSE)
    m <- regmatches(txt, regexpr("status_code = [0-9]+", txt))
    if (length(m) == 0) NA_character_ else sub("\\D+", "", m[1])
  }, character(1), USE.NAMES = FALSE)
  bad <- basename(mocks)[!is.na(status) & status != "200"]
  expect_length(bad, 0)
})
