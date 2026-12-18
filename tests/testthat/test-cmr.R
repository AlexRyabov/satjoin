# NASA Earthdata (source "cmr"): CMR granule search and downloads with
# Earthdata Login, against mocked servers. Files are synthetic NASA L3m
# grids (lat/lon, no time axis) around Fram Strait.

par_fun <- function(lat, lon, day) 50 - (lat - 75) + 0.1 * lon + 0.01 * day
par_lon <- seq(-9.9, 9.9, by = 0.2)
par_lat <- seq(75.1, 82.9, by = 0.2)

# One L3m-like NetCDF file per period start; returns paths named by file id.
make_par_files <- function(dir, starts, ids) {
  paths <- vapply(seq_along(starts), function(i) {
    r <- grid_raster(par_lon, par_lat, function(lat, lon) {
      par_fun(lat, lon, day_number(starts[i]))
    })
    names(r) <- "par"
    path <- file.path(dir, ids[i])
    terra::writeCDF(r, path, varname = "par", overwrite = TRUE)
    path
  }, character(1))
  stats::setNames(paths, ids)
}

par_id <- function(start, end) {
  paste0("AQUA_MODIS.", gsub("-", "", start), "_", gsub("-", "", end),
         ".L3m.8D.PAR.par.4km.nc")
}

# A CMR granule entry as in granules.json.
cmr_entry <- function(id, start, end, updated = "2025-01-01T00:00:00Z") {
  list(
    producer_granule_id = id,
    time_start = paste0(start, "T00:00:00.000Z"),
    time_end = paste0(end, "T23:59:59.000Z"),
    updated = updated,
    links = list(
      list(rel = "http://esipfed.org/ns/fedsearch/1.1/data#",
           href = paste0("https://archive.example.org/public/", id)),
      list(rel = "http://esipfed.org/ns/fedsearch/1.1/s3#",
           href = paste0("s3://public/", id)),
      list(rel = "http://esipfed.org/ns/fedsearch/1.1/metadata#",
           href = "https://archive.example.org/s3credentials"),
      list(rel = "http://esipfed.org/ns/fedsearch/1.1/data#",
           href = "https://search.earthdata.nasa.gov/search/granules?p=C1")
    )
  )
}

cmr_page <- function(entries, after = NULL) {
  body <- jsonlite::toJSON(list(feed = list(entry = entries)),
                           auto_unbox = TRUE)
  headers <- list(`Content-Type` = "application/json")
  if (!is.null(after)) headers[["CMR-Search-After"]] <- after
  httr2::response(200, headers = headers, body = charToRaw(body))
}

par_ds <- function(...) {
  entry <- list(
    source = "cmr", dataset_id = "MODISA_L3m_PAR",
    catalog = list(type = "cmr", version = "2022.0", provider = "OB_CLOUD",
                   filename_filter = "*.L3m.8D.PAR.par.4km.nc"),
    variables = "par", dims = list(lat = "lat", lon = "lon", time = "time"),
    lon_range = c(-180, 180), crs = "EPSG:4326", period = "8 days",
    default_tolerance = list(lat = 0.1, lon = 0.1, time = "4 days")
  )
  ds <- new_dataset("PAR_TEST", utils::modifyList(entry, list(...)))
  expect_length(validate_dataset("PAR_TEST", unclass(ds)), 0)
  ds
}

starts <- c("2024-06-25", "2024-07-03", "2024-07-11")
ends <- c("2024-07-02", "2024-07-10", "2024-07-18")

test_that("cmr catalog: pages, half-open periods, duplicates, links", {
  log <- new.env()
  log$reqs <- list()
  httr2::local_mocked_responses(function(req) {
    log$reqs <- c(log$reqs, list(req))
    if (is.null(req$headers[["CMR-Search-After"]])) {
      cmr_page(list(cmr_entry(par_id(starts[1], ends[1]), starts[1], ends[1]),
                    cmr_entry(par_id(starts[2], ends[2]), starts[2], ends[2],
                              "2025-01-01T00:00:00Z")),
               after = "token-1")
    } else {
      # Second page: a newer revision of the second granule and the third.
      cmr_page(list(cmr_entry(par_id(starts[2], ends[2]), starts[2], ends[2],
                              "2026-07-01T00:00:00Z"),
                    cmr_entry(par_id(starts[3], ends[3]), starts[3], ends[3])))
    }
  })
  withr::local_options(satjoin.cmr_page_size = 2)
  ds <- par_ds()
  cat <- list_times(ds, c("2024-06-28", "2024-07-12"))
  expect_length(log$reqs, 2)
  expect_equal(log$reqs[[2]]$headers[["CMR-Search-After"]], "token-1")
  q <- httr2::url_parse(log$reqs[[1]]$url)$query
  expect_equal(q$short_name, "MODISA_L3m_PAR")
  expect_equal(q$version, "2022.0")
  expect_equal(q$provider, "OB_CLOUD")
  expect_equal(q$readable_granule_name, "*.L3m.8D.PAR.par.4km.nc")
  expect_equal(q[["options[readable_granule_name][pattern]"]], "true")
  expect_equal(q$temporal, "2024-06-28T00:00:00Z,2024-07-12T00:00:00Z")
  expect_equal(nrow(cat), 3)
  expect_equal(cat$file_id, par_id(starts, ends))
  expect_equal(cat$time_start, utc(starts))
  expect_equal(cat$time_end, utc(ends) + 86400)
  expect_equal(cat$url, paste0("https://archive.example.org/public/",
                               par_id(starts, ends)))
  # The catalog is not cached: the next call searches again.
  list_times(ds, c("2024-06-28", "2024-07-12"))
  expect_length(log$reqs, 4)
})

test_that("cmr catalog: no granules gives an empty catalog", {
  httr2::local_mocked_responses(function(req) cmr_page(list()))
  cat <- list_times(par_ds(), c("2001-01-01", "2001-01-10"))
  expect_equal(nrow(cat), 0)
})

# Mocked archive with Earthdata Login: the archive redirects to the login
# host, which checks basic auth and redirects back; the archive then
# redirects to the file host. Requests are logged with their auth header.
local_earthdata_server <- function(files, user = "u", password = "p",
                                   login = "https://urs.earthdata.nasa.gov",
                                   archive_status = NULL,
                                   login_error = NULL,
                                   env = parent.frame()) {
  log <- new.env()
  log$hits <- list()
  good <- paste("Basic", jsonlite::base64_enc(paste0(user, ":", password)))
  httr2::local_mocked_responses(function(req) {
    u <- httr2::url_parse(req$url)
    auth <- httr2::req_get_headers(req, "reveal")[["Authorization"]]
    log$hits <- c(log$hits, list(list(host = u$hostname, auth = auth)))
    redirect <- function(to) httr2::response(302, headers = list(Location = to))
    if (u$hostname == "archive.example.org" && startsWith(u$path, "/public/")) {
      if (!is.null(archive_status)) return(httr2::response(archive_status))
      return(redirect(paste0(login, "/oauth/authorize",
                             "?state=", basename(u$path))))
    }
    if (u$hostname == "urs.earthdata.nasa.gov" && u$path != "/login-done") {
      if (!identical(auth, good)) {
        return(httr2::response(401, body = charToRaw(
          "Credentials (username, password) are invalid")))
      }
      if (!is.null(login_error)) {
        # As Earthdata does: unencoded spaces in error_msg.
        return(redirect(paste0("https://archive.example.org/login?error=",
                               "access_denied&state=x&error_msg=",
                               login_error)))
      }
      return(redirect(paste0("/login-done?state=", u$query$state)))
    }
    if (u$path == "/login-done") {
      # Relative location on the login host, then on to the file host.
      return(redirect(paste0("https://files.example.org/", u$query$state,
                             "?Signature=a/b+c==&Key-Pair-Id=K")))
    }
    if (u$hostname == "files.example.org") {
      # A signed link (as CloudFront): the query must arrive as sent.
      if (!grepl("?Signature=a/b+c==&Key-Pair-Id=K", req$url, fixed = TRUE)) {
        return(httr2::response(403))
      }
      f <- unname(files[basename(u$path)])
      if (is.na(f)) return(httr2::response(404))
      return(httr2::response(200, body = readBin(f, "raw",
                                                 file.info(f)$size)))
    }
    httr2::response(500)
  }, env = env)
  log
}

test_that("earthdata_download: password only to the login host", {
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "p")
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts[1], par_id(starts[1], ends[1]))
  log <- local_earthdata_server(files)
  dest <- file.path(withr::local_tempdir(), "a.nc")
  earthdata_download(paste0("https://archive.example.org/public/",
                            names(files)), dest)
  expect_true(file.exists(dest))
  expect_equal(unname(tools::md5sum(dest)), unname(tools::md5sum(files)))
  hosts <- vapply(log$hits, `[[`, "", "host")
  has_auth <- vapply(log$hits, function(h) !is.null(h$auth), TRUE)
  expect_equal(hosts, c("archive.example.org", "urs.earthdata.nasa.gov",
                        "urs.earthdata.nasa.gov", "files.example.org"))
  # Sent to the login host only (the second login-host request is the
  # relative redirect, which carries the auth again: same host).
  expect_equal(has_auth, c(FALSE, TRUE, TRUE, FALSE))
  expect_false(file.exists(paste0(dest, ".tmp")))
})

test_that("earthdata_download: wrong login, missing login, missing file", {
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts[1], par_id(starts[1], ends[1]))
  url <- paste0("https://archive.example.org/public/", names(files))
  dest <- file.path(withr::local_tempdir(), "a.nc")
  local_earthdata_server(files)
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "bad")
  err <- expect_error(earthdata_download(url, dest), "refused")
  # Not a per-file fetch error: add_remote() stops instead of trying the
  # next files (Earthdata locks the profile after repeated failures).
  expect_s3_class(err, "dd_auth_error")
  expect_false(inherits(err, "dd_fetch_error"))
  expect_false(grepl("bad", conditionMessage(err)))
  withr::local_envvar(EARTHDATA_USERNAME = "", EARTHDATA_PASSWORD = "")
  expect_error(earthdata_download(url, dest), "EARTHDATA_USERNAME")
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "p")
  err <- expect_error(earthdata_download(
    "https://archive.example.org/public/none.nc", dest), "not found")
  expect_s3_class(err, "dd_missing_file")
  expect_false(file.exists(dest))
})

test_that("add_remote with source cmr: values, periods, cache", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "p")
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts, par_id(starts, ends))
  log <- local_earthdata_server(files)
  local_mocked_bindings(cmr_search = function(ds, time_range = NULL) {
    lapply(seq_along(starts), function(i) {
      cmr_entry(par_id(starts[i], ends[i]), starts[i], ends[i])
    })
  })
  meta <- data.frame(lat = c(79.1, 78.5, 80.3), lon = c(2.1, -3.3, 5.5),
                     date = c("2024-07-05", "2024-07-05", "2024-07-12"))
  res <- add_remote(meta, par_ds(), tolerance = list(lat = 0, lon = 0,
                                                     time = 0),
                    return = "both")
  m <- res$match
  expect_equal(m$status, rep("ok", 3))
  expect_equal(m$file_id, par_id(starts[c(2, 2, 3)], ends[c(2, 2, 3)]))
  expect_equal(m$file_time_start, utc(starts[c(2, 2, 3)]))
  expect_equal(m$file_time_end, utc(ends[c(2, 2, 3)]) + 86400)
  expect_equal(m$value, par_fun(m$sat_lat, m$sat_lon,
                                day_number(starts[c(2, 2, 3)])),
               tolerance = 1e-4)
  expect_equal(res$data$PAR_TEST_par, m$value)
  # Two files downloaded once each; a second call reads the cache.
  n_file_hits <- function() {
    sum(vapply(log$hits, `[[`, "", "host") == "files.example.org")
  }
  expect_equal(n_file_hits(), 2)
  add_remote(meta, par_ds(), tolerance = list(lat = 0, lon = 0, time = 0))
  expect_equal(n_file_hits(), 2)
})

test_that("registry NASA PAR aliases are valid cmr datasets", {
  for (alias in "NASA_MODIS_AQUA_PAR_8D") {
    ds <- get_dataset(alias)
    expect_equal(ds$source, "cmr")
    expect_equal(ds$catalog$type, "cmr")
    expect_match(ds$catalog$filename_filter, "\\.PAR\\.par\\.4km\\.nc$")
  }
})

test_that("earthdata_download: https only for the password, archive refusal", {
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "p")
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts[1], par_id(starts[1], ends[1]))
  url <- paste0("https://archive.example.org/public/", names(files))
  dest <- file.path(withr::local_tempdir(), "a.nc")
  log <- local_earthdata_server(files, login = "http://urs.earthdata.nasa.gov")
  err <- expect_error(earthdata_download(url, dest), "unencrypted")
  expect_s3_class(err, "dd_fetch_error")
  expect_false(any(vapply(log$hits, function(h) !is.null(h$auth), TRUE)))
  local_earthdata_server(files, archive_status = 403)
  err <- expect_error(earthdata_download(url, dest), "refused access")
  expect_match(conditionMessage(err), "Earthdata profile")
})

test_that("cmr periods: end in the last second rounds up to midnight", {
  e <- cmr_entry("x.nc", "2024-07-03", "2024-07-10")
  e2 <- e
  e2$time_end <- "2024-07-10T23:59:59.999Z"
  e3 <- e
  e3$time_end <- "2024-07-10T12:00:00Z"
  g <- cmr_granule_table(list(e, e2, e3))
  expect_equal(g$time_end, utc(c("2024-07-11 00:00:00", "2024-07-11 00:00:00",
                                 "2024-07-10 12:00:00")))
})

test_that("cmr cache keeps only crops, reused when they cover the request", {
  cache <- withr::local_tempdir()
  withr::local_options(satjoin.cache = cache)
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "p")
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts[2], par_id(starts[2], ends[2]))
  log <- local_earthdata_server(files)
  local_mocked_bindings(cmr_search = function(ds, time_range = NULL) {
    list(cmr_entry(par_id(starts[2], ends[2]), starts[2], ends[2]))
  })
  hits <- function() {
    sum(vapply(log$hits, `[[`, "", "host") == "files.example.org")
  }
  tol <- list(lat = 0, lon = 0, time = 0)
  meta <- data.frame(lat = c(79.1, 78.5), lon = c(2.1, -3.3),
                     date = "2024-07-05")
  add_remote(meta, par_ds(), tolerance = tol)
  expect_equal(hits(), 1)
  cached <- list.files(cache, recursive = TRUE)
  cached <- cached[!grepl("catalog", cached)]
  expect_equal(basename(cached),
               paste0(par_id(starts[2], ends[2]), "__78_80_-4_3.tif"))
  expect_false(any(grepl("\\.nc$", cached)))
  # Inside the cached crop: no download, same values as from the file.
  inside <- data.frame(lat = 79.5, lon = 0.3, date = "2024-07-06")
  res <- add_remote(inside, par_ds(), tolerance = tol, return = "both")
  expect_equal(hits(), 1)
  expect_equal(res$match$value,
               par_fun(res$match$sat_lat, res$match$sat_lon,
                       day_number(starts[2])), tolerance = 1e-4)
  # Outside but near: downloaded again, merged into one crop.
  outside <- data.frame(lat = 80.5, lon = 3.5, date = "2024-07-06")
  res <- add_remote(outside, par_ds(), tolerance = tol, return = "both")
  expect_equal(hits(), 2)
  expect_equal(res$match$status, "ok")
  crops <- list.files(file.path(cache, "PAR_TEST", "files"))
  expect_equal(crops, paste0(par_id(starts[2], ends[2]), "__78_81_-4_4.tif"))
  # The merged crop still serves the first stations without a download.
  add_remote(meta, par_ds(), tolerance = tol)
  expect_equal(hits(), 2)
  # A damaged crop is removed and the file downloaded again.
  writeLines("broken", file.path(cache, "PAR_TEST", "files", crops[1]))
  res <- suppressWarnings(add_remote(meta, par_ds(), tolerance = tol,
                                     return = "both"))
  expect_equal(unique(res$match$status), "fetch_error")
  expect_length(list.files(file.path(cache, "PAR_TEST", "files")), 0)
  add_remote(meta, par_ds(), tolerance = tol)
  expect_equal(hits(), 3)
})

test_that("cmr datasets need a collection version", {
  entry <- unclass(par_ds())
  entry$catalog$version <- NULL
  expect_match(validate_dataset("PAR_TEST", entry), "catalog.version",
               all = FALSE)
})

test_that("cmr crops of distant regions are kept apart", {
  cache <- withr::local_tempdir()
  withr::local_options(satjoin.cache = cache)
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "p")
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts[2], par_id(starts[2], ends[2]))
  log <- local_earthdata_server(files)
  local_mocked_bindings(cmr_search = function(ds, time_range = NULL) {
    list(cmr_entry(par_id(starts[2], ends[2]), starts[2], ends[2]))
  })
  tol <- list(lat = 0, lon = 0, time = 0)
  add_remote(data.frame(lat = 75.5, lon = -9.5, date = "2024-07-05"),
             par_ds(), tolerance = tol)
  res <- add_remote(data.frame(lat = 82.5, lon = 9.5, date = "2024-07-05"),
                    par_ds(), tolerance = tol, return = "both")
  expect_equal(res$match$status, "ok")
  crops <- list.files(file.path(cache, "PAR_TEST", "files"))
  expect_equal(sort(crops), sort(paste0(par_id(starts[2], ends[2]),
                                        c("__75_76_-10_-9.tif",
                                          "__82_83_9_10.tif"))))
  expect_match(terra::describe(file.path(cache, "PAR_TEST", "files",
                                         crops[1])), "DEFLATE", all = FALSE)
})

test_that("a refused login stops add_remote at the first file", {
  withr::local_options(satjoin.cache = withr::local_tempdir())
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "bad")
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts, par_id(starts, ends))
  log <- local_earthdata_server(files)
  local_mocked_bindings(cmr_search = function(ds, time_range = NULL) {
    lapply(seq_along(starts), function(i) {
      cmr_entry(par_id(starts[i], ends[i]), starts[i], ends[i])
    })
  })
  meta <- data.frame(lat = c(79.1, 80.3), lon = c(2.1, 5.5),
                     date = c("2024-07-05", "2024-07-12"))
  expect_error(add_remote(meta, par_ds(), tolerance = list(lat = 0, lon = 0,
                                                           time = 0)),
               class = "dd_auth_error")
  login_hits <- vapply(log$hits, `[[`, "", "host") == "urs.earthdata.nasa.gov"
  expect_equal(sum(login_hits), 1)
})

test_that("a licence not agreed in the profile gives a clear error", {
  dir <- withr::local_tempdir()
  files <- make_par_files(dir, starts[1], par_id(starts[1], ends[1]))
  url <- paste0("https://archive.example.org/public/", names(files))
  dest <- file.path(withr::local_tempdir(), "a.nc")
  withr::local_envvar(EARTHDATA_USERNAME = "u", EARTHDATA_PASSWORD = "p")
  local_earthdata_server(files, login_error = paste(
    "Please update your profile for application required attributes",
    "Agreed To Meris Eula,Agreed To Sentinel Eula"))
  err <- expect_error(earthdata_download(url, dest), "access_denied")
  expect_s3_class(err, "dd_auth_error")
  expect_match(conditionMessage(err), "Agreed To Meris Eula")
  expect_match(conditionMessage(err), "profile")
  expect_false(file.exists(dest))
})

