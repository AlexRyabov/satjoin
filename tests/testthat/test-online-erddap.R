# Online checks against real servers (ERDDAP, Uni Bremen sea ice). Run only
# with DD_ONLINE_TESTS=true (network access to coastwatch.pfeg.noaa.gov and
# data.seaice.uni-bremen.de is needed).

skip_online <- function() {
  if (!identical(Sys.getenv("DD_ONLINE_TESTS"), "true")) {
    skip("Online tests are off (set DD_ONLINE_TESTS=true).")
  }
}

test_that("registry ERDDAP aliases: catalog, values in valid_range", {
  skip_online()
  withr::local_options(satjoin.cache = withr::local_tempdir())
  meta <- data.frame(lat = c(79.0, 78.8), lon = c(2.0, -3.0),
                     date = c("2020-07-10", "2020-08-05"))
  for (alias in c("ERDDAP_MUR_SST_1D", "ERDDAP_MODIS_AQUA_CHL_8D", "ERDDAP_OCCCI_CHL_8D", "ERDDAP_MODIS_AQUA_PAR_8D",
                   "ERDDAP_MODIS_AQUA_KD490_8D", "ERDDAP_OCCCI_KD490_8D")) {
    ds <- get_dataset(alias)
    cat <- list_times(ds, c("2020-07-01", "2020-08-31"))
    expect_gt(nrow(cat), 0)
    # Every period contains its own time stamp.
    stamp <- as.POSIXct(cat$file_id, format = "%Y-%m-%dT%H:%M:%OSZ",
                        tz = "UTC")
    expect_true(all(stamp >= cat$time_start & stamp < cat$time_end))
    out <- add_remote(meta, alias, tolerance = list(lat = 0.1, lon = 0.3),
                    method = "mean")
    chk <- check_match(out)
    expect_false(any(chk$problems$problem %in%
                       c("outside_time_window", "outside_space_window")))
  }
})

test_that("closest values agree with ERDDAP's own nearest-node values", {
  skip_online()
  withr::local_options(satjoin.cache = withr::local_tempdir())
  meta <- data.frame(lat = c(79.03, 78.71, 76.4), lon = c(2.04, -3.13, 10.2),
                     date = c("2020-07-10", "2020-07-10", "2020-08-05"))
  for (alias in c("ERDDAP_MUR_SST_1D", "ERDDAP_MODIS_AQUA_CHL_8D", "ERDDAP_OCCCI_CHL_8D", "ERDDAP_MODIS_AQUA_PAR_8D",
                   "ERDDAP_MODIS_AQUA_KD490_8D", "ERDDAP_OCCCI_KD490_8D")) {
    ds <- get_dataset(alias)
    var <- ds$variables[1]
    res <- add_remote(meta, alias, tolerance = list(lat = 0, lon = 0,
                                                  time = 0),
                    return = "both")
    m <- res$match
    for (i in which(m$status == "ok")) {
      ref <- erddap_point_value(ds, var, m$file_id[i], meta$lat[m$row_id[i]],
                                meta$lon[m$row_id[i]])
      expect_equal(m$value[i], ref, tolerance = 1e-4,
                   label = paste(alias, "row", m$row_id[i]))
    }
  }
})

test_that("ERDDAP_NSIDC_CDR_SIC_1D (projected ERDDAP grid) agrees with ERDDAP's nodes", {
  skip_online()
  withr::local_options(satjoin.cache = withr::local_tempdir())
  ds <- get_dataset("ERDDAP_NSIDC_CDR_SIC_1D")
  meta <- data.frame(lat = c(79.5, 78.2, 80.6, 77.9),
                     lon = c(-6, -2.5, 4, 11),
                     date = c("2020-03-10", "2020-03-10", "2020-07-10",
                              "2020-07-10"))
  res <- add_remote(meta, ds, tolerance = list(x = 0, y = 0, time = 0),
                  return = "both")
  m <- res$match
  expect_true(all(m$status %in% c("ok", "all_na")))
  xy <- project_points(meta$lon, meta$lat, ds$crs)
  for (i in which(m$status == "ok")) {
    k <- m$row_id[i]
    ref <- erddap_xy_value(ds, ds$variables[1], m$file_id[i], xy$y[k],
                           xy$x[k])
    expect_equal(m$value[i], ref, tolerance = 1e-4,
                 label = paste("NSIDC row", k))
  }
})

test_that("UB_AMSR_ASI_SIC_1D: download, both satellites, gap, file CRS", {
  skip_online()
  withr::local_options(satjoin.cache = withr::local_tempdir())
  ds <- get_dataset("UB_AMSR_ASI_SIC_1D")
  meta <- data.frame(lat = c(79.5, 80.6, 79.5), lon = c(-6, 4, -6),
                     date = c("2011-03-10", "2020-03-10", "2012-01-15"))
  res <- add_remote(meta, ds, tolerance = list(x = 0, y = 0, time = 0),
                  return = "both")
  m <- res$match
  expect_equal(m$status[m$row_id == 3], "no_file")  # AMSR-E/AMSR2 gap
  files <- list.files(file.path(cache_dir("UB_AMSR_ASI_SIC_1D"), "files"),
                      full.names = TRUE)
  expect_length(files, 2)
  for (i in which(m$status == "ok")) {
    f <- files[grepl(gsub("-", "", meta$date[m$row_id[i]]), files)]
    r <- suppressWarnings(terra::rast(f, subds = "z"))
    xy <- project_points(meta$lon[m$row_id[i]], meta$lat[m$row_id[i]],
                         ds$crs)
    ref <- terra::extract(r, cbind(xy$x, xy$y))[[1]]
    expect_equal(m$value[i], ref, tolerance = 1e-5)
  }
})
