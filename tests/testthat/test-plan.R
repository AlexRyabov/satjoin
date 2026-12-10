utc <- function(x) as.POSIXct(x, tz = "UTC")

# Catalog of 8-day composites starting 2011-06-26, 07-04, 07-12, 07-20.
cat8 <- function() {
  s <- utc(c("2011-06-26", "2011-07-04", "2011-07-12", "2011-07-20"))
  catalog_rows(s, s + 8 * 86400, paste0("F", 1:4, ".nc"))
}

ds_geo <- local_dataset("PLAN_TEST", path = tempdir(), variables = "v")

pts <- function(time, lat = 79, lon = 2) {
  data.frame(point_id = seq_along(time), lat = lat, lon = lon,
             time = utc(time))
}

sel <- function(plan) plan$assign[plan$assign$selected, ]

test_that("a point inside a period gets that step with dt = 0", {
  p <- plan_requests(pts("2011-07-08 12:00"), cat8(), ds_geo)
  s <- sel(p)
  expect_equal(s$file_id, "F2.nc")
  expect_equal(s$dt_days, 0)
  expect_equal(s$dt_center_days, -0.5)
  expect_s3_class(p, "dd_plan")
})

test_that("period ends are exclusive: the boundary belongs to the next step", {
  s <- sel(plan_requests(pts("2011-07-12 00:00"), cat8(), ds_geo))
  expect_equal(s$file_id, "F3.nc")
  s <- sel(plan_requests(pts("2011-07-11 23:59"), cat8(), ds_geo))
  expect_equal(s$file_id, "F2.nc")
})

test_that("a midnight time with tolerance picks the day that contains it", {
  days <- utc(c("2020-06-30", "2020-07-01", "2020-07-02"))
  cat <- catalog_rows(days, days + 86400, c("D0.nc", "D1.nc", "D2.nc"))
  p <- plan_requests(pts("2020-07-01 00:00"), cat, ds_geo,
                     tolerance = list(time = "0.5 days"))
  expect_equal(nrow(p$assign), 2)
  expect_equal(sel(p)$file_id, "D1.nc")
  expect_equal(p$assign$rank[p$assign$file_id == "D0.nc"], 2L)
})

test_that("mean over overlapping periods warns about pseudo-replicates", {
  days <- utc(c("2020-06-29", "2020-06-30", "2020-07-01"))
  rolling <- catalog_rows(days, days + 7 * 86400,
                          c("W0.nc", "W1.nc", "W2.nc"))
  tol <- list(time = "1 day")
  expect_warning(plan_requests(pts("2020-07-02"), rolling, ds_geo,
                               tolerance = tol, method = "mean"),
                 "overlap")
  expect_no_warning(plan_requests(pts("2020-07-02"), rolling, ds_geo,
                                  tolerance = tol))
  expect_no_warning(plan_requests(pts("2011-07-14"), cat8(), ds_geo,
                                  tolerance = list(time = "7 days"),
                                  method = "mean"))
})

test_that("between periods: no file without tolerance, nearest with it", {
  # Gap: catalog without the 07-12 step.
  cat <- cat8()[-3, ]
  p0 <- plan_requests(pts("2011-07-14"), cat, ds_geo)
  expect_true(is.na(p0$assign$step))
  expect_equal(nrow(p0$files), 0)

  p <- plan_requests(pts("2011-07-14"), cat, ds_geo,
                     tolerance = list(time = "3 days"))
  # 07-14 is 2 days after F2 ends (07-12) and 6 days before F4 starts.
  expect_equal(p$assign$file_id, "F2.nc")
  expect_equal(p$assign$dt_days, -2)
  p7 <- plan_requests(pts("2011-07-14"), cat, ds_geo,
                      tolerance = list(time = "7 days"))
  expect_equal(nrow(p7$assign), 2)
  expect_equal(sel(p7)$file_id, "F2.nc")
  expect_equal(sort(p7$assign$dt_days), c(-2, 6))
})

test_that("closest ties go to the nearer centre, then the earlier step", {
  # Overlapping daily and 3-day steps that both contain the point.
  s <- utc(c("2020-07-01", "2020-07-02"))
  # A: 07-01..07-05 (centre 07-03 00:00), B: 07-02..07-03 (centre 07-02 12h)
  cat <- catalog_rows(s, s + c(4, 1) * 86400, c("A.nc", "B.nc"))
  s1 <- sel(plan_requests(pts("2020-07-02 12:00"), cat, ds_geo))
  expect_equal(s1$file_id, "B.nc")
  # Same centres: earlier start wins.
  cat2 <- catalog_rows(utc(c("2020-07-02", "2020-07-02")),
                       utc(c("2020-07-03", "2020-07-03")),
                       c("X.nc", "Y.nc"))
  s2 <- sel(plan_requests(pts("2020-07-02 06:00"), cat2, ds_geo))
  expect_equal(s2$file_id, "X.nc")
})

test_that("mean keeps all overlapping steps", {
  p <- plan_requests(pts("2011-07-12"), cat8(), ds_geo,
                     tolerance = list(time = "5 days"), method = "mean")
  expect_equal(p$assign$file_id, c("F2.nc", "F3.nc"))
  expect_true(all(p$assign$selected))
  expect_equal(p$files$n_points, c(1L, 1L))
})

test_that("one region per file covers its points plus the tolerance", {
  points <- pts(c("2011-07-05", "2011-07-06", "2011-07-13"),
                lat = c(79, 80, 78.5), lon = c(-2, 4, 0))
  p <- plan_requests(points, cat8(), ds_geo,
                     tolerance = list(lat = 0.5, lon = 1))
  f <- p$files
  expect_equal(f$file_id, c("F2.nc", "F3.nc"))
  expect_equal(f$n_points, c(2L, 1L))
  expect_equal(unlist(f[1, c("lon_min", "lon_max", "lat_min", "lat_max")]),
               c(lon_min = -3, lon_max = 5, lat_min = 78.5, lat_max = 80.5))
  expect_equal(unlist(f[2, c("lon_min", "lon_max")]),
               c(lon_min = -1, lon_max = 1))
})

test_that("regions across the dateline use the short way round", {
  points <- pts(c("2011-07-05", "2011-07-06"), lat = 10,
                lon = c(179.5, -179.5))
  p <- plan_requests(points, cat8(), ds_geo,
                     tolerance = list(lon = 0.2))
  expect_equal(unlist(p$files[1, c("lon_min", "lon_max")]),
               c(lon_min = 179.3, lon_max = -179.3))
})

test_that("lon_cover() handles single points, edges and full circles", {
  expect_equal(lon_cover(5, 1), c(4, 6))
  expect_equal(lon_cover(179.9, 0.1), c(179.8, 180))
  # Largest gap (-170 -> 0, first of two equal gaps) is left out.
  expect_equal(lon_cover(c(-170, 0, 170), 1), c(-1, -169))
  expect_equal(lon_cover(c(-90, 90), 100), c(-180, 180))
})

test_that("projected datasets get regions in grid units", {
  ds_xy <- local_dataset("PLAN_XY", path = tempdir(), variables = "v",
                         dims = list(x = "x", y = "y", time = "time"),
                         crs = "EPSG:3413")
  points <- pts(c("2011-07-05", "2011-07-06"), lat = c(79, 80),
                lon = c(-2, 4))
  p <- plan_requests(points, cat8(), ds_xy,
                     tolerance = list(x = 10000, y = 10000))
  xy <- project_points(points$lon, points$lat, "EPSG:3413")
  f <- p$files
  expect_named(f, c("step", "file_id", "n_points", "x_min", "x_max",
                    "y_min", "y_max"))
  expect_equal(f$x_min, min(xy$x) - 10000)
  expect_equal(f$y_max, max(xy$y) + 10000)
  expect_error(plan_requests(points, cat8(), ds_xy,
                             tolerance = list(lat = 1)), "Unknown axis")
})

test_that("tolerances combine user values, dataset defaults and 0", {
  ds <- local_dataset("TOL_TEST", path = tempdir(), variables = "v",
                      default_tolerance = list(lat = 0.1, lon = 0.2,
                                               time = "4 days"))
  expect_equal(resolve_tolerance(NULL, ds),
               list(lat = 0.1, lon = 0.2, time = 4))
  expect_equal(resolve_tolerance(list(time = "12 hours", lat = 1), ds),
               list(lat = 1, lon = 0.2, time = 0.5))
  expect_equal(resolve_tolerance(c(lat = 2), ds)$lat, 2)
  expect_equal(resolve_tolerance(NULL, ds_geo),
               list(lat = 0, lon = 0, time = 0))
  expect_error(resolve_tolerance(list(lat = -1), ds), "non-negative")
  expect_error(resolve_tolerance(list(1, 2), ds), "named list")
  expect_error(resolve_tolerance(list(depth = 5), ds), "Unknown axis")
  expect_error(resolve_tolerance(list(time = "5 parsecs"), ds), "unit")
})

test_that("plan_requests() validates inputs", {
  expect_error(plan_requests(data.frame(a = 1), cat8(), ds_geo), "columns")
  bad <- pts("2011-07-05")
  bad$time <- "2011-07-05"
  expect_error(plan_requests(bad, cat8(), ds_geo), "POSIXct")
  expect_error(plan_requests(rbind(pts("2011-07-05"), pts("2011-07-06")),
                             cat8(), ds_geo), "unique")
  expect_error(plan_requests(pts("2011-07-05"), data.frame(), ds_geo),
               "list_times")
  expect_error(plan_requests(pts("2011-07-05"), cat8(), ds_geo,
                             method = "max"), "closest")
})

test_that("plan works end-to-end with a local catalog and real points", {
  dir <- withr::local_tempdir()
  make_test_grid(dir, c("2011-07-04", "2011-07-12", "2011-07-20"))
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  m <- read_metadata(test_path("fixtures", "meta_small.csv"))
  std <- standardize_meta(m, c(lat = "Latitude", lon = "Longitude",
                               time = "date"))
  u <- unique_points(std)
  p <- plan_requests(u$points, list_times(ds), ds,
                     tolerance = list(lat = 0.1, lon = 0.1))
  # Only ST01 (2011-07-01) is near the catalog, but outside all periods.
  expect_true(all(is.na(p$assign$step)))
  p2 <- plan_requests(u$points, list_times(ds), ds,
                      tolerance = list(time = "3 days"))
  s <- sel(p2)
  expect_equal(s$file_id[s$point_id == 1], list_times(ds)$file_id[1])
  expect_equal(s$dt_days[s$point_id == 1], 3)
  expect_output(print(p2), NA)
  expect_identical(p2$catalog, list_times(ds))
})

test_that("network catalogs are cached in catalog.rds; refresh rebuilds", {
  root <- withr::local_tempdir()
  withr::local_options(satjoin.cache = root)
  calls <- 0
  catalog_times.fakecat <- function(type, ds, ...) {
    calls <<- calls + 1
    s <- utc("2020-07-01") + (calls - 1) * 86400
    catalog_rows(s, s + 86400, "remote.nc")
  }
  registerS3method("catalog_times", "fakecat", catalog_times.fakecat,
                   envir = asNamespace("satjoin"))
  ds <- new_dataset("FAKE_NET", list(source = "erddap", dataset_id = "x",
                                     url = "u", variables = "v",
                                     catalog = list(type = "fakecat")))
  a <- list_times(ds)
  b <- list_times(ds)
  expect_equal(calls, 1)
  expect_equal(a, b)
  expect_true(file.exists(file.path(root, "FAKE_NET", "catalog.rds")))
  c <- list_times(ds, refresh = TRUE)
  expect_equal(calls, 2)
  expect_equal(format(c$time_start), "2020-07-02")
  # A changed dataset definition invalidates the cache.
  ds$dataset_id <- "y"
  list_times(ds)
  expect_equal(calls, 3)
  expect_error(list_times(ds, refresh = NA), "refresh")
})

test_that("cached catalogs are rebuilt for newer dates, TTL and schema", {
  root <- withr::local_tempdir()
  withr::local_options(satjoin.cache = root)
  last <- utc("2020-07-31")
  calls <- 0
  catalog_times.growcat <- function(type, ds, ...) {
    calls <<- calls + 1
    s <- seq(utc("2020-07-01"), last, by = "1 day")
    catalog_rows(s, s + 86400, paste0("d", format(s, "%Y%m%d"), ".nc"))
  }
  registerS3method("catalog_times", "growcat", catalog_times.growcat,
                   envir = asNamespace("satjoin"))
  ds <- new_dataset("GROW_NET", list(source = "erddap", dataset_id = "x",
                                     url = "u", variables = "v",
                                     catalog = list(type = "growcat")))
  expect_equal(nrow(list_times(ds, c("2020-07-10", "2020-07-20"))), 11)
  expect_equal(calls, 1)
  # Inside the cached range: no rebuild.
  list_times(ds, c("2020-07-01", "2020-07-30"))
  expect_equal(calls, 1)
  # Provider has new files, but the cache is fresh (< 1 day): no rebuild,
  # only a message (e.g. finished dataset or NRT delay).
  last <- utc("2020-08-15")
  expect_message(
    cat <- list_times(ds, c("2020-08-01", "2020-08-05")),
    "not rebuilt"
  )
  expect_equal(calls, 1)
  expect_equal(nrow(cat), 0)
  # Once the cache is older than a day, a request for August rebuilds it.
  f <- file.path(root, "GROW_NET", "catalog.rds")
  old <- readRDS(f)
  old$created <- Sys.time() - 2 * 86400
  saveRDS(old, f)
  cat <- list_times(ds, c("2020-08-01", "2020-08-05"))
  expect_equal(calls, 2)
  expect_equal(nrow(cat), 5)
  # TTL: zero days forces a rebuild.
  withr::local_options(satjoin.catalog_ttl = 0)
  list_times(ds, c("2020-07-01", "2020-07-02"))
  expect_equal(calls, 3)
  withr::local_options(satjoin.catalog_ttl = NULL)
  # Old schema in the file is not accepted.
  old <- readRDS(f)
  old$key$schema <- 0L
  saveRDS(old, f)
  list_times(ds, c("2020-07-01", "2020-07-02"))
  expect_equal(calls, 4)
})
