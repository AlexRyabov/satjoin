# Spatial windows in km and Gaussian averaging (method "gauss") for
# add_remote() and add_insitu(), on synthetic grids and profiles.

# Reference: all cells of `r` within `km` of the point (or containing it),
# their distances and values, computed without the package's window code.
ref_cells <- function(r, lat, lon, km) {
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  d <- haversine_km(lat, lon, xy[, 2], xy[, 1])
  contain <- seq_len(terra::ncell(r)) == terra::cellFromXY(r, cbind(lon, lat))
  keep <- d <= km + 1e-9 | contain
  data.frame(lat = xy[keep, 2], lon = xy[keep, 1], d = d[keep],
             value = terra::values(r)[keep, 1])
}

ref_gauss <- function(cells, sigma) {
  cells <- cells[!is.na(cells$value), ]
  w <- exp(-cells$d^2 / (2 * sigma^2))
  list(value = sum(w * cells$value) / sum(w), n = nrow(cells),
       n_eff = sum(w)^2 / sum(w^2),
       sd = sqrt(sum(w * (cells$value - sum(w * cells$value) / sum(w))^2) /
                   sum(w)))
}

test_that("km window selects a circle, wider in degrees of longitude", {
  r <- std_grid()
  grid <- memory_grid(r)
  ds <- memory_ds()
  p <- pts(79.25, 2.25)
  m <- match_points(p, grid, ds, tolerance = list(km = 60), method = "mean")
  ref <- ref_cells(r, 79.25, 2.25, 60)
  expect_equal(m$n_cells, nrow(ref))
  expect_equal(m$value, mean(ref$value), tolerance = 1e-9)
  # About +-0.54 deg of latitude and +-2.9 deg of longitude at 79.25 N.
  expect_equal(range(ref$lat), c(78.75, 79.75))
  expect_equal(range(ref$lon), c(-0.25, 4.75))
  # A degree window of the same lat width is a narrow band in longitude.
  m_deg <- match_points(p, grid, ds, tolerance = list(lat = 0.54, lon = 0.54),
                        method = "mean")
  expect_lt(m_deg$n_cells, m$n_cells)
})

test_that("gauss: weighted mean, weighted sd and n_eff of the circle", {
  r <- std_grid()
  ds <- memory_ds()
  p <- pts(c(79.3, 77.1), c(2.2, -4.4))
  m <- match_points(p, memory_grid(r), ds, method = "gauss", sigma_km = 20)
  for (i in 1:2) {
    ref <- ref_gauss(ref_cells(r, p$lat[i], p$lon[i], 60), 20)
    expect_equal(m$value[i], ref$value, tolerance = 1e-9)
    expect_equal(m$n_eff[i], ref$n_eff, tolerance = 1e-9)
  }
  expect_true(all(m$status == "ok"))
  # The weighted mean position is near the point.
  expect_lt(max(m$dist_km), 10)
  expect_equal(unique(m$method), "gauss")
})

test_that("gauss: empty cells are left out and the weights renormalised", {
  r <- std_grid()
  near <- ref_cells(r, 79.25, 2.25, 15)
  r_na <- r
  cell <- terra::cellFromXY(r_na, cbind(c(2.25, 2.75), c(79.25, 79.25)))
  r_na[cell] <- NA
  m <- match_points(pts(79.25, 2.25), memory_grid(r_na), memory_ds(),
                    method = "gauss", sigma_km = 20)
  ref <- ref_gauss(ref_cells(r_na, 79.25, 2.25, 60), 20)
  expect_equal(m$value, ref$value, tolerance = 1e-9)
  expect_equal(m$n_na, 2L)
  all_na <- r
  all_na[] <- NA
  m2 <- match_points(pts(79.25, 2.25), memory_grid(all_na), memory_ds(),
                     method = "gauss", sigma_km = 20)
  expect_equal(m2$status, "all_na")
  expect_true(is.na(m2$value))
  expect_gt(nrow(near), 0)
})

test_that("gauss and km windows: argument checks and warnings", {
  r <- std_grid()
  g <- memory_grid(r)
  ds <- memory_ds()
  p <- pts(79.25, 2.25)
  expect_error(match_points(p, g, ds, method = "gauss"), "sigma_km")
  expect_error(match_points(p, g, ds, method = "gauss", sigma_km = -1),
               "sigma_km")
  expect_error(match_points(p, g, ds, sigma_km = 10), "only used")
  expect_error(match_points(p, g, ds, tolerance = list(km = 5, lat = 1)),
               "both")
  expect_error(match_points(p, g, ds, method = "gauss", sigma_km = 10,
                            tolerance = list(lat = 1, lon = 1)), "km")
  expect_warning(match_points(p, g, ds, method = "gauss", sigma_km = 20,
                              tolerance = list(km = 30)), "3 \\* ")
  # A user km window replaces default lat/lon windows of the dataset.
  ds_def <- memory_ds(default_tolerance = list(lat = 5, lon = 5))
  m <- match_points(p, g, ds_def, tolerance = list(km = 20), method = "mean")
  expect_equal(m$n_cells, nrow(ref_cells(r, 79.25, 2.25, 20)))
  # A km default in the registry is used when no window is given.
  ds_km <- memory_ds(default_tolerance = list(km = 20))
  expect_length(validate_dataset("MEM", unclass(ds_km)), 0)
  m <- match_points(p, g, ds_km, method = "mean")
  expect_equal(m$n_cells, nrow(ref_cells(r, 79.25, 2.25, 20)))
  bad <- unclass(memory_ds(default_tolerance = list(km = 20, lat = 1)))
  expect_match(validate_dataset("MEM", bad), "both", all = FALSE)
})

test_that("add_remote gauss: download covers 3 sigma, stats, match, QC", {
  s <- local_add_setup()
  meta <- s$meta[s$meta$id %in% c("a", "b", "d"), ]
  plan <- add_remote(meta, s$ds, by = s$by, method = "gauss",
                     sigma_km = 10, dry_run = TRUE)
  f <- plan$files[plan$files$file_id == basename(s$paths[1]), ]
  # Point a (79.25, 2.25) alone in the first file: window 30 km.
  expect_equal(f$lat_min, 79.25 - 30 / km_per_degree, tolerance = 1e-9)
  expect_equal(f$lon_max - 2.25, lon_halfwidth(30, 79.25), tolerance = 1e-9)
  expect_equal(plan$tolerance$km, 30)
  expect_warning(
    res <- add_remote(meta, s$ds, by = s$by, method = "gauss",
                      sigma_km = 10, stats = TRUE, return = "both"),
    "smaller than the grid cell"
  )
  out <- res$data
  expect_true(all(c("TEST_LOCAL_sst", "TEST_LOCAL_sst_n", "TEST_LOCAL_sst_sd",
                    "TEST_LOCAL_sst_neff") %in% names(out)))
  r <- terra::rast(s$paths[1])
  ref <- ref_gauss(ref_cells(r, 79.25, 2.25, 30), 10)
  expect_equal(out$TEST_LOCAL_sst[out$id == "a"], ref$value,
               tolerance = 1e-5)
  expect_equal(out$TEST_LOCAL_sst_neff[out$id == "a"], ref$n_eff,
               tolerance = 1e-6)
  expect_equal(out$TEST_LOCAL_sst_sd[out$id == "a"], ref$sd,
               tolerance = 1e-5)
  expect_true("n_eff" %in% names(res$match))
  chk <- check_match(res$match)
  expect_false(any(chk$problems$problem == "outside_space_window"))
})

test_that("add_remote gauss pools the files of the time window", {
  s <- local_add_setup()
  meta <- s$meta[s$meta$id == "a", ]   # 2020-07-03
  out <- add_remote(meta, s$ds, by = s$by, method = "gauss", sigma_km = 60,
                    tolerance = list(time = "10 days"), stats = TRUE)
  ref <- lapply(s$paths[1:2], function(f) {
    ref_cells(terra::rast(f), 79.25, 2.25, 180)
  })
  pooled <- ref_gauss(do.call(rbind, ref), 60)
  expect_equal(out$TEST_LOCAL_sst, pooled$value, tolerance = 1e-5)
  expect_equal(out$TEST_LOCAL_sst_n, pooled$n)
  m <- get_match(out)
  expect_equal(nrow(m), 2)
  expect_true(all(m$used))
})

# add_insitu ---------------------------------------------------------------

test_that("add_insitu gauss weights the profiles in the window", {
  ctd <- make_casts()
  by_m <- c(lat = "lat", lon = "lon", time = "date", depth = "depth")
  by_d <- c(lat = "lat", lon = "lon", time = "time", depth = "depth",
            profile = "cast")
  meta <- data.frame(lat = 79.001, lon = 2, date = "2020-07-01", depth = 10)
  res <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, method = "gauss", sigma_km = 5,
                    stats = TRUE, return = "both")
  d1 <- haversine_km(79.001, 2, 79, 2)
  d2 <- haversine_km(79.001, 2, 79.05, 2)
  w <- exp(-c(d1, d2)^2 / (2 * 25))
  expect_equal(res$data$CTD_temp, sum(w * c(20, 30)) / sum(w))
  expect_equal(res$data$CTD_temp_n, 2L)   # profiles
  expect_equal(res$data$CTD_temp_neff, sum(w)^2 / sum(w^2))
  m <- res$match
  expect_equal(m$file_id, c("1", "2"))
  expect_equal(m$weight, w)
  expect_equal(m$value, c(20, 30))
  expect_true(all(m$used))
  expect_false(any(check_match(m)$problems$problem ==
                     "outside_space_window"))
})

test_that("add_insitu gauss: default window 3 sigma, whole profiles", {
  ctd <- make_casts()
  by_d <- c(lat = "lat", lon = "lon", time = "time", profile = "cast")
  meta <- data.frame(lat = 79.001, lon = 2, date = "2020-07-01")
  by_m <- c(lat = "lat", lon = "lon", time = "date")
  # sigma 1 km: window 3 km, only cast 1; all its levels weigh the same.
  out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, method = "gauss", sigma_km = 1)
  expect_equal(out$CTD_temp, mean(c(5, 10, 20, 50) + 10))
  # A profile with many levels weighs as much as one with few: cast 2 gets
  # extra levels, the result stays the weighted mean of the profile means.
  dense <- rbind(ctd, data.frame(cast = 2, lat = 79.05, lon = 2,
                                 time = ctd$time[ctd$cast == 2][1],
                                 depth = c(30, 40), temp = c(50, 60)))
  res <- add_insitu(meta, dense, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, method = "gauss", sigma_km = 5,
                    stats = TRUE, return = "both")
  w <- exp(-haversine_km(79.001, 2, c(79, 79.05), 2)^2 / (2 * 25))
  pm <- c(mean(c(5, 10, 20, 50) + 10), mean(c(c(5, 10, 20, 50) + 20, 50, 60)))
  expect_equal(res$data$CTD_temp, sum(w * pm) / sum(w))
  expect_equal(res$data$CTD_temp_neff, sum(w)^2 / sum(w^2))
  # sigma 50 km: window 150 km reaches cast 3 (about 125 km away).
  res <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, method = "gauss", sigma_km = 50,
                    tolerance = list(time = "2 days"), return = "both")
  expect_equal(sort(res$match$file_id), c("1", "2", "3"))
  # No profile in the window.
  far <- data.frame(lat = 70, lon = 0, date = "2020-07-01")
  res <- add_insitu(far, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, method = "gauss", sigma_km = 5,
                    return = "both")
  expect_true(is.na(res$data$CTD_temp))
  expect_equal(res$match$status, "no_profile")
  expect_error(add_insitu(meta, ctd, "CTD", by = by_m, by_data = by_d,
                          method = "gauss"), "sigma_km")
  expect_warning(add_insitu(meta, ctd, "CTD", by = by_m, by_data = by_d,
                            method = "gauss", sigma_km = 5,
                            tolerance = list(km = 5)), "3 \\* ")
})

test_that("km window on a polar grid south of true scale (EPSG:3413)", {
  # 62 N is south of the true-scale latitude 70 N: projected distances are
  # longer than great-circle ones, so the search box must be padded.
  crs <- "EPSG:3413"
  c0 <- project_points(-45, 62, crs)
  xs <- c0$x + seq(-300000, 300000, by = 10000)
  ys <- c0$y + seq(-300000, 300000, by = 10000)
  r <- grid_raster(xs, ys, function(y, x) (x - c0$x + 2 * (y - c0$y)) / 1e4,
                   crs = crs)
  names(r) <- "z"
  ds <- new_dataset("POLAR", list(source = "local", path = ".",
                                  variables = "z",
                                  dims = list(x = "x", y = "y",
                                              time = "time"),
                                  crs = crs))
  p <- pts(62.3, -44.6)
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  ll <- unproject_points(xy[, 1], xy[, 2], crs)
  d <- haversine_km(62.3, -44.6, ll$lat, ll$lon)
  ref <- d <= 100
  m <- match_points(p, memory_grid(r, vars = "z"), ds,
                    tolerance = list(km = 100), method = "mean")
  expect_equal(m$n_cells, sum(ref))
  g <- match_points(p, memory_grid(r, vars = "z"), ds, method = "gauss",
                    sigma_km = 30)
  keep <- d <= 90
  w <- exp(-d[keep]^2 / (2 * 30^2))
  v <- terra::values(r)[keep, 1]
  expect_equal(g$value, sum(w * v) / sum(w), tolerance = 1e-9)
  expect_equal(g$n_cells, sum(keep))
})
