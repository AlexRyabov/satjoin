# Invariants of the match table (test level 2) on random points and windows.

check_invariants <- function(ex, plan, res = 0.5) {
  m <- ex$match
  v <- ex$values
  tol <- plan$tolerance
  # One value per point and variable.
  expect_equal(anyDuplicated(v[, c("point_id", "var")]), 0)
  expect_setequal(unique(m$point_id), v$point_id)
  # Value present exactly when the status is ok.
  expect_equal(!is.na(m$value), m$status == "ok")
  expect_equal(!is.na(v$value), v$status == "ok")
  expect_true(all(m$n_na + m$n_flagged <= m$n_cells))
  # n_files counts the files whose value was used; used rows are ok.
  expect_true(all(m$status[m$used] == "ok"))
  n_ok <- tapply(m$used, paste(m$point_id, m$var), sum)
  expect_equal(unname(v$n_files),
               unname(as.integer(n_ok[paste(v$point_id, v$var)])))
  # Time distance never exceeds the window.
  with_file <- !is.na(m$file_id)
  expect_true(all(abs(m$dt_days[with_file]) <= tol$time + 1e-9))
  ok <- m$status == "ok"
  if (plan$method == "closest") {
    expect_true(all(abs(m$dlat[ok]) <= max(tol$lat, res / 2) + 1e-9))
    expect_true(all(abs(m$dlon[ok]) <= max(tol$lon, res / 2) + 1e-9))
    expect_true(all(table(m$point_id) == 1))
  } else {
    expect_true(all(abs(m$dlat[ok]) <= tol$lat + res / 2 + 1e-9))
  }
  # The grid is linear, so the value of a file equals the function at the
  # (mean) satellite position and the file's day.
  day <- day_number(as.Date(m$file_time_start[ok]))
  expect_equal(m$value[ok], grid_fun(m$sat_lat[ok], m$sat_lon[ok], day),
               tolerance = 1e-6)
}

test_that("match invariants hold for random points and windows", {
  dir <- withr::local_tempdir()
  starts <- seq(as.Date("2020-06-01"), by = 8, length.out = 8)
  make_test_grid(dir, starts)
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  cat <- list_times(ds)
  set.seed(42)
  n <- 60
  p <- tibble::tibble(
    point_id = seq_len(n), lat = runif(n, 74, 83), lon = runif(n, -11, 11),
    time = utc("2020-05-25") + runif(n, 0, 80) * 86400
  )
  for (method in c("closest", "mean", "median")) {
    for (i in 1:3) {
      tol <- list(lat = sample(c(0, 0.3, 0.5, 1), 1),
                  lon = sample(c(0, 0.3, 0.5, 1), 1),
                  time = sample(c(0, 3, 10), 1))
      plan <- plan_requests(p, cat, ds, tol, method)
      ex <- extract_values(plan, p, ds)
      if (method == "median") {
        ok <- ex$match$status == "ok"
        expect_true(all(is.finite(ex$match$value[ok])))
      } else {
        check_invariants(ex, plan)
      }
    }
  }
})
