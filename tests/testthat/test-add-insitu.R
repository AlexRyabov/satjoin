# add_insitu(): synthetic profiles with value = depth + 10 * cast.

make_casts <- function() {
  casts <- data.frame(
    cast = c(1, 2, 3),
    lat = c(79, 79.05, 80),
    lon = c(2, 2, 5),
    time = as.POSIXct(c("2020-07-01 12:00", "2020-07-02 12:00",
                        "2020-07-01 12:00"), tz = "UTC")
  )
  depths <- c(5, 10, 20, 50)
  d <- casts[rep(seq_len(nrow(casts)), each = length(depths)), ]
  d$depth <- rep(depths, nrow(casts))
  d$temp <- d$depth + 10 * d$cast
  rownames(d) <- NULL
  d
}

by_m <- c(lat = "lat", lon = "lon", time = "date", depth = "depth")
by_d <- c(lat = "lat", lon = "lon", time = "time", depth = "depth",
          profile = "cast")

test_that("closest picks the nearest cast and the nearest level", {
  ctd <- make_casts()
  meta <- data.frame(lat = 79.001, lon = 2, date = "2020-07-01",
                     depth = 12, keep = "x")
  out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, stats = TRUE)
  expect_equal(out$CTD_temp, 10 + 10)          # cast 1, level 10
  expect_equal(out$keep, "x")
  expect_lt(out$CTD_temp_dist_km, 0.2)
  m <- get_match(out, "CTD")
  expect_equal(m$file_id, "1")
  expect_equal(m$sat_depth, 10)
  expect_equal(m$ddepth, -2)
  expect_equal(m$status, "ok")
  expect_equal(m$dt_days, 0)   # date-only sample: same day
})

test_that("mean and median use the levels in the depth window", {
  ctd <- make_casts()
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01 12:00",
                     depth = 10)
  mean_out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                         by_data = by_d, method = "mean",
                         tolerance = list(depth = 5), stats = TRUE)
  expect_equal(mean_out$CTD_temp, mean(c(5, 10) + 10))
  expect_equal(mean_out$CTD_temp_n, 2L)
  med <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, method = "median",
                    tolerance = list(depth = 100))
  expect_equal(med$CTD_temp, stats::median(c(5, 10, 20, 50) + 10))
})

test_that("depth interval uses the levels inside it", {
  ctd <- make_casts()
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01", dmin = 8,
                     dmax = 25)
  by_i <- c(lat = "lat", lon = "lon", time = "date", depth_min = "dmin",
            depth_max = "dmax")
  out <- add_insitu(meta, ctd, "CTD", by = by_i, by_data = by_d,
                    method = "mean", vars = "temp")
  expect_equal(out$CTD_temp, mean(c(10, 20) + 10))
  cl <- add_insitu(meta, ctd, "CTD", by = by_i, by_data = by_d,
                   vars = "temp")
  # closest in an interval: nearest the middle (16.5) -> 20
  expect_equal(cl$CTD_temp, 20 + 10)
})

test_that("without sample depth: whole profile or shallowest level", {
  ctd <- make_casts()
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01")
  by_n <- c(lat = "lat", lon = "lon", time = "date")
  mn <- add_insitu(meta, ctd, "CTD", by = by_n, by_data = by_d,
                   method = "mean", vars = "temp")
  expect_equal(mn$CTD_temp, mean(c(5, 10, 20, 50) + 10))
  cl <- add_insitu(meta, ctd, "CTD", by = by_n, by_data = by_d,
                   vars = "temp")
  expect_equal(cl$CTD_temp, 5 + 10)
})

test_that("time window limits are included; outside gives no_profile", {
  ctd <- make_casts()
  # cast 3 is far away; cast 1 at 2020-07-01 12:00, cast 2 one day later
  meta <- data.frame(
    lat = c(79, 79, 79),
    lon = c(2, 2, 2),
    date = c("2020-06-30 12:00", "2020-06-30 11:59", "2020-07-10"),
    depth = 5
  )
  out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d)
  expect_equal(out$CTD_temp, c(15, NA, NA))
  m <- get_match(out, "CTD")
  expect_equal(m$status, c("ok", "no_profile", "no_profile"))
})

test_that("distance first, then time; km window respected", {
  ctd <- make_casts()
  # 2020-07-02 00:00: cast 1 and cast 2 are both 0.5 days away; the point
  # is closer to cast 2 (79.05) in space.
  meta <- data.frame(lat = 79.04, lon = 2, date = "2020-07-02", depth = 5)
  out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d)
  expect_equal(out$CTD_temp, 5 + 20)
  # Equal distance: the nearer time wins.
  meta2 <- data.frame(lat = 79.025, lon = 2, date = "2020-07-02 06:00",
                      depth = 5)
  out2 <- add_insitu(meta2, ctd, "CTD", vars = "temp", by = by_m,
                     by_data = by_d)
  expect_equal(out2$CTD_temp, 5 + 20)
  # 2 km window: no cast near enough.
  meta3 <- data.frame(lat = 79.1, lon = 2, date = "2020-07-02", depth = 5)
  out3 <- add_insitu(meta3, ctd, "CTD", vars = "temp", by = by_m,
                     by_data = by_d, tolerance = list(km = 2))
  expect_true(is.na(out3$CTD_temp))
})

test_that("NA values give all_na, no switch to another cast", {
  ctd <- make_casts()
  ctd$temp[ctd$cast == 1 & ctd$depth == 5] <- NA
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01 12:00",
                     depth = 5)
  out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d)
  expect_true(is.na(out$CTD_temp))
  expect_equal(get_match(out, "CTD")$status, "all_na")
  # with a depth window the next level with a value is used
  out2 <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                     by_data = by_d, tolerance = list(depth = 5))
  expect_equal(out2$CTD_temp, 10 + 10)
})

test_that("profiles without an id are grouped by position and time", {
  ctd <- make_casts()
  meta <- data.frame(lat = 80, lon = 5, date = "2020-07-01", depth = 50)
  out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d[names(by_d) != "profile"])
  expect_equal(out$CTD_temp, 50 + 30)
})

test_that("rows, order, invalid rows and repeated calls are kept", {
  ctd <- make_casts()
  meta <- data.frame(lat = c(80, NA, 79), lon = c(5, 2, 2),
                     date = c("2020-07-01", "2020-07-01", "2020-07-01"),
                     depth = c(20, 5, 5))
  expect_warning(
    out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                      by_data = by_d),
    "Invalid"
  )
  expect_equal(nrow(out), 3)
  expect_equal(out$CTD_temp, c(50, NA, 15))
  m <- get_match(out, "CTD")
  expect_equal(m$status, c("ok", "invalid_input", "ok"))
  out2 <- suppressWarnings(suppressMessages(
    add_insitu(out, ctd, "CTD", vars = "temp", by = by_m, by_data = by_d,
               method = "mean", stats = TRUE)
  ))
  expect_equal(sum(names(out2) == "CTD_temp"), 1)
  expect_true("CTD_temp_sd" %in% names(out2))
})

test_that("check_match works on add_insitu results", {
  ctd <- make_casts()
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01", depth = 5)
  out <- add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                    by_data = by_d)
  chk <- check_match(out, "CTD")
  expect_equal(nrow(chk$problems), 0)
})

test_that("input errors are clear", {
  ctd <- make_casts()
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01", depth = 5)
  expect_error(add_insitu(meta, ctd, vars = "temp", by = by_m,
                          by_data = by_d), "alias")
  expect_error(add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                          by_data = by_d, tolerance = list(lat = 0.1)),
               "km")
  expect_error(add_insitu(meta, ctd, "CTD", vars = "nope", by = by_m,
                          by_data = by_d), "not found")
  expect_error(add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                          by_data = c(lat = "x", lon = "lon",
                                      time = "time")), "not found")
  ctd$txt <- "a"
  expect_error(add_insitu(meta, ctd, "CTD", vars = "txt", by = by_m,
                          by_data = by_d), "numeric")
})

test_that("date-only samples stand for the whole day (symmetric window)", {
  casts <- data.frame(
    cast = 1:3, lat = 79, lon = 2,
    time = as.POSIXct(c("2020-06-30 10:00", "2020-07-01 18:00",
                        "2020-07-02 10:00"), tz = "UTC"),
    depth = 5, temp = c(1, 2, 3)
  )
  meta <- data.frame(lat = 79, lon = 2, date = as.Date("2020-07-01"),
                     depth = 5)
  out <- add_insitu(meta, casts, "CTD", vars = "temp", by = by_m,
                    by_data = by_d, stats = TRUE)
  expect_equal(out$CTD_temp, 2)
  expect_equal(out$CTD_temp_dt_days, 0)
  # Without the same-day cast, both neighbours are inside +-1 day.
  prev <- add_insitu(meta, casts[casts$cast != 2, ], "CTD", vars = "temp",
                     by = by_m, by_data = by_d, stats = TRUE)
  expect_equal(prev$CTD_temp, 3)          # +1d 10:00 is 10 h after the day
  expect_equal(prev$CTD_temp_dt_days, 10 / 24)
  only_prev <- add_insitu(meta, casts[casts$cast == 1, ], "CTD",
                          vars = "temp", by = by_m, by_data = by_d,
                          stats = TRUE)
  expect_equal(only_prev$CTD_temp, 1)
  expect_equal(only_prev$CTD_temp_dt_days, -14 / 24)
})

test_that("closest without sample depth: shallowest level with a value", {
  ctd <- make_casts()
  ctd$temp[ctd$depth == 5] <- NA
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01")
  out <- add_insitu(meta, ctd, "CTD", vars = "temp",
                    by = c(lat = "lat", lon = "lon", time = "date"),
                    by_data = by_d)
  expect_equal(out$CTD_temp, 10 + 10)
  expect_equal(get_match(out, "CTD")$sat_depth, 10)
})

test_that("data rows without a profile id count as ignored", {
  ctd <- make_casts()
  ctd$cast[1] <- NA
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01", depth = 5)
  expect_warning(
    add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m, by_data = by_d),
    "1 of 12 rows"
  )
})

test_that("add_insitu(): names are plain column names, one per variable", {
  ctd <- make_casts()
  ctd$sal <- 34
  meta <- data.frame(lat = 79, lon = 2, date = "2020-07-01", depth = 5)
  out <- add_insitu(meta, ctd, "CTD", vars = c("temp", "sal"), by = by_m,
                    by_data = by_d, names = c("t_ctd", "s_ctd"))
  expect_equal(out$t_ctd, 15)
  expect_equal(out$s_ctd, 34)
  expect_error(add_insitu(meta, ctd, "CTD", vars = "temp", by = by_m,
                          by_data = by_d, names = "{alias}_{var}"),
               "no longer a template")
  expect_error(add_insitu(meta, ctd, "CTD", vars = c("temp", "sal"),
                          by = by_m, by_data = by_d, names = "t"),
               "1 name for 2 variables")
  expect_error(add_insitu(meta, ctd, "CTD", vars = c("temp", "temp"),
                          by = by_m, by_data = by_d, names = c("a", "b")),
               "duplicated variables")
})
