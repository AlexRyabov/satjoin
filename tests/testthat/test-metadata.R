fixture <- function(name) test_path("fixtures", name)

by_fram <- c(lat = "Latitude", lon = "Longitude", time = "date",
             depth_min = "standdepth_min", depth_max = "standdepth_max")

test_that("read_metadata() reads xlsx, csv and rds", {
  x <- read_metadata(fixture("meta_small.xlsx"))
  expect_s3_class(x, "tbl_df")
  expect_equal(nrow(x), 6)
  expect_true(inherits(x$date, "POSIXct"))

  c <- read_metadata(fixture("meta_small.csv"))
  expect_equal(nrow(c), 6)
  expect_equal(c$Latitude, x$Latitude)

  f <- withr::local_tempfile(fileext = ".rds")
  saveRDS(as.data.frame(x), f)
  expect_equal(nrow(read_metadata(f)), 6)
})

test_that("read_metadata() errors on missing or unsupported files", {
  expect_error(read_metadata("nope.csv"), "does not exist")
  f <- withr::local_tempfile(fileext = ".json")
  writeLines("{}", f)
  expect_error(read_metadata(f), "Unsupported file type")
})

test_that("xlsx and csv give the same standardised table", {
  a <- standardize_meta(read_metadata(fixture("meta_small.xlsx")), by_fram)
  b <- standardize_meta(read_metadata(fixture("meta_small.csv")), by_fram)
  expect_equal(a, b)
  expect_named(a, c("row_id", "lat", "lon", "time", "depth_min",
                    "depth_max", "input_ok", "input_issue"))
  expect_equal(attr(a$time, "tzone"), "UTC")
  expect_equal(format(a$time[1], "%Y-%m-%d %H:%M"), "2011-07-01 00:00")
  expect_true(all(a$input_ok))
})

test_that("by is validated", {
  m <- read_metadata(fixture("meta_small.csv"))
  expect_error(standardize_meta(m, c("Latitude", "Longitude")), "named")
  expect_error(standardize_meta(m, c(lat = "Latitude", lon = "Longitude")),
               "time")
  expect_error(standardize_meta(m, c(lat = "Lat", lon = "Longitude",
                                     time = "date")), "Lat")
  expect_error(standardize_meta(m, c(by_fram[1:3], height = "x")),
               "Unknown axis")
  expect_error(standardize_meta(m, c(by_fram[1:4])), "both")
  expect_error(standardize_meta(m, c(by_fram, depth = "standdepth_min")),
               "either")
})

test_that("time parsing handles Date, POSIXct, strings and rejects numbers", {
  expect_equal(format(as_utc_time(as.Date("2020-01-02"))), "2020-01-02")
  p <- as.POSIXct("2020-01-02 12:00:00", tz = "Europe/Berlin")
  u <- as_utc_time(p)
  expect_equal(attr(u, "tzone"), "UTC")
  expect_equal(as.numeric(u), as.numeric(p))
  expect_equal(format(as_utc_time("2020-01-02T03:04:05Z"),
                      "%Y-%m-%d %H:%M:%S"), "2020-01-02 03:04:05")
  expect_equal(format(as_utc_time(c("01.02.2020", NA, ""))),
               c("2020-02-01", NA, NA))
  expect_error(as_utc_time(c("2020-01-02", "yesterday")), "Could not parse")
  expect_error(as_utc_time(43831), "Excel")
})

test_that("invalid rows are kept, flagged and warned about", {
  m <- data.frame(
    lat = c(79, NA, 95, 79, 79, 79),
    lon = c(2, 2, 2, 400, 2, 2),
    t = c("2020-07-01", "2020-07-01", "2020-07-01", "2020-07-01", NA,
          "2020-07-01"),
    dmin = c(0, 0, 0, 0, 0, 100), dmax = c(50, 50, 50, 50, 50, 50)
  )
  by <- c(lat = "lat", lon = "lon", time = "t",
          depth_min = "dmin", depth_max = "dmax")
  expect_warning(s <- standardize_meta(m, by), "5 of 6 rows")
  expect_equal(nrow(s), 6)
  expect_equal(s$input_ok, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(s$input_issue, c(NA, "missing_lat", "lat_out_of_range",
                                "lon_out_of_range", "missing_time",
                                "depth_min_gt_max"))
})

test_that("longitudes are normalised and numeric strings accepted", {
  m <- data.frame(lat = c("79,5", "80"), lon = c("350", "-10"),
                  t = c("2020-07-01", "2020-07-02"), d = c(-1, 10))
  s <- suppressWarnings(
    standardize_meta(m, c(lat = "lat", lon = "lon", time = "t", depth = "d"))
  )
  expect_equal(s$lat, c(79.5, 80))
  expect_equal(s$lon, c(-10, -10))
  expect_equal(s$input_issue, c("negative_depth", NA))
  bad <- data.frame(lat = "north", lon = 1, t = "2020-07-01")
  expect_error(standardize_meta(bad, c(lat = "lat", lon = "lon", time = "t")),
               "must be numeric")
})

test_that("unique_points() collapses identical stations", {
  s <- standardize_meta(read_metadata(fixture("meta_small.xlsx")), by_fram)
  u <- unique_points(s)
  expect_equal(nrow(u$points), 4)
  expect_named(u$points, c("point_id", "lat", "lon", "time"))
  expect_equal(u$point_id, c(1L, 1L, 1L, 2L, 3L, 4L))

  s$input_ok[5] <- FALSE
  u2 <- unique_points(s)
  expect_equal(nrow(u2$points), 3)
  expect_true(is.na(u2$point_id[5]))
})

test_that("time strings must match completely; nothing is dropped", {
  fmt <- function(x) format(x, "%Y-%m-%d %H:%M:%S")
  # ISO without seconds keeps the time.
  expect_equal(fmt(as_utc_time("2020-07-01T12:30")), "2020-07-01 12:30:00")
  expect_equal(fmt(as_utc_time("2020/07/01 12:30")), "2020-07-01 12:30:00")
  # Mixed date-only and date-time values are parsed row by row.
  expect_equal(fmt(as_utc_time(c("2020-07-01 12:30", "2020-07-02"))),
               c("2020-07-01 12:30:00", "2020-07-02 00:00:00"))
  # Explicit offsets are applied.
  expect_equal(fmt(as_utc_time("2020-07-01 12:30:00+02:00")),
               "2020-07-01 10:30:00")
  expect_equal(fmt(as_utc_time("2020-07-01T12:30:00-0130")),
               "2020-07-01 14:00:00")
  expect_equal(fmt(as_utc_time("2020-07-01T12:30:00Z")),
               "2020-07-01 12:30:00")
  expect_equal(fmt(as_utc_time("2020-07-01T12:30:05.5Z")),
               "2020-07-01 12:30:05")
  expect_equal(fmt(as_utc_time("01.07.2020 08:15")), "2020-07-01 08:15:00")
  # Trailing garbage is an error, not silently ignored.
  expect_error(as_utc_time("2020-07-01 12:30 local"), "Could not parse")
  expect_error(as_utc_time("2020-07-01abc"), "Could not parse")
})

test_that("impossible dates and implausible years are rejected", {
  expect_error(as_utc_time("2020-02-30"), "Invalid date")
  expect_error(as_utc_time("2020-07-01 25:00"), "Invalid date")
  expect_error(as_utc_time("01.07.20"), "Could not parse")
  expect_error(as_utc_time(as.Date("0020-07-01")), "Implausible year")
  expect_error(as_utc_time("1850-07-01"), "Implausible year")
})

test_that("semicolon CSV from Excel (RU/DE locale) is detected", {
  f <- withr::local_tempfile(fileext = ".csv")
  writeLines(c("Latitude;Longitude;date", "79,5;-2,25;01.07.2011",
               "80,1;6;03.08.2015"), f)
  m <- read_metadata(f)
  expect_named(m, c("Latitude", "Longitude", "date"))
  expect_equal(m$Latitude, c(79.5, 80.1))
  s <- standardize_meta(m, c(lat = "Latitude", lon = "Longitude",
                             time = "date"))
  expect_equal(format(s$time), c("2011-07-01", "2015-08-03"))
})

test_that("warning text does not depend on pluralisation", {
  m <- data.frame(lat = c(79, NA), lon = c(2, 2),
                  t = c("2020-07-01", "2020-07-01"))
  expect_warning(standardize_meta(m, c(lat = "lat", lon = "lon", time = "t")),
                 "in 1 of 2 rows")
})

test_that("a UTC offset is only accepted after a time", {
  expect_error(as_utc_time("2020-07-01-05"), "Could not parse")
  expect_error(as_utc_time("2020-07-01Z"), "Could not parse")
})
