test_that("lon_to_180() and lon_to_360() convert conventions", {
  expect_equal(lon_to_180(c(0, 10, 180, 190, 359, -10, NA)),
               c(0, 10, -180, -170, -1, -10, NA))
  expect_equal(lon_to_360(c(-10, 10, -180, 0, NA)), c(350, 10, 180, 0, NA))
  expect_equal(lon_to_180(lon_to_360(c(-179.5, -1, 0, 45, 179.5))),
               c(-179.5, -1, 0, 45, 179.5))
  expect_error(lon_to_180("10"), "numeric")
})

test_that("lon_to_dataset() follows lon_range", {
  expect_equal(lon_to_dataset(-10, c(0, 360)), 350)
  expect_equal(lon_to_dataset(350, c(-180, 180)), -10)
  expect_equal(lon_to_dataset(350, NULL), -10)
})

test_that("lon_diff() is the shortest signed difference", {
  expect_equal(lon_diff(179, -179), 2)
  expect_equal(lon_diff(-179, 179), -2)
  expect_equal(lon_diff(10, 20), 10)
  expect_equal(lon_diff(0, 180), 180)
})

test_that("lon_between() and lon_window() handle the dateline", {
  w <- lon_window(179.8, 0.5)
  expect_equal(w, c(179.3, -179.7))
  expect_true(lon_between(179.9, w[1], w[2]))
  expect_true(lon_between(-179.8, w[1], w[2]))
  expect_false(lon_between(0, w[1], w[2]))
  expect_false(lon_between(179, w[1], w[2]))

  w2 <- lon_window(5, 1)
  expect_equal(w2, c(4, 6))
  expect_equal(lon_between(c(3.9, 4, 5, 6, 6.1), w2[1], w2[2]),
               c(FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(lon_window(0, 200), c(-180, 180))
  expect_true(all(lon_between(c(-170, 0, 170), -180, 180)))
})

test_that("project_points() round-trips through a polar grid", {
  lon <- c(-5.5, 0, 6.1, 120, NA)
  lat <- c(78.6, 79.5, 80, 85, 80)
  xy <- project_points(lon, lat, "EPSG:3413")
  expect_named(xy, c("x", "y"))
  expect_true(all(abs(xy$x[1:4]) < 2e6))
  expect_true(is.na(xy$x[5]))
  back <- unproject_points(xy$x, xy$y, "EPSG:3413")
  expect_equal(back$lon[1:4], lon[1:4], tolerance = 1e-8)
  expect_equal(back$lat[1:4], lat[1:4], tolerance = 1e-8)
  # North pole maps to the grid origin.
  pole <- project_points(0, 90, "EPSG:3413")
  expect_equal(unlist(pole), c(x = 0, y = 0), tolerance = 1e-6)
})

test_that("project_points() errors clearly", {
  expect_error(project_points(1:2, 1, "EPSG:3413"), "same length")
  expect_error(project_points(1, 1, "EPSG:999999"), "Could not transform")
})

test_that("haversine_km() gives known distances", {
  expect_equal(haversine_km(0, 0, 0, 1), 111.19, tolerance = 1e-3)
  expect_equal(haversine_km(79, 0, 79, 0), 0)
  # Across the dateline the distance is short.
  expect_lt(haversine_km(0, 179.9, 0, -179.9), 23)
})

test_that("lon_between() is vectorised over lo and hi", {
  expect_equal(lon_between(c(5, 179.9, 0), c(4, 179.3, -180),
                           c(6, -179.7, 180)),
               c(TRUE, TRUE, TRUE))
  expect_equal(lon_between(c(7, 0), c(4, 179.3), c(6, -179.7)),
               c(FALSE, FALSE))
})

test_that("projection errors name the right argument", {
  expect_error(project_points("a", 1, "EPSG:3413"), "lon")
  expect_error(unproject_points(1, "b", "EPSG:3413"), "`y`")
})

test_that("lon_between() keeps NA for missing longitudes", {
  expect_equal(lon_between(c(NA, 10), -180, 180), c(NA, TRUE))
  expect_equal(lon_between(c(NA, 5), 4, 6), c(NA, TRUE))
})
