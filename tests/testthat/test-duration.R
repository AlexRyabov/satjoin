test_that("parse_duration() converts to days", {
  expect_equal(parse_duration("5 days"), 5)
  expect_equal(parse_duration("1 day"), 1)
  expect_equal(parse_duration("12 hours"), 0.5)
  expect_equal(parse_duration("36h"), 1.5)
  expect_equal(parse_duration("2 weeks"), 14)
  expect_equal(parse_duration("90 minutes"), 90 / 1440)
  expect_equal(parse_duration(" 0.5  d "), 0.5)
  expect_equal(parse_duration(3), 3)
  expect_equal(parse_duration(0L), 0)
})

test_that("parse_duration() rejects bad input", {
  expect_error(parse_duration("5 months"), "Unknown duration unit")
  expect_error(parse_duration("five days"), "Could not parse")
  expect_error(parse_duration(-1), "negative")
  expect_error(parse_duration(c(1, 2)), "number or a string")
  expect_error(parse_duration(NA), "number or a string")
})

test_that("parse_period() keeps calendar units", {
  expect_equal(parse_period("8 days"), list(n = 8, unit = "day"))
  expect_equal(parse_period("1 month"), list(n = 1, unit = "month"))
  expect_equal(parse_period("1 year"), list(n = 1, unit = "year"))
  expect_equal(parse_period("1 week"), list(n = 1, unit = "week"))
  expect_error(parse_period("0 days"), "positive")
  expect_error(parse_period("1 fortnight"), "Unknown period unit")
})

test_that("parse_duration() accepts difftime", {
  expect_equal(parse_duration(as.difftime(36, units = "hours")), 1.5)
  expect_equal(parse_duration(as.difftime(2, units = "weeks")), 14)
})
