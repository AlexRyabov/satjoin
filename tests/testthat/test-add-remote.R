# add_remote() end to end on local synthetic grids, and the QC helpers.

local_add_setup <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  starts <- c("2020-07-01", "2020-07-09", "2020-07-17")
  paths <- make_test_grid(dir, starts)
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst",
                      valid_range = c(0, 840))
  meta <- data.frame(
    id = c("a", "b", "b2", "c", "bad", "d"),
    Lat = c(79.25, 78.75, 78.75, 77.25, NA, 80.25),
    Lon = c(2.25, -1.25, -1.25, 0.25, 1, 5.25),
    Date = c("2020-07-03", "2020-07-12", "2020-07-12", "2019-01-01",
             "2020-07-03", "2020-07-20"),
    stringsAsFactors = FALSE
  )
  list(dir = dir, paths = paths, ds = ds, meta = meta,
       by = c(lat = "Lat", lon = "Lon", time = "Date"),
       days = day_number(starts))
}

test_that("add_remote adds columns in row order, NA where there is no data", {
  s <- local_add_setup()
  expect_warning(out <- add_remote(s$meta, s$ds, by = s$by), "Invalid")
  expect_equal(nrow(out), nrow(s$meta))
  expect_equal(out[, 1:4], s$meta, ignore_attr = TRUE)
  v <- out$TEST_LOCAL_sst
  expect_equal(v[1], grid_fun(79.25, 2.25, s$days[1]), tolerance = 1e-6)
  expect_equal(v[2], v[3])
  expect_equal(v[2], grid_fun(78.75, -1.25, s$days[2]), tolerance = 1e-6)
  expect_true(is.na(v[4]) && is.na(v[5]))
  expect_equal(v[6], grid_fun(80.25, 5.25, s$days[3]), tolerance = 1e-6)
  expect_s3_class(out, "data.frame")
})

test_that("match table is keyed by row_id with invalid rows explained", {
  s <- local_add_setup()
  res <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by,
                                   return = "both"))
  m <- res$match
  expect_identical(m, get_match(res$data))
  expect_identical(m, get_match(res$data, "TEST_LOCAL"))
  expect_equal(m$row_id, 1:6)
  expect_equal(m$alias, rep("TEST_LOCAL", 6))
  expect_equal(m$status, c("ok", "ok", "ok", "no_file", "invalid_input",
                           "ok"))
  expect_equal(m$note[5], "missing_lat")
  expect_equal(m$point_id[2], m$point_id[3])
  expect_equal(attr(m, "dd_info")$tolerance$time, 0)
  expect_error(get_match(s$meta), "no match table")
  expect_error(get_match(res$data, "OTHER"), "No match table")
})

test_that("stats columns, names template and repeated calls", {
  s <- local_add_setup()
  out <- suppressWarnings(add_remote(
    s$meta, s$ds, by = s$by, tolerance = list(lat = 0.5, lon = 0.5),
    method = "mean", stats = TRUE
  ))
  expect_equal(out$TEST_LOCAL_sst_n[1:2], c(9L, 9L))
  expect_true(all(out$TEST_LOCAL_sst_sd[1:2] > 0))
  expect_equal(out$TEST_LOCAL_sst[1], grid_fun(79.25, 2.25, s$days[1]),
               tolerance = 1e-6)
  # Again with closest: same alias replaces its columns, stale _sd goes.
  expect_message(
    out2 <- suppressWarnings(add_remote(out, s$ds, by = s$by, stats = TRUE)),
    "Replacing"
  )
  expect_false("TEST_LOCAL_sst_sd" %in% names(out2))
  expect_true(all(c("TEST_LOCAL_sst_dist_km", "TEST_LOCAL_sst_dt_days") %in%
                    names(out2)))
  expect_equal(sum(names(out2) == "TEST_LOCAL_sst"), 1)
  expect_equal(out2$TEST_LOCAL_sst_n[1], 1L)
  # Custom names.
  out3 <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by,
                                    names = "sat_sst"))
  expect_true("sat_sst" %in% names(out3))
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = "Lat"),
               "overwrite")
})

test_that("two datasets keep separate match tables", {
  s <- local_add_setup()
  ds2 <- s$ds
  ds2$alias <- "OTHER"
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by))
  out <- suppressWarnings(add_remote(out, ds2, by = s$by))
  expect_setequal(names(attr(out, "dd_match")), c("TEST_LOCAL", "OTHER"))
  expect_equal(nrow(get_match(out)), 12)
  expect_error(check_match(out), "several")
  expect_s3_class(check_match(out, "OTHER"), "dd_check")
})

test_that("dry_run returns the plan without reading files", {
  s <- local_add_setup()
  for (p in s$paths) writeLines("broken", p)
  plan <- NULL
  suppressWarnings(
    expect_message(plan <- add_remote(s$meta, s$ds, by = s$by,
                                    dry_run = TRUE),
                   "3 files to read")
  )
  expect_s3_class(plan, "dd_plan")
})

test_that("fallback takes the next time step when the nearest is empty", {
  dir <- withr::local_tempdir()
  starts <- c("2020-07-01", "2020-07-09")
  make_test_grid(dir, starts[1], na = data.frame(lat = 79.25, lon = 2.25))
  make_test_grid(dir, starts[2])
  ds <- local_dataset("TEST_LOCAL", path = dir, variables = "sst")
  meta <- data.frame(lat = 79.25, lon = 2.25, date = "2020-07-07")
  tol <- list(time = "3 days")
  a <- add_remote(meta, ds, tolerance = tol, return = "both")
  expect_true(is.na(a$data$TEST_LOCAL_sst))
  expect_equal(a$match$status, "all_na")
  b <- add_remote(meta, ds, tolerance = tol, fallback = TRUE,
                return = "both")
  expect_equal(b$data$TEST_LOCAL_sst,
               grid_fun(79.25, 2.25, day_number(starts[2])),
               tolerance = 1e-6)
  expect_equal(b$match$rank, 1:2)
  expect_equal(b$match$used, c(FALSE, TRUE))
  expect_equal(b$match$status, c("all_na", "ok"))
})

test_that("check_match uses a per-variable valid_range", {
  s <- local_add_setup()
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by,
                                   tolerance = list(time = 1)))
  m <- get_match(out)
  info <- attr(m, "dd_info")
  info$valid_range <- list(sst = c(0, 840))
  attr(m, "dd_info") <- info
  vr <- check_match(m)$problems
  expect_setequal(vr$row_id[vr$problem == "out_of_valid_range"], c(1, 6))
  info$valid_range <- list(other = c(0, 1))
  attr(m, "dd_info") <- info
  expect_false("out_of_valid_range" %in% check_match(m)$problems$problem)
})

test_that("add_remote checks its arguments", {
  s <- local_add_setup()
  expect_error(add_remote(s$meta, s$ds, vars = "chl", by = s$by), "Unknown")
  expect_error(add_remote(s$meta, s$ds, by = s$by, stats = "yes"), "stats")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = 1), "names")
  expect_error(add_remote(s$meta, "NO_SUCH_ALIAS", by = s$by))
})

test_that("check_match reports statuses, deviations and problems", {
  s <- local_add_setup()
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by,
                                   tolerance = list(time = 1)))
  chk <- check_match(out)
  expect_s3_class(chk, "dd_check")
  st <- chk$status
  expect_equal(st$n[st$status == "ok"], 4)
  # valid_range is [0, 840]: rows 1 (about 850) and 6 (about 884) are
  # outside, rows 2-3 (about 816) inside.
  vr <- chk$problems[chk$problems$problem == "out_of_valid_range", ]
  expect_setequal(vr$row_id, c(1, 6))
  expect_message(print(chk), "out_of_valid_range")
  # A time distance beyond the tolerance is reported as a bug; user limits.
  m <- get_match(out)
  m$dt_days[1] <- 5
  m$dist_km[2] <- 50
  chk2 <- check_match(m, max_dist_km = 10, max_dt_days = 2)
  p <- chk2$problems
  expect_equal(p$row_id[p$problem == "outside_time_window"], 1)
  expect_equal(p$row_id[p$problem == "dist_gt_max"], 2)
  expect_equal(p$row_id[p$problem == "dt_gt_max"], 1)
  expect_error(check_match(out, max_dist_km = "a"), "number")
  expect_error(check_match(list()), "match table")
})

test_that("plot_match draws without error", {
  s <- local_add_setup()
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by,
                                   tolerance = list(lat = 0.5, lon = 0.5),
                                   method = "mean"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot_match(out))
  m <- get_match(out)
  m$used <- FALSE
  expect_warning(plot_match(m), "No values")
})

test_that("add_remote on Alex-like metadata: shared stations, depth columns", {
  s <- local_add_setup()
  meta <- data.frame(Lat = c(79.25, 79.25), Lon = c(2.25, 2.25),
                     Date = "2020-07-03", dmin = c(0, 10), dmax = c(5, 50))
  by <- c(s$by, depth_min = "dmin", depth_max = "dmax")
  # 2-D dataset: depth is ignored for the key, one point for both rows.
  res <- add_remote(meta, s$ds, by = by, return = "both")
  expect_equal(res$match$point_id, c(1L, 1L))
  expect_equal(res$data$TEST_LOCAL_sst[1], res$data$TEST_LOCAL_sst[2])
})

test_that("get_match warns when meta was filtered or reordered", {
  s <- local_add_setup()
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by))
  expect_no_warning(get_match(out))
  out$note <- "new column"
  expect_no_warning(get_match(out))
  filtered <- dplyr::filter(out, .data$id != "a")
  expect_warning(get_match(filtered), "stale")
  sorted <- dplyr::arrange(out, dplyr::desc(.data$id))
  expect_warning(check_match(sorted), "stale")
  edited <- out
  edited$Lat[1] <- 70
  expect_warning(get_match(edited), "stale")
  # Adding a second dataset to the filtered table: only the first is stale.
  ds2 <- s$ds
  ds2$alias <- "OTHER"
  f2 <- suppressWarnings(add_remote(filtered, ds2, by = s$by))
  expect_no_warning(get_match(f2, "OTHER"))
  expect_warning(get_match(f2, "TEST_LOCAL"), "TEST_LOCAL")
})

test_that("a column of another dataset is not taken over", {
  s <- local_add_setup()
  ds2 <- s$ds
  ds2$alias <- "OTHER"
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by, names = "sst"))
  expect_error(suppressWarnings(add_remote(out, ds2, by = s$by,
                                         names = "sst")),
               "holds data of")
  # The same dataset may replace its own column.
  expect_message(suppressWarnings(add_remote(out, s$ds, by = s$by,
                                           names = "sst")),
                 "Replacing")
})

test_that("no valid rows: no catalog, all NA", {
  s <- local_add_setup()
  meta <- data.frame(Lat = c(NA, 95), Lon = c(1, 1),
                     Date = c("2020-07-03", "2020-07-03"))
  local_mocked_bindings(list_times = function(...) stop("catalog called"))
  res <- suppressWarnings(add_remote(meta, s$ds, by = s$by, return = "both"))
  expect_true(all(is.na(res$data$TEST_LOCAL_sst)))
  expect_equal(res$match$status, rep("invalid_input", 2))
})

test_that("check_match flags values from outside the spatial window", {
  s <- local_add_setup()
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by,
                                   tolerance = list(lat = 0.5, lon = 0.5),
                                   method = "mean"))
  m <- get_match(out)
  expect_equal(attr(m, "dd_info")$res, c(0.5, 0.5))
  expect_false("outside_space_window" %in% check_match(m)$problems$problem)
  m$dlon[1] <- 0.6
  p <- check_match(m)$problems
  expect_equal(p$row_id[p$problem == "outside_space_window"], 1)
})

test_that("the old name add_data() stops with an error naming add_remote()", {
  expect_error(add_data(), "renamed to .*add_remote")
  expect_error(add_data(data.frame(), "ERDDAP_MUR_SST_1D"), "add_remote")
})

test_that("names: one plain column name per variable", {
  s <- local_add_setup()
  out <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by,
                                     names = "my_sst", stats = TRUE))
  expect_true(all(c("my_sst", "my_sst_n", "my_sst_dist_km") %in% names(out)))
  expect_false("TEST_LOCAL_sst" %in% names(out))
  expect_equal(attr(get_match(out), "dd_info")$columns, "my_sst")
  # Default names stay {alias}_{var}.
  def <- suppressWarnings(add_remote(s$meta, s$ds, by = s$by))
  expect_true("TEST_LOCAL_sst" %in% names(def))
  # Errors.
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = "{alias}_{var}"),
               "no longer a template")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = "sat_{var}"),
               "no longer a template")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = c("a", "b")),
               "2 names for 1 variable")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = character()),
               "0 names")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = ""), "empty")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = " "), "empty")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = NA_character_),
               "without")
  expect_error(add_remote(s$meta, s$ds, by = s$by, names = 1), "character")
  expect_error(add_remote(s$meta, s$ds, vars = c("sst", "sst"), by = s$by,
                          names = c("a", "b")), "duplicated variables")
})

test_that("names: duplicates and order with several variables", {
  vars <- c("a", "b")
  expect_error(check_column_names(c("x", "x"), vars, NULL), "duplicated")
  cols <- new_column_names(c("x", "y"), "AL", vars, "mean", TRUE, c())
  expect_equal(cols$value, c(a = "x", b = "y"))
  expect_equal(unname(cols$sd), c("x_sd", "y_sd"))
  def <- new_column_names(NULL, "AL", vars, "closest", FALSE, c())
  expect_equal(unname(def$value), c("AL_a", "AL_b"))
})
