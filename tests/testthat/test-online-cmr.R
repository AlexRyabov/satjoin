# NASA Earthdata aliases against the real servers. Needs DD_ONLINE_TESTS=true
# and EARTHDATA_USERNAME / EARTHDATA_PASSWORD (downloads ~25 MB per file).

test_that("NASA_MODIS_AQUA_PAR_*: catalog, download, values in valid_range", {
  if (!identical(Sys.getenv("DD_ONLINE_TESTS"), "true")) {
    skip("Online tests are off (set DD_ONLINE_TESTS=true).")
  }
  skip_if(!nzchar(Sys.getenv("EARTHDATA_USERNAME")) ||
            !nzchar(Sys.getenv("EARTHDATA_PASSWORD")),
          "No Earthdata login in the environment")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  meta <- data.frame(lat = c(79.01, 78.51), lon = c(2.01, 5.01),
                     date = c("2024-07-05", "2024-07-05"))
  for (alias in c("NASA_MODIS_AQUA_PAR_1D", "NASA_MODIS_AQUA_PAR_8D")) {
    ds <- get_dataset(alias)
    cat <- list_times(ds, c("2024-07-01", "2024-07-10"))
    expect_gt(nrow(cat), 0)
    expect_false(anyDuplicated(cat$file_id) > 0)
    expect_true(all(cat$time_end > cat$time_start))
    res <- add_remote(meta, alias, return = "both")
    m <- res$match
    expect_true(all(m$status %in% c("ok", "all_na")))
    expect_true(any(m$status == "ok"))
    chk <- check_match(res$match)
    expect_false(any(chk$problems$problem %in%
                       c("outside_time_window", "outside_space_window",
                         "out_of_valid_range")))
  }
})
