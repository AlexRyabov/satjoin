# Online checks against Copernicus Marine (public STAC catalog and ARCO
# Zarr stores; no login needed). Run only with DD_ONLINE_TESTS=true
# (network access to stac.marine.copernicus.eu and s3.waw3-1.cloudferro.com).

skip_online_copernicus <- function() {
  if (!identical(Sys.getenv("DD_ONLINE_TESTS"), "true")) {
    skip("Online tests are off (set DD_ONLINE_TESTS=true).")
  }
}

# Value of one point read independently of the package: the whole layer of
# the store, terra::extract at the point (projected to the grid CRS), in
# the units after the registry's units_convert.
copernicus_reference <- function(ds, step, var, lat, lon) {
  x <- zarr_layer(step$url, var, step$layer, ds, time = step$time_start)
  r <- x$r[[1]]   # shallowest level for depth datasets
  p <- terra::vect(cbind(lon, lat), crs = "EPSG:4326")
  if (!terra::is.lonlat(r, warn = FALSE)) {
    p <- terra::project(p, terra::crs(r))
  }
  v <- terra::extract(r, p)[, 2]
  conv <- ds$units_convert[[var]]
  if (is.null(conv)) v else dd_unit_conversions[[conv]](v)
}

copernicus_cases <- list(
  list(alias = "COPERN_ARC_SIC_NRT_1D", date = "2025-03-10"),
  list(alias = "COPERN_ARC_SIC_MY_1D", date = "2020-03-10"),
  list(alias = "COPERN_ARC_SST_1D", date = "2020-07-07"),
  list(alias = "COPERN_ARC_CHL_L3_1D", date = "2020-06-20"),
  list(alias = "COPERN_ARC_BGC_MODEL_MY_1D", date = "2020-06-20")
)

test_that("Copernicus aliases: daily catalog, values = direct Zarr read", {
  skip_online_copernicus()
  withr::local_options(satjoin.cache = withr::local_tempdir())
  pts <- data.frame(lat = c(79.0, 78.8, 80.2, 79.5),
                    lon = c(2.0, -3.0, 5.0, -8.0))
  for (case in copernicus_cases) {
    ds <- get_dataset(case$alias)
    cat <- list_times(ds, c(case$date, case$date))
    expect_equal(nrow(cat), 1, label = case$alias)
    expect_equal(format(cat$time_start, "%Y-%m-%d"), case$date)
    meta <- cbind(pts, date = case$date)
    out <- add_remote(meta, case$alias, tolerance = list(time = 0),
                    method = "closest", return = "both")
    var <- ds$variables[1]
    got <- out$data[[paste0(case$alias, "_", var)]]
    ref <- vapply(seq_len(nrow(pts)), function(i) {
      copernicus_reference(ds, cat, var, pts$lat[i], pts$lon[i])
    }, numeric(1))
    expect_equal(got, ref, tolerance = 1e-6, label = case$alias)
    if (case$alias != "COPERN_ARC_CHL_L3_1D") {   # chlorophyll may be all cloud
      expect_true(any(!is.na(got)), label = case$alias)
    }
    vr <- var_valid_range(ds$valid_range, var)
    if (!is.null(vr)) {
      expect_true(all(is.na(got) | (got >= vr[1] & got <= vr[2])),
                  label = case$alias)
    }
  }
})

test_that("Copernicus SST is in degree C, ice fraction in percent", {
  skip_online_copernicus()
  withr::local_options(satjoin.cache = withr::local_tempdir())
  meta <- data.frame(lat = c(78.5, 79.0), lon = c(8.0, 2.0),
                     date = c("2020-07-07", "2020-07-07"))
  out <- add_remote(meta, "COPERN_ARC_SST_1D")
  expect_true(all(out$COPERN_ARC_SST_analysed_st > -8 &
                    out$COPERN_ARC_SST_analysed_st < 12))
  expect_true(all(out$COPERN_ARC_SST_sea_ice_fraction >= 0 &
                    out$COPERN_ARC_SST_sea_ice_fraction <= 100))
  expect_equal(check_match(out)$problems$problem, character())
})
