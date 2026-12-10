# Fake Copernicus Marine: a small uncompressed Zarr v2 store written by
# hand (the layout of the ARCO "timeChunked" stores: time x lat x lon, one
# chunk per time step, latitude ascending) and a STAC item that points to
# it.

zarr_json <- function(x, path) {
  writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null",
                              digits = NA), path)
}

zarr_array <- function(store, name, values, dims, dtype, chunks,
                       attrs = list(), fill = NULL) {
  dir <- file.path(store, name)
  dir.create(dir, recursive = TRUE)
  shape <- if (is.null(dim(values))) length(values) else dim(values)
  zarr_json(list(chunks = as.list(chunks), compressor = NULL, dtype = dtype,
                 fill_value = fill, filters = NULL, order = "C",
                 shape = as.list(shape), zarr_format = 2),
            file.path(dir, ".zarray"))
  zarr_json(c(list("_ARRAY_DIMENSIONS" = as.list(dims)), attrs),
            file.path(dir, ".zattrs"))
  size <- if (dtype == "<f8") 8 else 4
  if (length(shape) == 1) {
    writeBin(as.numeric(values), file.path(dir, "0"), size = size,
             endian = "little")
  } else {
    # values[t, y, x]; chunk t holds the y x x slice in C (row-major) order
    for (k in seq_len(shape[1])) {
      slice <- values[k, , ]
      writeBin(as.numeric(t(slice)), file.path(dir, paste0(k - 1, ".0.0")),
               size = size, endian = "little")
    }
  }
}

# Store with variable `var` on a lon/lat grid (or x/y with `projected`),
# n days from `start`. value = x + 100 * y + 1000 * (day index, from 0)
# (y in degrees, or x/y in km for projected grids).
make_test_zarr <- function(dir, var = "CHL", start = "2020-07-01", n = 3,
                           projected = FALSE) {
  store <- file.path(dir, "timeChunked.zarr")
  dir.create(store, recursive = TRUE)
  zarr_json(list(zarr_format = 2), file.path(store, ".zgroup"))
  if (projected) {
    x <- seq(-500, 500, by = 100) * 1000
    y <- seq(500, -300, by = -100) * 1000
    xn <- "xc"
    yn <- "yc"
    xa <- list(units = "m", standard_name = "projection_x_coordinate")
    ya <- list(units = "m", standard_name = "projection_y_coordinate")
  } else {
    x <- seq(-10, 10, by = 0.5)
    y <- seq(76, 82, by = 0.25)
    xn <- "longitude"
    yn <- "latitude"
    xa <- list(units = "degrees_east", standard_name = "longitude")
    ya <- list(units = "degrees_north", standard_name = "latitude")
  }
  days <- as.numeric(as.Date(start)) + seq_len(n) - 1
  zarr_array(store, xn, x, xn, "<f8", length(x), xa)
  zarr_array(store, yn, y, yn, "<f8", length(y), ya)
  zarr_array(store, "time", days, "time", "<f8", n,
             list(units = "days since 1970-01-01", calendar = "standard"))
  scale <- if (projected) 1000 else 1
  v <- array(NA_real_, c(n, length(y), length(x)))
  for (k in seq_len(n)) {
    v[k, , ] <- outer(y / scale, x / scale,
                      function(b, a) a + 100 * b) + 1000 * (k - 1)
  }
  v[1, 1, 1] <- NaN
  attrs <- list(units = "1")
  if (projected) attrs$grid_mapping <- "crs"   # named but not stored
  zarr_array(store, var, v, c("time", yn, xn), "<f4",
             c(1, length(y), length(x)), attrs, fill = "NaN")
  store
}

# STAC item as served by stac.marine.copernicus.eu, reduced to what the
# package reads.
fake_stac_item <- function(href, start = "2020-07-01", n = 3,
                           valid_start = NULL, time_name = "time") {
  t0 <- as.numeric(as.POSIXct(start, tz = "UTC")) * 1000
  tdim <- list(len = n, units = "milliseconds since 1970-01-01",
               coords = list(type = "minMaxStep", min = t0,
                             max = t0 + (n - 1) * 86400000,
                             step = 86400000, len = n))
  if (!is.null(valid_start)) tdim$validStartIndex <- valid_start
  view <- stats::setNames(list(tdim), time_name)
  cube <- stats::setNames(list(list(type = "temporal", step = "P1D")),
                          time_name)
  list(id = "test_dataset_P1D_202611",
       properties = list("cube:dimensions" = cube),
       assets = list(timeChunked = list(href = href, viewDims = view)))
}

local_fake_stac <- function(item, status = 200, env = parent.frame()) {
  log <- new.env()
  log$urls <- character()
  httr2::local_mocked_responses(function(req) {
    log$urls <- c(log$urls, req$url)
    if (status != 200) return(httr2::response(status))
    httr2::response(200, body = charToRaw(
      as.character(jsonlite::toJSON(item, auto_unbox = TRUE, digits = NA))
    ))
  }, env = env)
  log
}

copernicus_test_ds <- function(...) {
  entry <- list(
    source = "copernicus", product = "TEST_PRODUCT_009_123",
    dataset_id = "test_dataset_P1D_202611", variables = "CHL",
    dims = list(lat = "latitude", lon = "longitude", time = "time"),
    crs = "EPSG:4326"
  )
  new_dataset("COPERN_TEST", utils::modifyList(entry, list(...)))
}

# Store with a depth axis: `var`[time, depth, latitude, longitude], the
# lon/lat grid of make_test_zarr(); value = x + 100 * y + 1000 * (day
# index) + 10000 * (depth index), all from 0.
make_test_zarr_depth <- function(dir, var = "chl", start = "2020-07-01",
                                 n = 2, depths = c(0.5, 10, 50)) {
  store <- file.path(dir, "depth.zarr")
  dir.create(store, recursive = TRUE)
  zarr_json(list(zarr_format = 2), file.path(store, ".zgroup"))
  x <- seq(-10, 10, by = 0.5)
  y <- seq(76, 82, by = 0.25)
  zarr_array(store, "longitude", x, "longitude", "<f8", length(x),
             list(units = "degrees_east", standard_name = "longitude"))
  zarr_array(store, "latitude", y, "latitude", "<f8", length(y),
             list(units = "degrees_north", standard_name = "latitude"))
  zarr_array(store, "depth", depths, "depth", "<f4", length(depths),
             list(units = "m", positive = "down", standard_name = "depth"))
  days <- as.numeric(as.Date(start)) + seq_len(n) - 1
  zarr_array(store, "time", days, "time", "<f8", n,
             list(units = "days since 1970-01-01"))
  dir <- file.path(store, var)
  dir.create(dir)
  zarr_json(list(chunks = list(1, 1, length(y), length(x)),
                 compressor = NULL, dtype = "<f4", fill_value = "NaN",
                 filters = NULL, order = "C",
                 shape = list(n, length(depths), length(y), length(x)),
                 zarr_format = 2), file.path(dir, ".zarray"))
  zarr_json(list("_ARRAY_DIMENSIONS" = list("time", "depth", "latitude",
                                            "longitude")),
            file.path(dir, ".zattrs"))
  for (k in seq_len(n)) {
    for (j in seq_along(depths)) {
      v <- outer(y, x, function(b, a) a + 100 * b) + 1000 * (k - 1) +
        10000 * (j - 1)
      writeBin(as.numeric(t(v)),
               file.path(dir, sprintf("%d.%d.0.0", k - 1, j - 1)),
               size = 4, endian = "little")
    }
  }
  store
}
