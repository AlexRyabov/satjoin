# Copernicus Marine: ARCO Zarr stores described by the public STAC catalog.
#
# Requests (no login is needed for the STAC metadata and the ARCO data):
#   dataset item: {stac_url}{product}/{dataset_id}/dataset.stac.json
#   data:         the "timeChunked" Zarr store of the item (one chunk per
#                 time step), read with GDAL's Zarr driver:
#                 ZARR:"/vsicurl/<href>":/<variable>
# GDAL opens a Zarr variable as one layer per time step; only the chunks
# of the requested layer and window are downloaded.

copernicus_stac_url <- "https://stac.marine.copernicus.eu/metadata/"

# STAC dataset item (parsed JSON) of a Copernicus dataset.
copernicus_item <- function(ds) {
  base <- ds[["catalog"]][["stac_url"]] %||% copernicus_stac_url
  if (!endsWith(base, "/")) base <- paste0(base, "/")
  url <- paste0(base, ds[["product"]], "/", ds[["dataset_id"]],
                "/dataset.stac.json")
  text <- tryCatch(http_text(url), dd_http_error = function(e) {
    cli::cli_abort(c(
      "Could not read the Copernicus Marine catalog entry of \\
       {.val {ds$alias}}.",
      "i" = "Check {.code product} and {.code dataset_id} in the registry."
    ), parent = e, call = NULL)
  })
  jsonlite::fromJSON(text, simplifyVector = FALSE)
}

#' @export
catalog_times.copernicus <- function(type, ds, ...) {
  item <- copernicus_item(ds)
  asset_name <- ds[["catalog"]][["asset"]] %||% "timeChunked"
  asset <- item[["assets"]][[asset_name]]
  if (is.null(asset) || !rlang::is_string(asset[["href"]])) {
    cli::cli_abort(c(
      "Copernicus dataset {.val {ds$dataset_id}} has no {.val {asset_name}} \\
       data store.",
      "i" = "It may be in preparation; choose another dataset variant."
    ), call = NULL)
  }
  tdim <- asset[["viewDims"]][[ds[["dims"]][["time"]]]]
  t <- copernicus_times(tdim)
  if (is.null(ds[["period"]])) {
    step <- item[["properties"]][["cube:dimensions"]][[
      ds[["dims"]][["time"]]]][["step"]]
    ds[["period"]] <- iso_period(step)
  }
  layer <- seq_along(t)
  # Steps before the provider's "valid start" (e.g. a pre-operational
  # period of a near-real-time product) are left out.
  first <- tdim[["validStartIndex"]]
  if (is.numeric(first) && first > 0) {
    keep <- layer > first
    t <- t[keep]
    layer <- layer[keep]
  }
  out <- stamp_catalog(list(time = t, id = format(t, "%Y-%m-%d")), ds)
  if (nrow(out) == 0) return(out)
  out$file_id <- paste0(ds[["dataset_id"]], "#", layer)
  out$layer <- as.integer(layer)
  out$url <- asset[["href"]]
  out
}

# Time stamps of a STAC "viewDims" time axis (milliseconds since 1970).
copernicus_times <- function(tdim) {
  co <- tdim[["coords"]]
  if (is.null(co)) {
    cli::cli_abort("The Copernicus catalog entry has no time axis.",
                   call = NULL)
  }
  ms <- switch(
    co[["type"]] %||% "",
    minMaxStep = seq(co[["min"]], by = co[["step"]], length.out = co[["len"]]),
    explicit = as.numeric(unlist(co[["values"]])),
    cli::cli_abort("Unknown time axis type {.val {co$type}} in the \\
                    Copernicus catalog.", call = NULL)
  )
  as.POSIXct(ms / 1000, origin = "1970-01-01", tz = "UTC")
}

# "P1D", "P8D", "P1M", "P1Y" -> period string for parse_period().
iso_period <- function(x) {
  m <- regmatches(x, regexec("^P(\\d+)([DWMY])$", x %||% ""))[[1]]
  if (length(m) != 3) {
    cli::cli_abort(c(
      "Unknown Copernicus time step {.val {x}}.",
      "i" = "Add {.code period} (e.g. {.val 1 day}) to the registry."
    ), call = NULL)
  }
  unit <- c(D = "days", W = "weeks", M = "months", Y = "years")[[m[3]]]
  paste(m[2], unit)
}

# Subsets are cached as small .rds files (one per day, window and set of
# variables), so a repeated run does not read the store again. The key
# holds the date, not the layer index: after a reprocessing or in a
# sliding near-real-time window the same index can be another day.
# Datasets with a depth axis (`dims: depth`) get one layer per depth level
# and variable, like the other sources.
#' @export
fetch_source.copernicus <- function(source, ds, step, bbox, vars) {
  href <- step$url
  if (!rlang::is_string(href) || is.na(href) || is.na(step$layer)) {
    cli::cli_abort("Catalog row {.val {step$file_id}} has no data store.")
  }
  when <- format(step$time_start, "%Y-%m-%dT%H:%M:%S", tz = "UTC")
  key <- rlang::hash(list(href, when, vars, bbox))
  dest <- file.path(cache_dir(ds[["alias"]]), "files", paste0(key, ".rds"))
  cached <- NULL
  if (file.exists(dest)) {
    cached <- tryCatch({
      x <- readRDS(dest)
      x$pieces <- lapply(x$pieces, terra::unwrap)
      x
    }, error = function(e) NULL)
  }
  if (is.null(cached$pieces) || is.null(cached$layer_depth)) {
    layers <- lapply(vars, function(v) {
      zarr_layer(href, v, step$layer, ds, time = step$time_start)
    })
    layer_var <- rep(vars, vapply(layers, function(x) terra::nlyr(x$r),
                                  numeric(1)))
    layer_depth <- unlist(lapply(layers, `[[`, "depth"))
    r <- terra::rast(lapply(layers, `[[`, "r"))
    names(r) <- make.unique(layer_var)
    pieces <- crop_bbox(r, bbox, ds)
    pieces <- lapply(pieces, function(p) terra::unwrap(terra::wrap(p)))
    cached <- list(pieces = pieces, layer_var = layer_var,
                   layer_depth = layer_depth)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    tryCatch(saveRDS(list(pieces = lapply(pieces, terra::wrap),
                          layer_var = layer_var, layer_depth = layer_depth),
                     dest),
             error = function(e) NULL)
  }
  new_grid(cached$pieces, step, ds[["alias"]], cached$layer_var,
           cached$layer_depth)
}

# Open Zarr variables and the time and depth of their bands, kept for the
# R session so a store is opened once per variable (keyed by the GDAL
# source string). Emptied by list_times(refresh = TRUE) and clear_cache().
zarr_session <- new.env(parent = emptyenv())

forget_zarr_session <- function() {
  rm(list = ls(zarr_session, all.names = TRUE), envir = zarr_session)
}

# Open variable `var` of a Zarr store (URL or local path), once per
# session: list(r = all bands, bands = data frame of the time and depth of
# each band, or NULL when GDAL does not report them).
zarr_open <- function(href, var, ds) {
  path <- if (grepl("^https?://", href)) paste0("/vsicurl/", href) else href
  src <- sprintf('ZARR:"%s":/%s', path, var)
  open <- zarr_session[[src]]
  if (!is.null(open)) return(open)
  r <- tryCatch(
    suppressWarnings(quiet_gdal(zarr_rast(src))),
    error = function(e) {
      fetch_abort(c(
        "Could not open {.val {var}} in the Copernicus data store.",
        "x" = cli_escape(conditionMessage(e))
      ))
    }
  )
  bands <- zarr_band_info(src, ds[["dims"]][["time"]] %||% "time",
                          ds[["dims"]][["depth"]])
  if (!is.null(bands) && nrow(bands) != terra::nlyr(r)) bands <- NULL
  open <- list(r = r, bands = bands)
  assign(src, open, envir = zarr_session)
  open
}

# One time step of a variable of a Zarr store: list(r, depth), with one
# layer (depth NA) or, for datasets with a depth axis, one layer per depth
# level (shallowest first). With `time`, the step is found on the store's
# own time axis; a day missing from the store is a fetch error (the
# catalog is out of date). Without time metadata the catalog's index
# `layer` is used unchecked (datasets without depth) or the step is a
# fetch error (datasets with depth).
zarr_layer <- function(href, var, layer, ds, time = NULL) {
  open <- zarr_open(href, var, ds)
  r <- open$r
  bands <- open$bands
  n <- terra::nlyr(r)
  missing_step <- function() {
    day <- format(time, "%Y-%m-%d %H:%M", tz = "UTC")
    fetch_abort(c(
      "Time step {day} is not in the data store of {.val {ds$alias}}.",
      "i" = "The dataset may have been reprocessed: use \\
             {.code refresh = TRUE}."
    ))
  }
  if (!is.null(ds[["dims"]][["depth"]])) {
    if (is.null(bands) || anyNA(bands$depth)) {
      fetch_abort("Could not read the depth axis of {.val {var}} in the \\
                   data store of {.val {ds$alias}}.")
    }
    # The bands of one time step are found by their time stamps only: the
    # order of time and depth bands is not guessed.
    if (is.null(time) || anyNA(bands$time)) {
      fetch_abort("Could not read the time axis of {.val {var}} in the \\
                   data store of {.val {ds$alias}}.")
    }
    idx <- which(abs(as.numeric(bands$time) - as.numeric(time)) < 60)
    if (length(idx) == 0) missing_step()
    idx <- idx[order(bands$depth[idx])]
    depth <- bands$depth[idx]
  } else {
    if (!is.null(time) && !is.null(bands) && !anyNA(bands$time)) {
      layer <- zarr_find_layer(bands$time, time, layer)
      if (is.na(layer)) missing_step()
    }
    if (n < layer) {
      fetch_abort(c(
        "Time step {layer} is not in the data store of {.val {ds$alias}} \\
         ({n} steps).",
        "i" = "The dataset may have been reprocessed: use \\
               {.code refresh = TRUE}."
      ))
    }
    idx <- layer
    depth <- NA_real_
  }
  r <- r[[idx]]
  # Some stores name a grid mapping without storing it (e.g. the sea ice
  # original grid): the registry crs is used then.
  if (!nzchar(terra::crs(r)) && rlang::is_string(ds[["crs"]])) {
    terra::crs(r) <- ds[["crs"]]
  }
  list(r = r, depth = depth)
}

# Open a Zarr variable with GDAL's classic raster reader. terra >= 1.8
# would open a local store with its multidimensional reader, which ignores
# that latitude ascends in the store and returns the map upside down;
# `md = FALSE` prevents that. Older terra has no `md` argument (an error,
# with a message that depends on the locale) and always uses the classic
# reader, so any error is retried without it; a real read error then comes
# from the second call.
zarr_rast <- function(src) {
  tryCatch(terra::rast(src, md = FALSE),
           error = function(e) terra::rast(src))
}

# Layer of `times` equal to `time` (within a minute): the catalog's layer
# when it matches, otherwise the matching layer, or NA.
zarr_find_layer <- function(times, time, layer) {
  d <- abs(as.numeric(times) - as.numeric(time))
  if (layer <= length(d) && isTRUE(d[layer] < 60)) return(as.integer(layer))
  hit <- which(d < 60)
  if (length(hit) == 0) NA_integer_ else as.integer(hit[1])
}

# Time and depth of each band of a Zarr variable, from GDAL's band
# metadata (DIM_<axis>_VALUE and DIM_<axis>_UNIT): a data frame with one
# row per band (time POSIXct, depth numeric in metres, positive down; NA
# when not reported), or NULL when GDAL reports no band metadata.
zarr_band_info <- function(src, tname, dname = NULL) {
  md <- tryCatch(trimws(quiet_gdal(terra::describe(src))),
                 error = function(e) character())
  start <- grep("^Band [0-9]+ ", md)
  if (length(start) == 0) return(NULL)
  block <- findInterval(seq_along(md), start)
  value <- function(lines, axis, what) {
    if (is.null(axis)) return(NA_character_)
    hit <- lines[startsWith(lines, paste0("DIM_", axis, "_", what, "="))]
    if (length(hit) == 0) NA_character_ else sub("^[^=]*=", "", hit[1])
  }
  info <- lapply(seq_along(start), function(i) {
    lines <- md[block == i]
    c(t = value(lines, tname, "VALUE"), tu = value(lines, tname, "UNIT"),
      d = value(lines, dname, "VALUE"))
  })
  info <- do.call(rbind, info)
  tv <- suppressWarnings(as.numeric(info[, "t"]))
  tu <- stats::na.omit(info[, "tu"])
  time <- if (length(tu) > 0 && !all(is.na(tv))) {
    tryCatch(cf_time(tv, tu[1]),
             error = function(e) rep(as.POSIXct(NA, tz = "UTC"), length(tv)))
  } else {
    rep(as.POSIXct(NA, tz = "UTC"), length(tv))
  }
  depth <- suppressWarnings(as.numeric(info[, "d"]))
  # Depth is positive downwards in the package. Copernicus models give the
  # vertical axis as elevation (0 at the surface, negative below).
  if (!all(is.na(depth)) && all(depth <= 0, na.rm = TRUE)) depth <- -depth
  data.frame(time = time, depth = depth)
}

# CF time values ("<unit> since <origin>") as POSIXct UTC.
cf_time <- function(x, units) {
  units <- trimws(units)
  m <- regmatches(units, regexec("^(\\w+)\\s+since\\s+(.+)$", units))[[1]]
  if (length(m) != 3) stop("Not a CF time unit: ", units)
  mult <- c(milliseconds = 1e-3, seconds = 1, second = 1, s = 1,
            minutes = 60, minute = 60, hours = 3600, hour = 3600,
            h = 3600, days = 86400, day = 86400, d = 86400)
  f <- unname(mult[tolower(m[2])])
  if (is.na(f)) stop("Unknown time unit: ", m[2])
  origin <- sub("(Z| UTC| ?[+]00:?00)$", "", sub("T", " ", m[3]))
  o <- as.POSIXct(origin, tz = "UTC",
                  tryFormats = c("%Y-%m-%d %H:%M:%OS", "%Y-%m-%d %H:%M",
                                 "%Y-%m-%d"))
  o + x * f
}
