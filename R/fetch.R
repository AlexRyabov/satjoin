# Fetching (and for local files: opening and cropping) gridded data.

#' Fetch one time step of a dataset for a region
#'
#' @section Syntax:
#' ```
#' grid <- fetch_grid(ds, step, bbox)
#' grid <- fetch_grid(ds, step, bbox, vars)
#' ```
#'
#' @description
#' `grid <- fetch_grid(ds, step, bbox)` returns the data of one catalog row
#' `step` (from [list_times()]) cut to the bounding box `bbox`, for all
#' variables of `ds`.
#'
#' `grid <- fetch_grid(ds, step, bbox, vars)` returns only the variables
#' `vars`.
#'
#' For local datasets the file is opened and cropped. ERDDAP datasets
#' download and cache the subset; `download` datasets download and cache the
#' whole file, then crop it. A longitude window that crosses the
#' edge of the grid (e.g. -5 to 6 degrees on a 0-360 grid) is returned as two
#' pieces.
#'
#' @param ds A dataset from [get_dataset()] or [local_dataset()].
#' @param step One row of [list_times()].
#' @param bbox Named numeric vector `c(lon_min, lon_max, lat_min, lat_max)`
#'   in degrees (longitudes in -180..180, `lon_min > lon_max` means the window
#'   crosses 180 degrees), or `c(x_min, x_max, y_min, y_max)` in grid units
#'   for projected grids.
#' @param vars Variables to return; defaults to all of `ds$variables`.
#'   Quality flag variables named in the registry (`quality`) may be
#'   requested too.
#'
#' @return A `dd_grid`: a list with `pieces` (list of `SpatRaster`),
#'   `layer_var` and `layer_depth` (variable and depth of each layer; depth
#'   is `NA` for datasets without a depth axis), `step` and `alias`.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' step <- list_times(ds)[1, ]
#' grid <- fetch_grid(ds, step, bbox = c(lon_min = -3, lon_max = 3,
#'                                       lat_min = 78.5, lat_max = 79.5))
#' grid$pieces[[1]]
#' terra::global(grid$pieces[[1]], "mean", na.rm = TRUE)
fetch_grid <- function(ds, step, bbox, vars = NULL) {
  if (!inherits(ds, "dd_dataset")) {
    cli::cli_abort("{.arg ds} must be a dataset from {.fn get_dataset}.")
  }
  if (!is.data.frame(step) || nrow(step) != 1) {
    cli::cli_abort("{.arg step} must be one row of {.fn list_times}.")
  }
  vars <- vars %||% ds[["variables"]]
  unknown <- setdiff(vars, c(ds[["variables"]], quality_flags(ds)))
  if (length(unknown) > 0) {
    cli::cli_abort(c(
      "Unknown variable {.val {unknown}} for {.val {ds$alias}}.",
      "i" = "Available: {.val {ds$variables}}."
    ))
  }
  bbox <- check_bbox(bbox)
  fetch_source(structure(list(), class = ds[["source"]]), ds, step, bbox,
               vars)
}

# Internal generic: dispatches on the source (first argument is an empty
# object of class = source). New sources add fetch_source.<source>().
# Methods signal problems with the data itself (file unreadable, download
# failed, variable missing) with fetch_abort(): extract_values() turns those
# into status "fetch_error" and goes on; any other error stops the run.
fetch_source <- function(source, ds, step, bbox, vars) {
  UseMethod("fetch_source")
}

#' @export
fetch_source.default <- function(source, ds, step, bbox, vars) {
  cli::cli_abort("Source {.val {ds$source}} is not implemented yet.")
}

#' @export
fetch_source.local <- function(source, ds, step, bbox, vars) {
  x <- read_layers(step$path, vars, ds, step$layer)
  new_grid(crop_bbox(x$raster, bbox, ds), step, ds[["alias"]], x$layer_var,
           x$layer_depth)
}

# Read variables `vars` of a gridded file as one SpatRaster. `layer` picks
# one time layer of a multi-time file (NA: the file is one time step).
# Datasets with a depth axis get one layer per depth level. Returns
# list(raster, layer_var, layer_depth).
read_layers <- function(path, vars, ds, layer = NA) {
  depth_name <- ds[["dims"]][["depth"]]
  layer_depth <- numeric()
  layers <- lapply(vars, function(v) {
    r <- open_layer(path, v)
    if (!is.null(depth_name)) {
      if (!is.na(layer)) {
        cli::cli_abort("Files with both time and depth layers are not \\
                        supported yet ({.val {ds$alias}}).")
      }
      layer_depth <<- c(layer_depth, layer_depths(r, depth_name, v))
    } else if (!is.na(layer)) {
      r <- r[[layer]]
      layer_depth <<- c(layer_depth, NA_real_)
    } else if (terra::nlyr(r) > 1) {
      cli::cli_abort(c(
        "File {.file {basename(path)}} has {terra::nlyr(r)} layers \\
         for {.val {v}} but the catalog treats it as one time step.",
        "i" = "Use {.code catalog: time_from: axis} for {.val {ds$alias}}."
      ))
    } else {
      layer_depth <<- c(layer_depth, NA_real_)
    }
    r
  })
  layer_var <- rep(vars, vapply(layers, terra::nlyr, numeric(1)))
  r <- drop_categories(xy_to_metres(terra::rast(layers), ds))
  names(r) <- make.unique(layer_var)
  list(raster = r, layer_var = layer_var, layer_depth = layer_depth)
}

# Projected axes stored in km (registry `xy_units: km`, e.g. AWI CS2SMOS
# xc/yc). Depending on the terra/GDAL version the grid comes back in km or
# already converted to metres, so the extent is checked: coordinates below
# 100 km in absolute value everywhere can only be km for these
# hemispheric grids, and are scaled to metres. The registry `crs` and
# tolerances are then always in metres.
xy_to_metres <- function(r, ds) {
  if (!identical(ds[["xy_units"]], "km")) return(r)
  e <- as.vector(terra::ext(r))
  if (max(abs(e)) < 1e5) terra::ext(r) <- terra::ext(e * 1000)
  r
}

# Constructor of the object returned by fetch_grid(). All `pieces` have the
# same layers: layer i holds variable layer_var[i] at depth layer_depth[i].
new_grid <- function(pieces, step, alias, layer_var,
                     layer_depth = rep(NA_real_, length(layer_var))) {
  stopifnot(length(layer_var) == length(layer_depth))
  pieces <- lapply(pieces, drop_categories)
  structure(list(pieces = pieces, step = step, alias = alias,
                 layer_var = layer_var, layer_depth = layer_depth),
            class = "dd_grid")
}

# terra (>= 1.9) reads NetCDF variables with `flag_values` and
# `flag_meanings` (e.g. sea ice concentration with land and pole-hole
# flags) as categorical rasters; their values then come back as labels or
# NA. The grid values are always the stored numbers.
drop_categories <- function(r) {
  if (inherits(r, "SpatRaster") && any(terra::is.factor(r))) {
    levels(r) <- NULL
  }
  r
}

# Depth of each layer of a NetCDF variable; terra names the layers
# "<var>_<depth axis>=<value>".
layer_depths <- function(r, depth_name, var) {
  pattern <- paste0("^.*_", depth_name, "=")
  nm <- names(r)
  d <- suppressWarnings(as.numeric(sub(pattern, "", nm)))
  if (!all(grepl(pattern, nm)) || anyNA(d)) {
    if (terra::nlyr(r) == 1) return(0)
    fetch_abort(c(
      "Could not read the {.val {depth_name}} axis of {.val {var}}.",
      "i" = "Layer names: {.val {utils::head(nm, 3)}}."
    ))
  }
  d
}

# Flag variables named in the registry `quality` section.
quality_flags <- function(ds) {
  q <- ds[["quality"]] %||% list()
  unique(vapply(q, function(x) x[["flag"]] %||% NA_character_,
                character(1)))
}

# Open variable `var` of a gridded file as a SpatRaster.
open_layer <- function(path, var) {
  r <- tryCatch(
    suppressWarnings(terra::rast(path, subds = var)),
    error = function(e) NULL
  )
  # For single-variable files terra may ignore `subds`: check the name.
  if (!is.null(r) && !var %in% c(terra::varnames(r), names(r))) r <- NULL
  if (is.null(r)) {
    all <- tryCatch(suppressWarnings(terra::rast(path)),
                    error = function(e) NULL)
    if (!is.null(all) && var %in% names(all)) r <- all[[var]]
  }
  if (is.null(r)) {
    fetch_abort("Variable {.val {var}} not found in {.file {path}}.")
  }
  r
}

# Error with class `dd_fetch_error`: the data of one step could not be
# read. Used by fetch_source methods.
fetch_abort <- function(message, ..., .envir = parent.frame()) {
  cli::cli_abort(message, ..., class = "dd_fetch_error", .envir = .envir,
                 call = NULL)
}

check_bbox <- function(bbox, call = rlang::caller_env()) {
  geo <- c("lon_min", "lon_max", "lat_min", "lat_max")
  prj <- c("x_min", "x_max", "y_min", "y_max")
  if (!is.numeric(bbox) || length(bbox) != 4 || anyNA(bbox) ||
      !(setequal(names(bbox), geo) || setequal(names(bbox), prj))) {
    cli::cli_abort(c(
      "{.arg bbox} must be a named numeric vector of length 4.",
      "i" = "Names: {.val {geo}} or {.val {prj}}."
    ), call = call)
  }
  if (all(geo %in% names(bbox))) {
    bbox <- bbox[geo]
    if (bbox[["lat_min"]] > bbox[["lat_max"]]) {
      cli::cli_abort("{.code lat_min} must not exceed {.code lat_max}.",
                     call = call)
    }
  } else {
    bbox <- bbox[prj]
    if (bbox[["x_min"]] > bbox[["x_max"]] ||
        bbox[["y_min"]] > bbox[["y_max"]]) {
      cli::cli_abort("{.arg bbox} minimum must not exceed maximum.",
                     call = call)
    }
  }
  bbox
}

# Crop a raster to bbox; returns a list of 0, 1 or 2 SpatRasters.
crop_bbox <- function(r, bbox, ds) {
  if ("x_min" %in% names(bbox)) {
    e <- terra::ext(bbox[["x_min"]], bbox[["x_max"]],
                    bbox[["y_min"]], bbox[["y_max"]])
    return(compact(list(safe_crop(r, e))))
  }
  grid_360 <- is_grid_360(r, ds[["lon_range"]])
  lat <- c(bbox[["lat_min"]], bbox[["lat_max"]])
  if (lat[2] <= lat[1]) lat <- lat + c(-1e-9, 1e-9)
  compact(lapply(lon_pieces(bbox, grid_360), function(p) {
    safe_crop(r, terra::ext(p[1], p[2], lat[1], lat[2]))
  }))
}

# Longitude windows of bbox in the grid convention (0..360 or -180..180):
# one window, or two when it crosses the edge of the grid. Zero-width
# windows (one point, zero tolerance) get a tiny width.
lon_pieces <- function(bbox, grid_360) {
  lo <- bbox[["lon_min"]]
  hi <- bbox[["lon_max"]]
  if (grid_360) {
    lo <- lon_to_360(lo)
    hi <- lon_to_360(hi)
    if (isTRUE(all.equal(hi, 0)) && bbox[["lon_max"]] > 0) hi <- 360
  }
  pieces <- if (lo <= hi) {
    if (hi - lo < 1e-9) list(c(lo - 1e-9, hi + 1e-9)) else list(c(lo, hi))
  } else {
    edge_hi <- if (grid_360) 360 else 180
    edge_lo <- if (grid_360) 0 else -180
    list(c(lo, edge_hi), c(edge_lo, hi))
  }
  Filter(function(p) p[2] > p[1], pieces)
}

# Longitude convention of a grid: from the registry `lon_range` when given,
# otherwise guessed from the extent (xmax > 180 means 0..360).
is_grid_360 <- function(r, lon_range = NULL) {
  if (!is.null(lon_range)) {
    return(identical(as.numeric(lon_range), c(0, 360)))
  }
  terra::ext(r)$xmax > 180 + 1e-6
}

# Crop with snap = "out" so cells touching the window are kept; NULL if the
# window does not overlap the raster. Cropping reads the values, so a read
# failure here is a fetch error.
safe_crop <- function(r, e) {
  common <- terra::intersect(terra::ext(r), e)
  if (is.null(common)) return(NULL)
  ce <- as.vector(common)
  if (ce[["xmax"]] <= ce[["xmin"]] || ce[["ymax"]] <= ce[["ymin"]]) {
    return(NULL)
  }
  out <- tryCatch(
    quiet_gdal(terra::crop(r, e, snap = "out")),
    error = function(err) {
      src <- terra::sources(r)[1]
      fetch_abort(c("Could not read the data of {.file {src}}.",
                    "x" = cli_escape(conditionMessage(err))))
    }
  )
  if (terra::ncell(out) == 0) NULL else out
}

compact <- function(x) x[!vapply(x, is.null, logical(1))]

# Evaluate expr, muffling GDAL's informational warnings about NetCDF axes
# ("GDAL Message 1: dimension #1 (easting) is not a Longitude/X
# dimension."), which GDAL emits when reading projected NetCDF files.
quiet_gdal <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("^GDAL Message", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

#' @export
print.dd_grid <- function(x, ...) {
  cli::cli_text("{.strong {x$alias}} {x$step$file_id}: \\
                 {length(x$pieces)} piece{?s}")
  for (p in x$pieces) print(p)
  invisible(x)
}
