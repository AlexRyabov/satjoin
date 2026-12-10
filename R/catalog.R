# Catalog of available time steps / files of a dataset.

#' List available time steps of a dataset
#'
#' @section Syntax:
#' ```
#' cat <- list_times(ds)
#' cat <- list_times(ds, time_range)
#' cat <- list_times(ds, refresh = TRUE)
#' ```
#'
#' @description
#' `cat <- list_times(ds)` returns all files or time steps of the dataset
#' `ds` (from [get_dataset()]) with the period each of them covers.
#'
#' `cat <- list_times(ds, time_range)` keeps only the steps whose period
#' overlaps `time_range`.
#'
#' `cat <- list_times(ds, refresh = TRUE)` asks the provider again instead
#' of using the cached catalog, e.g. to see newly published files.
#'
#' The lookup used depends on `ds$catalog$type`: `local` (files in a
#' folder), `erddap` (the time axis of a griddap dataset), `url_template`
#' (file URLs built from dates, e.g. Uni Bremen sea ice; days missing on the
#' server show up later as status `"no_file"`) or `listing` (files listed
#' in remote FTP or HTTP folders, e.g. AWI ice thickness).
#' Periods are half-open intervals
#' `[time_start, time_end)`: a monthly file for July 2011 has
#' `time_start = 2011-07-01 00:00` and `time_end = 2011-08-01 00:00`.
#'
#' @param ds A dataset from [get_dataset()].
#' @param time_range Optional length-2 vector of dates or times; anything
#'   accepted as a metadata time (e.g. `c("2011-07-01", "2011-07-31")`).
#' @param refresh If `TRUE`, rebuild a cached catalog. Network sources keep
#'   the catalog in `<cache_dir(alias)>/catalog.rds`; it is also rebuilt
#'   automatically when `time_range` reaches past the last cached period
#'   (only if the cache is older than one day, or than the TTL if shorter)
#'   or the cache is older than the option `satjoin.catalog_ttl`
#'   (days).
#'   Local folders are always listed fresh.
#' @param ... Passed to methods.
#'
#' @return A tibble with columns `time_start`, `time_end`, `time_center`
#'   (POSIXct UTC), `file_id`, `path`, `layer` (layer index inside the file,
#'   `NA` = whole file) and `url` (`NA` for local files), ordered by
#'   `time_start`.
#' @export
#' @examples
#' # A local dataset of monthly MODIS files shipped with the package tests.
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' cat <- list_times(ds)
#' cat[, c("time_start", "time_end", "file_id")]
list_times <- function(ds, time_range = NULL, refresh = FALSE, ...) {
  if (!inherits(ds, "dd_dataset")) {
    cli::cli_abort("{.arg ds} must be a dataset from {.fn get_dataset}.")
  }
  if (!rlang::is_bool(refresh)) {
    cli::cli_abort("{.arg refresh} must be {.code TRUE} or {.code FALSE}.")
  }
  # Stores opened in this session may be out of date too (their time axis
  # is kept for the session).
  if (refresh) forget_zarr_session()
  type <- ds[["catalog"]][["type"]]
  obj <- structure(list(), class = type)
  out <- if (catalog_cacheable(obj)) {
    cached_catalog(ds, refresh, function() catalog_times(obj, ds, ...),
                   time_range = time_range)
  } else {
    # Types with their own caching (listing) get the range and refresh.
    catalog_times(obj, ds, time_range = time_range, refresh = refresh, ...)
  }
  out <- out[order(out$time_start), , drop = FALSE]
  filter_time_range(out, time_range)
}

# Whether the catalog of a type is cached on disk. Local folders are listed
# fresh every time (cheap, and files may be added); network catalogs are
# cached in <cache_dir(alias)>/catalog.rds.
catalog_cacheable <- function(type) UseMethod("catalog_cacheable")

#' @export
catalog_cacheable.default <- function(type) TRUE

#' @export
catalog_cacheable.local <- function(type) FALSE

# Version of the catalog table layout; bump when its columns change so that
# old catalog.rds files are rebuilt.
catalog_schema <- 1L

# Read the cached catalog of `ds`, or build it with `build()` and save it.
# The cache is rebuilt when
# * `refresh` is TRUE;
# * it was made for a different dataset definition or catalog schema;
# * it is older than the option `satjoin.catalog_ttl` (days; unset =
#   no age limit);
# * the requested `time_range` ends at or after the last cached period end
#   (growing near-real-time datasets get new files) and the cache is older
#   than min(ttl, 1 day). The age guard stops a request past the end of a
#   finished dataset, or within the NRT delay, from hitting the network on
#   every call.
cached_catalog <- function(ds, refresh, build, time_range = NULL) {
  path <- file.path(cache_dir(ds[["alias"]]), "catalog.rds")
  key <- catalog_key(ds)
  if (!refresh && file.exists(path)) {
    cached <- tryCatch(readRDS(path), error = function(e) NULL)
    if (catalog_cache_valid(cached, key, time_range)) {
      return(cached$catalog)
    }
  }
  cat <- build()
  cache_dir(ds[["alias"]], create = TRUE)
  tmp <- paste0(path, ".tmp")
  saveRDS(list(key = key, created = Sys.time(), catalog = cat), tmp)
  if (!isTRUE(file.rename(tmp, path))) {
    unlink(tmp)
    cli::cli_warn(c(
      "Could not save the catalog cache {.path {path}}.",
      "i" = "The file may be locked (antivirus, sync client). The catalog \\
             is used but will be rebuilt next time."
    ))
  }
  cat
}

catalog_cache_valid <- function(cached, key, time_range) {
  if (!is.list(cached) || !identical(cached$key, key) ||
      !is.data.frame(cached$catalog)) {
    return(FALSE)
  }
  ttl <- getOption("satjoin.catalog_ttl", default = NULL)
  if (!is.null(ttl)) {
    age_days <- as.numeric(difftime(Sys.time(), cached$created,
                                    units = "days"))
    if (!is.finite(age_days) || age_days > ttl) return(FALSE)
  }
  if (!is.null(time_range) && nrow(cached$catalog) > 0) {
    tr <- as_utc_time(time_range, "time_range")
    last <- max(cached$catalog$time_end)
    if (max(tr, na.rm = TRUE) >= last) {
      age_days <- as.numeric(difftime(Sys.time(), cached$created,
                                      units = "days"))
      grace <- min(ttl %||% Inf, 1)
      if (!is.finite(age_days) || age_days >= grace) return(FALSE)
      cli::cli_inform(c(
        "i" = "The requested time range ends after the last cached file \
               ({format(last, '%Y-%m-%d', tz = 'UTC')}); the catalog was \
               updated less than a day ago and is not rebuilt.",
        " " = "Use {.code refresh = TRUE} to rebuild it now."
      ))
    }
  }
  TRUE
}

catalog_key <- function(ds) {
  list(schema = catalog_schema, source = ds[["source"]],
       dataset_id = ds[["dataset_id"]], url = ds[["url"]],
       catalog = ds[["catalog"]], period = ds[["period"]])
}

# Internal generic: dispatches on the catalog type (first argument is an
# empty object of class = type). New catalog types add a method
# catalog_times.<type>(type, ds, ...).
catalog_times <- function(type, ds, ...) UseMethod("catalog_times")

#' @export
catalog_times.default <- function(type, ds, ...) {
  type <- ds[["catalog"]][["type"]]
  cli::cli_abort(
    "Catalog type {.val {type}} is not implemented yet ({.val {ds$alias}})."
  )
}

#' @export
catalog_times.local <- function(type, ds, ...) {
  files <- local_files(ds)
  cat <- ds[["catalog"]]
  time_from <- cat[["time_from"]] %||% "filename"
  rows <- if (identical(time_from, "axis")) {
    lapply(files, times_from_axis, ds = ds)
  } else {
    lapply(files, times_from_filename, ds = ds)
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) out <- empty_catalog()
  dup <- unique(out$file_id[duplicated(out$file_id)])
  if (length(dup) > 0) {
    cli::cli_abort("Duplicate file ids in {.val {ds$alias}}: {.val {dup}}.")
  }
  out
}

relative_id <- function(path, ds) {
  dir <- normalizePath(path.expand(ds[["path"]]), winslash = "/",
                       mustWork = FALSE)
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  # Windows paths are case-insensitive (drive letter, folder names).
  fold <- if (.Platform$OS.type == "windows") tolower else identity
  if (startsWith(fold(p), fold(paste0(dir, "/")))) {
    substring(p, nchar(dir) + 2)
  } else {
    basename(path)
  }
}

empty_catalog <- function() {
  t0 <- as.POSIXct(character(), tz = "UTC")
  tibble::tibble(time_start = t0, time_end = t0, time_center = t0,
                 file_id = character(), path = character(),
                 layer = integer(), url = character())
}

# `id` is the file's path relative to the dataset folder (unique also with
# recursive listing); layers inside one file get "#<layer>".
catalog_rows <- function(start, end, path, layer = NA_integer_,
                         id = basename(path)) {
  tibble::tibble(
    time_start = start,
    time_end = end,
    time_center = start + (as.numeric(end) - as.numeric(start)) / 2,
    file_id = if (all(is.na(layer))) id else paste0(id, "#", layer),
    path = path,
    layer = as.integer(layer),
    url = NA_character_
  )
}

local_files <- function(ds) {
  dir <- path.expand(ds[["path"]])
  if (!dir.exists(dir)) {
    cli::cli_abort(
      "Folder {.path {dir}} of dataset {.val {ds$alias}} does not exist."
    )
  }
  pattern <- ds[["catalog"]][["pattern"]] %||% "\\.nc$"
  files <- list.files(dir, pattern = pattern, full.names = TRUE,
                      recursive = isTRUE(ds[["catalog"]][["recursive"]]))
  if (length(files) == 0) {
    cli::cli_warn("No files matching {.val {pattern}} in {.path {dir}}.")
  }
  sort(files)
}

# Default: first stand-alone 8-digit date in the name is the start; an
# optional second date ("20110701_20110731") is the last day (inclusive) of
# the period.
# Without a second date the end is start + period.
default_date_regex <- "(?<!\\d)(\\d{8})(?!\\d)(?:_(\\d{8})(?!\\d))?"

times_from_filename <- function(path, ds) {
  p <- filename_period(basename(path), ds)
  catalog_rows(p$start, p$end, path, id = relative_id(path, ds))
}

# Period list(start, end) of a file from the date(s) in its name.
filename_period <- function(name, ds) {
  regex <- ds[["catalog"]][["date_regex"]] %||% default_date_regex
  m <- regmatches(name, regexec(regex, name, perl = TRUE))
  m <- m[[1]]
  if (length(m) < 2 || is.na(m[2]) || !nzchar(m[2])) {
    cli::cli_abort(c(
      "Could not find a date in file name {.file {name}}.",
      "i" = "Set {.code catalog: date_regex} in the registry entry \\
             {.val {ds$alias}}."
    ))
  }
  start <- parse_yyyymmdd(m[2], name)
  if (length(m) >= 3 && !is.na(m[3]) && nzchar(m[3])) {
    end <- parse_yyyymmdd(m[3], name) + 86400
  } else {
    end <- add_period(start, dataset_period(ds, name))
  }
  if (end <= start) {
    cli::cli_abort("End date before start date in {.file {name}}.")
  }
  list(start = start, end = end)
}

times_from_axis <- function(path, ds) {
  r <- open_layer(path, ds[["variables"]][[1]])
  t <- terra::time(r)
  if (all(is.na(t))) {
    cli::cli_abort(c(
      "File {.file {basename(path)}} has no time axis.",
      "i" = "Use {.code catalog: time_from: filename} for {.val {ds$alias}}."
    ))
  }
  t <- as.POSIXct(t, tz = "UTC")
  attr(t, "tzone") <- "UTC"
  period <- dataset_period(ds, path)
  catalog_rows(t, add_period(t, period), path, layer = seq_along(t),
               id = relative_id(path, ds))
}

dataset_period <- function(ds, path) {
  p <- ds[["period"]]
  if (is.null(p)) {
    cli::cli_abort(c(
      "Cannot tell the period of {.file {basename(path)}}.",
      "i" = "Add {.code period} (e.g. {.val 8 days}) to {.val {ds$alias}}."
    ))
  }
  parse_period(p)
}

parse_yyyymmdd <- function(x, path) {
  out <- as.POSIXct(x, format = "%Y%m%d", tz = "UTC")
  if (is.na(out) || format(out, "%Y%m%d") != x) {
    cli::cli_abort("Invalid date {.val {x}} in {.file {basename(path)}}.")
  }
  out
}

# Add a nominal period (from parse_period()) to POSIXct times. Months and
# years follow the calendar.
add_period <- function(t, period) {
  n <- period$n
  switch(
    period$unit,
    day = t + n * 86400,
    week = t + n * 7 * 86400,
    month = ,
    year = {
      by <- if (period$unit == "month") "month" else "year"
      if (n != round(n)) {
        cli::cli_abort("Month and year periods must be whole numbers.")
      }
      # seq() rolls 31 January + 1 month over to 3 March, so monthly periods
      # must start on the first day of a month (true for L3m composites).
      if (by == "month" && any(format(t, "%d", tz = "UTC") != "01")) {
        cli::cli_abort(c(
          "Monthly periods must start on the 1st of a month.",
          "x" = "Got {.val {format(t[format(t, '%d') != '01'][1])}}."
        ))
      }
      out <- vapply(seq_along(t), function(i) {
        as.numeric(seq(t[i], by = paste(n, by), length.out = 2)[2])
      }, numeric(1))
      as.POSIXct(out, origin = "1970-01-01", tz = "UTC")
    }
  )
}

filter_time_range <- function(cat, time_range) {
  if (is.null(time_range)) return(cat)
  tr <- as_utc_time(time_range, "time_range")
  if (length(tr) != 2 || anyNA(tr) || tr[1] > tr[2]) {
    cli::cli_abort("{.arg time_range} must be two increasing times.")
  }
  keep <- cat$time_end > tr[1] & cat$time_start <= tr[2]
  cat[keep, , drop = FALSE]
}

#' Define a local dataset without editing the registry
#'
#' @section Syntax:
#' ```
#' ds <- local_dataset(alias, path, variables)
#' ds <- local_dataset(alias, path, variables, period = period)
#' ds <- local_dataset(alias, path, variables, ...)
#' ```
#'
#' @description
#' `ds <- local_dataset(alias, path, variables)` describes a folder of
#' gridded files (NetCDF, GeoTIFF) with the dates in the file names, such as
#' NASA OceanColor L3m files (`AQUA_MODIS.20110701_20110731.L3m.MO...nc`).
#' The result works like an entry from [get_dataset()].
#'
#' `ds <- local_dataset(alias, path, variables, period = period)` sets the
#' period of files whose name has only one date, e.g. `"8 days"`.
#'
#' `ds <- local_dataset(alias, path, variables, ...)` sets further registry
#' fields, e.g. `catalog = list(type = "local", time_from = "axis")` or
#' `crs = "EPSG:3413"`.
#'
#' @param alias Alias for the dataset (`UPPER_CASE_WITH_UNDERSCORES`).
#' @param path Folder with the files.
#' @param variables Variable (layer) names in the files.
#' @param period Nominal period of one file, e.g. `"1 month"`.
#' @param dims Axis names; defaults to lat/lon/time.
#' @param ... Further registry fields.
#'
#' @return A `dd_dataset` object.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' ds
#' cat <- list_times(ds, c("2011-07-10", "2011-07-20"))
#' cat$file_id
local_dataset <- function(alias, path, variables, period = NULL,
                          dims = list(lat = "lat", lon = "lon", time = "time"),
                          ...) {
  entry <- list(source = "local", path = path, variables = variables,
                dims = dims, ...)
  if (!is.null(period)) entry$period <- period
  if (is.null(entry$catalog)) entry$catalog <- list(type = "local")
  problems <- validate_dataset(alias, entry)
  if (length(problems) > 0) {
    cli::cli_abort(c(
      "Invalid local dataset:",
      rlang::set_names(cli_escape(problems), rep("x", length(problems)))
    ))
  }
  new_dataset(alias, entry)
}
