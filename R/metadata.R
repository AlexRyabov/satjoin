# Reading and standardising the input metadata table.

meta_axes <- c("lat", "lon", "time", "depth", "depth_min", "depth_max")

#' Read a metadata file
#'
#' @section Syntax:
#' ```
#' meta <- read_metadata(path)
#' meta <- read_metadata(path, sheet = sheet)
#' meta <- read_metadata(path, ...)
#' ```
#'
#' @description
#' `meta <- read_metadata(path)` reads a table of samples or stations from a
#' CSV, TSV/TXT (tab separated), Excel (`.xlsx`, `.xls`) or RDS file into a
#' tibble. Column names are kept as they are; the `by` argument of
#' `add_remote()` says which columns hold latitude, longitude, time and depth.
#'
#' `meta <- read_metadata(path, sheet = sheet)` reads the given Excel sheet
#' (name or number) instead of the first one.
#'
#' `meta <- read_metadata(path, ...)` passes further arguments to
#' [utils::read.csv()], [utils::read.delim()] or [readxl::read_excel()],
#' e.g. `skip = 2` or `sep = ";"`.
#'
#' @param path Path to the file.
#' @param sheet Excel sheet name or number (Excel only).
#' @param ... Passed to the reader function.
#'
#' @return A tibble with the file's columns.
#' @export
#' @examples
#' # Write a small station table and read it back.
#' f <- tempfile(fileext = ".csv")
#' write.csv(data.frame(Latitude = c(79, 79.5), Longitude = c(2, -3),
#'                      date = c("2020-07-01", "2020-07-03")),
#'           f, row.names = FALSE)
#' meta <- read_metadata(f)
#' nrow(meta)
#' range(meta$Latitude)
read_metadata <- function(path, sheet = NULL, ...) {
  if (!rlang::is_string(path)) {
    cli::cli_abort("{.arg path} must be a single string.")
  }
  if (!file.exists(path)) {
    cli::cli_abort("File {.path {path}} does not exist.")
  }
  ext <- tolower(tools::file_ext(path))
  out <- switch(
    ext,
    csv = read_csv_any(path, ...),
    tsv = ,
    txt = utils::read.delim(path, check.names = FALSE,
                            stringsAsFactors = FALSE, ...),
    xlsx = ,
    xls = readxl::read_excel(path, sheet = sheet %||% 1, ...),
    rds = readRDS(path),
    cli::cli_abort(c(
      "Unsupported file type {.val {ext}} for {.path {path}}.",
      "i" = "Use .csv, .tsv, .txt, .xlsx, .xls or .rds."
    ))
  )
  if (!is.data.frame(out)) {
    cli::cli_abort("{.path {path}} does not contain a table.")
  }
  tibble::as_tibble(out, .name_repair = "minimal")
}

# Read a CSV. Files written by Excel in German/Russian locales use ";" as
# separator and "," as decimal mark; they are detected from the header line
# (more ";" than ",") and read with read.csv2().
read_csv_any <- function(path, ...) {
  header <- readLines(path, n = 1, warn = FALSE, encoding = "UTF-8")
  n_semi <- lengths(regmatches(header, gregexpr(";", header, fixed = TRUE)))
  n_comma <- lengths(regmatches(header, gregexpr(",", header, fixed = TRUE)))
  reader <- if (length(header) == 1 && n_semi > n_comma) {
    utils::read.csv2
  } else {
    utils::read.csv
  }
  reader(path, check.names = FALSE, stringsAsFactors = FALSE, ...)
}

# Standardise the metadata columns named in `by` into a tibble with columns
# row_id, lat, lon (-180..180), time (POSIXct UTC), optional depth or
# depth_min/depth_max, input_ok and input_issue. Rows with invalid keys are
# kept (input_ok = FALSE) so that the output of add_remote() has the same rows
# as the input; a single warning summarises them.
standardize_meta <- function(meta, by, call = rlang::caller_env()) {
  if (!is.data.frame(meta)) {
    cli::cli_abort("{.arg meta} must be a data frame.", call = call)
  }
  check_by(by, meta, call = call)

  n <- nrow(meta)
  issue <- rep(NA_character_, n)
  flag <- function(bad, what) {
    bad <- bad & is.na(issue)
    issue[bad] <<- what
  }

  lat <- key_numeric(meta[[by[["lat"]]]], by[["lat"]], call)
  lon <- key_numeric(meta[[by[["lon"]]]], by[["lon"]], call)
  time <- as_utc_time(meta[[by[["time"]]]], by[["time"]], call)

  flag(is.na(lat), "missing_lat")
  flag(is.na(lon), "missing_lon")
  flag(is.na(time), "missing_time")
  flag(!is.na(lat) & abs(lat) > 90, "lat_out_of_range")
  flag(!is.na(lon) & (lon < -180 | lon > 360), "lon_out_of_range")

  out <- tibble::tibble(
    row_id = seq_len(n),
    lat = lat,
    lon = ifelse(is.na(lon), NA_real_, lon_to_180(lon)),
    time = time
  )

  if ("depth" %in% names(by)) {
    out$depth <- key_numeric(meta[[by[["depth"]]]], by[["depth"]], call)
    flag(!is.na(out$depth) & out$depth < 0, "negative_depth")
  }
  if ("depth_min" %in% names(by)) {
    out$depth_min <- key_numeric(meta[[by[["depth_min"]]]],
                                 by[["depth_min"]], call)
    out$depth_max <- key_numeric(meta[[by[["depth_max"]]]],
                                 by[["depth_max"]], call)
    flag(!is.na(out$depth_min) & !is.na(out$depth_max) &
           out$depth_min > out$depth_max, "depth_min_gt_max")
    flag(!is.na(out$depth_min) & out$depth_min < 0, "negative_depth")
  }

  out$input_ok <- is.na(issue)
  out$input_issue <- issue

  if (!all(out$input_ok)) {
    tab <- table(issue[!is.na(issue)])
    n_bad <- sum(!out$input_ok)
    cli::cli_warn(c(
      "Invalid coordinates or time in {n_bad} of {n} rows; they will get NA.",
      rlang::set_names(paste0(names(tab), ": ", tab), rep("*", length(tab)))
    ), call = call)
  }
  out
}

check_by <- function(by, meta, call) {
  if (!is.character(by) || is.null(names(by)) || any(!nzchar(names(by)))) {
    cli::cli_abort(c(
      "{.arg by} must be a named character vector.",
      "i" = "E.g. {.code by = c(lat = \"Latitude\", lon = \"Longitude\", \\
             time = \"date\")}."
    ), call = call)
  }
  bad <- setdiff(names(by), meta_axes)
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "Unknown axis name{?s} in {.arg by}: {.val {bad}}.",
      "i" = "Allowed: {.val {meta_axes}}."
    ), call = call)
  }
  if (anyDuplicated(names(by))) {
    cli::cli_abort("Axis names in {.arg by} must be unique.", call = call)
  }
  miss <- setdiff(c("lat", "lon", "time"), names(by))
  if (length(miss) > 0) {
    cli::cli_abort("{.arg by} must name {.val {miss}}.", call = call)
  }
  has_d <- "depth" %in% names(by)
  has_min <- "depth_min" %in% names(by)
  has_max <- "depth_max" %in% names(by)
  if (has_min != has_max) {
    cli::cli_abort("Give both {.val depth_min} and {.val depth_max} in \\
                    {.arg by}, or neither.", call = call)
  }
  if (has_d && has_min) {
    cli::cli_abort("Use either {.val depth} or {.val depth_min}/\\
                    {.val depth_max} in {.arg by}, not both.", call = call)
  }
  cols <- unname(by)
  absent <- setdiff(cols, names(meta))
  if (length(absent) > 0) {
    cli::cli_abort(c(
      "Column{?s} {.val {absent}} not found in {.arg meta}.",
      "i" = "Available columns: {.val {names(meta)}}."
    ), call = call)
  }
  invisible(by)
}

key_numeric <- function(x, col, call) {
  if (is.numeric(x)) return(as.numeric(x))
  if (is.character(x) || is.factor(x)) {
    x <- as.character(x)
    num <- suppressWarnings(as.numeric(sub(",", ".", x, fixed = TRUE)))
    bad <- !is.na(x) & nzchar(trimws(x)) & is.na(num)
    if (any(bad)) {
      cli::cli_abort(c(
        "Column {.val {col}} must be numeric.",
        "x" = "Not a number: {.val {utils::head(unique(x[bad]), 3)}}."
      ), call = call)
    }
    return(num)
  }
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  cli::cli_abort("Column {.val {col}} must be numeric.", call = call)
}

# Accepted date-time string patterns. Each value must match one pattern
# completely; nothing is silently dropped. Groups: year, month, day, hour,
# minute, second, UTC offset (only allowed after a time).
time_patterns <- list(
  iso = paste0(
    "^(\\d{4})-(\\d{1,2})-(\\d{1,2})",
    "(?:[T ](\\d{1,2}):(\\d{2})(?::(\\d{2}(?:\\.\\d+)?))?",
    "\\s*(Z|[+-]\\d{2}(?::?\\d{2})?)?)?$"
  ),
  slash = paste0(
    "^(\\d{4})/(\\d{1,2})/(\\d{1,2})",
    "(?:[T ](\\d{1,2}):(\\d{2})(?::(\\d{2}(?:\\.\\d+)?))?",
    "\\s*(Z|[+-]\\d{2}(?::?\\d{2})?)?)?$"
  ),
  dotted = paste0(
    "^(\\d{1,2})\\.(\\d{1,2})\\.(\\d{4})",
    "(?: (\\d{1,2}):(\\d{2})(?::(\\d{2}(?:\\.\\d+)?))?",
    "\\s*(Z|[+-]\\d{2}(?::?\\d{2})?)?)?$"
  )
)

# Convert a time column to POSIXct in UTC. Date and date-only strings become
# midnight UTC. Strings are parsed value by value (mixed date-only and
# date-time values are fine); an explicit UTC offset (+02:00, Z) is applied.
as_utc_time <- function(x, col = "time", call = rlang::caller_env()) {
  out <- if (inherits(x, "POSIXt")) {
    o <- as.POSIXct(x)
    attr(o, "tzone") <- "UTC"
    o
  } else if (inherits(x, "Date")) {
    as.POSIXct(format(x), tz = "UTC")
  } else if (is.character(x) || is.factor(x)) {
    parse_time_strings(as.character(x), col, call)
  } else if ((is.numeric(x) || is.logical(x)) && all(is.na(x))) {
    as.POSIXct(rep(NA_character_, length(x)), tz = "UTC")
  } else if (is.numeric(x)) {
    cli::cli_abort(c(
      "Column {.val {col}} is numeric, not a date.",
      "i" = "Convert it to Date or POSIXct first (Excel serial numbers: \\
             {.code as.Date(x, origin = \"1899-12-30\")})."
    ), call = call)
  } else {
    cli::cli_abort("Column {.val {col}} must be a date or time.", call = call)
  }
  check_years(out, col, call)
  out
}

parse_time_strings <- function(x, col, call) {
  vals <- trimws(x)
  vals[!is.na(vals) & !nzchar(vals)] <- NA_character_
  n <- length(vals)
  y <- mo <- d <- h <- mi <- sec <- off <- rep(NA_character_, n)
  done <- is.na(vals)
  for (nm in names(time_patterns)) {
    todo <- which(!done)
    if (length(todo) == 0) break
    m <- regmatches(vals[todo],
                    regexec(time_patterns[[nm]], vals[todo], perl = TRUE))
    hit <- lengths(m) > 0
    if (!any(hit)) next
    g <- do.call(rbind, m[hit])
    idx <- todo[hit]
    if (nm == "dotted") {
      d[idx] <- g[, 2]
      mo[idx] <- g[, 3]
      y[idx] <- g[, 4]
    } else {
      y[idx] <- g[, 2]
      mo[idx] <- g[, 3]
      d[idx] <- g[, 4]
    }
    h[idx] <- g[, 5]
    mi[idx] <- g[, 6]
    sec[idx] <- g[, 7]
    off[idx] <- g[, 8]
    done[idx] <- TRUE
  }
  if (!all(done)) {
    bad <- utils::head(unique(vals[!done]), 3)
    cli::cli_abort(c(
      "Could not parse dates in column {.val {col}}.",
      "x" = "Example value{?s}: {.val {bad}}.",
      "i" = "Use e.g. {.val 2020-07-01}, {.val 2020-07-01 12:30}, \\
             {.val 2020-07-01T12:30:00Z} or {.val 01.07.2020}."
    ), call = call)
  }
  zero <- function(v) ifelse(is.na(v) | !nzchar(v), "0", v)
  iso <- ifelse(
    is.na(vals), NA_character_,
    sprintf("%s-%s-%s %s:%s:%s", y, mo, d, zero(h), zero(mi), zero(sec))
  )
  out <- as.POSIXct(iso, format = "%Y-%m-%d %H:%M:%OS", tz = "UTC")
  # as.POSIXct() rolls over impossible dates (2020-02-30); detect that.
  back <- format(out, "%Y-%m-%d")
  want <- sprintf("%04d-%02d-%02d", suppressWarnings(as.integer(y)),
                  suppressWarnings(as.integer(mo)),
                  suppressWarnings(as.integer(d)))
  invalid <- !is.na(vals) & (is.na(out) | back != want |
                               as.numeric(zero(h)) > 23 |
                               as.numeric(zero(mi)) > 59 |
                               as.numeric(zero(sec)) >= 61)
  if (any(invalid)) {
    bad <- utils::head(unique(vals[invalid]), 3)
    cli::cli_abort(
      "Invalid date in column {.val {col}}: {.val {bad}}.",
      call = call
    )
  }
  out - offset_seconds(off)
}

# "+02:00" -> 7200; "Z", "" or NA -> 0.
offset_seconds <- function(off) {
  off[is.na(off) | off %in% c("", "Z")] <- "+0000"
  off <- gsub(":", "", off, fixed = TRUE)
  off <- ifelse(nchar(off) == 3, paste0(off, "00"), off)
  sign <- ifelse(substr(off, 1, 1) == "-", -1, 1)
  hh <- as.numeric(substr(off, 2, 3))
  mm <- as.numeric(substr(off, 4, 5))
  sign * (hh * 3600 + mm * 60)
}

check_years <- function(time, col, call) {
  yr <- as.integer(format(time, "%Y", tz = "UTC"))
  max_yr <- as.integer(format(Sys.Date(), "%Y")) + 1
  bad <- !is.na(yr) & (yr < 1900 | yr > max_yr)
  if (any(bad)) {
    ex <- utils::head(unique(format(time[bad], "%Y-%m-%d")), 3)
    cli::cli_abort(c(
      "Implausible year in column {.val {col}}: {.val {ex}}.",
      "i" = "Years must be between 1900 and {max_yr}; two-digit years \\
             (e.g. {.val 01.07.20}) are not supported."
    ), call = call)
  }
  invisible(time)
}

# Collapse identical stations (same lat, lon and time) among valid rows.
# With `depth = TRUE` (datasets with a depth axis) the depth columns of
# `std` (depth, or depth_min and depth_max) are part of the key, so samples
# from different depths stay separate points.
# Returns list(points = tibble(point_id, lat, lon, time[, depth...]),
#              point_id = integer per input row, NA for invalid rows).
unique_points <- function(std, depth = FALSE) {
  key <- c("lat", "lon", "time")
  if (depth) key <- c(key, intersect(c("depth", "depth_min", "depth_max"),
                                     names(std)))
  ok <- std[std$input_ok, c("row_id", key)]
  points <- dplyr::distinct(ok, dplyr::across(dplyr::all_of(key)))
  points <- tibble::add_column(points, point_id = seq_len(nrow(points)),
                               .before = 1)
  joined <- dplyr::left_join(ok, points, by = key)
  pid <- rep(NA_integer_, nrow(std))
  pid[joined$row_id] <- joined$point_id
  list(points = points, point_id = pid)
}
