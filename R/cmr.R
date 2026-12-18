# NASA Earthdata: catalog from the CMR granule search, files
# downloaded with Earthdata Login and cropped locally (the OB.DAAC cloud
# archive has no subsetting service).
#
#   catalog: {type: cmr, filename_filter: "*.L3m.8D.PAR.par.4km.nc",
#             version: "2022.0"}            # version is optional
#   dataset_id: the CMR collection short name, e.g. MODISA_L3m_PAR
#
# Login: environment variables EARTHDATA_USERNAME and EARTHDATA_PASSWORD
# (set them in ~/.Renviron, never in the registry or in scripts).

cmr_granules_url <- "https://cmr.earthdata.nasa.gov/search/granules.json"
earthdata_login_host <- "urs.earthdata.nasa.gov"

# Granules are searched for the requested time range on every call (one
# request per 2000 granules), so the catalog is not cached on disk.
#' @export
catalog_cacheable.cmr <- function(type) FALSE

#' @export
catalog_times.cmr <- function(type, ds, time_range = NULL, ...) {
  entries <- cmr_search(ds, time_range)
  if (length(entries) == 0) return(empty_catalog())
  g <- cmr_granule_table(entries)
  # A reprocessed granule can be listed twice under the same file name:
  # keep the latest revision.
  g <- g[order(g$file_id, g$updated, decreasing = TRUE), , drop = FALSE]
  g <- g[!duplicated(g$file_id), , drop = FALSE]
  out <- catalog_rows(g$time_start, g$time_end, NA_character_,
                      id = g$file_id)
  out$url <- g$url
  check_catalog_ids(out, ds)
}

# All granule entries (JSON lists) of the collection in `time_range`,
# page by page with the CMR-Search-After header.
cmr_search <- function(ds, time_range = NULL) {
  cat <- ds[["catalog"]]
  query <- list(short_name = ds[["dataset_id"]],
                version = cat[["version"]],
                provider = cat[["provider"]],
                page_size = getOption("satjoin.cmr_page_size", 2000),
                sort_key = "start_date")
  if (!is.null(cat[["filename_filter"]])) {
    query$readable_granule_name <- cat[["filename_filter"]]
    query[["options[readable_granule_name][pattern]"]] <- "true"
  }
  if (!is.null(time_range)) {
    tr <- as_utc_time(time_range, "time_range")
    query$temporal <- paste(format(min(tr), "%Y-%m-%dT%H:%M:%SZ",
                                   tz = "UTC"),
                            format(max(tr), "%Y-%m-%dT%H:%M:%SZ",
                                   tz = "UTC"), sep = ",")
  }
  query <- query[!vapply(query, is.null, logical(1))]
  entries <- list()
  after <- NULL
  repeat {
    req <- httr2::req_url_query(dd_request(cmr_granules_url), !!!query)
    if (!is.null(after)) {
      req <- httr2::req_headers(req, `CMR-Search-After` = after)
    }
    resp <- perform_request(req, cmr_granules_url, fetch = FALSE)
    page <- jsonlite::fromJSON(httr2::resp_body_string(resp),
                               simplifyVector = FALSE)$feed$entry
    entries <- c(entries, page)
    after <- httr2::resp_header(resp, "CMR-Search-After")
    if (length(page) < query$page_size || is.null(after)) break
  }
  entries
}

# One row per granule entry: file name, period, revision and HTTPS link.
cmr_granule_table <- function(entries) {
  field <- function(e, name) e[[name]] %||% NA_character_
  id <- vapply(entries, function(e) {
    field(e, "producer_granule_id") %|NA|% field(e, "title")
  }, character(1))
  start <- as_utc_time(vapply(entries, field, character(1), "time_start"),
                       "time_start")
  end <- as_utc_time(vapply(entries, field, character(1), "time_end"),
                     "time_end")
  # CMR gives the last second of the period (23:59:59); the catalog uses
  # half-open intervals [start, end): an end within 1 s before midnight is
  # rounded up to midnight.
  midnight <- as.POSIXct(as.Date(end, tz = "UTC") + 1, tz = "UTC")
  gap <- as.numeric(difftime(midnight, end, units = "secs"))
  end[!is.na(gap) & gap > 0 & gap <= 1] <-
    midnight[!is.na(gap) & gap > 0 & gap <= 1]
  url <- vapply(seq_along(entries), function(i) {
    cmr_data_link(entries[[i]], id[i])
  }, character(1))
  tibble::tibble(file_id = id, time_start = start, time_end = end,
                 updated = vapply(entries, field, character(1), "updated"),
                 url = url)
}

`%|NA|%` <- function(x, y) if (is.na(x) || !nzchar(x)) y else x

# The HTTPS download link of a granule: a "data#" link whose file name is
# the granule's (not the s3credentials, search or directory links).
cmr_data_link <- function(entry, id) {
  for (l in entry[["links"]]) {
    href <- l[["href"]] %||% ""
    if (grepl("data#$", l[["rel"]] %||% "") && startsWith(href, "https://") &&
        identical(basename(href), id)) {
      return(href)
    }
  }
  NA_character_
}

# Global L3m files are large (~25 MB at 4 km), so only a crop is kept in
# the cache: the region of the request rounded outward to whole degrees,
# all variables of the dataset, as GeoTIFF in <cache_dir(alias)>/files/
# named <file>__<lat0>_<lat1>_<lon0>_<lon1>.tif. A later request inside a
# cached crop reads the crop; otherwise the file is downloaded again (to a
# temporary file) and saved as a crop, merged with nearby old crops.
#' @export
fetch_source.cmr <- function(source, ds, step, bbox, vars) {
  if (!rlang::is_string(step$url) || is.na(step$url)) {
    cli::cli_abort("Catalog row {.val {step$file_id}} has no URL.")
  }
  dir <- file.path(cache_dir(ds[["alias"]]), "files")
  path <- cmr_cached_crop(dir, step$file_id, bbox)
  if (is.null(path)) {
    # Nearby crops are merged into one: the new box grows to cover an old
    # crop when the union is at most twice the area of the two boxes (far
    # apart regions keep separate crops). Merged crops are deleted once the
    # new crop is written.
    old <- cmr_crops(dir, step$file_id)
    box <- cmr_crop_box(bbox)
    merged <- logical(length(old$file))
    for (i in seq_along(old$file)) {
      b <- old$box[[i]]
      u <- c(lat0 = min(box[["lat0"]], b[1]), lat1 = max(box[["lat1"]], b[2]),
             lon0 = min(box[["lon0"]], b[3]), lon1 = max(box[["lon1"]], b[4]))
      if (box_area(u) <= 2 * (box_area(box) + box_area(b))) {
        box <- u
        merged[i] <- TRUE
      }
    }
    tmp <- tempfile(fileext = ".nc")
    on.exit(unlink(tmp), add = TRUE)
    earthdata_download(step$url, tmp)
    x <- read_layers(tmp, ds[["variables"]], ds)
    r <- terra::crop(x$raster, terra::ext(box[["lon0"]], box[["lon1"]],
                                          box[["lat0"]], box[["lat1"]]),
                     snap = "out")
    path <- file.path(dir, cmr_crop_name(step$file_id, box))
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    out <- paste0(path, ".tmp.tif")
    terra::writeRaster(r, out, overwrite = TRUE,
                       gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
    if (!isTRUE(file.rename(out, path))) {
      unlink(out)
      cli::cli_abort("Could not write {.path {path}}.")
    }
    stale <- setdiff(file.path(dir, old$file[merged]), path)
    unlink(stale)
  }
  # terra reads lazily: read the values here so that a damaged crop fails
  # inside tryCatch and is removed from the cache. (terra::toMemory() would
  # keep the file open on Windows, so the old crop could not be deleted.)
  r <- tryCatch({
    src <- terra::rast(path)[[vars]]
    r <- terra::rast(src)
    terra::values(r) <- terra::values(src)
    names(r) <- names(src)
    r
  }, error = function(e) {
    unlink(path)
    fetch_abort("Could not read the cached crop {.file {basename(path)}}.")
  })
  new_grid(crop_bbox(r, bbox, ds), step, ds[["alias"]], vars)
}

# The request region rounded outward to whole degrees (the whole longitude
# range when the region crosses 180 degrees).
cmr_crop_box <- function(bbox) {
  lon <- c(bbox[["lon_min"]], bbox[["lon_max"]])
  if (lon[1] > lon[2]) lon <- c(-180, 180)
  box <- c(lat0 = max(-90, floor(bbox[["lat_min"]])),
           lat1 = min(90, ceiling(bbox[["lat_max"]])),
           lon0 = max(-180, floor(lon[1])),
           lon1 = min(180, ceiling(lon[2])))
  if (box[["lat1"]] <= box[["lat0"]]) box[["lat1"]] <- box[["lat0"]] + 1
  if (box[["lon1"]] <= box[["lon0"]]) box[["lon1"]] <- box[["lon0"]] + 1
  box
}

cmr_crop_name <- function(file_id, box) {
  paste0(safe_file_name(file_id), "__",
         paste(sprintf("%g", box), collapse = "_"), ".tif")
}

# Path of a cached crop of `file_id` that covers `bbox`, or NULL.
cmr_cached_crop <- function(dir, file_id, bbox) {
  crops <- cmr_crops(dir, file_id)
  need <- cmr_crop_box(bbox)
  for (i in seq_along(crops$file)) {
    v <- crops$box[[i]]
    if (v[1] <= need[["lat0"]] && v[2] >= need[["lat1"]] &&
        v[3] <= need[["lon0"]] && v[4] >= need[["lon1"]]) {
      return(file.path(dir, crops$file[i]))
    }
  }
  NULL
}

# Cached crops of `file_id`: file names and boxes (lat0, lat1, lon0, lon1).
cmr_crops <- function(dir, file_id) {
  prefix <- paste0(safe_file_name(file_id), "__")
  files <- list.files(dir, pattern = "\\.tif$")
  files <- files[startsWith(files, prefix)]
  box <- lapply(files, function(f) {
    suppressWarnings(as.numeric(strsplit(
      sub("\\.tif$", "", substring(f, nchar(prefix) + 1)), "_")[[1]]))
  })
  ok <- vapply(box, function(v) length(v) == 4 && !anyNA(v), logical(1))
  list(file = files[ok], box = box[ok])
}

# Earthdata Login: the archive redirects to urs.earthdata.nasa.gov, which
# takes the user name and password (basic auth, sent to that host only)
# and redirects back with a session cookie; the archive then redirects to
# the file. Redirects are followed here, one by one, so the password never
# goes to another host.
# Earthdata Login accepted the password but refused the application: it
# redirects back with `error` and `error_msg` (unencoded spaces, e.g. a
# licence the profile has not agreed to). Stops with that message.
earthdata_login_error <- function(location, url) {
  if (!grepl("[?&]error=", location)) return(invisible())
  field <- function(name) {
    m <- regmatches(location, regexpr(paste0("[?&]", name, "=[^&]*"),
                                      location))
    if (length(m) == 0) return(NA_character_)
    utils::URLdecode(gsub("+", " ", sub("^[?&][^=]*=", "", m), fixed = TRUE))
  }
  msg <- field("error_msg")
  cli::cli_abort(c(
    "Earthdata Login refused access: {field(\"error\")}.",
    "x" = if (!is.na(msg)) "{msg}",
    "i" = "Fix this in your profile at \\
           {.url https://urs.earthdata.nasa.gov/profile} (for OB.DAAC, \\
           agree to the licences it names, e.g. MERIS and Sentinel EULA).",
    "i" = "URL: {.url {url}}"
  ), class = c("dd_auth_error", "dd_http_error"), call = NULL)
}

earthdata_download <- function(url, dest, fetch = TRUE) {
  login <- earthdata_credentials()
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(dest, ".tmp")
  on.exit(unlink(tmp), add = TRUE)
  jar <- file.path(tempdir(), "satjoin-earthdata-cookies.txt")
  current <- url
  for (hop in seq_len(10)) {
    req <- dd_request(current)
    req <- httr2::req_options(req, followlocation = 0L)
    req <- httr2::req_cookie_preserve(req, jar)
    req <- httr2::req_error(req, is_error = function(resp) FALSE)
    parsed <- httr2::url_parse(current)
    on_login <- identical(parsed$hostname, earthdata_login_host)
    if (on_login) {
      if (!identical(parsed$scheme, "https")) {
        cli::cli_abort(c(
          "Refusing to send the Earthdata password over an unencrypted \\
           connection.",
          "i" = "URL: {.url {current}}"
        ), class = c("dd_http_error", if (fetch) "dd_fetch_error"),
        call = NULL)
      }
      req <- httr2::req_auth_basic(req, login$user, login$password)
    }
    unlink(tmp)
    resp <- perform_request(req, url, fetch, path = tmp)
    status <- httr2::resp_status(resp)
    if (status >= 300 && status < 400) {
      location <- httr2::resp_header(resp, "Location")
      if (is.null(location)) break
      if (on_login) earthdata_login_error(location, url)
      # Servers may send raw spaces in a Location, which curl rejects.
      location <- gsub(" ", "%20", location, fixed = TRUE)
      # An absolute Location is used as sent: re-encoding the query would
      # break signed download links (CloudFront answers 403).
      current <- if (grepl("^https?://", location)) location else
        httr2::url_modify_relative(current, location)
      next
    }
    if (status %in% c(401, 403)) {
      cli::cli_abort(c(
        if (on_login) "Earthdata Login refused the user name or password."
        else "The NASA archive refused access (HTTP {status}).",
        "i" = "Check {.envvar EARTHDATA_USERNAME} and \\
               {.envvar EARTHDATA_PASSWORD} in {.file ~/.Renviron}, and \\
               that the OB.DAAC application is authorised in your \\
               Earthdata profile.",
        "i" = "URL: {.url {url}}",
        "i" = "Stopped at the first refused file: Earthdata locks the \\
               profile after repeated failed logins."
      ), class = c("dd_auth_error", "dd_http_error"), call = NULL)
    }
    if (status >= 400) earthdata_status_abort(status, url, fetch)
    if (!isTRUE(file.rename(tmp, dest)) &&
        !file.copy(tmp, dest, overwrite = TRUE)) {
      cli::cli_abort("Could not write {.path {dest}}.")
    }
    return(invisible(dest))
  }
  cli::cli_abort(c("Too many redirects while downloading from NASA.",
                   "i" = "URL: {.url {url}}"),
                 class = c("dd_http_error", if (fetch) "dd_fetch_error"),
                 call = NULL)
}

earthdata_status_abort <- function(status, url, fetch) {
  missing <- status %in% c(404, 410)
  cli::cli_abort(
    c(if (missing) "File not found on the server (HTTP {status})." else
        "Download from the provider failed (HTTP {status}).",
      "i" = "URL: {.url {url}}"),
    class = c(if (missing) "dd_missing_file", "dd_http_error",
              if (fetch) "dd_fetch_error"),
    call = NULL
  )
}

# User name and password from the environment (never printed).
earthdata_credentials <- function() {
  user <- Sys.getenv("EARTHDATA_USERNAME")
  password <- Sys.getenv("EARTHDATA_PASSWORD")
  if (!nzchar(user) || !nzchar(password)) {
    cli::cli_abort(c(
      "NASA Earthdata needs a login.",
      "i" = "Add {.envvar EARTHDATA_USERNAME} and \\
             {.envvar EARTHDATA_PASSWORD} to {.file ~/.Renviron} (free \\
             account: {.url https://urs.earthdata.nasa.gov}) and restart R."
    ), class = c("dd_http_error", "dd_fetch_error"), call = NULL)
  }
  list(user = user, password = password)
}

# Area of a crop box in square degrees (lat0, lat1, lon0, lon1).
box_area <- function(b) (b[[2]] - b[[1]]) * (b[[4]] - b[[3]])
