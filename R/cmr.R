# NASA Earthdata: catalog from the CMR granule search, whole files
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
  # half-open intervals [start, end).
  end <- end + ifelse(format(end, "%S", tz = "UTC") == "59", 1, 0)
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

#' @export
fetch_source.cmr <- function(source, ds, step, bbox, vars) {
  fetch_whole_file(ds, step, bbox, vars, download = earthdata_download)
}

# Earthdata Login: the archive redirects to urs.earthdata.nasa.gov, which
# takes the user name and password (basic auth, sent to that host only)
# and redirects back with a session cookie; the archive then redirects to
# the file. Redirects are followed here, one by one, so the password never
# goes to another host.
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
    on_login <- identical(httr2::url_parse(current)$hostname,
                          earthdata_login_host)
    if (on_login) {
      req <- httr2::req_auth_basic(req, login$user, login$password)
    }
    unlink(tmp)
    resp <- perform_request(req, url, fetch, path = tmp)
    status <- httr2::resp_status(resp)
    if (status >= 300 && status < 400) {
      location <- httr2::resp_header(resp, "Location")
      if (is.null(location)) break
      current <- httr2::url_modify_relative(current, location)
      next
    }
    if (status %in% c(401, 403) && on_login) {
      cli::cli_abort(c(
        "Earthdata Login refused the user name or password.",
        "i" = "Check {.envvar EARTHDATA_USERNAME} and \\
               {.envvar EARTHDATA_PASSWORD} in {.file ~/.Renviron}, and \\
               that the OB.DAAC application is authorised in your \\
               Earthdata profile."
      ), class = c("dd_http_error", if (fetch) "dd_fetch_error"),
      call = NULL)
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
