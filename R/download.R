# Whole files downloaded by URL (providers without a subsetting service,
# e.g. Uni Bremen ASI sea ice, AWI CryoSat-2/SMOS ice thickness), and the
# two catalog types that give their URLs:
#   url_template: URLs built from dates, e.g.
#     https://host/{%Y}/asi-n6250-{%Y%m%d}-v5.4.nc
#   listing:      files listed in remote directories built from dates, e.g.
#     ftp://host/nh/{%Y}/{%m}/ (FTP name list or an HTTP index page)
# Both take `templates`, a list of {url, from, to} (to defaults to today),
# or a single `url` with `from` and `to`, plus optional `months` (only
# these months of the year).

#' @export
fetch_source.download <- function(source, ds, step, bbox, vars) {
  fetch_whole_file(ds, step, bbox, vars, download = http_download)
}

# Download the whole file of `step` into <cache_dir(alias)>/files/ (once)
# and crop it to `bbox`. `download(url, dest)` fetches one file.
fetch_whole_file <- function(ds, step, bbox, vars, download) {
  if (!rlang::is_string(step$url) || is.na(step$url)) {
    cli::cli_abort("Catalog row {.val {step$file_id}} has no URL.")
  }
  dest <- file.path(cache_dir(ds[["alias"]]), "files",
                    safe_file_name(step$file_id))
  if (!file.exists(dest)) download(step$url, dest)
  x <- tryCatch(read_layers(dest, vars, ds, step$layer),
                dd_fetch_error = function(e) {
                  unlink(dest)  # a broken download must not stay cached
                  rlang::cnd_signal(e)
                })
  new_grid(crop_bbox(x$raster, bbox, ds), step, ds[["alias"]], x$layer_var,
           x$layer_depth)
}

safe_file_name <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)

# URL templates are cheap to expand, so their catalog is not cached.
#' @export
catalog_cacheable.url_template <- function(type) FALSE

#' @export
catalog_times.url_template <- function(type, ds, ...) {
  per <- parse_period(ds[["period"]])
  rows <- lapply(catalog_templates(ds), function(tp) {
    t <- template_times(tp, per, ds)
    if (length(t) == 0) return(NULL)
    url <- fill_template(tp$url, t)
    out <- catalog_rows(t, add_period(t, per), NA_character_,
                        id = basename(url))
    out$url <- url
    out
  })
  check_catalog_ids(bind_catalog(rows), ds)
}

# Listings are cached per folder in <cache_dir(alias)>/listing.rds, and
# only the folders near `time_range` are listed: a folder is listed again
# only when it may have got new files since (its dates reach past the time
# it was listed), with `refresh = TRUE`, or after the option
# `satjoin.catalog_ttl` (days).
#' @export
catalog_cacheable.listing <- function(type) FALSE

#' @export
catalog_times.listing <- function(type, ds, time_range = NULL,
                                  refresh = FALSE, ...) {
  pattern <- ds[["catalog"]][["pattern"]] %||% "\\.nc$"
  margin <- listing_margin(ds)
  cache <- read_listing_cache(ds)
  now <- Sys.time()
  ttl <- getOption("satjoin.catalog_ttl", default = NULL)
  grace <- min(ttl %||% Inf, 1) * 86400
  day <- list(n = 1, unit = "day")
  wanted <- character()
  last_day <- numeric()
  for (tp in catalog_templates(ds)) {
    days <- template_times(tp, day, ds)
    dirs <- fill_template(tp$url, days)
    last <- tapply(as.numeric(days), dirs, max)
    last_day[names(last)] <- last
    keep <- rep(TRUE, length(days))
    if (!is.null(time_range)) {
      tr <- as.numeric(as_utc_time(time_range, "time_range"))
      keep <- as.numeric(days) >= min(tr) - margin &
        as.numeric(days) <= max(tr) + margin
    }
    wanted <- c(wanted, unique(dirs[keep]))
  }
  wanted <- unique(wanted)
  stale <- vapply(wanted, function(d) {
    f <- cache$folders[[d]]
    if (refresh || is.null(f)) return(TRUE)
    age <- as.numeric(now) - as.numeric(f$listed)
    if (!is.null(ttl) && age > ttl * 86400) return(TRUE)
    open <- as.numeric(f$listed) < last_day[[d]] + 86400 + margin
    open && age >= grace
  }, logical(1))
  todo <- wanted[stale]
  if (length(todo) > 1) {
    cli::cli_inform("Listing {length(todo)} folders of {.val {ds$alias}}.")
  }
  for (d in todo) {
    cache$folders[[d]] <- list(listed = now,
                               rows = list_folder(d, pattern, ds))
  }
  if (length(todo) > 0) write_listing_cache(ds, cache)
  check_catalog_ids(bind_catalog(lapply(cache$folders, `[[`, "rows")), ds)
}

# Catalog rows of the files in one remote folder.
list_folder <- function(d, pattern, ds) {
  files <- list_remote_dir(d)
  files <- sort(files[grepl(pattern, files, perl = TRUE)])
  if (length(files) == 0) return(NULL)
  p <- lapply(files, filename_period, ds = ds)
  start <- do.call(c, lapply(p, `[[`, "start"))
  end <- do.call(c, lapply(p, `[[`, "end"))
  out <- catalog_rows(start, end, NA_character_, id = files)
  out$url <- paste0(sub("/*$", "/", d), utils::URLencode(files))
  out
}

# Files of a folder may cover days of the neighbouring folder (a weekly
# window from 29 December in the January folder): list folders up to one
# period (at least a month) beyond the requested range. In seconds.
listing_margin <- function(ds) {
  days <- 31
  if (!is.null(ds[["period"]])) {
    per <- parse_period(ds[["period"]])
    days <- max(days, per$n * c(day = 1, week = 7, month = 31,
                                year = 366)[[per$unit]])
  }
  days * 86400
}

read_listing_cache <- function(ds) {
  path <- file.path(cache_dir(ds[["alias"]]), "listing.rds")
  key <- catalog_key(ds)
  cached <- if (file.exists(path)) {
    tryCatch(readRDS(path), error = function(e) NULL)
  }
  if (is.list(cached) && identical(cached$key, key)) return(cached)
  list(key = key, folders = list())
}

write_listing_cache <- function(ds, cache) {
  path <- file.path(cache_dir(ds[["alias"]], create = TRUE), "listing.rds")
  tmp <- paste0(path, ".tmp")
  saveRDS(cache, tmp)
  if (!isTRUE(file.rename(tmp, path))) {
    unlink(tmp)
    cli::cli_warn("Could not save the folder listing {.path {path}}.")
  }
}

bind_catalog <- function(rows) {
  rows <- compact(rows)
  if (length(rows) == 0) empty_catalog() else dplyr::bind_rows(rows)
}

check_catalog_ids <- function(out, ds) {
  dup <- unique(out$file_id[duplicated(out$file_id)])
  if (length(dup) > 0) {
    cli::cli_abort("Duplicate file names in {.val {ds$alias}}: \\
                    {.val {utils::head(dup, 3)}}.")
  }
  out
}

# The `templates` of a url_template/listing catalog as a list of
# list(url, from, to); a single `url` + `from` + `to` is one template.
catalog_templates <- function(ds) {
  cat <- ds[["catalog"]]
  tps <- cat[["templates"]] %||% list(list(url = cat[["url"]],
                                           from = cat[["from"]],
                                           to = cat[["to"]]))
  lapply(tps, function(tp) {
    tp$months <- cat[["months"]]
    tp
  })
}

# Start times of the periods of template `tp`: from `from` in steps of
# `per` up to `to` (inclusive; default today, UTC), only in `months`.
template_times <- function(tp, per, ds) {
  from <- as.POSIXct(as.character(tp$from), tz = "UTC")
  to <- if (is.null(tp$to)) {
    as.POSIXct(format(Sys.time(), "%Y-%m-%d", tz = "UTC"), tz = "UTC")
  } else {
    as.POSIXct(as.character(tp$to), tz = "UTC")
  }
  if (to < from) return(from[0])
  by <- switch(per$unit,
               day = per$n * 86400,
               week = per$n * 7 * 86400,
               month = paste(per$n, "months"),
               year = paste(per$n, "years"))
  t <- seq(from, to, by = by)
  if (!is.null(tp$months)) {
    t <- t[as.integer(format(t, "%m", tz = "UTC")) %in% tp$months]
  }
  t
}

# Replace each "{<strftime format>}" in `template` by the formatted time,
# one URL per element of `t`.
fill_template <- function(template, t) {
  out <- rep(template, length(t))
  for (tok in template_tokens(template)) {
    val <- format(t, substr(tok, 2, nchar(tok) - 1), tz = "UTC")
    out <- vapply(seq_along(out), function(i) {
      gsub(tok, val[i], out[i], fixed = TRUE)
    }, character(1))
  }
  out
}

template_tokens <- function(template) {
  unique(regmatches(template, gregexpr("\\{[^{}]*\\}", template))[[1]])
}

# File names in a remote folder: an FTP name list, or the links of an HTTP
# index page. A folder that does not exist gives no files; other failures
# are errors (an incomplete listing must not be cached as the catalog).
list_remote_dir <- function(url) {
  url <- sub("/*$", "/", url)
  req <- dd_request(url)
  ftp <- grepl("^ftps?://", url)
  if (ftp) req <- httr2::req_options(req, dirlistonly = TRUE)
  text <- tryCatch(http_text(url, req = req),
                   dd_missing_file = function(e) NULL)
  if (is.null(text)) return(character())
  if (ftp) {
    files <- trimws(strsplit(text, "\n", fixed = TRUE)[[1]])
  } else {
    href <- regmatches(text, gregexpr("href=\"[^\"]*\"", text,
                                      ignore.case = TRUE))[[1]]
    files <- sub("^href=\"(.*)\"$", "\\1", href, ignore.case = TRUE)
    files <- files[!grepl("[?#]|/$|^\\.", files)]
    files <- utils::URLdecode(basename(files))
  }
  unique(basename(files[nzchar(files)]))
}
