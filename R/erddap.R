# ERDDAP griddap: catalog from the time axis, subsets as NetCDF.
#
# Requests (see https://coastwatch.pfeg.noaa.gov/erddap/griddap/
# documentation.html):
#   info:    {url}info/{dataset_id}/index.csv
#   times:   {url}griddap/{dataset_id}.csv0?{time}
#   subset:  {url}griddap/{dataset_id}.nc?{var}[(t)][(lat0):(lat1)]
#            [(lon0):(lon1)]  (one line in the URL)

# Dataset description from ERDDAP, cached in <cache_dir(alias)>/erddap_info.rds.
# Returns list(axes = tibble(name, n, spacing, min, max) in dataset order,
# var_axes = named list var -> axis names).
erddap_info <- function(ds, refresh = FALSE, fetch = FALSE) {
  path <- file.path(cache_dir(ds[["alias"]]), "erddap_info.rds")
  key <- list(url = ds[["url"]], dataset_id = ds[["dataset_id"]])
  if (!refresh && file.exists(path)) {
    cached <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.list(cached) && identical(cached$key, key)) return(cached$info)
  }
  url <- paste0(erddap_base(ds), "info/", ds[["dataset_id"]], "/index.csv")
  info <- parse_erddap_info(http_text(url, fetch = fetch))
  cache_dir(ds[["alias"]], create = TRUE)
  tryCatch(saveRDS(list(key = key, info = info), path),
           error = function(e) NULL)
  info
}

erddap_base <- function(ds) {
  url <- ds[["url"]]
  if (!endsWith(url, "/")) url <- paste0(url, "/")
  url
}

parse_erddap_info <- function(text) {
  tab <- utils::read.csv(text = text, stringsAsFactors = FALSE,
                         check.names = FALSE, colClasses = "character")
  need <- c("Row Type", "Variable Name", "Attribute Name", "Value")
  if (!all(need %in% names(tab))) {
    cli::cli_abort("Unexpected ERDDAP info format (columns {.val {need}}).")
  }
  dims <- tab[tab[["Row Type"]] == "dimension", , drop = FALSE]
  num <- function(pattern, x) {
    m <- regmatches(x, regexpr(pattern, x, perl = TRUE))
    if (length(m) == 0) return(NA_real_)
    as.numeric(sub(pattern, "\\1", m, perl = TRUE))
  }
  axes <- lapply(seq_len(nrow(dims)), function(i) {
    nm <- dims[["Variable Name"]][i]
    val <- dims[["Value"]][i]
    rng <- tab[["Value"]][tab[["Variable Name"]] == nm &
                            tab[["Attribute Name"]] == "actual_range"]
    r <- if (length(rng) == 1) {
      as.numeric(strsplit(rng, ",")[[1]])
    } else {
      c(NA_real_, NA_real_)
    }
    tibble::tibble(
      name = nm,
      n = num("nValues=(\\d+)", val),
      spacing = num("averageSpacing=(-?[0-9.]+(?:[eE][-+]?\\d+)?)", val),
      min = min(r), max = max(r)
    )
  })
  vars <- tab[tab[["Row Type"]] == "variable", , drop = FALSE]
  var_axes <- stats::setNames(
    lapply(vars[["Value"]], function(v) trimws(strsplit(v, ",")[[1]])),
    vars[["Variable Name"]]
  )
  list(axes = dplyr::bind_rows(axes), var_axes = var_axes)
}

# Building the catalog (first use, refresh = TRUE, TTL, newer dates) also
# refreshes the cached ERDDAP metadata, so a reprocessed dataset (new
# ranges or axes) is picked up together with its new time axis.
#' @export
catalog_times.erddap <- function(type, ds, ...) {
  time_name <- ds[["dims"]][["time"]]
  url <- paste0(erddap_base(ds), "griddap/", ds[["dataset_id"]], ".csv0?",
                time_name)
  stamps <- tryCatch({
    erddap_info(ds, refresh = TRUE)
    parse_erddap_times(http_text(url))
  }, dd_http_error = function(e) {
    cli::cli_abort("Could not list the time steps of {.val {ds$alias}} \
                    from ERDDAP.", parent = e, call = NULL)
  })
  erddap_catalog(stamps, ds)
}

parse_erddap_times <- function(text) {
  lines <- trimws(strsplit(text, "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines)]
  t <- as.POSIXct(lines, format = "%Y-%m-%dT%H:%M:%OSZ", tz = "UTC")
  if (anyNA(t)) {
    bad <- lines[is.na(t)][1]
    cli::cli_abort("Unexpected ERDDAP time format: {.val {bad}}.")
  }
  list(time = t, id = lines)
}

# Catalog rows from the time stamps of the axis. `catalog.stamp` says where
# the stamp lies in the period: "start" (default), "center" or "day"
# (somewhere in the UTC day that starts the period, e.g. 09:00 for MUR).
erddap_catalog <- function(stamps, ds) {
  out <- stamp_catalog(stamps, ds)
  if (nrow(out) > 0) {
    out$url <- paste0(erddap_base(ds), "griddap/", ds[["dataset_id"]])
  }
  out
}

# Catalog rows (no URL) from time stamps; see erddap_catalog(). Also used
# by Copernicus.
stamp_catalog <- function(stamps, ds) {
  t <- stamps$time
  if (length(t) == 0) return(empty_catalog())
  per <- if (is.null(ds[["period"]])) infer_period(t, ds) else
    parse_period(ds[["period"]])
  stamp <- ds[["catalog"]][["stamp"]] %||% "start"
  monthly <- per$unit %in% c("month", "year")
  start <- switch(
    stamp,
    start = t,
    day = floor_day(t),
    center = if (monthly) floor_month(t) else
      t - per$n * unit_days(per$unit) * 86400 / 2
  )
  if (monthly) start <- floor_month(start)
  # A period ends at the next stamp's period start at the latest: the last
  # 8-day composite of a year (e.g. MODIS, 27-31 December) is shorter but
  # stamped like a full one.
  o <- order(start)
  end <- add_period(start, per)
  nxt <- c(start[o][-1], end[o][length(o)])
  end[o] <- pmin(end[o], nxt)
  catalog_rows(start, end, NA_character_, id = stamps$id)
}

floor_day <- function(t) {
  as.POSIXct(format(t, "%Y-%m-%d", tz = "UTC"), tz = "UTC")
}

floor_month <- function(t) {
  as.POSIXct(paste0(format(t, "%Y-%m", tz = "UTC"), "-01"), tz = "UTC")
}

unit_days <- function(unit) c(day = 1, week = 7)[[unit]]

infer_period <- function(t, ds) {
  d <- stats::median(diff(as.numeric(sort(t)))) / 86400
  if (length(t) < 2 || !is.finite(d) || d > 27) {
    cli::cli_abort(c(
      "Cannot infer the period of {.val {ds$alias}} from its time axis.",
      "i" = "Add {.code period} (e.g. {.val 1 month}) to the registry."
    ))
  }
  list(n = round(d, 6), unit = "day")
}

#' @export
fetch_source.erddap <- function(source, ds, step, bbox, vars) {
  info <- erddap_info(ds, fetch = TRUE)
  urls <- erddap_subset_urls(ds, info, step, bbox, vars)
  pieces <- list()
  layer_var <- NULL
  layer_depth <- NULL
  for (u in urls) {
    dest <- file.path(cache_dir(ds[["alias"]]), "files",
                      paste0(rlang::hash(u), ".nc"))
    if (!file.exists(dest)) http_download(u, dest)
    x <- tryCatch(read_layers(dest, vars, ds),
                  dd_fetch_error = function(e) {
                    unlink(dest)  # a broken download must not stay cached
                    rlang::cnd_signal(e)
                  })
    pieces[[length(pieces) + 1]] <- x$raster
    layer_var <- x$layer_var
    layer_depth <- x$layer_depth
  }
  new_grid(pieces, step, ds[["alias"]], layer_var %||% vars,
           layer_depth %||% rep(NA_real_, length(vars)))
}

# One griddap .nc request per longitude piece of bbox. The window is widened
# by one grid spacing so that the cell containing a point near the edge is
# included, and clamped to the axis range.
erddap_subset_urls <- function(ds, info, step, bbox, vars) {
  axes <- info$axes
  var_axes <- info$var_axes[[vars[1]]]
  if (is.null(var_axes)) {
    cli::cli_abort("Variable {.val {vars[1]}} is not in ERDDAP dataset \\
                    {.val {ds$dataset_id}}.")
  }
  dims <- ds[["dims"]]
  role <- stats::setNames(names(dims), unlist(dims))
  projected <- "x_min" %in% names(bbox)
  windows <- if (projected) {
    list(list(x = c(bbox[["x_min"]], bbox[["x_max"]]),
              y = c(bbox[["y_min"]], bbox[["y_max"]])))
  } else {
    lon_ax <- axes[axes$name == dims[["lon"]], ]
    grid_360 <- if (!is.null(ds[["lon_range"]])) {
      identical(as.numeric(ds[["lon_range"]]), c(0, 360))
    } else {
      isTRUE(lon_ax$max > 180)
    }
    lat <- c(bbox[["lat_min"]], bbox[["lat_max"]])
    lapply(lon_pieces(bbox, grid_360), function(p) list(lon = p, lat = lat))
  }
  urls <- character()
  for (w in windows) {
    cons <- character()
    skip <- FALSE
    for (a in var_axes) {
      ax <- axes[axes$name == a, ]
      r <- role[a]
      con <- if (is.na(r)) {
        if (!isTRUE(ax$n == 1)) {
          cli::cli_abort(c(
            "ERDDAP axis {.val {a}} of {.val {ds$alias}} is not in \\
             {.code dims}.",
            "i" = "Map it, e.g. {.code dims: {{depth: {a}}}}."
          ))
        }
        "[0]"
      } else if (r == "time") {
        paste0("[(", step$file_id, ")]")
      } else if (r == "depth") {
        axis_range(c(ax$min, ax$max), ax)
      } else {
        rng <- w[[r]]
        sp <- abs(ax$spacing %|NA|% 0)
        rng <- c(rng[1] - sp, rng[2] + sp)
        if (is.finite(ax$min) && is.finite(ax$max)) {
          if (rng[2] < ax$min || rng[1] > ax$max) skip <- TRUE
          rng <- c(max(rng[1], ax$min), min(rng[2], ax$max))
        }
        axis_range(rng, ax)
      }
      cons <- c(cons, con)
    }
    if (skip) next
    query <- paste0(vars, paste(cons, collapse = ""), collapse = ",")
    query <- gsub("[", "%5B", gsub("]", "%5D", query, fixed = TRUE),
                  fixed = TRUE)
    urls <- c(urls, paste0(erddap_base(ds), "griddap/", ds[["dataset_id"]],
                           ".nc?", query))
  }
  urls
}

# "[(lo):(hi)]", reversed for axes stored in descending order.
axis_range <- function(rng, ax) {
  if (isTRUE(ax$spacing < 0)) rng <- rev(rng)
  sprintf("[(%s):(%s)]", format_coord(rng[1]), format_coord(rng[2]))
}

format_coord <- function(x) trimws(formatC(x, digits = 10, format = "fg"))

`%|NA|%` <- function(x, y) if (length(x) == 0 || is.na(x)) y else x
