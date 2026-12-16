# add_insitu(): add values from another table (in-situ samples, CTD casts,
# buoys) instead of a gridded dataset. Two steps per row of meta: choose the
# nearest profile of `data` in space and time, then pick or summarise its
# levels by depth.

#' Add values from another table (in-situ profiles) to a metadata table
#'
#' @section Syntax:
#' ```
#' meta <- add_insitu(meta, data, alias)
#' meta <- add_insitu(meta, data, alias, vars, by = by, by_data = by_data)
#' meta <- add_insitu(meta, data, alias, ..., tolerance = tolerance,
#'                    method = "mean")
#' meta <- add_insitu(meta, data, alias, ..., method = "gauss",
#'                    sigma_km = 10)
#' meta <- add_insitu(meta, data, alias, ..., stats = TRUE)
#' meta <- add_insitu(meta, data, alias, vars, ..., names = names)
#' res  <- add_insitu(meta, data, alias, ..., return = "both")
#' ```
#'
#' @description
#' `meta <- add_insitu(meta, data, alias)` adds one column per numeric
#' variable of the table `data` to `meta`, named `{alias}_{var}`. For each
#' row of `meta` the nearest *profile* of `data` is chosen: the rows of
#' `data` with the same position and time (or the same profile id, see
#' `by_data`). Only profiles within `tolerance$km` (great-circle distance)
#' and `tolerance$time` (default 1 day, limits included) are considered; of
#' these the nearest in distance wins, then the nearest in time. Then the
#' levels of that profile are used as described under *Depth*. If all times
#' of `meta` are dates without a time of day (00:00 UTC), each sample stands
#' for its whole day: the time distance is measured to that day (0 within
#' it), so the window is symmetric. This is decided for the whole time
#' column: if any row has a time of day, all rows use their exact times.
#' Rows of `meta` keep their order; rows
#' without a profile get `NA`.
#'
#' `meta <- add_insitu(meta, data, alias, vars, by = by, by_data = by_data)`
#' adds only the columns `vars` of `data`. `by` names the columns of
#' `meta` (as in [add_remote()]: `lat`, `lon`, `time`, and `depth` or
#' `depth_min`/`depth_max`); `by_data` names the columns of `data`: `lat`,
#' `lon`, `time`, optional `depth` and optional `profile` (a cast or
#' station id that groups the rows of one profile). By default `by_data`
#' is `by`.
#'
#' `meta <- add_insitu(meta, data, alias, ..., tolerance = tolerance,
#' method = "mean")` sets the windows, e.g.
#' `list(km = 10, time = "1 day", depth = 5)`, and averages the levels in
#' the depth window (`"median"` is also available). Missing entries keep
#' their defaults (`km = 10`, `time = "1 day"`, `depth = 0`). Unlike
#' [add_remote()], the spatial window is in km, not in degrees.
#'
#' `meta <- add_insitu(meta, data, alias, ..., method = "gauss",
#' sigma_km = 10)` averages *all* profiles within `tolerance$km` (default
#' 3 * `sigma_km`) and `tolerance$time`, instead of taking the nearest one.
#' Each profile is weighted by `exp(-d^2 / (2 sigma^2))` of its distance
#' `d` (km) to the sample; profiles in the time window weigh the same. Each
#' profile contributes the mean of its levels selected as for `"mean"` (see
#' *Depth*; without a sample depth all levels), so a cast with many levels
#' does not weigh more than one with few. The match table then has one row
#' per profile used, with its weight in `weight`; with `stats = TRUE`, `_n`
#' is the number of profiles, `_sd` their weighted spread and `_neff` the
#' effective number of profiles `(sum w)^2 / sum w^2`.
#'
#' `meta <- add_insitu(meta, data, alias, ..., stats = TRUE)` also adds
#' `_n` (number of levels used), `_dist_km` and `_dt_days` (distance to the
#' profile) and, for mean/median, `_sd` (gauss: `_n` profiles, weighted
#' `_sd` and `_neff`).
#'
#' `meta <- add_insitu(meta, data, alias, vars, ..., names = names)` names
#' the new columns `names`: one column name per variable, in the order of
#' `vars`, e.g. `vars = c("temp", "sal"), names = c("ctd_t", "ctd_s")`.
#'
#' `res <- add_insitu(meta, data, alias, ..., return = "both")` returns
#' `list(data = meta, match = match)`. With the default `return = "data"`
#' the match table is attached to the result and read with
#' `get_match(meta, alias)`; [check_match()] and [plot_match()] work as for
#' satellite data.
#'
#' Calling `add_insitu()` again with the same alias replaces its columns.
#'
#' @section Depth:
#' Within the chosen profile (when `data` has a depth column):
#'
#' * `meta` row with `depth`: the levels within +-`tolerance$depth`
#'   (default 0), or the nearest level if there is none.
#' * `meta` row with `depth_min`/`depth_max`: the levels in the interval,
#'   or the nearest level if there is none.
#' * `meta` without depth (or depth `NA`): `"mean"` and `"median"` use the
#'   whole profile; `"closest"` uses the shallowest level with a value.
#'
#' `"closest"` takes the level nearest in depth (then nearest the middle of
#' the interval, then the shallower one) that has a value; `"mean"` and
#' `"median"` summarise all levels with a value. Without a depth column in
#' `data`, all rows of the profile are its levels and `"closest"` takes the
#' first row with a value.
#'
#' @section Match table:
#' One row per row of `meta` and variable: `row_id`, `alias`, `var`,
#' `method`, `meta_lat`, `meta_lon`, `meta_time` (and `meta_depth...`),
#' `file_id` (the profile id), `sat_lat`, `sat_lon`, `sat_time` and
#' `sat_depth` (the profile and level(s) used), `dist_km`, `dlat`, `dlon`,
#' `dt_days`, `ddepth` (profile minus sample), `value`, `n_cells` (levels
#' in the depth window), `n_na`, `status` (`ok`, `no_profile`, `all_na`,
#' `invalid_input`), `note` and `used`. With `method = "gauss"`: one row
#' per row of `meta`, variable and profile in the window, plus `weight`.
#'
#' @param meta A data frame with one row per sample.
#' @param data A data frame with the values to add, one row per level.
#' @param alias A short name for `data` (e.g. `"CTD"`): column prefix and
#'   key for [get_match()].
#' @param vars Numeric columns of `data` to add; default all columns not
#'   named in `by_data`.
#' @param by Named character vector: standard axis = column of `meta`.
#' @param by_data Named character vector: standard axis = column of `data`
#'   (`lat`, `lon`, `time`, optional `depth`, `profile`).
#' @param tolerance Named list with `km`, `time` (`"1 day"` or a number of
#'   days) and `depth` (m). Missing entries: `km = 10` (gauss:
#'   3 * `sigma_km`), `time = "1 day"`, `depth = 0`.
#' @param method `"closest"`, `"mean"` or `"median"` (the depth step), or
#'   `"gauss"` (all profiles in the window, weighted by distance).
#' @param sigma_km For `method = "gauss"`: standard deviation of the
#'   Gaussian weights, in km.
#' @param stats Add the columns `_n`, `_dist_km`, `_dt_days` and `_sd`.
#' @param names Names of the new columns: one per variable, in the order of
#'   `vars`. Default `NULL`: `{alias}_{var}`, e.g. `CTD_temp`.
#' @param return `"data"` or `"both"`.
#'
#' @return `meta` with the new columns and the match table attached (see
#'   [get_match()]); with `return = "both"` `list(data = meta, match =
#'   match)`.
#' @seealso [add_remote()] for satellite and model data.
#' @export
#' @examples
#' # Two CTD casts, values = depth + 10 * cast.
#' ctd <- data.frame(
#'   cast = rep(c(1, 2), each = 3),
#'   lat = rep(c(79, 79.5), each = 3), lon = rep(c(2, 4), each = 3),
#'   time = rep(c("2020-07-01 10:00", "2020-07-03 08:00"), each = 3),
#'   pressure = rep(c(5, 20, 50), 2),
#'   temp = c(5, 20, 50, 15, 30, 60)
#' )
#' meta <- data.frame(
#'   station = c("A", "B", "C"),
#'   Latitude = c(79.02, 79.5, 70), Longitude = c(2.05, 4, 0),
#'   date = c("2020-07-01", "2020-07-03", "2020-07-01"),
#'   depth = c(20, 40, 10)
#' )
#' meta2 <- add_insitu(meta, ctd, "CTD", vars = "temp",
#'   by = c(lat = "Latitude", lon = "Longitude", time = "date",
#'          depth = "depth"),
#'   by_data = c(lat = "lat", lon = "lon", time = "time",
#'               depth = "pressure", profile = "cast"),
#'   tolerance = list(km = 10, time = "1 day", depth = 15),
#'   method = "mean", stats = TRUE)
#' meta2
#' # Which cast and levels gave each value; C has no cast within 10 km:
#' m <- get_match(meta2, "CTD")
#' m[, c("row_id", "file_id", "sat_depth", "dist_km", "value", "status")]
add_insitu <- function(meta, data, alias, vars = NULL,
                       by = c(lat = "lat", lon = "lon", time = "date"),
                       by_data = by,
                       tolerance = list(km = 10, time = "1 day", depth = 0),
                       method = c("closest", "mean", "median", "gauss"),
                       sigma_km = NULL,
                       stats = FALSE, names = NULL,
                       return = c("data", "both")) {
  method <- rlang::arg_match(method)
  return <- rlang::arg_match(return)
  sigma_km <- check_sigma(sigma_km, method)
  # The default window is 10 km, or 3 * sigma_km for method "gauss".
  if (missing(tolerance)) tolerance <- NULL
  if (!rlang::is_string(alias) || !nzchar(alias)) {
    cli::cli_abort("{.arg alias} must be a single non-empty string, e.g. \\
                    {.val CTD}.")
  }
  if (!rlang::is_bool(stats)) {
    cli::cli_abort("{.arg stats} must be {.code TRUE} or {.code FALSE}.")
  }
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a data frame.")
  }
  tol <- resolve_insitu_tolerance(tolerance, sigma_km)
  d <- standardize_data(data, by_data)
  vars <- insitu_vars(data, vars, by_data)
  cols <- new_column_names(names, alias, vars, method, stats, by)

  std <- standardize_meta(meta, by)
  u <- unique_points(std, depth = d$has_depth)
  # Dates without a time (all at 00:00 UTC) stand for the whole day.
  t_ok <- std$time[std$input_ok]
  date_only <- length(t_ok) > 0 && all(as.numeric(t_ok) %% 86400 == 0)
  res <- insitu_values(u$points, d, data, vars, tol, method, date_only)
  values <- res$values

  all_matches <- attr(meta, "dd_match") %||% list()
  new_cols <- unlist(cols, use.names = FALSE)
  meta <- prepare_columns(meta, all_matches, alias, new_cols)
  for (var in vars) {
    vv <- values[values$var == var, , drop = FALSE]
    k <- match(u$point_id, vv$point_id)
    meta[[cols$value[var]]] <- vv$value[k]
    if (stats) {
      meta[[cols$n[var]]] <- dplyr::coalesce(vv$n_used[k], 0L)
      if (method == "closest") {
        meta[[cols$dist_km[var]]] <- vv$dist_km[k]
        meta[[cols$dt_days[var]]] <- vv$dt_days[k]
      } else {
        meta[[cols$sd[var]]] <- vv$sd[k]
        if (method == "gauss") meta[[cols$neff[var]]] <- vv$n_eff[k]
      }
    }
  }

  vals <- res$match
  vals$used <- vals$status == "ok"
  vals$n_used <- NULL
  vals$sd <- NULL
  match <- rows_match(vals, std, u, vars, alias, method)
  attr(match, "dd_info") <- list(
    alias = alias, method = method, tolerance = tol, source = "insitu",
    columns = unname(cols$value[vars]), all_columns = new_cols,
    n_rows = nrow(meta), key = key_columns(meta, by)
  )
  all_matches[[alias]] <- match
  attr(meta, "dd_match") <- all_matches
  if (return == "both") list(data = meta, match = match) else meta
}

# Windows of add_insitu(): list(km, time (days), depth (m)).
resolve_insitu_tolerance <- function(tolerance, sigma_km = NULL,
                                     call = rlang::caller_env()) {
  if (is.null(tolerance)) tolerance <- list()
  if (is.numeric(tolerance) && !is.null(names(tolerance))) {
    tolerance <- as.list(tolerance)
  }
  if (!is.list(tolerance) || (length(tolerance) > 0 &&
                              is.null(names(tolerance)))) {
    cli::cli_abort(c(
      "{.arg tolerance} must be a named list.",
      "i" = "E.g. {.code tolerance = list(km = 10, time = \"1 day\", \\
             depth = 5)}."
    ), call = call)
  }
  bad <- setdiff(names(tolerance), c("km", "time", "depth"))
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "Unknown axis in {.arg tolerance}: {.val {bad}}.",
      "i" = "{.fn add_insitu} uses {.val km}, {.val time} and {.val depth}; \\
             the spatial window is in km, not degrees."
    ), call = call)
  }
  defaults <- list(km = if (is.null(sigma_km)) 10 else 3 * sigma_km,
                   time = 1, depth = 0)
  out <- list()
  for (ax in names(defaults)) {
    val <- tolerance[[ax]] %||% defaults[[ax]]
    out[[ax]] <- if (ax == "time") {
      parse_duration(val, arg = "tolerance$time", call = call)
    } else {
      if (!is.numeric(val) || length(val) != 1 || is.na(val) || val < 0) {
        cli::cli_abort(
          "{.code tolerance${ax}} must be a single non-negative number.",
          call = call
        )
      }
      as.numeric(val)
    }
  }
  if (!is.null(sigma_km)) {
    out$sigma_km <- sigma_km
    warn_short_window(out$km, sigma_km)
  }
  out
}

# Standardise the key columns of `data`. Returns list(rows = tibble(row,
# lat, lon, time[, depth], profile) of valid rows, profiles = tibble(
# profile, lat, lon, time, id), has_depth).
standardize_data <- function(data, by_data, call = rlang::caller_env()) {
  axes <- c("lat", "lon", "time", "depth", "profile")
  if (!is.character(by_data) || is.null(names(by_data)) ||
      any(!nzchar(names(by_data)))) {
    cli::cli_abort(c(
      "{.arg by_data} must be a named character vector.",
      "i" = "E.g. {.code by_data = c(lat = \"lat\", lon = \"lon\", \\
             time = \"datetime\", depth = \"pressure\")}."
    ), call = call)
  }
  # by_data defaults to by, which may name depth_min/depth_max of meta.
  bad <- setdiff(names(by_data), c(axes, "depth_min", "depth_max"))
  if (length(bad) > 0 || anyDuplicated(names(by_data))) {
    cli::cli_abort(c(
      "Unknown or duplicated axis name{?s} in {.arg by_data}: \\
       {.val {unique(c(bad, names(by_data)[duplicated(names(by_data))]))}}.",
      "i" = "Allowed: {.val {axes}}."
    ), call = call)
  }
  if (any(c("depth_min", "depth_max") %in% names(by_data))) {
    cli::cli_abort(c(
      "{.arg by_data} cannot use {.val depth_min}/{.val depth_max}.",
      "i" = "Give the depth column of {.arg data}, e.g. \\
             {.code by_data = c(..., depth = \"pressure\")}."
    ), call = call)
  }
  miss <- setdiff(c("lat", "lon", "time"), names(by_data))
  if (length(miss) > 0) {
    cli::cli_abort("{.arg by_data} must name {.val {miss}}.", call = call)
  }
  absent <- setdiff(unname(by_data), names(data))
  if (length(absent) > 0) {
    cli::cli_abort(c(
      "Column{?s} {.val {absent}} not found in {.arg data}.",
      "i" = "Set {.arg by_data} to the column names of {.arg data}; \\
             available: {.val {names(data)}}."
    ), call = call)
  }
  lat <- key_numeric(data[[by_data[["lat"]]]], by_data[["lat"]], call)
  lon <- key_numeric(data[[by_data[["lon"]]]], by_data[["lon"]], call)
  time <- as_utc_time(data[[by_data[["time"]]]], by_data[["time"]], call)
  ok <- !is.na(lat) & !is.na(lon) & !is.na(time) & abs(lat) <= 90 &
    lon >= -180 & lon <= 360
  rows <- tibble::tibble(row = seq_len(nrow(data)), lat = lat,
                         lon = ifelse(is.na(lon), NA_real_, lon_to_180(lon)),
                         time = time)
  has_depth <- "depth" %in% names(by_data)
  if (has_depth) {
    rows$depth <- key_numeric(data[[by_data[["depth"]]]], by_data[["depth"]],
                              call)
    ok <- ok & !is.na(rows$depth)
  }
  if ("profile" %in% names(by_data)) {
    rows$profile <- as.character(data[[by_data[["profile"]]]])
    ok <- ok & !is.na(rows$profile)
  } else {
    rows$profile <- paste(rows$lat, rows$lon, as.numeric(rows$time))
  }
  if (any(!ok)) {
    cli::cli_warn("{sum(!ok)} of {nrow(data)} row{?s} of {.arg data} have \\
                   missing or invalid position, time, depth or profile \\
                   and are ignored.", call = call)
  }
  rows <- rows[ok, , drop = FALSE]
  key <- unique(rows$profile)
  rows$pid <- match(rows$profile, key)
  # Position and time of a profile: mean of its rows (casts may drift).
  profiles <- dplyr::summarise(
    dplyr::group_by(rows, .data$pid),
    lat = mean(.data$lat), lon = mean_lon(.data$lon),
    time = mean(.data$time), .groups = "drop"
  )
  profiles$id <- if ("profile" %in% names(by_data)) key[profiles$pid] else
    paste0("profile_", profiles$pid)
  list(rows = rows, profiles = profiles, has_depth = has_depth)
}

# Variables to add: numeric columns of data.
insitu_vars <- function(data, vars, by_data, call = rlang::caller_env()) {
  if (is.null(vars)) {
    vars <- setdiff(names(data), unname(by_data))
    vars <- vars[vapply(data[vars], is.numeric, logical(1))]
    if (length(vars) == 0) {
      cli::cli_abort("{.arg data} has no numeric column besides those in \\
                      {.arg by_data}.", call = call)
    }
    return(vars)
  }
  if (!is.character(vars) || length(vars) == 0 || anyNA(vars)) {
    cli::cli_abort("{.arg vars} must be a character vector of column \\
                    names of {.arg data}.", call = call)
  }
  absent <- setdiff(vars, names(data))
  if (length(absent) > 0) {
    cli::cli_abort(c(
      "Column{?s} {.val {absent}} not found in {.arg data}.",
      "i" = "Available: {.val {names(data)}}."
    ), call = call)
  }
  clash <- intersect(vars, unname(by_data))
  if (length(clash) > 0) {
    cli::cli_abort("{.arg vars} must not include the key column{?s} \\
                    {.val {clash}} of {.arg by_data}.", call = call)
  }
  not_num <- vars[!vapply(data[vars], is.numeric, logical(1))]
  if (length(not_num) > 0) {
    cli::cli_abort("Column{?s} {.val {not_num}} of {.arg data} must be \\
                    numeric.", call = call)
  }
  vars
}

# list(values = one row per point and variable: point_id, var, value,
# n_used, sd, n_eff, dist_km, dt_days, status; match = the match rows: the
# same rows for closest/mean/median, one row per profile for gauss).
insitu_values <- function(points, d, data, vars, tol, method,
                          date_only = FALSE) {
  prof <- d$profiles
  rows <- d$rows
  vals <- vector("list", nrow(points))
  match <- vector("list", nrow(points))
  for (i in seq_len(nrow(points))) {
    p <- points[i, , drop = FALSE]
    if (method == "gauss") {
      g <- insitu_point_gauss(p, prof, rows, data, vars, tol, date_only)
      g$values <- tibble::add_column(g$values, point_id = p$point_id,
                                     .before = 1)
      g$values$dist_km <- NA_real_
      g$values$dt_days <- NA_real_
      vals[[i]] <- g$values
      match[[i]] <- g$match
    } else {
      m <- insitu_point(p, prof, rows, data, vars, tol, method, date_only)
      match[[i]] <- m
      vals[[i]] <- m[, c("point_id", "var", "value", "n_used", "sd",
                         "dist_km", "dt_days", "status")]
    }
  }
  if (length(vals) == 0) {
    empty <- tibble::tibble(point_id = integer(), var = character(),
                            method = character(), value = numeric(),
                            n_used = integer(), sd = numeric(),
                            dist_km = numeric(), dt_days = numeric(),
                            status = character())
    return(list(values = empty, match = empty))
  }
  list(values = dplyr::bind_rows(vals), match = dplyr::bind_rows(match))
}

insitu_point <- function(p, prof, rows, data, vars, tol, method,
                         date_only = FALSE) {
  base <- tibble::tibble(
    point_id = p$point_id, var = vars, method = method,
    meta_lat = p$lat, meta_lon = p$lon, meta_time = p$time
  )
  for (cl in intersect(c("depth", "depth_min", "depth_max"), names(p))) {
    base[[paste0("meta_", cl)]] <- p[[cl]]
  }
  dist <- haversine_km(p$lat, p$lon, prof$lat, prof$lon)
  dt <- insitu_dt(p, prof, date_only)
  cand <- which(dist <= tol$km + 1e-9 & abs(dt) <= tol$time + 1e-9)
  na_time <- as.POSIXct(NA_real_, tz = "UTC")
  base$file_id <- NA_character_
  base$file_time_start <- na_time
  base$file_time_end <- na_time
  base$sat_time <- na_time
  base$dt_days <- NA_real_
  base$sat_lat <- NA_real_
  base$sat_lon <- NA_real_
  base$dist_km <- NA_real_
  base$dlat <- NA_real_
  base$dlon <- NA_real_
  if (length(cand) == 0) {
    base$n_flagged <- 0L
    base$value <- NA_real_
    base$n_cells <- 0L
    base$n_na <- 0L
    base$n_used <- 0L
    base$sd <- NA_real_
    base$status <- "no_profile"
    base$note <- NA_character_
    base$rank <- NA_integer_
    return(base)
  }
  # Distances equal to 1 mm count as ties (rounding of the haversine).
  j <- cand[order(round(dist[cand], 6), abs(dt[cand]), cand)[1]]
  pr <- prof[j, , drop = FALSE]
  lv <- rows[rows$pid == pr$pid, , drop = FALSE]
  base$file_id <- pr$id
  base$file_time_start <- pr$time
  base$file_time_end <- pr$time
  base$sat_time <- pr$time
  base$dt_days <- dt[j]
  base$sat_lat <- pr$lat
  base$sat_lon <- pr$lon
  base$dist_km <- dist[j]
  base$dlat <- pr$lat - p$lat
  base$dlon <- lon_diff(p$lon, pr$lon)
  sel <- insitu_levels(p, lv, tol$depth, method)
  res <- lapply(vars, function(v) {
    val <- as.numeric(data[[v]][sel$row])
    ok <- !is.na(val)
    n_used <- sum(ok)
    if (n_used == 0) {
      return(list(value = NA_real_, n_used = 0L, sd = NA_real_,
                  sat_depth = NA_real_, ddepth = NA_real_, status = "all_na",
                  n_cells = nrow(sel), n_na = sum(!ok)))
    }
    s <- sel[ok, , drop = FALSE]
    val <- val[ok]
    if (method == "closest") {
      k <- order(abs(s$ddepth), s$dmid, s$depth)[1]
      return(list(value = val[k], n_used = 1L, sd = NA_real_,
                  sat_depth = s$depth[k], ddepth = s$ddepth[k],
                  status = "ok", n_cells = nrow(sel), n_na = sum(!ok)))
    }
    fun <- if (method == "mean") mean else stats::median
    list(value = fun(val), n_used = n_used,
         sd = if (n_used > 1) stats::sd(val) else NA_real_,
         sat_depth = mean(s$depth), ddepth = mean(s$ddepth), status = "ok",
         n_cells = nrow(sel), n_na = sum(!ok))
  })
  pick <- function(f, type) vapply(res, function(r) r[[f]], type)
  base$value <- pick("value", numeric(1))
  base$n_used <- pick("n_used", integer(1))
  base$sd <- pick("sd", numeric(1))
  if (d_has_depth(lv)) {
    base$sat_depth <- pick("sat_depth", numeric(1))
    base$ddepth <- pick("ddepth", numeric(1))
  }
  base$n_cells <- as.integer(pick("n_cells", numeric(1)))
  base$n_na <- as.integer(pick("n_na", numeric(1)))
  base$n_flagged <- 0L
  base$status <- pick("status", character(1))
  base$note <- NA_character_
  base$rank <- 1L
  base
}

d_has_depth <- function(lv) "depth" %in% names(lv)

# Levels of one profile to use for a point: data frame row (row of data),
# depth, ddepth (level minus sample depth or interval), dmid.
insitu_levels <- function(p, lv, tol_depth, method) {
  if (!d_has_depth(lv)) {
    return(data.frame(row = lv$row, depth = NA_real_, ddepth = 0,
                      dmid = seq_len(nrow(lv))))
  }
  dl <- lv$depth
  lo <- hi <- NA_real_
  if ("depth" %in% names(p)) {
    lo <- hi <- p$depth
  } else if (all(c("depth_min", "depth_max") %in% names(p))) {
    lo <- p$depth_min
    hi <- p$depth_max
  }
  if (is.na(lo) || is.na(hi)) {
    # No sample depth: all levels; closest takes the shallowest level that
    # has a value (dmid = depth orders them from the top).
    return(data.frame(row = lv$row, depth = dl, ddepth = NA_real_,
                      dmid = dl))
  }
  dd <- ifelse(dl < lo, dl - lo, ifelse(dl > hi, dl - hi, 0))
  k <- which(abs(dd) <= tol_depth + 1e-9)
  if (length(k) == 0) k <- which(abs(dd) == min(abs(dd)))
  data.frame(row = lv$row[k], depth = dl[k], ddepth = dd[k],
             dmid = abs(dl[k] - (lo + hi) / 2))
}

# method "gauss": all profiles within the km and time windows. Each profile
# gives the mean of its selected levels (see insitu_levels(); equal
# weights), and the profiles are averaged with the Gaussian weight of their
# distance, so the vertical resolution of a cast does not change its
# weight. Returns list(values = one row per variable, match = one row per
# profile and variable).
insitu_point_gauss <- function(p, prof, rows, data, vars, tol,
                               date_only = FALSE) {
  base <- insitu_point(p, prof[0, , drop = FALSE], rows, data, vars, tol,
                       "gauss", date_only)
  dist <- haversine_km(p$lat, p$lon, prof$lat, prof$lon)
  dt <- insitu_dt(p, prof, date_only)
  cand <- which(dist <= tol$km + 1e-9 & abs(dt) <= tol$time + 1e-9)
  if (length(cand) == 0) {
    base$weight <- NA_real_
    empty <- tibble::tibble(var = vars, value = NA_real_, n_used = 0L,
                            sd = NA_real_, n_eff = NA_real_,
                            status = "no_profile")
    return(list(values = empty, match = base))
  }
  cand <- cand[order(round(dist[cand], 6), abs(dt[cand]), cand)]
  match <- lapply(cand, function(j) {
    # The mean of the selected levels of this profile, as for "mean".
    m <- insitu_point(p, prof[j, , drop = FALSE], rows, data, vars, tol,
                      "mean", date_only)
    m$method <- "gauss"
    m$weight <- gauss_weight(dist[j], tol$sigma_km)
    m
  })
  match <- dplyr::bind_rows(match)
  values <- lapply(vars, function(v) {
    pm <- match[match$var == v & match$status == "ok", , drop = FALSE]
    if (nrow(pm) == 0) {
      return(tibble::tibble(var = v, value = NA_real_, n_used = 0L,
                            sd = NA_real_, n_eff = NA_real_,
                            status = "all_na"))
    }
    w <- pm$weight
    tibble::tibble(var = v, value = sum(w * pm$value) / sum(w),
                   n_used = nrow(pm), sd = weighted_sd(pm$value, w),
                   n_eff = sum(w)^2 / sum(w^2), status = "ok")
  })
  list(values = dplyr::bind_rows(values), match = match)
}

# Signed time from the sample to each profile in days. Date-only samples:
# the time distance to the day [t, t + 1 day), 0 inside.
insitu_dt <- function(p, prof, date_only) {
  if (date_only) {
    -interval_dt_days(prof$time, p$time, p$time + 86400)
  } else {
    (as.numeric(prof$time) - as.numeric(p$time)) / 86400
  }
}
