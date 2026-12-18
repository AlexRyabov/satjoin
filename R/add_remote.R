# The user-facing function: add the values of one dataset to a metadata
# table.

#' Add satellite data to a metadata table
#'
#' @section Syntax:
#' ```
#' meta <- add_remote(meta, alias)
#' meta <- add_remote(meta, alias, vars, by = by)
#' meta <- add_remote(meta, alias, vars, by = by, tolerance = tolerance,
#'                  method = "mean")
#' meta <- add_remote(meta, alias, ..., method = "gauss", sigma_km = 10)
#' meta <- add_remote(meta, alias, ..., fallback = TRUE)
#' meta <- add_remote(meta, alias, vars, ..., stats = TRUE, names = names)
#' res  <- add_remote(meta, alias, ..., return = "both")
#' plan <- add_remote(meta, alias, ..., dry_run = TRUE)
#' ```
#'
#' @description
#' `meta <- add_remote(meta, alias)` adds one column per variable of the
#' dataset `alias` to `meta`, named `{alias}_{var}`, using the dataset's
#' default tolerances and the cell (and time step) that contains each
#' point. Rows keep their order; rows without data get `NA`.
#'
#' `meta <- add_remote(meta, alias, vars, by = by)` adds only `vars` and
#' reads the coordinates from the columns named in `by`, e.g.
#' `by = c(lat = "Latitude", lon = "Longitude", time = "date")` (plus
#' `depth`, or `depth_min` and `depth_max`, for datasets with a depth axis).
#'
#' `meta <- add_remote(meta, alias, vars, by = by, tolerance = tolerance,
#' method = "mean")` averages all valid cells within +-`tolerance` of each
#' point, over all time steps in the window (`"median"` is also
#' available). `tolerance` is a list of half-widths, e.g.
#' `list(lat = 0.25, lon = 0.25, time = "5 days")`, or gives the spatial
#' window as a radius in km, e.g. `list(km = 10, time = "5 days")`: then
#' the cells within 10 km of the point are used (a circle, converted to
#' degrees at the latitude of each point; on polar grids km * 1000 m). A
#' window in degrees of longitude gets narrower towards the pole (1 degree
#' is about 21 km at 79 N), a window in km does not. `km` cannot be
#' combined with `lat`/`lon` (or `x`/`y`).
#'
#' `meta <- add_remote(meta, alias, ..., method = "gauss", sigma_km = 10)`
#' averages the valid cells with Gaussian weights `exp(-d^2 / (2 sigma^2))`
#' of their distance `d` to the point (km): value = sum(w * x) / sum(w).
#' Only cells within `tolerance$km` are used, by default 3 * `sigma_km`
#' (about 99% of the weight); a shorter window gives a warning. The download
#' covers that window. Empty cells (clouds, ice, land) are left out and the
#' weights of the others renormalised. Time steps and depth levels in the
#' window weigh the same: their valid cells are pooled, each with its
#' distance weight, so a clearer time step (more valid cells) contributes
#' more than a cloudy one, as with `"mean"`. `_sd` is the weighted spread
#' with normalised weights (divisor `sum w`, not `n - 1` as in `"mean"`). `sat_lat`/`sat_lon` are
#' the weighted mean position, and `n_eff` = `(sum w)^2 / sum w^2` in the
#' match table is the effective number of cells: small when most of the
#' window is cloudy. When `sigma_km` is below a third of a grid cell the
#' value is close to the nearest cell (warning); about half to one cell is a
#' useful range.
#'
#' `meta <- add_remote(meta, alias, ..., fallback = TRUE)` (closest only)
#' takes the next nearest time step in the window when the nearest one has
#' no value at the point, e.g. chlorophyll under clouds. All steps in the
#' window are then read.
#'
#' `meta <- add_remote(meta, alias, vars, ..., stats = TRUE, names = names)`
#' also adds `_n` (number of cells used), `_sd` (mean/median/gauss; weighted
#' for gauss), `_neff` (gauss) or `_dist_km` and `_dt_days` (closest), and
#' names the new columns `names`: one column
#' name per variable, in the order of `vars`, e.g.
#' `vars = c("analysed_st", "sea_ice_fraction"), names = c("sst", "ice_frac")`.
#' The statistics columns get the same names plus `_n`, `_sd`, ...
#'
#' `res <- add_remote(meta, alias, ..., return = "both")` returns
#' `list(data = meta, match = match)`. With the default `return = "data"`
#' the match table is attached to the result and read with [get_match()];
#' check it with [check_match()] and [plot_match()].
#'
#' `plan <- add_remote(meta, alias, ..., dry_run = TRUE)` only lists the
#' time steps and plans which files would be read; nothing is downloaded
#' and the plan from [plan_requests()] is returned.
#'
#' Identical stations (same position, time and, for depth datasets, depth)
#' are matched once. Calling `add_remote()` again with the same alias
#' replaces its columns instead of adding copies.
#'
#' @section Datasets:
#' Aliases in the package registry, named
#' SERVER_SATELLITE-OR-PRODUCT_QUANTITY_PERIOD (Copernicus: COPERN_ARC_...).
#' `list_datasets()` lists them with their variables and full descriptions;
#' `get_dataset(alias)` shows all settings of one alias (variables, period,
#' time stamp, default tolerance, coverage).
#'
#' | Alias | Variables | Data | Recommended |
#' |---|---|---|---|
#' | `ERDDAP_MUR_SST_1D` | `analysed_sst` | MUR sea surface temperature L4, daily, 0.01 deg | `method = "gauss", sigma_km = 5, tolerance = list(time = 0)` |
#' | `ERDDAP_MODIS_AQUA_CHL_8D` | `chlor_a` | MODIS Aqua chlorophyll-a, 8-day, 4 km, 2002-07 onwards | `method = "median", tolerance = list(km = 8, time = 0)` |
#' | `ERDDAP_OCCCI_CHL_8D` | `chlor_a` | ESA OC-CCI chlorophyll-a (multi-sensor), 8-day, 4 km, 1997-09 onwards | `method = "median", tolerance = list(km = 8, time = 0)` |
#' | `ERDDAP_MODIS_AQUA_PAR_8D` | `par` | MODIS Aqua PAR at the surface, 8-day, 4 km, 2002-07 to 2023-09 | `method = "closest"` |
#' | `ERDDAP_MODIS_AQUA_KD490_8D` | `Kd_490` | MODIS Aqua Kd(490), NASA KD2, 8-day, 4 km, 2002-07 onwards | `method = "median", tolerance = list(km = 8, time = 0)` |
#' | `ERDDAP_OCCCI_KD490_8D` | `kd_490` | OC-CCI Kd(490), Lee algorithm, 8-day, 4 km, 1997-09 onwards | `method = "median", tolerance = list(km = 8, time = 0)` |
#' | `ERDDAP_MODIS_AQUA_KD490_1D` | `Kd_490` | MODIS Aqua Kd(490), NASA KD2, daily, 4 km, 2002-07 onwards | `method = "median", tolerance = list(km = 8, time = "1 day")` |
#' | `ERDDAP_OCCCI_KD490_1D` | `kd_490` | OC-CCI Kd(490), Lee algorithm, daily, 4 km, 1997-09 onwards | `method = "median", tolerance = list(km = 8, time = "1 day")` |
#' | `NASA_MODIS_AQUA_PAR_8D` | `par` | MODIS Aqua PAR at the surface from NASA OB.DAAC, 8-day, 4 km, 2002-07 onwards; needs Earthdata Login | `method = "closest"` |
#' | `UB_AMSR_ASI_SIC_1D` | `z` | Uni Bremen ASI sea ice concentration (AMSR-E/AMSR2), Arctic, daily, 6.25 km | `method = "gauss", sigma_km = 3, tolerance = list(time = 0)` |
#' | `AWI_CS2SMOS_SIT_7D` | `analysis_sea_ice_thickness`, ... | AWI CryoSat-2/SMOS sea ice thickness, 7-day windows (overlapping, use closest), 25 km, Oct-Apr | `method = "closest"` |
#' | `COPERN_ARC_SIC_NRT_1D` | `sic` | Copernicus Arctic sea ice concentration, near real time, daily, 2024-11 onwards | `method = "mean", tolerance = list(km = 4, time = 0)` |
#' | `COPERN_ARC_SIC_MY_1D` | `sic` | Copernicus Arctic sea ice concentration, multi-year, daily, 1 km, 2014-10 to 2024-10 | `method = "mean", tolerance = list(km = 4, time = 0)` |
#' | `COPERN_ARC_SST_1D` | `analysed_st`, `sea_ice_fraction` | Copernicus Arctic sea and ice surface temperature (deg C) and ice fraction (%), daily, 1982 onwards | `method = "closest"` |
#' | `COPERN_ARC_CHL_L3_1D` | `CHL` | Copernicus Arctic chlorophyll-a L3 (multi-sensor), daily, 4 km, 1997-09 onwards | `method = "median", tolerance = list(km = 8, time = "1 day")` |
#' | `COPERN_ARC_BGC_MODEL_MY_1D` | `chl`, `phyc`, `nppv`, ... | MODEL, not observations: Copernicus Arctic biogeochemistry reanalysis, surface, daily, 0.25 deg, 2007-2022 | `method = "closest"` |
#'
#' For composites (8-day, 7-day) the whole period is matched; `sat_time` in
#' the match table is the period centre. The column Recommended gives
#' starting points for `tolerance` and `method` (also in
#' `list_datasets()$recommended`); `vignette("matching-windows")` explains
#' them.
#'
#' @param meta A data frame with one row per sample.
#' @param alias Dataset alias from the registry (see [list_datasets()]), or
#'   a dataset object from [get_dataset()] or [local_dataset()].
#' @param vars Variables to add; default all variables of the dataset.
#' @param by Named character vector: standard axis = column of `meta`.
#' @param tolerance Named list of half-widths per axis; missing axes use the
#'   dataset's `default_tolerance`, otherwise 0. Time as `"5 days"` or a
#'   number of days. `km`: spatial window as a radius in km instead of
#'   `lat`/`lon`.
#' @param method `"closest"`, `"mean"`, `"median"` or `"gauss"`.
#' @param sigma_km For `method = "gauss"`: standard deviation of the
#'   Gaussian weights, in km.
#' @param fallback Closest only: use the next nearest time step when the
#'   nearest has no value.
#' @param quality Quality masking; see [match_points()].
#' @param stats Add the columns `_n`, `_sd`, `_neff`, `_dist_km`,
#'   `_dt_days` (depending on `method`).
#' @param names Names of the new columns: one per variable, in the order of
#'   `vars` (or of the dataset's variables when `vars` is `NULL`). Default
#'   `NULL`: `{alias}_{var}`, e.g. `COPERN_ARC_SST_1D_analysed_st`.
#' @param refresh Rebuild the cached list of time steps (see
#'   [list_times()]).
#' @param dry_run Only plan; return the plan.
#' @param return `"data"` or `"both"`.
#' @param registry Registry from [load_datasets()]; default the package
#'   registry (or the file in option `satjoin.config`).
#'
#' @return `meta` with the new columns and the attribute `dd_match` (a list
#'   of match tables by alias); with `return = "both"`
#'   `list(data = meta, match = match)`; with `dry_run = TRUE` a `dd_plan`.
#'   The match table has one row per row of `meta`, variable and file read:
#'   `row_id` (row of `meta`), `alias` and the columns described in
#'   [match_points()] and [extract_values()]. Rows with invalid
#'   coordinates or time have status `"invalid_input"` and the reason in
#'   `note`.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' meta <- data.frame(
#'   station = c("A", "B", "B", "C"),
#'   Latitude = c(79, 79.5, 79.5, 80),
#'   Longitude = c(-2, 0, 0, 4),
#'   date = c("2011-07-15", "2011-08-03", "2011-08-03", "2011-12-01")
#' )
#' by <- c(lat = "Latitude", lon = "Longitude", time = "date")
#' meta2 <- add_remote(meta, ds, by = by,
#'                   tolerance = list(lat = 0.1, lon = 0.3),
#'                   method = "mean", stats = TRUE)
#' meta2
#' # Which file and cells gave each value:
#' m <- get_match(meta2)
#' m[, c("row_id", "file_id", "value", "n_cells", "status")]
#' check_match(meta2)
#' # Gaussian average with sigma 5 km (window 15 km):
#' meta3 <- add_remote(meta, ds, by = by, method = "gauss", sigma_km = 5,
#'                     stats = TRUE)
#' meta3[, c("station", "MODIS_LOCAL_chlor_a", "MODIS_LOCAL_chlor_a_neff")]
add_remote <- function(meta, alias, vars = NULL,
                     by = c(lat = "lat", lon = "lon", time = "date"),
                     tolerance = NULL,
                     method = c("closest", "mean", "median", "gauss"),
                     sigma_km = NULL,
                     fallback = FALSE, quality = NULL, stats = FALSE,
                     names = NULL, refresh = FALSE,
                     dry_run = FALSE, return = c("data", "both"),
                     registry = NULL) {
  method <- rlang::arg_match(method)
  return <- rlang::arg_match(return)
  sigma_km <- check_sigma(sigma_km, method)
  for (arg in c("stats", "dry_run", "fallback", "refresh")) {
    if (!rlang::is_bool(get(arg))) {
      cli::cli_abort("{.arg {arg}} must be {.code TRUE} or {.code FALSE}.")
    }
  }
  ds <- if (inherits(alias, "dd_dataset")) {
    alias
  } else {
    get_dataset(alias, registry %||% load_datasets())
  }
  al <- ds[["alias"]]
  vars <- vars %||% ds[["variables"]]
  unknown <- setdiff(vars, ds[["variables"]])
  if (length(unknown) > 0) {
    cli::cli_abort(c(
      "Unknown variable {.val {unknown}} for {.val {al}}.",
      "i" = "Available: {.val {ds$variables}}."
    ))
  }
  cols <- new_column_names(names, al, vars, method, stats, by)

  std <- standardize_meta(meta, by)
  all_matches <- attr(meta, "dd_match") %||% list()
  has_depth <- "depth" %in% names(ds[["dims"]])
  u <- unique_points(std, depth = has_depth)
  tol <- resolve_tolerance(tolerance, ds, sigma_km)
  time_range <- NULL
  if (nrow(u$points) > 0) {
    time_range <- range(u$points$time) + c(-1, 1) * tol$time * 86400
  }
  # No valid row: nothing to look up, skip the (possibly network) catalog.
  catalog <- if (is.null(time_range)) empty_catalog() else
    list_times(ds, time_range, refresh = refresh)
  plan <- plan_requests(u$points, catalog, ds, tolerance, method, fallback,
                        sigma_km)
  if (dry_run) {
    cli::cli_inform(c(
      "i" = "{.strong {al}}: {nrow(meta)} row{?s}, {nrow(u$points)} unique \\
             point{?s}, {nrow(plan$files)} file{?s} to read.",
      " " = "{sum(is.na(plan$assign$step))} point{?s} without a time step \\
             in the window."
    ))
    return(plan)
  }

  ex <- extract_values(plan, u$points, ds, vars, quality)
  v <- ex$values
  new_cols <- unlist(cols, use.names = FALSE)
  meta <- prepare_columns(meta, all_matches, al, new_cols)
  for (var in vars) {
    vv <- v[v$var == var, , drop = FALSE]
    k <- match(u$point_id, vv$point_id)
    meta[[cols$value[var]]] <- vv$value[k]
    if (stats) {
      meta[[cols$n[var]]] <- dplyr::coalesce(vv$n_cells[k], 0L)
      if (method == "closest") {
        meta[[cols$dist_km[var]]] <- vv$dist_km[k]
        meta[[cols$dt_days[var]]] <- vv$dt_days[k]
      } else {
        meta[[cols$sd[var]]] <- vv$sd[k]
        if (method == "gauss") meta[[cols$neff[var]]] <- vv$n_eff[k]
      }
    }
  }

  match <- rows_match(ex$match, std, u, vars, al, method)
  attr(match, "dd_info") <- list(
    alias = al, method = method, tolerance = plan$tolerance,
    sigma_km = sigma_km,
    valid_range = ds[["valid_range"]], units = ds[["units"]],
    columns = unname(cols$value[vars]), all_columns = new_cols,
    res = ex$res, projected = identical(spatial_axes(ds), c("x", "y")),
    n_rows = nrow(meta), key = key_columns(meta, by)
  )
  all_matches[[al]] <- match
  attr(meta, "dd_match") <- all_matches
  if (return == "both") list(data = meta, match = match) else meta
}

# Make room for the new columns of `alias`: a column made for another
# alias is not silently taken over (e.g. names = "sst" for two SST
# datasets), and the columns of an earlier call with the same alias are
# removed, so stale statistics of another method do not stay behind.
prepare_columns <- function(meta, all_matches, alias, new_cols,
                            call = rlang::caller_env()) {
  for (other in setdiff(base::names(all_matches), alias)) {
    taken <- intersect(new_cols, intersect(
      attr(all_matches[[other]], "dd_info")$all_columns, base::names(meta)
    ))
    if (length(taken) > 0) {
      cli::cli_abort(c(
        "Column {.field {taken}} holds data of {.val {other}}.",
        "i" = "Choose other column names with {.arg names}, or leave it \\
               out for the default {.code <alias>_<var>}."
      ), call = call)
    }
  }
  prev <- all_matches[[alias]]
  old_cols <- intersect(attr(prev, "dd_info")$all_columns, base::names(meta))
  replaced <- intersect(union(new_cols, old_cols), base::names(meta))
  if (length(replaced) > 0) {
    cli::cli_inform("Replacing existing column{?s} {.field {replaced}}.")
  }
  meta[setdiff(old_cols, new_cols)] <- NULL
  meta
}

# Copy of the key columns of meta (those named in `by`), kept with the
# match table to detect that meta was filtered or reordered later.
key_columns <- function(meta, by) {
  out <- lapply(unname(by), function(cl) {
    x <- meta[[cl]]
    a <- attributes(x)
    attributes(x) <- a[intersect(base::names(a), c("class", "tzone",
                                                   "levels"))]
    x
  })
  stats::setNames(out, unname(by))
}

# TRUE when meta no longer has the rows the match table was made for.
match_stale <- function(meta, info) {
  if (is.null(info$key)) return(FALSE)
  if (!identical(nrow(meta), info$n_rows)) return(TRUE)
  cols <- base::names(info$key)
  if (!all(cols %in% base::names(meta))) return(TRUE)
  !identical(key_columns(meta, cols), info$key)
}

# Names of the new columns: list(value = c(var = name), n = ..., ...).
# `names` is NULL (default "{alias}_{var}") or one column name per
# variable, in the order of `vars`.
new_column_names <- function(names, alias, vars, method, stats, by,
                             call = rlang::caller_env()) {
  if (anyDuplicated(vars)) {
    cli::cli_abort("{.arg vars} contains duplicated variables: \\
                    {.val {unique(vars[duplicated(vars)])}}.", call = call)
  }
  base <- if (is.null(names)) {
    paste0(alias, "_", vars)
  } else {
    check_column_names(names, vars, call)
  }
  base <- stats::setNames(base, vars)
  out <- list(value = base)
  if (stats) {
    out$n <- paste0(base, "_n")
    if (method == "closest") {
      out$dist_km <- paste0(base, "_dist_km")
      out$dt_days <- paste0(base, "_dt_days")
    } else {
      out$sd <- paste0(base, "_sd")
      if (method == "gauss") out$neff <- paste0(base, "_neff")
    }
    out[-1] <- lapply(out[-1], function(x) stats::setNames(x, vars))
  }
  all <- unlist(out, use.names = FALSE)
  clash <- intersect(all, unname(by))
  if (length(clash) > 0) {
    cli::cli_abort("New column {.field {clash}} would overwrite a column \\
                    named in {.arg by}.", call = call)
  }
  if (anyDuplicated(all)) {
    cli::cli_abort("{.arg names} gives duplicated column names.",
                   call = call)
  }
  out
}

# Match table keyed by the rows of meta: point rows are repeated for every
# row of meta that shares the point; invalid rows get "invalid_input".
rows_match <- function(match, std, u, vars, alias, method) {
  link <- tibble::tibble(row_id = std$row_id, point_id = u$point_id)
  valid <- link[!is.na(link$point_id), , drop = FALSE]
  m <- dplyr::inner_join(valid, match, by = "point_id",
                         relationship = "many-to-many")
  bad <- std[!std$input_ok, , drop = FALSE]
  if (nrow(bad) > 0) {
    inv <- tibble::tibble(
      row_id = rep(bad$row_id, each = length(vars)),
      var = rep(vars, times = nrow(bad)),
      method = method,
      meta_lat = rep(bad$lat, each = length(vars)),
      meta_lon = rep(bad$lon, each = length(vars)),
      meta_time = rep(bad$time, each = length(vars)),
      status = "invalid_input",
      note = rep(bad$input_issue, each = length(vars)),
      used = FALSE
    )
    m <- dplyr::bind_rows(m, inv)
  }
  m <- tibble::add_column(m, alias = alias, .after = "row_id")
  m[order(m$row_id, match(m$var, vars), m$file_time_start), , drop = FALSE]
}

# Check user-given column names: one plain, non-empty, unique name per
# variable. Curly braces mean the old template form ("{alias}_{var}").
check_column_names <- function(names, vars, call) {
  if (is.character(names) && any(grepl("[{}]", names))) {
    cli::cli_abort(c(
      "{.arg names} is no longer a template: give the column names \\
       themselves, one per variable in {.arg vars}.",
      "i" = "E.g. {.code vars = c(\"analysed_st\", \"sea_ice_fraction\"), \\
             names = c(\"sst\", \"ice_frac\")}.",
      "i" = "Leave {.arg names} out for the default {.code <alias>_<var>}, \\
             e.g. {.code COPERN_ARC_SST_1D_analysed_st}."
    ), call = call)
  }
  if (!is.character(names) || anyNA(names)) {
    cli::cli_abort("{.arg names} must be a character vector without \\
                    {.code NA}.", call = call)
  }
  if (length(names) != length(vars)) {
    cli::cli_abort(c(
      "{.arg names} has {length(names)} name{?s} for {length(vars)} \\
       variable{?s}.",
      "i" = "Give one column name per variable, in the order of \\
             {.arg vars}: {.val {vars}}."
    ), call = call)
  }
  if (!all(nzchar(trimws(names)))) {
    cli::cli_abort("{.arg names} contains an empty name.", call = call)
  }
  if (anyDuplicated(names)) {
    cli::cli_abort("{.arg names} contains duplicated names: \\
                    {.val {unique(names[duplicated(names)])}}.", call = call)
  }
  unname(names)
}
