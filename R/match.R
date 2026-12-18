# Matching points to gridded data (one file) and assembling the values of
# several files per point.

# Unit conversions allowed in the registry field `units_convert`.
dd_unit_conversions <- list(
  K_to_C = function(x) x - 273.15,
  C_to_K = function(x) x + 273.15,
  fraction_to_percent = function(x) x * 100,
  percent_to_fraction = function(x) x / 100
)

#' Match points to one gridded time step
#'
#' @section Syntax:
#' ```
#' m <- match_points(points, grid, ds)
#' m <- match_points(points, grid, ds, tolerance = tolerance)
#' m <- match_points(points, grid, ds, method = "mean")
#' m <- match_points(points, grid, ds, vars = vars, quality = quality)
#' m <- match_points(points, grid, ds, method = "gauss", sigma_km = 10)
#' ```
#'
#' @description
#' `m <- match_points(points, grid, ds)` takes, for each point, the value of
#' the grid cell that contains it (dataset default tolerances apply). The
#' result is the match table of this file: one row per point and variable.
#'
#' `m <- match_points(points, grid, ds, tolerance = tolerance)` searches a
#' window of +-`tolerance` around each point: cells whose centre lies in the
#' window, plus the cell that contains the point. With the default
#' `method = "closest"` one cell with a value is used, chosen in this order:
#' nearest depth level (for a depth interval: levels inside it count as 0,
#' ties go to the level nearest the middle of the interval, then the
#' shallower one); the cell that contains the point; the smallest distance.
#' So a cloudy or land cell is replaced by a valid neighbour inside the
#' window.
#'
#' `m <- match_points(points, grid, ds, method = "mean")` (or `"median"`)
#' summarises all cells with a value in the window. `sat_lat`/`sat_lon` are
#' then the mean position of those cells.
#'
#' `m <- match_points(points, grid, ds, vars = vars, quality = quality)`
#' matches only `vars` and masks cells by a quality flag; see `quality`.
#'
#' `m <- match_points(points, grid, ds, method = "gauss", sigma_km = 10)`
#' averages the cells with a value within `tolerance$km` (default
#' 3 * `sigma_km`) with Gaussian weights `exp(-d^2 / (2 sigma_km^2))` of
#' their distance `d` (km) to the point; see [add_remote()].
#'
#' For datasets with a depth axis the point depth (`depth`, or the interval
#' `depth_min`..`depth_max`) selects depth levels within +-`tolerance$depth`;
#' if no level is in the window the nearest level is used. Points without
#' depth use the shallowest level.
#'
#' @param points Unique points: data frame with `point_id`, `lat`, `lon`,
#'   `time` (POSIXct) and, for depth datasets, `depth` or `depth_min` and
#'   `depth_max`.
#' @param grid A grid from [fetch_grid()].
#' @param ds The dataset, from [get_dataset()] or [local_dataset()].
#' @param tolerance Named list of half-widths, e.g.
#'   `list(lat = 0.25, lon = 0.25)`; `x`/`y` in grid units for projected
#'   grids, `depth` in metres; or a radius in km, `list(km = 10)`. Missing
#'   axes use `ds$default_tolerance`, otherwise 0.
#' @param method `"closest"`, `"mean"`, `"median"` or `"gauss"`.
#' @param sigma_km For `"gauss"`: standard deviation of the Gaussian
#'   weights in km.
#' @param vars Variables to match; defaults to all variables of `ds` that
#'   are in `grid`.
#' @param quality Quality masking. `NULL` (default) uses the registry field
#'   `quality` (`{sst: {flag: qual_sst, max: 1}}`): cells whose flag is above
#'   `max` or missing count as `NA`. `list(sst = 2)` changes the threshold,
#'   `list(sst = list(flag = "qual_sst", max = 1))` sets flag and threshold,
#'   `FALSE` switches masking off. The flag variable must be in `grid`.
#'
#' @return A tibble (the match table of this file) with columns `point_id`,
#'   `var`, `method`, `file_id`, `file_path`, `file_time_start`,
#'   `file_time_end`, `sat_time` (period centre), `dt_days` (days from the
#'   point time to the period, 0 inside), `meta_lat`, `meta_lon`,
#'   `meta_time`, `sat_lat`, `sat_lon`, `dist_km`, `dlat`, `dlon`
#'   (satellite minus point), `value`, `n_cells` (cells in the window),
#'   `n_na` (empty cells), `n_flagged` (cells removed by the quality flag),
#'   `status` (`"ok"`, `"all_na"` or `"out_of_grid"`) and `note`;
#'   `"gauss"` adds `n_eff`, the effective number of cells
#'   `(sum w)^2 / sum w^2`. Depth
#'   datasets add `meta_depth` (or `meta_depth_min`, `meta_depth_max`),
#'   `sat_depth` and `ddepth`. Values are converted by the registry field
#'   `units_convert`.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' step <- list_times(ds)[1, ]
#' grid <- fetch_grid(ds, step, bbox = c(lon_min = -3, lon_max = 3,
#'                                       lat_min = 78.5, lat_max = 79.5))
#' points <- data.frame(point_id = 1:2, lat = c(79, 79.2), lon = c(-2, 1),
#'                      time = as.POSIXct("2011-07-15", tz = "UTC"))
#' m <- match_points(points, grid, ds, tolerance = list(lat = 0.1,
#'                                                      lon = 0.3),
#'                   method = "mean")
#' m[, c("point_id", "value", "n_cells", "n_na", "dist_km", "status")]
match_points <- function(points, grid, ds, tolerance = NULL,
                         method = c("closest", "mean", "median",
                                    "gauss"),
                         vars = NULL, quality = NULL, sigma_km = NULL) {
  method <- rlang::arg_match(method)
  sigma_km <- check_sigma(sigma_km, method)
  check_points(points)
  if (!inherits(grid, "dd_grid")) {
    cli::cli_abort("{.arg grid} must come from {.fn fetch_grid}.")
  }
  vars <- vars %||% intersect(ds[["variables"]], grid$layer_var)
  missing_vars <- setdiff(vars, grid$layer_var)
  if (length(missing_vars) > 0) {
    cli::cli_abort("Variable {.val {missing_vars}} is not in {.arg grid}.")
  }
  tol <- resolve_tolerance(tolerance, ds, sigma_km)
  if (!is.null(sigma_km)) warn_short_window(tol$km, sigma_km)
  q <- resolve_quality(quality, ds, vars)
  flags <- vapply(q, function(x) x$flag, character(1))
  missing_flags <- setdiff(flags, grid$layer_var)
  if (length(missing_flags) > 0) {
    cli::cli_abort(c(
      "Quality flag {.val {missing_flags}} is not in {.arg grid}.",
      "i" = "Fetch it too: {.code fetch_grid(ds, step, bbox, \\
             vars = c(vars, flags))}, or use {.code quality = FALSE}."
    ))
  }
  cells <- grid_cells(points, grid, ds, tol, vars, q)
  s <- summarise_cells(cells, points, vars, method, tol$sigma_km)
  file_rows(s, points, grid$step, method, ds)
}

#' Extract values for all points of a plan
#'
#' @section Syntax:
#' ```
#' ex <- extract_values(plan, points, ds)
#' ex <- extract_values(plan, points, ds, vars = vars)
#' ex <- extract_values(plan, points, ds, quality = quality)
#' ```
#'
#' @description
#' `ex <- extract_values(plan, points, ds)` reads every file of `plan` once
#' (via [fetch_grid()], cropped to the region of its points), matches the
#' points assigned to it ([match_points()]) and combines the files of each
#' point by `plan$method`: `"closest"` uses the nearest file in time (with
#' `plan_requests(fallback = TRUE)`: the nearest one that has a value at the
#' point); `"mean"`, `"median"` and `"gauss"` pool the valid cells of all
#' files in the time window (`"gauss"`: weighted by distance, files of the
#' window weigh the same).
#'
#' `ex <- extract_values(plan, points, ds, vars = vars)` extracts only
#' `vars` (default: all variables of `ds`).
#'
#' `ex <- extract_values(plan, points, ds, quality = quality)` controls
#' quality masking as in [match_points()].
#'
#' A file that cannot be read or downloaded does not stop the run: its
#' points get status `"fetch_error"` (message in `note`) and one warning is
#' given at the end. A file listed in the catalog but not found on the
#' server (HTTP 404, e.g. a day missing from a URL-template catalog) gives
#' status `"no_file"` and one message at the end (a warning when no file at
#' all was found, which points to a wrong URL template); with
#' `fallback = TRUE` in [plan_requests()] the next nearest file is used.
#' Other errors (invalid arguments, bugs) are not caught.
#'
#' @param plan A plan from [plan_requests()] for the same `points` and `ds`.
#' @param points The points used to make `plan`.
#' @param ds The dataset.
#' @param vars Variables to extract.
#' @param quality Quality masking; see [match_points()].
#'
#' @return A `dd_extract` list with
#'   * `values`: one row per point and variable: `point_id`, `var`, `value`,
#'     `status` (`"ok"`, `"no_file"`, `"all_na"`, `"out_of_grid"`,
#'     `"fetch_error"`), `n_files` (files that gave a value),
#'     `n_files_planned` (files in the time window; `n_files <
#'     n_files_planned` means part of the window is missing, e.g. a failed
#'     file or clouds), `n_cells` (cells with a value in the window of
#'     the files used), `sd` (spread of those cells, mean/median/gauss;
#'     weighted for gauss), `n_eff` (gauss: effective number of cells),
#'     `dist_km` (point to the cell used, or to the mean position of the
#'     cells) and `dt_days` (time distance of the file used, mean over
#'     files for mean/median);
#'   * `match`: the match table, one row per point, variable and file (see
#'     [match_points()]) plus `step`, `rank` (closeness of the step in time,
#'     1 = nearest) and `used` (the value of this row went into `values`);
#'     points without a file in the time window have one row with status
#'     `"no_file"`;
#'   * `res`: cell size (x, y) of the grid in grid units, `NULL` when no
#'     file was read.
#' @export
#' @examples
#' dir <- system.file("extdata", "modis", package = "satjoin")
#' ds <- local_dataset("MODIS_LOCAL", path = dir, variables = "chlor_a")
#' points <- data.frame(
#'   point_id = 1:3, lat = c(79, 79.5, 80), lon = c(-2, 0, 4),
#'   time = as.POSIXct(c("2011-07-15", "2011-07-31", "2011-12-01"),
#'                     tz = "UTC")
#' )
#' plan <- plan_requests(points, list_times(ds), ds,
#'                       tolerance = list(lat = 0.1, lon = 0.3,
#'                                        time = "3 days"),
#'                       method = "mean")
#' ex <- extract_values(plan, points, ds)
#' ex$values
#' ex$match[, c("point_id", "file_id", "value", "n_cells", "status")]
extract_values <- function(plan, points, ds, vars = NULL, quality = NULL) {
  if (!inherits(plan, "dd_plan")) {
    cli::cli_abort("{.arg plan} must come from {.fn plan_requests}.")
  }
  check_points(points)
  vars <- vars %||% ds[["variables"]]
  unknown <- setdiff(vars, ds[["variables"]])
  if (length(unknown) > 0) {
    cli::cli_abort("Unknown variable {.val {unknown}} for {.val {ds$alias}}.")
  }
  q <- resolve_quality(quality, ds, vars)
  flags <- unname(vapply(q, function(x) x$flag, character(1)))
  ds_fetch <- ds
  ds_fetch[["quality"]] <- q
  method <- plan$method
  tol <- plan$tolerance
  sigma <- tol$sigma_km
  read <- plan$assign$selected | isTRUE(plan$fallback)
  sel <- plan$assign[read & !is.na(plan$assign$step), ]
  unplanned <- setdiff(sel$point_id, points$point_id)
  if (length(unplanned) > 0) {
    cli::cli_abort("{.arg plan} was made for other {.arg points}.")
  }
  region_cols <- setdiff(names(plan$files), c("step", "file_id", "n_points"))

  rows <- list()
  pooled <- list()
  errors <- character()
  not_found <- character()
  res <- NULL
  for (k in seq_len(nrow(plan$files))) {
    f <- plan$files[k, ]
    step <- plan$catalog[f$step, , drop = FALSE]
    pts <- points[points$point_id %in% sel$point_id[sel$step == f$step], ,
                  drop = FALSE]
    bbox <- unlist(f[region_cols])
    grid <- tryCatch(
      fetch_grid(ds_fetch, step, bbox, unique(c(vars, flags))),
      dd_fetch_error = function(e) e
    )
    if (inherits(grid, "error")) {
      msg <- conditionMessage(grid)
      missing <- inherits(grid, "dd_missing_file")
      if (missing) not_found <- c(not_found, step$url) else
        errors <- c(errors, msg)
      s <- summarise_cells(NULL, pts, vars, method, sigma)
      s$status <- if (missing) "no_file" else "fetch_error"
      r <- file_rows(s, pts, step, method, ds)
      r$note <- msg
    } else {
      if (is.null(res) && length(grid$pieces) > 0) {
        res <- terra::res(grid$pieces[[1]])
        if (!is.null(sigma)) warn_coarse_grid(sigma, res, ds)
      }
      cells <- grid_cells(pts, grid, ds, tol, vars, q)
      s <- summarise_cells(cells, pts, vars, method, sigma)
      r <- file_rows(s, pts, step, method, ds)
      if (method != "closest" && !is.null(cells)) {
        pooled[[length(pooled) + 1]] <- cells[!is.na(cells$value), ]
      }
    }
    rows[[k]] <- tibble::add_column(r, step = f$step, .after = "method")
  }

  none <- plan$assign$point_id[is.na(plan$assign$step)]
  pts <- points[points$point_id %in% none, , drop = FALSE]
  if (nrow(pts) > 0) {
    s <- summarise_cells(NULL, pts, vars, method, sigma)
    s$status <- "no_file"
    r <- file_rows(s, pts, NULL, method, ds)
    rows[[length(rows) + 1]] <- tibble::add_column(r, step = NA_integer_,
                                                   .after = "method")
  }
  if (length(rows) == 0) {
    # No points at all: an empty match table with the usual columns.
    r <- file_rows(summarise_cells(NULL, points[0, ], vars, method, sigma),
                   points[0, ], NULL, method, ds)
    rows <- list(tibble::add_column(r, step = integer(), .after = "method"))
  }
  match <- dplyr::bind_rows(rows)
  match <- match[order(match$point_id, match(match$var, vars),
                       match$file_time_start), , drop = FALSE]

  a <- plan$assign
  match$rank <- a$rank[match(paste(match$point_id, match$step),
                             paste(a$point_id, a$step))]
  match$rank[is.na(match$step)] <- NA_integer_
  comb <- combine_files(match, pooled, points, vars, method, sigma)
  values <- comb$values
  match <- comb$match
  if (length(errors) > 0) {
    cli::cli_warn(c(
      "Could not read {length(errors)} file{?s}; their points have status \\
       {.val fetch_error}.",
      "x" = cli_escape(errors[1])
    ))
  }
  report_not_found(not_found, nrow(plan$files))
  structure(list(values = values, match = match, alias = ds[["alias"]],
                 method = method, res = res),
            class = "dd_extract")
}

# One message for files listed in the catalog but missing on the server. If
# none of the files was found the URL template is probably wrong: warn.
report_not_found <- function(urls, n_files) {
  n <- length(urls)
  if (n == 0) return(invisible())
  msg <- c("{n} of {n_files} file{?s} not found on the server; their \\
            points have status {.val no_file}.",
           "i" = "For example: {.url {urls[1]}}")
  if (n == n_files) {
    cli::cli_warn(c(msg, "!" = "No file was found: check the URL template \\
                               in the registry."))
  } else {
    cli::cli_inform(msg)
  }
  invisible()
}

#' @export
print.dd_extract <- function(x, ...) {
  v <- x$values
  n_ok <- sum(v$status == "ok")
  cli::cli_text("{.strong {x$alias}} ({x$method}): {n_ok} of {nrow(v)} \\
                 point-variable value{?s} found.")
  tab <- table(v$status)
  for (st in names(tab)) cli::cli_text("  {st}: {tab[[st]]}")
  invisible(x)
}

# Quality rules per variable: named list var -> list(flag, max).
resolve_quality <- function(quality, ds, vars, call = rlang::caller_env()) {
  conf <- ds[["quality"]] %||% list()
  if (isFALSE(quality)) return(list())
  if (is.null(quality)) {
    return(conf[intersect(names(conf), vars)])
  }
  if (!is.list(quality) || is.null(names(quality))) {
    cli::cli_abort(c(
      "{.arg quality} must be a named list, {.code NULL} or {.code FALSE}.",
      "i" = "E.g. {.code quality = list(sst = 1)}."
    ), call = call)
  }
  bad <- setdiff(names(quality), vars)
  if (length(bad) > 0) {
    cli::cli_abort("{.arg quality} names variable{?s} not extracted: \\
                    {.val {bad}}.", call = call)
  }
  out <- conf[intersect(names(conf), vars)]
  for (v in names(quality)) {
    q <- quality[[v]]
    if (is_number(q)) {
      if (is.null(conf[[v]][["flag"]])) {
        cli::cli_abort(c(
          "No quality flag is configured for {.val {v}}.",
          "i" = "Give it: {.code quality = list({v} = list(flag = \\
                 \"...\", max = {q}))}."
        ), call = call)
      }
      out[[v]] <- list(flag = conf[[v]][["flag"]], max = q)
    } else if (is.list(q) && rlang::is_string(q[["flag"]]) &&
               is_number(q[["max"]])) {
      out[[v]] <- list(flag = q[["flag"]], max = q[["max"]])
    } else {
      cli::cli_abort(
        "{.code quality${v}} must be a number or {.code list(flag, max)}.",
        call = call
      )
    }
  }
  out
}

# Cells in the window of each point, as a long tibble: point_id, var,
# cell_lat, cell_lon, cell_depth, ddepth, value (masked and converted),
# raw_na, flagged, dist_km, contain. NULL when no point touches the grid.
grid_cells <- function(points, grid, ds, tol, vars, quality) {
  projected <- identical(spatial_axes(ds), c("x", "y"))
  if (projected) {
    xy <- project_points(points$lon, points$lat, ds[["crs"]])
    px <- xy$x
    py <- xy$y
  } else {
    px <- points$lon
    py <- points$lat
  }
  hw <- point_halfwidths(tol, points$lat, projected, points$lon,
                         ds[["crs"]])
  tx <- hw$x
  ty <- hw$y
  levels <- point_levels(points, grid, tol$depth %||% 0)
  out <- list()
  for (r in grid$pieces) {
    hits <- window_cells(r, px, py, tx, ty, geographic = !projected)
    if (nrow(hits) == 0) next
    ucell <- unique(hits$cell)
    vals <- as.matrix(r[ucell])
    hits$row <- match(hits$cell, ucell)
    for (v in vars) {
      lv <- levels[[v]]
      h <- dplyr::inner_join(hits, lv, by = "i",
                             relationship = "many-to-many")
      value <- vals[cbind(h$row, h$layer)]
      raw_na <- is.na(value)
      flagged <- rep(FALSE, length(value))
      qv <- quality[[v]]
      if (!is.null(qv)) {
        fl <- flag_layer(grid, qv$flag, h$depth)
        fv <- vals[cbind(h$row, fl)]
        flagged <- !raw_na & (is.na(fv) | fv > qv$max)
        value[flagged] <- NA
      }
      conv <- ds[["units_convert"]][[v]]
      if (!is.null(conv)) value <- dd_unit_conversions[[conv]](value)
      out[[length(out) + 1]] <- tibble::tibble(
        point_id = points$point_id[h$i], var = v, i = h$i,
        cx = h$xc, cy = h$yc, cell_depth = h$depth, ddepth = h$ddepth,
        dmid = h$dmid,
        value = value, raw_na = raw_na, flagged = flagged,
        contain = h$contain
      )
    }
  }
  if (length(out) == 0) return(NULL)
  cells <- dplyr::bind_rows(out)
  if (projected) {
    ll <- unproject_points(cells$cx, cells$cy, ds[["crs"]])
    cells$cell_lat <- ll$lat
    cells$cell_lon <- ll$lon
  } else {
    cells$cell_lat <- cells$cy
    cells$cell_lon <- lon_to_180(cells$cx)
  }
  cells$dist_km <- haversine_km(points$lat[cells$i], points$lon[cells$i],
                                cells$cell_lat, cells$cell_lon)
  if (!is.null(tol$km)) {
    # km window: a circle around the point (plus the containing cell).
    cells <- cells[cells$contain | cells$dist_km <= tol$km + 1e-9, ,
                   drop = FALSE]
    if (nrow(cells) == 0) return(NULL)
  }
  cells[, setdiff(names(cells), c("i", "cx", "cy"))]
}

# Cells of raster r around points (px, py) in grid units: those whose
# centre is within +-(tx, ty) (one value or one per point) and the cell
# containing the point. Returns a
# data frame: i (point index), cell, xc, yc (centre in grid units),
# contain. Longitudes are compared on the circle for geographic grids.
window_cells <- function(r, px, py, tx, ty, geographic) {
  e <- as.vector(terra::ext(r))
  res <- terra::res(r)
  nc <- terra::ncol(r)
  nr <- terra::nrow(r)
  if (geographic) {
    mid <- (e[["xmin"]] + e[["xmax"]]) / 2
    px <- mid + lon_diff(mid, px)
  }
  ex <- 1e-6 * res[1]
  ey <- 1e-6 * res[2]
  col_of <- function(x) pmin(nc, pmax(1, floor((x - e[["xmin"]]) /
                                               res[1]) + 1))
  row_of <- function(y) pmin(nr, pmax(1, floor((e[["ymax"]] - y) /
                                               res[2]) + 1))
  tx_all <- rep_len(tx, length(px))
  ty_all <- rep_len(ty, length(px))
  rows <- lapply(seq_along(px), function(i) {
    x <- px[i]
    y <- py[i]
    tx <- tx_all[i]
    ty <- ty_all[i]
    if (is.na(x) || is.na(y) ||
        x + tx < e[["xmin"]] - ex || x - tx > e[["xmax"]] + ex ||
        y + ty < e[["ymin"]] - ey || y - ty > e[["ymax"]] + ey) {
      return(NULL)
    }
    g <- expand.grid(col = col_of(x - tx):col_of(x + tx),
                     row = row_of(y + ty):row_of(y - ty))
    xc <- e[["xmin"]] + (g$col - 0.5) * res[1]
    yc <- e[["ymax"]] - (g$row - 0.5) * res[2]
    inside <- x >= e[["xmin"]] && x <= e[["xmax"]] &&
      y >= e[["ymin"]] && y <= e[["ymax"]]
    contain <- inside & g$col == col_of(x) & g$row == row_of(y)
    keep <- contain | (abs(xc - x) <= tx + ex & abs(yc - y) <= ty + ey)
    if (!any(keep)) return(NULL)
    data.frame(i = i, cell = (g$row[keep] - 1) * nc + g$col[keep],
               xc = xc[keep], yc = yc[keep], contain = contain[keep])
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(i = integer(), cell = numeric(), xc = numeric(),
                      yc = numeric(), contain = logical())
  }
  out
}

# Layers to use for each point and variable: named list var -> data frame
# i, layer, depth, ddepth. Without a depth axis: the variable's one layer.
point_levels <- function(points, grid, tol_depth) {
  n <- nrow(points)
  out <- list()
  for (v in unique(grid$layer_var)) {
    lv <- which(grid$layer_var == v)
    dl <- grid$layer_depth[lv]
    if (length(lv) == 1 && is.na(dl)) {
      out[[v]] <- data.frame(i = seq_len(n), layer = lv, depth = NA_real_,
                             ddepth = NA_real_, dmid = 0)
      next
    }
    lo <- hi <- rep(NA_real_, n)
    if ("depth" %in% names(points)) {
      lo <- hi <- points$depth
    } else if (all(c("depth_min", "depth_max") %in% names(points))) {
      lo <- points$depth_min
      hi <- points$depth_max
    }
    surface <- is.na(lo) | is.na(hi)
    lo[surface] <- hi[surface] <- min(dl)
    rows <- lapply(seq_len(n), function(i) {
      dd <- ifelse(dl < lo[i], dl - lo[i], ifelse(dl > hi[i], dl - hi[i], 0))
      k <- which(abs(dd) <= tol_depth + 1e-9)
      if (length(k) == 0) k <- order(abs(dd), dl)[1]
      data.frame(i = i, layer = lv[k], depth = dl[k], ddepth = dd[k],
                 dmid = abs(dl[k] - (lo[i] + hi[i]) / 2))
    })
    out[[v]] <- do.call(rbind, rows)
  }
  out
}

# Layer of quality flag `flag` for each requested depth (a 2-D flag is used
# for all depths).
flag_layer <- function(grid, flag, depth) {
  lf <- which(grid$layer_var == flag)
  if (length(lf) == 1) return(rep(lf, length(depth)))
  k <- match(depth, grid$layer_depth[lf])
  if (anyNA(k)) {
    cli::cli_abort("Quality flag {.val {flag}} has no layer for some depths.")
  }
  lf[k]
}

# Summary per point and variable: n_cells, n_na, n_flagged, n_used, value,
# sat_lat, sat_lon, sat_depth, ddepth, status. `cells` may be NULL.
summarise_cells <- function(cells, points, vars, method, sigma_km = NULL) {
  base <- tibble::tibble(
    point_id = rep(points$point_id, each = length(vars)),
    var = rep(vars, times = nrow(points))
  )
  empty <- is.null(cells) || nrow(cells) == 0
  if (empty) {
    stats <- tibble::tibble(point_id = integer(), var = character(),
                            n_cells = integer(), n_na = integer(),
                            n_flagged = integer())
    pick <- tibble::tibble(point_id = integer(), var = character(),
                           value = numeric(), n_used = integer(),
                           sd = numeric(), n_eff = numeric(),
                           sat_lat = numeric(), sat_lon = numeric(),
                           sat_depth = numeric(), ddepth = numeric())
  } else {
    stats <- dplyr::summarise(
      dplyr::group_by(cells, .data$point_id, .data$var),
      n_cells = dplyr::n(), n_na = sum(.data$raw_na),
      n_flagged = sum(.data$flagged), .groups = "drop"
    )
    pick <- pick_values(cells[!is.na(cells$value), ], method, sigma_km)
  }
  out <- dplyr::left_join(base, stats, by = c("point_id", "var"))
  out <- dplyr::left_join(out, pick, by = c("point_id", "var"))
  for (cl in c("n_cells", "n_na", "n_flagged", "n_used")) {
    out[[cl]] <- as.integer(dplyr::coalesce(out[[cl]], 0L))
  }
  out$status <- as.character(ifelse(out$n_used > 0, "ok",
                                    ifelse(out$n_cells > 0, "all_na",
                                           "out_of_grid")))
  out
}

# Value per point and variable from the valid cells.
pick_values <- function(used, method, sigma_km = NULL) {
  if (method == "closest") {
    # Nearest depth, then level nearest the interval middle and shallower,
    # then the cell containing the point, then distance.
    ord <- order(used$point_id, match(used$var, unique(used$var)),
                 abs(dplyr::coalesce(used$ddepth, 0)), used$dmid,
                 dplyr::coalesce(used$cell_depth, 0), !used$contain,
                 used$dist_km)
    used <- used[ord, , drop = FALSE]
    first <- !duplicated(used[, c("point_id", "var")])
    p <- used[first, , drop = FALSE]
    n <- dplyr::count(used, .data$point_id, .data$var, name = "n_used")
    out <- tibble::tibble(point_id = p$point_id, var = p$var,
                          value = p$value, sat_lat = p$cell_lat,
                          sat_lon = p$cell_lon, sat_depth = p$cell_depth,
                          ddepth = p$ddepth, sd = NA_real_)
    return(dplyr::left_join(out, n, by = c("point_id", "var")))
  }
  if (method == "gauss") {
    used$w <- gauss_weight(used$dist_km, sigma_km)
    return(dplyr::summarise(
      dplyr::group_by(used, .data$point_id, .data$var),
      sd = weighted_sd(.data$value, .data$w),
      value = sum(.data$w * .data$value) / sum(.data$w),
      n_used = dplyr::n(),
      n_eff = sum(.data$w)^2 / sum(.data$w^2),
      sat_lat = sum(.data$w * .data$cell_lat) / sum(.data$w),
      sat_lon = weighted_mean_lon(.data$cell_lon, .data$w),
      sat_depth = mean(.data$cell_depth), ddepth = mean(.data$ddepth),
      .groups = "drop"
    ))
  }
  fun <- if (method == "mean") mean else stats::median
  dplyr::summarise(
    dplyr::group_by(used, .data$point_id, .data$var),
    # sd before value: summarise() replaces `value` by the summary.
    sd = if (dplyr::n() > 1) stats::sd(.data$value) else NA_real_,
    value = fun(.data$value), n_used = dplyr::n(),
    sat_lat = mean(.data$cell_lat), sat_lon = mean_lon(.data$cell_lon),
    sat_depth = mean(.data$cell_depth), ddepth = mean(.data$ddepth),
    .groups = "drop"
  )
}

# Mean of longitudes on the circle (around the first value), in -180..180.
mean_lon <- function(lon) {
  lon_to_180(lon[1] + mean(lon_diff(lon[1], lon)))
}

weighted_mean_lon <- function(lon, w) {
  lon_to_180(lon[1] + sum(w * lon_diff(lon[1], lon)) / sum(w))
}

# Weighted standard deviation with normalised weights: divisor sum(w), the
# population form (stats::sd() of method "mean" divides by n - 1); NA for
# a single value.
weighted_sd <- function(x, w) {
  if (length(x) < 2) return(NA_real_)
  m <- sum(w * x) / sum(w)
  sqrt(sum(w * (x - m)^2) / sum(w))
}

# A Gaussian narrower than a grid cell is nearly the value of the nearest
# cell: say so once.
warn_coarse_grid <- function(sigma_km, res, ds) {
  cell_km <- if (identical(spatial_axes(ds), c("x", "y"))) {
    max(res) / 1000
  } else {
    res[2] * km_per_degree
  }
  # Below a third of a cell the next cells get weights under exp(-4.5),
  # about 1%: the average is then the nearest cell.
  if (sigma_km < cell_km / 3) {
    cli::cli_warn(c(
      "{.arg sigma_km} ({sigma_km} km) is smaller than a third of the grid \\
       cell of {.val {ds$alias}} (about {signif(cell_km, 2)} km).",
      "i" = "The Gaussian average is then close to the value of the \\
             nearest cell."
    ))
  }
  invisible()
}

# Match-table rows of one file (step = one catalog row, NULL = no file).
file_rows <- function(s, points, step, method, ds) {
  p <- points[match(s$point_id, points$point_id), , drop = FALSE]
  has_step <- !is.null(step)
  na_time <- as.POSIXct(NA_real_, tz = "UTC")
  ts <- if (has_step) step$time_start else na_time
  te <- if (has_step) step$time_end else na_time
  path <- if (has_step) {
    p_local <- step[["path"]]
    if (!is.null(p_local) && !is.na(p_local)) p_local else step[["url"]]
  } else {
    NA_character_
  }
  out <- tibble::tibble(
    point_id = s$point_id, var = s$var, method = method,
    file_id = if (has_step) step$file_id else NA_character_,
    file_path = path %||% NA_character_,
    file_time_start = ts, file_time_end = te,
    sat_time = if (has_step) step$time_center else na_time,
    dt_days = if (has_step) interval_dt_days(p$time, ts, te) else NA_real_,
    meta_lat = p$lat, meta_lon = p$lon, meta_time = p$time
  )
  has_depth <- "depth" %in% names(ds[["dims"]])
  if (has_depth) {
    for (cl in intersect(c("depth", "depth_min", "depth_max"), names(p))) {
      out[[paste0("meta_", cl)]] <- p[[cl]]
    }
  }
  out$sat_lat <- s$sat_lat %||% NA_real_
  out$sat_lon <- s$sat_lon %||% NA_real_
  if (has_depth) out$sat_depth <- s$sat_depth %||% NA_real_
  out$dist_km <- haversine_km(out$meta_lat, out$meta_lon, out$sat_lat,
                              out$sat_lon)
  out$dlat <- out$sat_lat - out$meta_lat
  out$dlon <- lon_diff(out$meta_lon, out$sat_lon)
  if (has_depth) out$ddepth <- s$ddepth %||% NA_real_
  out$value <- s$value %||% NA_real_
  out$n_cells <- s$n_cells
  out$n_na <- s$n_na
  out$n_flagged <- s$n_flagged
  if (method == "gauss") out$n_eff <- s$n_eff %||% NA_real_
  out$status <- s$status
  out$note <- NA_character_
  out
}

# Final value per point and variable from the per-file match rows (and, for
# mean/median, the pooled valid cells of all files). Also marks the rows
# whose value was used (`match$used`). Returns list(values, match).
combine_files <- function(match, pooled, points, vars, method,
                          sigma_km = NULL) {
  ok <- match$status == "ok"
  key <- paste(match$point_id, match$var, sep = "\r")
  if (method == "closest") {
    # The ok file with the lowest rank (next nearest step on fallback).
    ord <- order(key, !ok, match$rank)
    first <- ord[!duplicated(key[ord])]
    match$used <- FALSE
    match$used[first[ok[first]]] <- TRUE
  } else {
    match$used <- ok
  }
  # summarise() evaluates in order: compute from the file statuses before
  # `status` is replaced by the combined one.
  st <- dplyr::summarise(
    dplyr::group_by(match, .data$point_id, .data$var),
    n_files = sum(.data$used),
    n_files_planned = sum(!is.na(.data$file_id)),
    value = if (any(.data$used)) .data$value[.data$used][1] else NA_real_,
    n_cells = sum((.data$n_cells - .data$n_na - .data$n_flagged)[.data$used]),
    dist_km = if (any(.data$used)) .data$dist_km[.data$used][1] else
      NA_real_,
    dt_days = if (any(.data$used)) mean(.data$dt_days[.data$used]) else
      NA_real_,
    status = combine_status(.data$status),
    .groups = "drop"
  )
  st$sd <- NA_real_
  st$n_eff <- NA_real_
  if (method != "closest") {
    cells <- dplyr::bind_rows(pooled)
    s <- summarise_cells(if (nrow(cells) > 0) cells else NULL, points, vars,
                         method, sigma_km)
    k <- match(paste(st$point_id, st$var), paste(s$point_id, s$var))
    st$value <- s$value[k]
    st$n_cells <- s$n_used[k]
    st$sd <- s$sd[k]
    if (method == "gauss") st$n_eff <- s$n_eff[k]
    p <- points[match(st$point_id, points$point_id), , drop = FALSE]
    st$dist_km <- haversine_km(p$lat, p$lon, s$sat_lat[k], s$sat_lon[k])
  }
  st <- st[order(st$point_id, match(st$var, vars)), , drop = FALSE]
  values <- tibble::tibble(
    point_id = st$point_id, var = st$var, value = st$value,
    status = st$status, n_files = as.integer(st$n_files),
    n_files_planned = as.integer(st$n_files_planned),
    n_cells = as.integer(dplyr::coalesce(st$n_cells, 0L)),
    sd = st$sd, dist_km = st$dist_km, dt_days = st$dt_days
  )
  if (method == "gauss") values$n_eff <- st$n_eff
  list(values = values, match = match)
}

combine_status <- function(status) {
  for (s in c("ok", "fetch_error", "all_na", "out_of_grid")) {
    if (s %in% status) return(s)
  }
  "no_file"
}
