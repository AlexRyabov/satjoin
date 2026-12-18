# Dataset registry: reading, validation and lookup of datasets.yml.

dd_sources <- c("erddap", "copernicus", "cmr", "local", "download")
dd_catalog_types <- c("erddap", "copernicus", "cmr", "obdaac", "local",
                      "url_template", "listing")
dd_alias_pattern <- "^[A-Z][A-Z0-9_]*$"

is_valid_alias <- function(x) {
  rlang::is_string(x) && grepl(dd_alias_pattern, x)
}

# Abort unless `alias` is a single string matching the alias pattern.
# Also prevents path traversal when the alias is used as a directory name.
check_alias <- function(alias, arg = rlang::caller_arg(alias),
                        call = rlang::caller_env()) {
  if (!is_valid_alias(alias)) {
    cli::cli_abort(
      c("{.arg {arg}} must be a single dataset alias.",
        "i" = "Aliases are UPPER_CASE_WITH_UNDERSCORES \\
               ({.code {dd_alias_pattern}})."),
      call = call
    )
  }
  invisible(alias)
}

#' Path to the dataset registry file
#'
#' @section Syntax:
#' ```
#' path <- registry_path()
#' ```
#'
#' @description
#' `path <- registry_path()` returns the YAML registry in use: the file in
#' the option `satjoin.config` when set, otherwise the
#' `datasets.yml` shipped with the package (`inst/config/datasets.yml`).
#'
#' @return Path to a YAML file (character string).
#' @export
#' @examples
#' path <- registry_path()
#' basename(path)
#' # Show the first lines of the registry.
#' head(readLines(path), 5)
registry_path <- function() {
  check_old_settings()
  path <- getOption("satjoin.config", default = NULL)
  if (is.null(path)) {
    path <- system.file("config", "datasets.yml", package = "satjoin")
  }
  if (!rlang::is_string(path) || !nzchar(path)) {
    cli::cli_abort(c(
      "Dataset registry not found.",
      "i" = "Set the option {.code satjoin.config} to a YAML file."
    ))
  }
  path
}

#' Load and validate the dataset registry
#'
#' @section Syntax:
#' ```
#' reg <- load_datasets()
#' reg <- load_datasets(path)
#' ```
#'
#' @description
#' `reg <- load_datasets()` reads the registry from [registry_path()] and
#' validates every entry. Problems in all aliases are collected and
#' reported together in one error.
#'
#' `reg <- load_datasets(path)` reads a registry from another YAML file,
#' e.g. a personal list of datasets.
#'
#' @param path Path to a `datasets.yml` file.
#'
#' @return A named list of `dd_dataset` objects, one per alias. Each object is
#'   the YAML entry plus the field `alias`, with `catalog$type` filled in from
#'   `source` when missing.
#' @export
#' @examples
#' reg <- load_datasets()
#' names(reg)
#' # Pass the loaded registry on to avoid re-reading the file.
#' chl <- get_dataset("ERDDAP_MODIS_AQUA_CHL_8D", registry = reg)
#' chl$dataset_id
load_datasets <- function(path = registry_path()) {
  if (!rlang::is_string(path)) {
    cli::cli_abort("{.arg path} must be a single string.")
  }
  if (!file.exists(path)) {
    cli::cli_abort("Registry file {.path {path}} does not exist.")
  }
  raw <- tryCatch(
    yaml::read_yaml(path),
    error = function(e) {
      cli::cli_abort(
        c("Could not read registry {.path {path}}.", "x" = conditionMessage(e)),
        call = NULL
      )
    }
  )
  if (is.null(raw)) raw <- list()
  if (!is.list(raw) || (length(raw) > 0 && is.null(names(raw)))) {
    cli::cli_abort(
      "Registry {.path {path}} must be a mapping of alias -> dataset entry."
    )
  }

  problems <- character()
  for (alias in names(raw)) {
    problems <- c(problems, validate_dataset(alias, raw[[alias]]))
  }
  problems <- c(problems, check_renamed_from(raw))
  if (length(problems) > 0) {
    cli::cli_abort(c(
      "Invalid dataset registry {.path {path}}:",
      rlang::set_names(cli_escape(problems), rep("x", length(problems)))
    ))
  }

  out <- lapply(names(raw), function(alias) new_dataset(alias, raw[[alias]]))
  rlang::set_names(out, names(raw))
}

#' Get one dataset entry by alias
#'
#' @section Syntax:
#' ```
#' ds <- get_dataset(alias)
#' ds <- get_dataset(alias, registry)
#' ```
#'
#' @description
#' `ds <- get_dataset(alias)` returns the registry entry for `alias` from
#' the configured registry.
#'
#' `ds <- get_dataset(alias, registry)` looks it up in a registry already
#' loaded with [load_datasets()].
#'
#' An unknown alias gives an error listing the known aliases.
#'
#' @param alias Dataset alias, e.g. `"ERDDAP_MODIS_AQUA_CHL_8D"`.
#' @param registry A registry from [load_datasets()].
#'
#' @return A `dd_dataset` object.
#' @export
#' @examples
#' ds <- get_dataset("ERDDAP_MODIS_AQUA_CHL_8D")
#' ds
#' # Fields used to build requests:
#' ds$url
#' ds$variables
get_dataset <- function(alias, registry = load_datasets()) {
  if (!rlang::is_string(alias)) {
    cli::cli_abort("{.arg alias} must be a single string.")
  }
  if (!alias %in% names(registry)) {
    new_name <- renamed_alias(alias, registry)
    if (!is.na(new_name)) {
      cli::cli_abort(c(
        "Dataset alias {.val {alias}} was renamed to {.val {new_name}}.",
        "i" = "Use {.code \"{new_name}\"}. To keep the downloaded data, \\
               rename the cache folder {.file {alias}} to \\
               {.file {new_name}} (see {.fun cache_dir})."
      ))
    }
    if (alias %in% names(removed_aliases)) {
      cli::cli_abort(c(
        "Dataset alias {.val {alias}} was removed from the registry.",
        "i" = removed_aliases[[alias]]
      ))
    }
    cli::cli_abort(c(
      "Unknown dataset alias {.val {alias}}.",
      "i" = "Known aliases: {.val {names(registry)}}."
    ))
  }
  registry[[alias]]
}

# Aliases removed from the registry, with the reason and what to use
# instead; get_dataset() names them in its error.
nsidc_removed <- paste(
  "The NSIDC sea ice CDR v4 daily dataset is no longer on the CoastWatch",
  "ERDDAP server; alias removed from satjoin on 2026-12-15. Daily sea ice",
  "concentration: \"UB_AMSR_ASI_SIC_1D\", \"COPERN_ARC_SIC_MY_1D\" or",
  "\"COPERN_ARC_SIC_NRT_1D\"."
)
removed_aliases <- c(
  ERDDAP_NSIDC_CDR_SIC_1D = nsidc_removed,
  NSIDC_ICE = nsidc_removed
)

# New alias of a renamed one (registry field `renamed_from`), or NA.
renamed_alias <- function(alias, registry) {
  for (a in names(registry)) {
    if (alias %in% registry[[a]][["renamed_from"]]) return(a)
  }
  NA_character_
}

# Problems with `renamed_from` across the registry: old names must be
# valid aliases, not in use as aliases and listed only once.
check_renamed_from <- function(raw) {
  p <- character()
  old <- character()
  for (a in names(raw)) {
    rf <- raw[[a]][["renamed_from"]]
    if (is.null(rf)) next
    if (!is.character(rf) || anyNA(rf) ||
        !all(vapply(rf, is_valid_alias, logical(1)))) {
      p <- c(p, paste0(a, ": `renamed_from` must be a list of old aliases"))
      next
    }
    clash <- intersect(rf, names(raw))
    if (length(clash) > 0) {
      p <- c(p, paste0(a, ": `renamed_from` name '", clash[1],
                       "' is still an alias"))
    }
    old <- c(old, rf)
  }
  dup <- unique(old[duplicated(old)])
  if (length(dup) > 0) {
    p <- c(p, paste0("`renamed_from` name '", dup[1],
                     "' is listed for more than one alias"))
  }
  p
}

#' List datasets in the registry
#'
#' @section Syntax:
#' ```
#' tab <- list_datasets()
#' tab <- list_datasets(registry)
#' ```
#'
#' @description
#' `tab <- list_datasets()` returns a table of all aliases in the
#' configured registry.
#'
#' `tab <- list_datasets(registry)` lists a registry already loaded with
#' [load_datasets()].
#'
#' @inheritParams get_dataset
#'
#' @return A data frame with one row per alias and columns `alias`, `source`,
#'   `dataset_id`, `variables` (comma-separated), `description` and
#'   `recommended` (suggested [add_remote()] arguments as R code; reasons in
#'   `vignette("matching-windows")`).
#' @export
#' @examples
#' tab <- list_datasets()
#' tab[, c("alias", "source")]
#' # All ERDDAP datasets:
#' tab$alias[tab$source == "erddap"]
#' # Suggested window and method of each alias:
#' tab[, c("alias", "recommended")]
list_datasets <- function(registry = load_datasets()) {
  field <- function(name) {
    vapply(registry, function(d) {
      v <- d[[name]]
      if (is.null(v)) NA_character_ else paste(v, collapse = ", ")
    }, character(1), USE.NAMES = FALSE)
  }
  data.frame(
    alias = names(registry) %||% character(),
    source = field("source"),
    dataset_id = field("dataset_id"),
    variables = field("variables"),
    description = field("description"),
    recommended = field("recommended"),
    stringsAsFactors = FALSE
  )
}

#' @export
print.dd_dataset <- function(x, ...) {
  alias <- x[["alias"]]
  src <- x[["source"]]
  desc <- x[["description"]]
  vars <- x[["variables"]]
  id <- if (is.null(x[["dataset_id"]])) "" else paste0(": ", x[["dataset_id"]])
  cli::cli_text("{.strong {alias}} ({src}{id})")
  if (!is.null(desc)) cli::cli_text("{desc}")
  cli::cli_text("Variables: {.val {vars}}")
  rec <- x[["recommended"]]
  if (!is.null(rec)) {
    cli::cli_text("Recommended: {.code {rec}} \\
                   (see {.code vignette(\"matching-windows\")})")
  }
  invisible(x)
}

new_dataset <- function(alias, entry) {
  entry[["alias"]] <- alias
  if (is.null(entry[["catalog"]])) entry[["catalog"]] <- list()
  if (is.null(entry[["catalog"]][["type"]])) {
    entry[["catalog"]][["type"]] <- entry[["source"]]
  }
  structure(entry, class = "dd_dataset")
}

# Returns a character vector of problems (empty if the entry is valid).
validate_dataset <- function(alias, entry) {
  p <- character()
  add <- function(msg) p <<- c(p, paste0(alias, ": ", msg))

  if (!is_valid_alias(alias)) {
    add("alias must be UPPER_CASE_WITH_UNDERSCORES (pattern ^[A-Z][A-Z0-9_]*$)")
  }
  if (!is.list(entry) || is.null(names(entry))) {
    add("entry must be a mapping of fields")
    return(p)
  }

  src <- entry[["source"]]
  if (!rlang::is_string(src)) {
    add("`source` is required")
  } else if (!src %in% dd_sources) {
    add(paste0("unknown `source` '", src, "'; expected one of ",
               paste(dd_sources, collapse = ", ")))
  }

  vars <- entry[["variables"]]
  if (!is.character(vars) || length(vars) == 0 ||
      anyNA(vars) || !all(nzchar(vars))) {
    add("`variables` must be a non-empty list of names")
  }

  dims <- entry[["dims"]]
  if (!is.list(dims) || is.null(names(dims))) {
    add("`dims` is required (mapping of axis -> dataset axis name)")
  } else {
    has_geo <- all(c("lat", "lon") %in% names(dims))
    has_xy <- all(c("x", "y") %in% names(dims))
    if (!has_geo && !has_xy) add("`dims` must contain lat + lon or x + y")
    if (!"time" %in% names(dims)) add("`dims` must contain time")
    known <- c("lat", "lon", "x", "y", "time", "depth")
    extra <- setdiff(names(dims), known)
    if (length(extra) > 0) {
      add(paste0("unknown `dims` axis: ", paste(extra, collapse = ", ")))
    }
    if (any(extra %in% c("TRUE", "FALSE"))) {
      add("write axis keys y/n in quotes (\"y\"): YAML reads bare y as TRUE")
    }
    bad <- !vapply(dims, rlang::is_string, logical(1))
    if (any(bad)) add("every `dims` value must be a single axis name")
    if (has_xy && !has_geo && !rlang::is_string(entry[["crs"]])) {
      add("`crs` is required for projected grids (dims x + y)")
    }
  }

  if (rlang::is_string(src)) {
    needs_id <- src %in% c("erddap", "copernicus", "cmr")
    if (needs_id && !rlang::is_string(entry[["dataset_id"]])) {
      add(paste0("`dataset_id` is required for source '", src, "'"))
    }
    if (src == "copernicus" && !rlang::is_string(entry[["product"]])) {
      add("`product` is required for source 'copernicus'")
    }
    if (src == "erddap" && !rlang::is_string(entry[["url"]])) {
      add("`url` is required for source 'erddap'")
    }
    if (src == "local" && !rlang::is_string(entry[["path"]])) {
      add("`path` is required for source 'local'")
    }
  }

  rec <- entry[["recommended"]]
  if (!is.null(rec)) {
    parsed <- if (rlang::is_string(rec)) {
      tryCatch(str2lang(paste0("f(", rec, ")")), error = function(e) NULL)
    }
    if (is.null(parsed)) {
      add("`recommended` must be one string of add_remote() arguments")
    } else if (length(parsed) > 1 &&
               (is.null(names(parsed)) || any(names(parsed)[-1] == ""))) {
      add("`recommended` arguments must be named (method = ...)")
    }
  }

  catalog <- entry[["catalog"]]
  cat_type <- if (is.list(catalog)) catalog[["type"]] else NULL
  if (!is.null(catalog) && !is.list(catalog)) {
    add("`catalog` must be a mapping, e.g. {type: cmr}")
  } else if (!is.null(cat_type) &&
             (!rlang::is_string(cat_type) || !cat_type %in% dd_catalog_types)) {
    add(paste0("unknown `catalog.type`; expected one of ",
               paste(dd_catalog_types, collapse = ", ")))
  }

  if (rlang::is_string(src) && src == "download" &&
      !(rlang::is_string(cat_type) && cat_type %in% c("url_template",
                                                      "listing"))) {
    add("source 'download' needs `catalog.type` url_template or listing")
  }
  if (identical(cat_type, "cmr") &&
      !(rlang::is_string(catalog[["version"]]) &&
        nzchar(catalog[["version"]]))) {
    # Without a version CMR mixes processing versions of the collection.
    add("catalog type cmr needs `catalog.version` (the collection version)")
  }
  if (rlang::is_string(cat_type) && cat_type %in% c("url_template",
                                                    "listing")) {
    for (msg in validate_templates(catalog)) add(msg)
    if (cat_type == "url_template" && is.null(entry[["period"]])) {
      add("`period` is required for catalog type url_template")
    }
  }

  stamp <- if (is.list(catalog)) catalog[["stamp"]] else NULL
  if (!is.null(stamp) &&
      !(rlang::is_string(stamp) && stamp %in% c("start", "center", "day"))) {
    add("`catalog.stamp` must be start, center or day")
  }

  xu <- entry[["xy_units"]]
  if (!is.null(xu) && !(rlang::is_string(xu) && xu %in% c("m", "km"))) {
    add("`xy_units` must be m or km")
  }

  lr <- entry[["lon_range"]]
  if (!is.null(lr) && !(is.numeric(lr) && length(lr) == 2 &&
                        (identical(as.numeric(lr), c(-180, 180)) ||
                         identical(as.numeric(lr), c(0, 360))))) {
    add("`lon_range` must be [-180, 180] or [0, 360]")
  }

  period <- entry[["period"]]
  if (!is.null(period)) {
    msg <- tryCatch({
      parse_period(period)
      NULL
    }, error = function(e) {
      "`period` must look like '1 day', '8 days' or '1 month'"
    })
    if (!is.null(msg)) add(msg)
  }

  tol <- entry[["default_tolerance"]]
  if (!is.null(tol)) {
    if (!is.list(tol) || is.null(names(tol))) {
      add("`default_tolerance` must be a mapping of axis -> tolerance")
    } else {
      if (is.list(dims) && !is.null(names(dims))) {
        extra_tol <- setdiff(names(tol), c(names(dims), "km"))
        if ("km" %in% names(tol) &&
            any(c("lat", "lon", "x", "y") %in% names(tol))) {
          add("`default_tolerance` cannot give both `km` and lat/lon (x/y)")
        }
        if (length(extra_tol) > 0) {
          add(paste0("`default_tolerance` has axes not in `dims`: ",
                     paste(extra_tol, collapse = ", ")))
        }
      }
      for (ax in names(tol)) {
        val <- tol[[ax]]
        ok <- if (identical(ax, "time")) {
          tryCatch({
            parse_duration(val)
            TRUE
          }, error = function(e) FALSE)
        } else {
          is.numeric(val) && length(val) == 1 && !is.na(val) && val >= 0
        }
        if (!ok) {
          add(paste0("`default_tolerance.", ax, "` must be ",
                     if (identical(ax, "time")) "a duration like '4 days'"
                     else "a non-negative number"))
        }
      }
    }
  }

  vr <- entry[["valid_range"]]
  range_ok <- function(r) {
    is.numeric(r) && length(r) == 2 && !anyNA(r) && r[1] < r[2]
  }
  if (is.list(vr) && !is.null(names(vr))) {
    for (v in names(vr)) {
      if (is.character(vars) && !v %in% vars) {
        add(paste0("`valid_range` names unknown variable '", v, "'"))
      }
      if (!range_ok(vr[[v]])) {
        add(paste0("`valid_range.", v, "` must be [min, max] with min < max"))
      }
    }
  } else if (!is.null(vr) && !range_ok(vr)) {
    add(paste0("`valid_range` must be [min, max] with min < max, or ",
               "{variable: [min, max]}"))
  }

  uc <- entry[["units_convert"]]
  if (!is.null(uc)) {
    if (!is.list(uc) || is.null(names(uc))) {
      add("`units_convert` must be a mapping of variable -> conversion")
    } else {
      for (v in names(uc)) {
        if (is.character(vars) && !v %in% vars) {
          add(paste0("`units_convert` names unknown variable '", v, "'"))
        }
        if (!rlang::is_string(uc[[v]]) ||
            !uc[[v]] %in% names(dd_unit_conversions)) {
          add(paste0("`units_convert.", v, "` must be one of ",
                     paste(names(dd_unit_conversions), collapse = ", ")))
        }
      }
    }
  }

  qa <- entry[["quality"]]
  if (!is.null(qa)) {
    if (!is.list(qa) || is.null(names(qa))) {
      add("`quality` must be a mapping of variable -> {flag, max}")
    } else {
      for (v in names(qa)) {
        if (is.character(vars) && !v %in% vars) {
          add(paste0("`quality` names unknown variable '", v, "'"))
        }
        q <- qa[[v]]
        if (!is.list(q) || !rlang::is_string(q[["flag"]]) ||
            !is_number(q[["max"]])) {
          add(paste0("`quality.", v, "` must be {flag: <variable>, ",
                     "max: <number>}"))
        }
      }
    }
  }

  p
}

is_number <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x)

# Problems of the `templates` (or `url` + `from` + `to`) and `months` of a
# url_template / listing catalog.
validate_templates <- function(catalog) {
  p <- character()
  tps <- catalog[["templates"]]
  if (is.null(tps)) {
    tps <- list(list(url = catalog[["url"]], from = catalog[["from"]],
                     to = catalog[["to"]]))
  } else if (!is.list(tps) || !is.null(names(tps)) || length(tps) == 0) {
    return("`catalog.templates` must be a list of {url, from, to}")
  }
  is_date <- function(x) {
    rlang::is_scalar_atomic(x) && !is.na(x) &&
      grepl("^\\d{4}-\\d{2}-\\d{2}$", as.character(x)) &&
      !is.na(as.Date(as.character(x), optional = TRUE))
  }
  for (i in seq_along(tps)) {
    tp <- tps[[i]]
    where <- if (length(tps) > 1) paste0("`catalog.templates[", i, "]`") else
      "`catalog`"
    if (!is.list(tp) || !rlang::is_string(tp[["url"]])) {
      p <- c(p, paste0(where, " needs `url` (a URL template)"))
      next
    }
    tok <- template_tokens(tp[["url"]])
    if (any(!startsWith(tok, "{%"))) {
      p <- c(p, paste0(where, ": placeholders must be strftime formats in ",
                       "braces, e.g. {%Y%m%d}"))
    }
    if (!is_date(tp[["from"]])) {
      p <- c(p, paste0(where, " needs `from` as YYYY-MM-DD"))
    } else if (!is.null(tp[["to"]]) &&
               (!is_date(tp[["to"]]) ||
                as.Date(as.character(tp[["to"]])) <
                as.Date(as.character(tp[["from"]])))) {
      p <- c(p, paste0(where, ": `to` must be a date (YYYY-MM-DD) not ",
                       "before `from`"))
    }
  }
  m <- catalog[["months"]]
  if (!is.null(m) && !(is.numeric(m) && length(m) > 0 && !anyNA(m) &&
                       all(m %in% 1:12))) {
    p <- c(p, "`catalog.months` must be month numbers 1-12")
  }
  p
}
