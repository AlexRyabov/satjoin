#' Cache directory for downloaded data
#'
#' @section Syntax:
#' ```
#' path <- cache_dir()
#' path <- cache_dir(alias)
#' path <- cache_dir(alias, create = TRUE)
#' ```
#'
#' @description
#' `path <- cache_dir()` returns the root directory where downloaded
#' satellite files and catalogs are cached. The root is, in order of
#' priority:
#' 1. the option `satjoin.cache`, usually set at the top of the
#'    script that downloads the data:
#'    `options(satjoin.cache = "C:/data/satjoin_cache")`;
#' 2. the environment variable `SATJOIN_CACHE` (e.g. set in the user
#'    `~/.Renviron` of each computer).
#'
#' There is no default: if neither is set, or the folder does not exist,
#' `cache_dir()` stops with an error. The package never creates the root
#' folder itself, so a path of another computer or a typo is not silently
#' turned into a new folder. Choose an existing local folder; a folder
#' synchronised with a cloud (Nextcloud, OneDrive, Dropbox, Google Drive,
#' iCloud) gives a warning, because cached files can take several GB.
#'
#' `path <- cache_dir(alias)` returns the per-dataset subdirectory
#' `<root>/<alias>` without creating it.
#'
#' `path <- cache_dir(alias, create = TRUE)` also creates the per-dataset
#' subdirectory if it does not exist (the root must exist).
#'
#' @param alias Optional dataset alias (`UPPER_CASE_WITH_UNDERSCORES`).
#' @param create If `TRUE`, create the per-dataset directory when it does
#'   not exist.
#'
#' @return A path (character string).
#' @export
#' @examples
#' # Use a temporary cache for this session and list what is cached.
#' old <- options(satjoin.cache = tempdir())
#' chl_dir <- cache_dir("ERDDAP_MODIS_AQUA_CHL_8D", create = TRUE)
#' dir.exists(chl_dir)
#' list.files(chl_dir)
#' options(old)
cache_dir <- function(alias = NULL, create = FALSE) {
  if (!rlang::is_bool(create)) {
    cli::cli_abort("{.arg create} must be {.code TRUE} or {.code FALSE}.")
  }
  root <- cache_root()
  path <- root
  if (!is.null(alias)) {
    check_alias(alias)
    path <- file.path(root, alias)
  }

  if (create && !dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(path)) {
      cli::cli_abort("Could not create cache directory {.path {path}}.")
    }
  }
  path
}

# The package was called dataDownloader until 2026-12-09. Its old options
# (dataDownloader.cache, .config, ...) stop with an error naming the new
# ones, so a script that still sets them does not silently use other
# settings. The old environment variable is checked only where it would
# have been used (no satjoin.cache option and no SATJOIN_CACHE).
check_old_settings <- function(env_var = FALSE, call = rlang::caller_env()) {
  old <- grep("^dataDownloader\\.", names(options()), value = TRUE)
  new <- sub("^dataDownloader\\.", "satjoin.", old)
  if (env_var && nzchar(Sys.getenv("DATADOWNLOADER_CACHE", unset = ""))) {
    old <- c(old, "DATADOWNLOADER_CACHE")
    new <- c(new, "SATJOIN_CACHE")
  }
  if (length(old) > 0) {
    cli::cli_abort(c(
      "The package {.pkg dataDownloader} was renamed to {.pkg satjoin}.",
      "x" = "Old setting{?s} still set: {.code {old}}.",
      "i" = "Use {.code {new}} instead (same values)."
    ), call = call)
  }
  invisible(NULL)
}

# Root of the cache: option, then environment variable; must exist.
cache_root <- function(call = rlang::caller_env()) {
  root <- getOption("satjoin.cache", default = NULL)
  check_old_settings(
    env_var = is.null(root) && !nzchar(Sys.getenv("SATJOIN_CACHE", unset = "")),
    call = call
  )
  from <- "the option {.code satjoin.cache}"
  if (is.null(root)) {
    env <- Sys.getenv("SATJOIN_CACHE", unset = "")
    if (nzchar(env)) {
      root <- env
      from <- "the environment variable {.envvar SATJOIN_CACHE}"
    }
  }
  how <- c(
    "i" = paste(
      "Set an existing local folder (preferably not in a cloud-synced",
      "folder such as Nextcloud or OneDrive) at the top of your script:"
    ),
    " " = '{.code options(satjoin.cache = "C:/data/dd_cache")}',
    "i" = paste(
      "Or set {.envvar SATJOIN_CACHE} in the {.file ~/.Renviron}",
      "of this computer."
    )
  )
  if (is.null(root)) {
    cli::cli_abort(c("No cache folder is set.", how), call = call)
  }
  if (!rlang::is_string(root) || !nzchar(root)) {
    cli::cli_abort(c(
      "Option {.code satjoin.cache} must be a single non-empty string.",
      "x" = "Got {.obj_type_friendly {root}}."
    ), call = call)
  }
  if (!dir.exists(root)) {
    cli::cli_abort(c(
      "The cache folder {.path {root}} does not exist.",
      "i" = paste0("It is set by ", from, "."),
      "i" = paste(
        "Point the cache to an existing folder, preferably a local one",
        "(not Nextcloud, OneDrive or another cloud-synced folder)."
      ),
      "i" = "The package does not create this folder itself."
    ), call = call)
  }
  if (is_cloud_path(root)) {
    cli::cli_warn(c(
      "The cache folder {.path {root}} looks like a cloud-synced folder.",
      "i" = paste(
        "Downloaded files can take several GB; a local folder outside",
        "Nextcloud/OneDrive is better."
      )
    ), .frequency = "once", .frequency_id = paste0("dd_cloud_cache_", root))
  }
  root
}

is_cloud_path <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  grepl("nextcloud|onedrive|dropbox|google ?drive|icloud", path,
        ignore.case = TRUE)
}

#' Clear cached data of a dataset
#'
#' @section Syntax:
#' ```
#' clear_cache(alias)
#' clear_cache(alias, what = "files")
#' ```
#'
#' @description
#' `clear_cache(alias)` deletes everything cached for `alias`: the list of
#' time steps (`catalog.rds`, `listing.rds`), provider metadata and
#' downloaded files.
#'
#' `clear_cache(alias, what = "files")` deletes only the downloaded subsets
#' (they are keyed by the exact request, so a slightly different set of
#' points downloads a new subset and old ones stay until cleared);
#' `what = "catalog"` deletes only the time-step list and provider metadata.
#'
#' Local datasets keep no cache; their files are never touched.
#'
#' Datasets with `source: download` (e.g. `UB_AMSR_ASI_SIC_1D`) cache whole files,
#' not subsets, so that other regions can reuse them. Years of daily files
#' can take gigabytes; clear them with `what = "files"` when done.
#'
#' @param alias Dataset alias.
#' @param what `"all"`, `"files"` or `"catalog"`.
#' @return The deleted paths, invisibly.
#' @export
#' @examples
#' op <- options(satjoin.cache = tempdir())
#' removed <- clear_cache("ERDDAP_MUR_SST_1D", what = "files")
#' length(removed)
#' options(op)
clear_cache <- function(alias, what = c("all", "files", "catalog")) {
  what <- rlang::arg_match(what)
  forget_zarr_session()
  dir <- cache_dir(alias)
  if (!dir.exists(dir)) return(invisible(character()))
  paths <- character()
  if (what %in% c("all", "files")) {
    paths <- c(paths, list.files(file.path(dir, "files"), full.names = TRUE))
  }
  if (what %in% c("all", "catalog")) {
    paths <- c(paths, file.path(dir, c("catalog.rds", "erddap_info.rds",
                                       "listing.rds")))
  }
  paths <- paths[file.exists(paths)]
  unlink(paths)
  if (length(paths) > 0) {
    n <- length(paths)
    cli::cli_inform("Deleted {n} cached file{?s} of {.val {alias}}.")
  }
  invisible(paths)
}
