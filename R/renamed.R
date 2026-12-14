# Functions that were renamed. They stop with an error naming the new
# function, so old scripts fail clearly instead of silently.

#' Renamed: use add_remote()
#'
#' @section Syntax:
#' ```
#' add_data(...)
#' ```
#'
#' @description
#' `add_data(...)` stops with an error: the function was renamed to
#' [add_remote()] (satellite and model data) on 2026-12-14, next to
#' [add_insitu()] (values from another table). The arguments are the same;
#' replace `add_data(` by `add_remote(` in your scripts.
#'
#' @param ... Ignored.
#' @return Nothing; always an error.
#' @seealso [add_remote()], [add_insitu()]
#' @keywords internal
#' @export
#' @examples
#' # The old name gives an error that names the new one:
#' msg <- tryCatch(add_data(), error = conditionMessage)
#' msg
add_data <- function(...) {
  cli::cli_abort(c(
    "{.fn add_data} was renamed to {.fn add_remote}.",
    "i" = "Replace {.code add_data(} by {.code add_remote(} in your \\
           script; the arguments are the same.",
    "i" = "Values from another table: {.fn add_insitu}."
  ))
}
