# HTTP helpers shared by the network sources (httr2).

# A request with the package user agent, a timeout (option
# satjoin.timeout, seconds) and retries on transient failures.
dd_request <- function(url) {
  req <- httr2::request(url)
  req <- httr2::req_user_agent(req, "satjoin (R package)")
  req <- httr2::req_timeout(req, getOption("satjoin.timeout", 300))
  httr2::req_retry(req, max_tries = getOption("satjoin.tries", 3),
                   is_transient = function(resp) {
                     httr2::resp_status(resp) %in% c(429, 500, 502, 503, 504)
                   })
}

# GET `url` and return the body as text. Failures raise an error of class
# `dd_http_error` (with `fetch = TRUE` also `dd_fetch_error`, so that
# extract_values() records the step as "fetch_error"); a file that does not
# exist on the server adds class `dd_missing_file` (status "no_file").
http_text <- function(url, fetch = FALSE, req = dd_request(url)) {
  resp <- perform_request(req, url, fetch)
  httr2::resp_body_string(resp)
}

# Download `url` to `dest` (written to dest.tmp first, then renamed, so an
# interrupted download never leaves a broken file in the cache).
http_download <- function(url, dest, fetch = TRUE) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(dest, ".tmp")
  on.exit(unlink(tmp), add = TRUE)
  perform_request(dd_request(url), url, fetch, path = tmp)
  if (!isTRUE(file.rename(tmp, dest))) {
    if (!file.copy(tmp, dest, overwrite = TRUE)) {
      cli::cli_abort("Could not write {.path {dest}}.")
    }
  }
  invisible(dest)
}

perform_request <- function(req, url, fetch, path = NULL) {
  resp <- tryCatch(
    httr2::req_perform(req, path = path),
    error = function(e) {
      status <- if (inherits(e, "httr2_http")) {
        paste0("HTTP ", e$status %||% "error")
      } else {
        "request failed"
      }
      detail <- http_error_detail(e)
      missing <- is_missing_file(e)
      cli::cli_abort(
        c(if (missing) "File not found on the server ({status})." else
            "Download from the provider failed ({status}).",
          "i" = "URL: {.url {url}}",
          "x" = cli_escape(detail)),
        class = c(if (missing) "dd_missing_file", "dd_http_error",
                  if (fetch) "dd_fetch_error"),
        call = NULL
      )
    }
  )
  # Mocked responses (tests) do not write `path`: httr2 mocks keep the body
  # in memory, httptest2 replays point to the recorded file.
  if (!is.null(path) && !file.exists(path)) {
    if (inherits(resp$body, "httr2_path")) {
      file.copy(unclass(resp$body), path)
    } else if (is.raw(resp$body)) {
      writeBin(resp$body, path)
    }
  }
  resp
}

# Error text of a failed request; ERDDAP puts its reason in the body.
http_error_detail <- function(e) {
  body <- tryCatch(httr2::resp_body_string(e$resp), error = function(x) "")
  msg <- conditionMessage(e)
  if (nzchar(body)) {
    body <- gsub("<[^>]+>", " ", body)
    body <- gsub("\\s+", " ", trimws(body))
    msg <- paste(msg, substr(body, 1, 300))
  }
  msg
}

# Whether a failed request means "no such file" rather than a failure of
# the server or the network: HTTP 404/410, or curl's "remote file not
# found" / "file does not exist" / "denied to change to the directory" for
# FTP (code 550; checked against a local FTP server).
is_missing_file <- function(e) {
  if (inherits(e, "httr2_http")) {
    return(isTRUE((e$status %||% 0) %in% c(404, 410)))
  }
  msg <- paste(conditionMessage(e),
               if (!is.null(e$parent)) conditionMessage(e$parent))
  grepl(paste0("Remote file not found|file does not exist|",
               "denied you to change|\\b550\\b"), msg)
}
