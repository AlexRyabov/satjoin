# Write a registry YAML to a temp file and return its path.
local_registry <- function(text, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".yml", .local_envir = env)
  writeLines(text, path)
  path
}

valid_entry <- "
SST_TEST:
  source: erddap
  url: https://example.org/erddap/
  dataset_id: abc
  variables: [sst]
  dims: {lat: latitude, lon: longitude, time: time}
"
