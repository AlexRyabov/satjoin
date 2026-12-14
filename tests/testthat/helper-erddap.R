# A fake ERDDAP server for offline tests. Responses are built from the
# documented ERDDAP formats (info index.csv, griddap .csv0, .nc); they are
# not recordings of a real server. Recorded fixtures follow once the test
# environment can reach ERDDAP (PLAN.md, phase 7).

fake_erddap_info <- function(lat = seq(81.75, 75.25, by = -0.5),
                             lon = seq(-9.75, 9.75, by = 0.5),
                             var = "sst", extra = NULL) {
  dim_row <- function(name, x) {
    sp <- if (length(x) > 1) mean(diff(x)) else 0
    c(sprintf(paste0('dimension,%s,"",double,"nValues=%d, ',
                     'evenlySpaced=true, averageSpacing=%s"'),
              name, length(x), format(sp)),
      sprintf('attribute,%s,actual_range,double,"%s, %s"', name,
              format(min(x)), format(max(x))))
  }
  axes <- c("time", extra, "latitude", "longitude")
  c("Row Type,Variable Name,Attribute Name,Data Type,Value",
    'attribute,NC_GLOBAL,cdm_data_type,String,Grid',
    paste0('dimension,time,"",double,"nValues=3, evenlySpaced=false, ',
           'averageSpacing=8 days"'),
    if (!is.null(extra)) dim_row(extra, 0),
    dim_row("latitude", lat), dim_row("longitude", lon),
    sprintf('variable,%s,"",float,"%s"', var, paste(axes, collapse = ", ")))
}

# Install mocked responses: `nc_path` is the NetCDF returned for every
# subset request. Returns an environment whose `urls` collects the requests.
local_fake_erddap <- function(nc_path, times, info = fake_erddap_info(),
                              fail_nc = FALSE, env = parent.frame()) {
  log <- new.env()
  log$urls <- character()
  httr2::local_mocked_responses(function(req) {
    u <- req$url
    log$urls <- c(log$urls, u)
    if (grepl("/info/", u)) {
      return(httr2::response(200, body = charToRaw(paste(info,
                                                         collapse = "\n"))))
    }
    if (grepl("\\.csv0\\?", u)) {
      return(httr2::response(200, body = charToRaw(paste(times,
                                                         collapse = "\n"))))
    }
    if (fail_nc) {
      return(httr2::response(500, body = charToRaw(
        "Error {\n    code=500;\n    message=\"Internal error\";\n}")))
    }
    httr2::response(200, body = readBin(nc_path, "raw",
                                        file.info(nc_path)$size))
  }, env = env)
  log
}

erddap_test_ds <- function(...) {
  entry <- list(
    source = "erddap", url = "https://erddap.example.org/erddap/",
    dataset_id = "testSST8day", variables = "sst",
    dims = list(lat = "latitude", lon = "longitude", time = "time"),
    period = "8 days"
  )
  new_dataset("ERD_TEST", utils::modifyList(entry, list(...)))
}

# Reference value from the same server: griddap .csv for one point, where
# ERDDAP itself picks the nearest grid node. Compared with add_remote(closest,
# tolerance 0) this checks latitude orientation in the .nc read by terra,
# longitude convention and time stamps.
erddap_point_value <- function(ds, var, stamp, lat, lon) {
  url <- paste0(erddap_base(ds), "griddap/", ds$dataset_id, ".csv?", var,
                "%5B(", stamp, ")%5D%5B(", lat, ")%5D%5B(", lon, ")%5D")
  tab <- utils::read.csv(text = http_text(url), skip = 2, header = FALSE)
  tab[[ncol(tab)]][1]
}

# Same for a projected grid (axes y, x in grid units).
erddap_xy_value <- function(ds, var, stamp, y, x) {
  url <- paste0(erddap_base(ds), "griddap/", ds$dataset_id, ".csv?", var,
                "%5B(", stamp, ")%5D%5B(", y, ")%5D%5B(", x, ")%5D")
  tab <- utils::read.csv(text = http_text(url), skip = 2, header = FALSE)
  tab[[ncol(tab)]][1]
}
