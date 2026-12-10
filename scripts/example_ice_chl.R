# Example: add sea ice concentration and chlorophyll-a to a station table.
#
# 1. Install the package once (the repository is private for now, so a
#    GitHub token is needed: GITHUB_PAT in ~/.Renviron or
#    gitcreds::gitcreds_set()).
# 2. Set an existing local cache folder below.
# 3. Run the script. The first run downloads data; later runs use the cache.

# install.packages("remotes")
# remotes::install_github("AlexRyabov/satjoin")

library(satjoin)

# Cache folder: must exist, should not be in Nextcloud/OneDrive/Dropbox.
options(satjoin.cache = file.path(Sys.getenv("USERPROFILE"), "Documents/satjoin_cache"))  # Windows
# options(satjoin.cache = "~/satjoin_cache")                                              # macOS/Linux

# Station table: date, latitude, longitude. Replace with your own file, e.g.
# meta <- read_metadata("my_stations.xlsx")
meta <- data.frame(
  station   = c("A", "B", "C"),
  Latitude  = c(78.83, 79.00, 79.73),
  Longitude = c(-1.98, 4.33, 4.50),
  date      = as.Date(c("2018-07-01", "2018-07-04", "2018-07-08"))
)

by <- c(lat = "Latitude", lon = "Longitude", time = "date")

# Optional: see which time steps would be downloaded, without downloading.
# plan <- add_data(meta, "ERDDAP_OCCCI_CHL_8D", by = by, dry_run = TRUE)

meta <- meta |>
  # Sea ice concentration (NOAA/NSIDC CDR, daily, 25 km, fraction 0-1),
  # nearest cell and day.
  add_data("ERDDAP_NSIDC_CDR_SIC_1D", by = by,
           names = "ice_conc") |>
  # Chlorophyll-a (ESA OC-CCI, 8-day, 4 km), mean over +-0.1 deg lat,
  # +-0.3 deg lon and +-4 days around each station.
  add_data("ERDDAP_OCCCI_CHL_8D", by = by,
           tolerance = list(lat = 0.1, lon = 0.3, time = "4 days"),
           method = "mean", stats = TRUE, names = "chl")

print(meta)

# Which satellite file and cell gave each value, and how far it is.
m <- get_match(meta, "ERDDAP_OCCCI_CHL_8D")
check_match(m)

write.csv(meta, "stations_ice_chl.csv", row.names = FALSE)
