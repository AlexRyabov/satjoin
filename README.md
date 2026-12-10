# satjoin

`satjoin` adds satellite and model data (sea surface temperature,
chlorophyll, sea ice, light, ...) to a table of sampling points with a date,
latitude, longitude and optional depth. You pick a dataset by a short alias;
the package finds the matching time steps, downloads only the region it
needs, caches it, and returns your table with new columns.

Status: early development. The interface may still change.

## Installation

```r
# install.packages("remotes")
remotes::install_github("AlexRyabov/satjoin", upgrade = "never")
```

## Cache folder. IMPORTANT! 

Downloaded data are cached in a local folder that you choose and create before running the script!!. If no cache is set or the folder does not
exist, the package STOPS with an error and does not create the folder itself.
Set it at the top of every script that downloads data. 
The folder must already exist and
should not be in a synced cloud folder (Nextcloud, OneDrive, Dropbox): the
cache can grow to several GB. Here few examples:

```r
# Windows
options(satjoin.cache = file.path(Sys.getenv("USERPROFILE"), "Documents/satjoin_cache"))  # macOS/Linux: options(satjoin.cache = "~/satjoin_cache")
# a folder next to your sources 
# options(satjoin.cache = file.path("../satjoin_cache"))  ```

As a fallback you can set the environment variable `SATJOIN_CACHE` in
`~/.Renviron`. 

## Quick start

```r
library(satjoin)
options(satjoin.cache = "C:/data/satjoin_cache")   # an existing local folder!!

meta <- read_metadata("samples_fram.xlsx")              # your data, which should include date, Latitude, Longitude 

meta <- meta |>
  add_data("UB_AMSR_ASI_SIC_1D",              # sea ice concentration
           by = c(lat = "Latitude", lon = "Longitude", time = "date")) |>
  add_data("ERDDAP_OCCCI_CHL_8D",                  # chlorophyll-a
           by = c(lat = "Latitude", lon = "Longitude", time = "date"),
           tolerance = list(lat = 0.1, lon = 0.3, time = "4 days"),
           method = "mean")
```

Each call returns the input table with the same rows in the same order and new
columns named `{alias}_{variable}` (change them with `names = ...`). Points
without data get `NA`, not an error.

Main arguments of `add_data()`:

- `by`: which columns of your table hold latitude, longitude, time and depth.
- `tolerance`: half-width of the search window on each axis (degrees, days
  as `"5 days"`, depth in m). Defaults come from the dataset registry.
- `method`: `"closest"`, `"mean"` or `"median"` over the window.
- `fallback = TRUE`: with `closest`, use the next time step if the nearest
  one is empty (clouds, ice).
- `dry_run = TRUE`: only show which files would be downloaded.

## Datasets

List the available aliases with `list_datasets()`. Alias names follow the
scheme SERVER_SATELLITE_VARIABLE_PERIOD.

| Alias | Data |
|---|---|
| `ERDDAP_MUR_SST_1D` | MUR sea surface temperature, daily, 0.01° |
| `ERDDAP_MODIS_AQUA_CHL_8D` | MODIS Aqua chlorophyll-a, 8-day, 4 km |
| `ERDDAP_OCCCI_CHL_8D` | ESA OC-CCI chlorophyll-a, 8-day, 4 km, 1997 onwards |
| `ERDDAP_MODIS_AQUA_PAR_8D` | MODIS Aqua PAR, 8-day, 4 km |
| `ERDDAP_MODIS_AQUA_KD490_8D` | MODIS Aqua Kd(490), 8-day, 4 km |
| `ERDDAP_OCCCI_KD490_8D` | OC-CCI Kd(490), 8-day, 4 km |
| `ERDDAP_NSIDC_CDR_SIC_1D` | NOAA/NSIDC sea ice concentration CDR, daily, 25 km |
| `UB_AMSR_ASI_SIC_1D` | Uni Bremen ASI sea ice concentration, daily, 6.25 km |
| `AWI_CS2SMOS_SIT_7D` | AWI CryoSat-2/SMOS sea ice thickness, 7-day windows |
| `COPERN_ARC_SIC_NRT_1D` | Copernicus Arctic sea ice concentration, near real time |
| `COPERN_ARC_SIC_MY_1D` | Copernicus Arctic sea ice concentration, multi-year |
| `COPERN_ARC_SST_1D` | Copernicus Arctic sea and ice surface temperature (°C) |
| `COPERN_ARC_CHL_1D` | Copernicus Arctic chlorophyll-a L3, daily, 4 km |
| `COPERN_ARC_BGC_MODEL_MY_1D` | Copernicus Arctic biogeochemistry **model** reanalysis |

Full descriptions (periods, time stamps, coverage) are in
`inst/config/datasets.yml`. No login is needed for any of these sources.

## Checking the match

Every call keeps a match table: which satellite file and grid cell gave each
value, and how far it is from the point in space and time.

```r
m <- get_match(meta, "ERDDAP_OCCCI_CHL_8D")
check_match(m, max_dist_km = 10, max_dt_days = 4)   # summary and warnings
plot_match(m)                                        # map and time offsets
```

## Development

```r
devtools::document()
devtools::test()      # offline tests; online tests need DD_ONLINE_TESTS=true
devtools::check()
```

## License

MIT
