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
remotes::install_github("AlexRyabov/satjoin")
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

# sea ice concentration
meta <- add_remote(meta, "UB_AMSR_ASI_SIC_1D",
                   by = c(lat = "Latitude", lon = "Longitude", time = "date"))

# chlorophyll-a
meta <- add_remote(meta, "ERDDAP_OCCCI_CHL_8D",
                   by = c(lat = "Latitude", lon = "Longitude", time = "date"),
                   tolerance = list(lat = 0.1, lon = 0.3, time = "4 days"),
                   method = "mean")
```

Each call returns the input table with the same rows in the same order and new
columns named `{alias}_{variable}`, or your own names with
`names = c("sst", "ice")` (one per variable in `vars`). Points without data
get `NA`, not an error.

Main arguments of `add_remote()`:

- `by`: which columns of your table hold latitude, longitude, time and depth.
- `tolerance`: half-width of the search window on each axis (degrees, days
  as `"5 days"`, depth in m), or a radius in km instead of degrees:
  `list(km = 10, time = "5 days")`. Defaults come from the dataset registry.
- `method`: `"closest"`, `"mean"` or `"median"` over the window, or
  `"gauss"` with `sigma_km = 10`: a mean weighted by
  `exp(-d^2 / (2 sigma^2))` of the distance to the station, over the cells
  within 3 sigma (time steps and depth levels weigh the same).
  `add_insitu()` has the same option for profiles.
- `fallback = TRUE`: with `closest`, use the next time step if the nearest
  one is empty (clouds, ice).
- `dry_run = TRUE`: only show which files would be downloaded.

Which window and method suit which dataset: `list_datasets()$recommended`
gives a starting point for every alias, and the vignette
`vignette("matching-windows")` explains the choices (install with
`build_vignettes = TRUE` to have it locally).

## Datasets

List the available aliases with `list_datasets()`; `get_dataset("ALIAS")`
shows all settings of one alias. Alias names follow the scheme
SERVER_SATELLITE-OR-PRODUCT_QUANTITY_PERIOD. The links lead to the dataset
pages of the providers (description, coverage, data access).

| Alias | Data | Dataset page |
|---|---|---|
| `ERDDAP_MUR_SST_1D` | MUR sea surface temperature, daily, 0.01° | [ERDDAP jplMURSST41](https://coastwatch.pfeg.noaa.gov/erddap/info/jplMURSST41/index.html) |
| `ERDDAP_MODIS_AQUA_CHL_8D` | MODIS Aqua chlorophyll-a, 8-day, 4 km | [ERDDAP erdMH1chla8day_R202SQ](https://coastwatch.pfeg.noaa.gov/erddap/info/erdMH1chla8day_R202SQ/index.html) |
| `ERDDAP_OCCCI_CHL_8D` | ESA OC-CCI chlorophyll-a, 8-day, 4 km, 1997 onwards | [ERDDAP pmlEsaCCI60OceanColor8Day](https://coastwatch.pfeg.noaa.gov/erddap/info/pmlEsaCCI60OceanColor8Day/index.html), [OC-CCI](https://www.oceancolour.org/) |
| `ERDDAP_MODIS_AQUA_PAR_8D` | MODIS Aqua PAR, 8-day, 4 km | [ERDDAP erdMH1par08day_R2022SQ](https://coastwatch.pfeg.noaa.gov/erddap/info/erdMH1par08day_R2022SQ/index.html) |
| `ERDDAP_MODIS_AQUA_KD490_8D` | MODIS Aqua Kd(490), 8-day, 4 km | [ERDDAP erdMH1kd4908day_R2022SQ](https://coastwatch.pfeg.noaa.gov/erddap/info/erdMH1kd4908day_R2022SQ/index.html) |
| `ERDDAP_OCCCI_KD490_8D` | OC-CCI Kd(490), 8-day, 4 km | [ERDDAP pmlEsaCCI60OceanColor8Day](https://coastwatch.pfeg.noaa.gov/erddap/info/pmlEsaCCI60OceanColor8Day/index.html), [OC-CCI](https://www.oceancolour.org/) |
| `ERDDAP_MODIS_AQUA_KD490_1D` | MODIS Aqua Kd(490), daily, 4 km | [ERDDAP erdMH1kd4901day_R2022SQ](https://coastwatch.pfeg.noaa.gov/erddap/info/erdMH1kd4901day_R2022SQ/index.html) |
| `ERDDAP_OCCCI_KD490_1D` | OC-CCI Kd(490), daily, 4 km | [ERDDAP pmlEsaCCI60OceanColorDaily](https://coastwatch.pfeg.noaa.gov/erddap/info/pmlEsaCCI60OceanColorDaily/index.html), [OC-CCI](https://www.oceancolour.org/) |
| `NASA_MODIS_AQUA_PAR_8D` | MODIS Aqua PAR, 8-day, 4 km (Earthdata Login) | [NASA OB.DAAC MODISA_L3m_PAR](https://cmr.earthdata.nasa.gov/search/concepts/C3380709277-OB_CLOUD.html) |
| `UB_AMSR_ASI_SIC_1D` | Uni Bremen ASI sea ice concentration, daily, 6.25 km | [Uni Bremen ASI AMSR-E/AMSR2](https://seaice.uni-bremen.de/sea-ice-concentration/amsre-amsr2/) |
| `AWI_CS2SMOS_SIT_7D` | AWI CryoSat-2/SMOS sea ice thickness, 7-day windows | [ESA SMOS-CryoSat L4 sea ice thickness](https://earth.esa.int/eogateway/catalog/smos-cryosat-l4-sea-ice-thickness), [AWI data portal](https://data.seaiceportal.de/) |
| `COPERN_ARC_SIC_NRT_1D` | Copernicus Arctic sea ice concentration, near real time | [SEAICE_ARC_PHY_AUTO_L4_MYNRT_011_024](https://data.marine.copernicus.eu/product/SEAICE_ARC_PHY_AUTO_L4_MYNRT_011_024/description) |
| `COPERN_ARC_SIC_MY_1D` | Copernicus Arctic sea ice concentration, multi-year | [SEAICE_ARC_PHY_AUTO_L4_MYNRT_011_024](https://data.marine.copernicus.eu/product/SEAICE_ARC_PHY_AUTO_L4_MYNRT_011_024/description) |
| `COPERN_ARC_SST_1D` | Copernicus Arctic sea and ice surface temperature (°C) | [SEAICE_ARC_PHY_CLIMATE_L4_MY_011_016](https://data.marine.copernicus.eu/product/SEAICE_ARC_PHY_CLIMATE_L4_MY_011_016/description) |
| `COPERN_ARC_CHL_L3_1D` | Copernicus Arctic chlorophyll-a L3, daily, 4 km | [OCEANCOLOUR_ARC_BGC_L3_MY_009_123](https://data.marine.copernicus.eu/product/OCEANCOLOUR_ARC_BGC_L3_MY_009_123/description) |
| `COPERN_ARC_BGC_MODEL_MY_1D` | Copernicus Arctic biogeochemistry **model** reanalysis | [ARCTIC_MULTIYEAR_BGC_002_005](https://data.marine.copernicus.eu/product/ARCTIC_MULTIYEAR_BGC_002_005/description) |

Full descriptions (periods, time stamps, coverage) are in
`inst/config/datasets.yml`. No login is needed except for the `NASA_*`
aliases, which need a free NASA Earthdata account
(<https://urs.earthdata.nasa.gov>). Put the user name and password in the
file `~/.Renviron` (never in a script) and restart R:

```
EARTHDATA_USERNAME=your_name
EARTHDATA_PASSWORD='your password'
```

Quote the password with single quotes if it contains a backslash, quotes
or `${`: R removes or expands them in `.Renviron`.
The `NASA_*` aliases download a global file (~25 MB) per period when the
cache has no crop covering the stations, and keep only compressed crops
of the regions requested so far (rounded out to whole degrees; nearby
regions are merged into one crop).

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
