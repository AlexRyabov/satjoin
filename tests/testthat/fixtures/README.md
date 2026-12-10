# Test fixtures

- `meta_small.xlsx`, `meta_small.csv`: synthetic metadata in the layout of
  the real sample table (station_id, sample_id, Latitude, Longitude,
  standdepth_min, standdepth_max, date). Station ST01 has three depth
  intervals on the same position and date (tests de-duplication).
  Values are invented, not real samples.
- `modis_sst/AQUA_MODIS.20090201_20090228.L3m.MO.SST.x_sst.nc`: real NASA
  MODIS Aqua monthly SST (4 km, 78-81 N, -10..15 E) with quality layer
  `qual_sst`. Source: NASA OB.DAAC, doi:10.5067/MODSA-MO4D9.
- Real chlorophyll files used by examples and tests live in
  `inst/extdata/modis/`.
