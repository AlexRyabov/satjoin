test_that("the shipped registry is valid", {
  reg <- load_datasets()
  expect_true(length(reg) > 0)
  expect_true(all(grepl("^[A-Z][A-Z0-9_]*$", names(reg))))
  for (d in reg) {
    expect_s3_class(d, "dd_dataset")
    expect_true(d$catalog$type %in% dd_catalog_types)
  }
})

test_that("get_dataset() returns entry with alias and default catalog", {
  reg <- load_datasets(local_registry(valid_entry))
  d <- get_dataset("SST_TEST", reg)
  expect_equal(d$alias, "SST_TEST")
  expect_equal(d$dataset_id, "abc")
  expect_equal(d$catalog$type, "erddap")
})

test_that("explicit catalog type is kept", {
  yml <- paste0(valid_entry, "  catalog: {type: obdaac}\n")
  reg <- load_datasets(local_registry(yml))
  expect_equal(reg$SST_TEST$catalog$type, "obdaac")
})

test_that("get_dataset() errors on unknown alias and lists known ones", {
  reg <- load_datasets(local_registry(valid_entry))
  expect_error(get_dataset("NOPE", reg), "SST_TEST")
  expect_error(get_dataset(c("A", "B"), reg), "alias")
})

test_that("list_datasets() returns one row per alias", {
  reg <- load_datasets(local_registry(valid_entry))
  df <- list_datasets(reg)
  expect_s3_class(df, "data.frame")
  expect_equal(df$alias, "SST_TEST")
  expect_equal(df$variables, "sst")
  expect_true(is.na(df$description))
})

test_that("option satjoin.config overrides the registry path", {
  path <- local_registry(valid_entry)
  withr::local_options(satjoin.config = path)
  expect_equal(registry_path(), path)
  expect_named(load_datasets(), "SST_TEST")
})

test_that("validation catches bad alias, source, dims and missing fields", {
  bad <- "
bad_alias:
  source: ftp
  variables: []
  dims: {lat: latitude, depthx: d}
"
  err <- expect_error(load_datasets(local_registry(bad)))
  msg <- conditionMessage(err)
  expect_match(msg, "UPPER_CASE")
  expect_match(msg, "unknown `source`")
  expect_match(msg, "`variables`")
  expect_match(msg, "lat \\+ lon or x \\+ y")
  expect_match(msg, "must contain time")
  expect_match(msg, "unknown `dims` axis: depthx")
})

test_that("validation requires source-specific fields", {
  yml <- "
A_ERDDAP:
  source: erddap
  variables: [v]
  dims: {lat: lat, lon: lon, time: time}
B_LOCAL:
  source: local
  variables: [v]
  dims: {x: x, y: y, time: time}
"
  msg <- conditionMessage(expect_error(load_datasets(local_registry(yml))))
  expect_match(msg, "A_ERDDAP: `dataset_id` is required")
  expect_match(msg, "A_ERDDAP: `url` is required")
  expect_match(msg, "B_LOCAL: `path` is required")
})

test_that("validation checks catalog type, lon_range and valid_range", {
  yml <- paste0(valid_entry,
                "  catalog: {type: ftp}\n",
                "  lon_range: [0, 180]\n",
                "  valid_range: [5, 1]\n")
  msg <- conditionMessage(expect_error(load_datasets(local_registry(yml))))
  expect_match(msg, "catalog.type")
  expect_match(msg, "lon_range")
  expect_match(msg, "valid_range")
})

test_that("valid_range may be given per variable", {
  ok <- paste0(valid_entry, "  valid_range: {sst: [-2, 40]}\n")
  expect_silent(load_datasets(local_registry(ok)))
  bad <- paste0(valid_entry,
                "  valid_range: {sst: [40, -2], chl: [0, 1]}\n")
  msg <- conditionMessage(expect_error(load_datasets(local_registry(bad))))
  expect_match(msg, "valid_range.sst")
  expect_match(msg, "unknown variable 'chl'")
})

test_that("duplicate aliases are rejected", {
  expect_error(load_datasets(local_registry(paste0(valid_entry, valid_entry))),
               "Duplicate")
})

test_that("missing or empty registry files are handled", {
  missing <- file.path(tempdir(), "nope.yml")
  expect_error(load_datasets(missing), "does not exist")
  expect_length(load_datasets(local_registry("")), 0)
  expect_equal(nrow(list_datasets(list())), 0)
})

test_that("bare y key gets a helpful message, quoted y works", {
  bare <- "
ICE_TEST:
  source: local
  path: x
  crs: EPSG:3411
  variables: [ice]
  dims: {y: yg, x: xg, time: time}
"
  expect_error(load_datasets(local_registry(bare)), "in quotes")
  quoted <- sub("{y: yg", "{\"y\": yg", bare, fixed = TRUE)
  reg <- load_datasets(local_registry(quoted))
  expect_equal(reg$ICE_TEST$dims$y, "yg")
})

test_that("catalog given as a string is reported, not a crash", {
  yml <- paste0(valid_entry, "  catalog: cmr\n")
  msg <- conditionMessage(expect_error(load_datasets(local_registry(yml))))
  expect_match(msg, "`catalog` must be a mapping")
})

test_that("projected grids (x + y) require crs", {
  yml <- "
ICE_NOCRS:
  source: local
  path: x
  variables: [ice]
  dims: {\"y\": yg, \"x\": xg, time: time}
"
  msg <- conditionMessage(expect_error(load_datasets(local_registry(yml))))
  expect_match(msg, "`crs` is required")
})

test_that("braces in user YAML do not break error messages or print", {
  yml <- "
BRACES:
  source: \"{x}\"
  variables: [v]
  dims: {lat: lat, lon: lon, time: time}
  description: \"SST {weekly}\"
"
  msg <- conditionMessage(expect_error(load_datasets(local_registry(yml))))
  expect_match(msg, "unknown `source` '{x}'", fixed = TRUE)

  ok <- sub('source: "{x}"', "source: local\n  path: p", yml, fixed = TRUE)
  d <- load_datasets(local_registry(ok))$BRACES
  expect_no_error(capture.output(print(d), type = "message"))
})

test_that("field lookup does not partially match names", {
  yml <- paste0(valid_entry, "  units_convert: {sst: K_to_C}\n")
  d <- load_datasets(local_registry(yml))$SST_TEST
  expect_null(d[["units"]])
})

test_that("period and default_tolerance are validated", {
  yml <- paste0(valid_entry,
                "  period: eight days\n",
                "  default_tolerance: {lat: -1, depth: 2, time: 4 parsecs}\n")
  msg <- conditionMessage(expect_error(load_datasets(local_registry(yml))))
  expect_match(msg, "`period` must look like")
  expect_match(msg, "default_tolerance.lat` must be a non-negative number")
  expect_match(msg, "axes not in `dims`: depth")
  expect_match(msg, "default_tolerance.time` must be a duration")

  good <- paste0(valid_entry, "  period: 8 days\n",
                 "  default_tolerance: {lat: 0.1, lon: 0.1, time: 4 days}\n")
  expect_named(load_datasets(local_registry(good)), "SST_TEST")
})

test_that("units_convert and quality are validated", {
  good <- paste0(valid_entry, "
  units_convert: {sst: K_to_C}
  quality: {sst: {flag: qual_sst, max: 1}}
")
  ds <- get_dataset("SST_TEST", load_datasets(local_registry(good)))
  expect_equal(ds$quality$sst, list(flag = "qual_sst", max = 1L))
  expect_equal(quality_flags(ds), "qual_sst")
  bad <- paste0(valid_entry, "
  units_convert: {sst: F_to_C, chl: K_to_C}
  quality: {sst: {flag: qual_sst}}
")
  msg <- conditionMessage(expect_error(load_datasets(local_registry(bad))))
  expect_match(msg, "units_convert.sst` must be one of K_to_C")
  expect_match(msg, "unknown variable 'chl'")
  expect_match(msg, "quality.sst` must be")
})

test_that("a renamed alias gives an error naming the new alias", {
  reg <- load_datasets(local_registry(
    sub("  source:", "  renamed_from: [OLD_SST]\n  source:", valid_entry,
        fixed = TRUE)))
  expect_s3_class(get_dataset("SST_TEST", reg), "dd_dataset")
  expect_error(get_dataset("OLD_SST", reg), "renamed to.*SST_TEST")
  expect_error(get_dataset("OTHER", reg), "Unknown dataset alias")
  expect_error(add_remote(data.frame(lat = 79, lon = 2, date = "2020-07-10"),
                        "OLD_SST", registry = reg), "renamed to")
})

test_that("bad renamed_from entries are rejected", {
  two <- paste0(valid_entry, sub("SST_TEST:", "SST_TWO:", valid_entry,
                                 fixed = TRUE))
  clash <- sub("SST_TWO:\n", "SST_TWO:\n  renamed_from: [SST_TEST]\n", two,
               fixed = TRUE)
  expect_error(load_datasets(local_registry(clash)), "still an alias")
  dup <- sub("SST_TEST:\n", "SST_TEST:\n  renamed_from: [OLD]\n",
             sub("SST_TWO:\n", "SST_TWO:\n  renamed_from: [OLD]\n", two,
                 fixed = TRUE), fixed = TRUE)
  expect_error(load_datasets(local_registry(dup)), "more than one alias")
  bad <- sub("SST_TEST:\n", "SST_TEST:\n  renamed_from: [old-name]\n",
             valid_entry, fixed = TRUE)
  expect_error(load_datasets(local_registry(bad)), "list of old aliases")
})

test_that("the package registry names follow SERVER_..._PERIOD", {
  reg <- load_datasets(system.file("config", "datasets.yml",
                                   package = "satjoin"))
  expect_true(all(grepl("_(1D|7D|8D|1M)$", names(reg))))
  old <- unlist(lapply(reg, `[[`, "renamed_from"))
  expect_true("MODIS_CHL" %in% old)
  expect_error(get_dataset("MODIS_CHL", reg),
               "ERDDAP_MODIS_AQUA_CHL_8D")
  # L3 in the name since 2026-12-18; both former names point to it.
  for (old_alias in c("COPERN_ARC_CHL_1D", "COPERN_ARC_CHL")) {
    expect_error(get_dataset(old_alias, reg),
                 "renamed to.*COPERN_ARC_CHL_L3_1D")
  }
})

test_that("help of add_remote lists every registry alias", {
  rd <- testthat::test_path("..", "..", "man", "add_remote.Rd")
  skip_if_not(file.exists(rd), "man/ not available (installed package)")
  txt <- paste(readLines(rd, warn = FALSE), collapse = "\n")
  aliases <- list_datasets()$alias
  missing <- aliases[!vapply(aliases, grepl, logical(1), x = txt, fixed = TRUE)]
  expect_equal(missing, character(0))
})

test_that("removed aliases give an error with the reason and replacements", {
  expect_false("ERDDAP_NSIDC_CDR_SIC_1D" %in% names(load_datasets()))
  expect_error(get_dataset("ERDDAP_NSIDC_CDR_SIC_1D"),
               "removed from the registry")
  expect_error(get_dataset("NSIDC_ICE"), "UB_AMSR_ASI_SIC_1D")
  expect_error(add_remote(data.frame(lat = 79, lon = 2, date = "2020-07-01"),
                          "ERDDAP_NSIDC_CDR_SIC_1D"), "removed")
  # Every suggested replacement exists.
  reg <- load_datasets()
  for (msg in unique(removed_aliases)) {
    named <- regmatches(msg, gregexpr("[A-Z][A-Z0-9_]+_1D", msg))[[1]]
    expect_gt(length(named), 0)
    expect_true(all(named %in% names(reg)))
  }
})

test_that("removed aliases are not registry aliases or renamed_from names", {
  reg <- load_datasets()
  old <- unlist(lapply(reg, `[[`, "renamed_from"))
  expect_length(intersect(names(removed_aliases), c(names(reg), old)), 0)
})

test_that("every alias has a valid `recommended` setup", {
  reg <- load_datasets()
  for (alias in names(reg)) {
    ds <- reg[[alias]]
    rec <- ds[["recommended"]]
    expect_true(rlang::is_string(rec), label = paste(alias, "recommended"))
    args <- as.list(str2lang(paste0("f(", rec, ")")))[-1]
    args <- lapply(args, eval, envir = baseenv())
    expect_true(all(names(args) %in% names(formals(add_remote))),
                label = paste(alias, "argument names"))
    method <- args$method %||% "closest"
    expect_true(method %in% c("closest", "mean", "median", "gauss"))
    # The window resolves without errors or warnings for this dataset.
    expect_no_warning(expect_no_error({
      sigma <- check_sigma(args$sigma_km, method)
      tol <- resolve_tolerance(args$tolerance, ds, sigma)
      if (!is.null(tol$km) && !is.null(sigma)) warn_short_window(tol$km, sigma)
    }), message = paste(alias, rec))
  }
  tab <- list_datasets(reg)
  expect_equal(tab$recommended, unname(vapply(reg, `[[`, "", "recommended")))
})

test_that("`recommended` must be named add_remote() arguments", {
  base <- list(source = "local", path = ".", variables = "z",
               dims = list(lat = "lat", lon = "lon", time = "time"))
  expect_length(validate_dataset("A", c(base, recommended = 'method = "mean"')), 0)
  expect_match(validate_dataset("A", c(base, recommended = "method = (")),
               "one string")
  expect_match(validate_dataset("A", c(base, list(recommended = c("a", "b")))),
               "one string")
  expect_match(validate_dataset("A", c(base, recommended = '"mean"')),
               "must be named")
})
