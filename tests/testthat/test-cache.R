test_that("cache_dir() has no default: it stops when nothing is set", {
  withr::local_options(satjoin.cache = NULL)
  withr::local_envvar(SATJOIN_CACHE = NA)
  expect_error(cache_dir(), "No cache folder is set")
  expect_error(cache_dir("ERDDAP_MODIS_AQUA_CHL_8D"), "satjoin.cache")
})

test_that("a missing cache folder is an error naming its source", {
  missing <- file.path(withr::local_tempdir(), "no_such_folder")
  withr::local_options(satjoin.cache = missing)
  err <- expect_error(cache_dir("X", create = TRUE), "does not exist")
  msg <- conditionMessage(err)
  expect_match(msg, "satjoin.cache")
  expect_match(msg, "no_such_folder")
  expect_false(dir.exists(missing))

  withr::local_options(satjoin.cache = NULL)
  withr::local_envvar(SATJOIN_CACHE = missing)
  expect_error(cache_dir(), "SATJOIN_CACHE")
  expect_false(dir.exists(missing))
})

test_that("a cloud-synced cache folder gives a warning", {
  root <- file.path(withr::local_tempdir(), "Nextcloud", "cache")
  dir.create(root, recursive = TRUE)
  withr::local_options(satjoin.cache = root)
  rlang::reset_warning_verbosity(paste0("dd_cloud_cache_", root))
  expect_warning(cache_dir(), "cloud")
  expect_true(is_cloud_path("C:/Users/a/OneDrive/x"))
  expect_false(is_cloud_path("C:/data/dd_cache"))
})

test_that("cache_dir() respects the satjoin.cache option", {
  root <- withr::local_tempdir()
  withr::local_options(satjoin.cache = root)
  expect_equal(cache_dir(), root)
  expect_equal(cache_dir("X"), file.path(root, "X"))
})

test_that("cache_dir(create = TRUE) creates the directory, otherwise not", {
  root <- withr::local_tempdir()
  withr::local_options(satjoin.cache = root)
  p <- cache_dir("NEW_ALIAS")
  expect_false(dir.exists(p))
  p2 <- cache_dir("NEW_ALIAS", create = TRUE)
  expect_true(dir.exists(p2))
})

test_that("cache_dir() rejects bad input", {
  withr::local_options(satjoin.cache = 42)
  expect_error(cache_dir(), "satjoin.cache")
  withr::local_options(satjoin.cache = withr::local_tempdir())
  expect_error(cache_dir(c("A", "B")), "alias")
  expect_error(cache_dir(""), "alias")
  expect_error(cache_dir("../x"), "alias")
  expect_error(cache_dir("a/b"), "alias")
  expect_error(cache_dir("lower_case"), "alias")
  expect_error(cache_dir(create = NA), "create")
})

test_that("empty cache option is rejected", {
  withr::local_options(satjoin.cache = "")
  expect_error(cache_dir(), "satjoin.cache")
})

test_that("create = TRUE fails clearly when a file blocks the path", {
  root <- withr::local_tempdir()
  withr::local_options(satjoin.cache = root)
  file.create(file.path(root, "BLOCKED"))
  expect_error(cache_dir("BLOCKED", create = TRUE), "Could not create")
})

test_that("SATJOIN_CACHE is used when the option is not set", {
  root <- withr::local_tempdir()
  withr::local_options(satjoin.cache = NULL)
  withr::local_envvar(SATJOIN_CACHE = root)
  expect_equal(cache_dir(), root)
})

test_that("the option has priority over SATJOIN_CACHE", {
  from_option <- withr::local_tempdir()
  withr::local_options(satjoin.cache = from_option)
  withr::local_envvar(SATJOIN_CACHE = withr::local_tempdir())
  expect_equal(cache_dir(), from_option)
})

test_that("old dataDownloader settings stop with an error naming the new ones", {
  root <- withr::local_tempdir()
  withr::local_envvar(SATJOIN_CACHE = NA, DATADOWNLOADER_CACHE = NA)
  withr::local_options(satjoin.cache = NULL, dataDownloader.cache = root)
  expect_error(cache_dir(), "renamed to")
  expect_error(cache_dir(), "satjoin.cache")
  withr::local_options(satjoin.cache = root)
  expect_error(cache_dir(), "dataDownloader.cache")
  expect_error(registry_path(), "renamed to")
})

test_that("old DATADOWNLOADER_CACHE matters only when no new setting is set", {
  root <- withr::local_tempdir()
  withr::local_envvar(SATJOIN_CACHE = NA, DATADOWNLOADER_CACHE = root)
  withr::local_options(satjoin.cache = NULL, dataDownloader.cache = NULL)
  expect_error(cache_dir(), "renamed to")
  expect_error(cache_dir(), "DATADOWNLOADER_CACHE")
  withr::local_options(satjoin.cache = root)
  expect_identical(cache_dir(), root)
  withr::local_options(satjoin.cache = NULL)
  withr::local_envvar(SATJOIN_CACHE = root)
  expect_identical(cache_dir(), root)
})
