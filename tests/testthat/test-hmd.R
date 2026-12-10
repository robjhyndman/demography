test_that("HMD data are downloaded only once per session", {
  unlink(download_cache(), recursive = TRUE)
  downloads <- character()
  local_mocked_bindings(
    readHMDweb = function(CNTRY, item, fixup, ...) {
      downloads <<- c(downloads, item)
      x <- data.frame(Year = 2000, Age = 0, Female = 1, Male = 2, Total = 3)
      if (fixup) cbind(x, OpenInterval = FALSE) else x
    },
    .package = "HMDHFDplus"
  )
  hmd.mx("NOR", "user", "pass")
  hmd.mx("NOR", "user", "pass")
  hmd.pop("NOR", "user", "pass")
  hmd.pop("NOR", "user", "pass")
  expect_equal(downloads, c("Mx_1x1", "Exposures_1x1", "Population"))
  # Other countries are downloaded separately
  hmd.mx("AUS", "user", "pass")
  expect_length(downloads, 5)
})

test_that("failed downloads are not kept", {
  unlink(download_cache(), recursive = TRUE)
  local_mocked_bindings(
    readHMDweb = function(...) stop("login didn't work"),
    .package = "HMDHFDplus"
  )
  expect_error(hmd.mx("NOR", "user", "pass"), "login didn't work")
  expect_length(list.files(download_cache()), 0)
})
