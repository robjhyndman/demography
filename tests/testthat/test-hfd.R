test_that("hfd.fx() builds a fertility demogdata object from HFD data", {
  # Rates and exposures in the long format of the HFD asfrRR and exposRR files
  long <- expand.grid(Age = nor.fert$age, Year = nor.fert$year)[, c("Year", "Age")]
  asfr <- cbind(long, ASFR = c(nor.fert$rate$female) / 1000)
  # Exposures cover more years and rows come in a different order
  expos <- cbind(long, Exposure = c(nor.fert$pop$female))
  expos <- rbind(expos, data.frame(Year = 1966, Age = nor.fert$age, Exposure = 1))
  expos <- expos[rev(seq_len(nrow(expos))), ]
  unlink(download_cache(), recursive = TRUE)
  downloads <- 0
  local_mocked_bindings(
    readHFDweb = function(CNTRY, item, ...) {
      downloads <<- downloads + 1
      switch(item, asfrRR = asfr, exposRR = expos)
    },
    .package = "HMDHFDplus"
  )
  x <- hfd.fx("NOR", "user", "pass", "Norway")
  expect_equal(downloads, 2)
  # A second call reads the files kept from the first, without downloading
  expect_identical(hfd.fx("NOR", "user", "pass", "Norway"), x)
  expect_equal(downloads, 2)
  expect_s3_class(x, "demogdata")
  expect_identical(x$type, "fertility")
  expect_identical(x$lambda, 0.4)
  expect_identical(names(x$rate), "female")
  expect_equal(x$year, nor.fert$year)
  expect_equal(x$age, nor.fert$age)
  expect_equal(x$rate$female, nor.fert$rate$female)
  expect_equal(x$pop$female, nor.fert$pop$female)
})
