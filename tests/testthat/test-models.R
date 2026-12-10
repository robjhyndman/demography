fr.short <- extract.years(fr.sm, 1960:2006)

test_that("bms() is lca() with the BMS adjustment and fitting period", {
  x <- extract.years(fr.mort, 1950:2006)
  b <- bms(x, series = "male", ages = 0:90, minperiod = 20)
  expect_s3_class(b, "lca")
  expect_equal(b$adjust, "dxt")
  expect_gt(min(b$year), 1950)
  expect_gte(length(b$year), 20)
  expect_equal(b$call[[1]], as.name("bms"))
  l <- lca(x,
    series = "male", ages = 0:90, adjust = "dxt", chooseperiod = TRUE,
    minperiod = 20, breakmethod = "bms"
  )
  b$call <- l$call <- NULL
  expect_equal(b, l)
})

test_that("isfe() gives forecast errors for each order and horizon", {
  e <- isfe(fr.short, max.order = 3, N = 5, h = 1:3)
  expect_equal(dim(e), c(4, 3))
  expect_equal(rownames(e), as.character(0:3))
  expect_true(all(is.finite(e) & e > 0))
  # Errors grow with the horizon, and one component beats none
  expect_true(all(apply(e, 1, diff) > 0))
  expect_lt(e[2, 1], e[1, 1])
})

test_that("models() prints the coefficient models", {
  fc <- forecast(fdm(fr.short, series = "male", order = 2), h = 5)
  out <- capture.output(models(fc))
  expect_equal(grep("-- Coefficient", out, value = TRUE), c("-- Coefficient 1 --", "-- Coefficient 2 --"))
  expect_true(any(grepl("ARIMA", out)))
  out <- capture.output(models(fc, select = 2))
  expect_equal(grep("-- Coefficient", out, value = TRUE), "-- Coefficient 2 --")

  fc2 <- forecast(coherentfdm(fr.short, order1 = 2, order2 = 2), h = 5)
  out <- capture.output(models(fc2))
  expect_true(all(
    c("************* PRODUCT MODEL *************", "*********** FEMALE ***********", "*********** MALE ***********")
    %in% out
  ))
})

test_that("update() recomputes forecasts from changed coefficient forecasts", {
  fc <- forecast(fdm(fr.short, series = "male", order = 2), h = 5)
  expect_equal(update(fc)$rate, fc$rate)

  # Shifting the first coefficient adds its basis function to the log rates
  fc1 <- fc
  fc1$coeff[[2]]$mean <- fc1$coeff[[2]]$mean + 1
  u <- update(fc1)
  expect_equal(
    log(u$rate$male) - log(fc$rate$male),
    matrix(fc$model$basis[, 2], nrow(fc$rate$male), 5),
    ignore_attr = TRUE
  )
  expect_true(all(u$rate$lower < u$rate$male & u$rate$male < u$rate$upper))
  expect_error(update.fmforecast(list()), "fmforecast")

  fc2 <- forecast(coherentfdm(fr.short, order1 = 2, order2 = 2), h = 5)
  u2 <- update(fc2)
  expect_equal(u2$male$rate$male, fc2$male$rate$male)
  expect_equal(u2$female$rate$female, fc2$female$rate$female)
})

test_that("hmd.e0() returns life expectancies as a time series", {
  unlink(download_cache(), recursive = TRUE)
  local_mocked_bindings(
    readHMDweb = function(CNTRY, item, ...) {
      expect_equal(item, "E0per")
      data.frame(Year = 2000:2002, Female = 80:82, Male = 75:77, Total = 78:80)
    },
    .package = "HMDHFDplus"
  )
  e0 <- hmd.e0("NOR", "user", "pass")
  expect_s3_class(e0, "ts")
  expect_equal(tsp(e0), c(2000, 2002, 1))
  expect_equal(colnames(e0), c("Female", "Male", "Total"))
  expect_equal(c(e0[, "Male"]), 75:77)
})
