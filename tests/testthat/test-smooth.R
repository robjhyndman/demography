test_that("smoothed mortality rates are positive, close to the data and rise at older ages", {
  x <- extract.years(fr.mort, 2000:2002)
  sm <- smooth.demogdata(x)
  expect_s3_class(sm, "demogdata")
  expect_equal(sm$age, x$age)
  expect_equal(sm$year, x$year)
  expect_true(all(sm$rate$male > 0))
  expect_lt(max(abs(log(sm$rate$male[1:90, ]) - log(x$rate$male[1:90, ]))), 0.5)
  # Monotonic above age b = 65
  older <- sm$age >= 65 & sm$age <= 100
  expect_true(all(apply(sm$rate$male[older, ], 2, diff) > 0))
  expect_true(all(c("obs.var", "serate") %in% names(sm)))
})

test_that("smoothed fertility rates interpolate grouped data to single years", {
  x <- extract.years(aus.fert, 1990:1992)
  sm <- smooth.demogdata(x)
  expect_equal(sm$year, x$year)
  expect_true(all(seq(17, 47) %in% sm$age))
  # With almost no penalty the curve passes through the data
  expect_equal(
    sm$rate$female[as.character(x$age), ], x$rate$female,
    tolerance = 1e-3, ignore_attr = TRUE
  )
})

test_that("smooth.demogdata() rejects unknown options", {
  expect_error(smooth.demogdata(fr.mort, method = "zzz"), "Unknown smoothing method")
  expect_error(smooth.demogdata(fr.mort, obs.var = "zzz"), "observational variance")
})
