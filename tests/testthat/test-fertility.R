test_that("tfr() sums age-specific rates over ages", {
  tf <- tfr(aus.fert)
  expect_s3_class(tf, "ts")
  expect_equal(tsp(tf), c(1921, 2002, 1))
  # Five-year age groups
  expect_equal(c(tf), unname(colSums(aus.fert$rate$female)) * 5)

  expect_error(tfr(list()), "demogdata")
  expect_error(tfr(fr.mort), "fertility")
})

test_that("tfr() of a forecast gives history, forecasts and intervals", {
  fc <- forecast(fdm(aus.fert, order = 2), h = 5)
  tf <- tfr(fc)
  expect_s3_class(tf, "forecast")
  expect_equal(c(tf$mean), unname(colSums(fc$rate$female)) * 5)
  expect_equal(tsp(tf$mean), c(2003, 2007, 1))
  expect_equal(end(tf$x), c(2002, 1))

  set.seed(1)
  tfp <- tfr(fc, PI = TRUE, nsim = 50)
  expect_equal(tfp$level, 80)
  expect_true(all(tfp$lower <= tfp$mean & tfp$mean <= tfp$upper))
  expect_equal(dim(tfp$sim), c(length(fc$age), 5, 50))
})
