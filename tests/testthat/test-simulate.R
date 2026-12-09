test_that("simulate() uses the seed argument (#65)", {
  fc <- forecast(fdm(extract.years(fr.mort, 1957:2006), order = 2), h = 5)
  sim1 <- simulate(fc, nsim = 3, seed = 1)
  expect_identical(sim1, simulate(fc, nsim = 3, seed = 1))
  set.seed(1)
  expect_identical(sim1, simulate(fc, nsim = 3))

  fc2 <- forecast(coherentfdm(extract.years(fr.sm, 1957:2006), order1 = 2, order2 = 1), h = 5)
  sim1 <- simulate(fc2, nsim = 3, seed = 1)
  expect_identical(sim1, simulate(fc2, nsim = 3, seed = 1))
  set.seed(1)
  expect_identical(sim1, simulate(fc2, nsim = 3))
})

test_that("simulate() handles a constant coefficient (#65)", {
  fit <- fdm(extract.years(fr.mort, 1957:2006), order = 2)
  fit$coeff[, 3] <- 0.5
  fc <- forecast(fit, h = 5)
  expect_identical(fc$coeff[[3]]$model, list("Constant", 0.5))
  sim <- simulate(fc, nsim = 4, seed = 1)
  expect_equal(dim(sim), c(length(fc$age), 5, 4))
  expect_false(anyNA(sim))

  # The constant coefficient adds no noise: simulations match those with its
  # basis function removed, after adding 0.5 times that basis function
  fc0 <- fc
  fc0$model$basis[, 3] <- 0
  sim0 <- simulate(fc0, nsim = 4, seed = 1, adjust.modelvar = FALSE)
  sim <- simulate(fc, nsim = 4, seed = 1, adjust.modelvar = FALSE)
  expect_equal(log(sim), log(sim0) + 0.5 * fc$model$basis[, 3])
})
