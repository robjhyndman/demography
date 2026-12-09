test_that("ARFIMA coefficient forecasts can be simulated when MLE fails (#63)", {
  fit <- fdm(extract.years(fr.mort, 1957:2006), order = 2)
  # A random walk with drift, for which arfima()'s MLE step fails. Before
  # forecast 9.1.0, it then returned a non-stationary least-squares AR part.
  set.seed(84)
  fit$coeff[, 2] <- cumsum(rnorm(50, 0.02, 0.1))
  fc <- suppressWarnings(
    forecast(fit, h = 10, method = "arfima", estim = "mle", drange = c(0, 0.5))
  )
  for (i in seq_along(fc$coeff)[-1]) {
    ar <- fc$coeff[[i]]$model$model$ar
    if (length(ar) > 0) {
      expect_gt(min(Mod(polyroot(c(1, -ar)))), 1)
    }
  }
  sim <- simulate(fc, nsim = 5, seed = 1)
  expect_equal(dim(sim), c(length(fc$age), 10, 5))
  expect_false(anyNA(sim))
})
