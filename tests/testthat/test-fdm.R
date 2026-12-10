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

test_that("summary() of fdm forecasts compares rates on the right scale", {
  fc <- forecast(fdm(fr.sm, series = "male", order = 2), h = 5)
  out <- expect_no_warning(capture.output(summary(fc)))
  expect_false(any(grepl("NaN|NA", out)))

  # Rate-scale errors compare the observed rates with the back-transformed one-step forecasts
  rates <- InvBoxCox(fc$model$y$y, fc$lambda)
  expect_equal(range(rates, na.rm = TRUE), range(fr.sm$rate$male))
  i <- grep("MORTALITY RATES", out)[1]
  mape <- as.numeric(strsplit(trimws(out[i + 4]), " +")[[1]])[4]
  expect_lt(mape, 1)

  # lca() stores the data on the log scale too, so its summaries go the same way
  fit <- lca(fr.mort, series = "male")
  expect_equal(exp(fit$y$y), fit$male, ignore_attr = TRUE)
  expect_no_warning(capture.output(summary(forecast(fit, h = 5))))

  # Coherent forecasts summarise each component, without missing averages
  fc2 <- forecast(coherentfdm(fr.sm, order1 = 2, order2 = 2), h = 5)
  out2 <- expect_no_warning(capture.output(summary(fc2)))
  expect_false(any(grepl("NaN", out2)))
  expect_true(all(c("*** PRODUCT MODEL ***", "FEMALE", "MALE") %in% out2))
})
