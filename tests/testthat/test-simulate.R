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

test_that("pop.sim() labels each simulated population by its year (#30)", {
  mort <- extract.years(fr.sm, 1957:2005)
  fc <- forecast(coherentfdm(mort, order1 = 2, order2 = 1), h = 3)
  set.seed(1)
  sim <- pop.sim(fc, firstyearpop = fr.sm, N = 2)
  # Starts from the 2006 population, so the first simulated year is 2007
  expect_identical(dimnames(sim$male)[[2]], c("2007", "2008", "2009"))
  expect_identical(dimnames(sim$female)[[2]], dimnames(sim$male)[[2]])
})

test_that("pop.sim() works without fertility forecasts", {
  mort <- extract.years(fr.sm, 1957:2005)
  fc <- forecast(coherentfdm(mort, order1 = 2, order2 = 1), h = 3)
  set.seed(1)
  expect_no_warning(sim <- pop.sim(fc, firstyearpop = fr.sm, N = 2))
  expect_false(anyNA(sim$male))
  expect_false(anyNA(sim$female))
  # With no births, each cohort only ages, so age 0 stays empty
  expect_true(all(sim$female["0", , ] == 0))
})

test_that("pop.sim() applies the survivorship ratio from age 0 to age 1", {
  fc <- forecast(coherentfdm(extract.years(fr.sm, 1950:1980), order1 = 2, order2 = 1), h = 1)
  # aus.fert has five-year age groups, pop.sim() needs single years
  rates <- aus.fert$rate$female[rep(1:7, each = 5), ]
  pop5 <- aus.fert$pop$female[rep(1:7, each = 5), ] / 5
  fert <- demogdata(rates, pop5, 15:49, aus.fert$year, "fertility", "Australia", "female")
  fert <- forecast(fdm(extract.years(fert, 1950:1980), order = 2), h = 1)
  set.seed(1)
  sim <- pop.sim(fc, fert, firstyearpop = fr.sm, N = 50)
  pop <- extract.years(fr.sm, 1981)$pop
  for (sex in c("female", "male")) {
    died <- 1 - mean(sim[[sex]]["1", 1, ]) / pop[[sex]][1]
    expected <- 1 - lifetable(fc[[sex]])$rx["0", 1]
    expect_equal(died / expected, 1, tolerance = 0.25, ignore_attr = TRUE)
  }
})
