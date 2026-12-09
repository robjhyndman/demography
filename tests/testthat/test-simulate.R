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
