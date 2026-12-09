synthetic_mortality <- function(empty_ages = integer(), zero_exposure = TRUE) {
  ages <- 0:100
  years <- 1971:2020
  m0 <- 0.0003 + exp(-10 + 0.1 * ages)
  m0[1] <- 0.01
  rates <- sapply(seq_along(years), function(t) m0 * exp(-0.015 * t))
  pop <- matrix(1000, length(ages), length(years))
  set.seed(3)
  deaths <- matrix(stats::rpois(length(rates), rates * pop), nrow(rates))
  # Empty ages have no deaths, and optionally no exposure either
  rows <- match(empty_ages, ages)
  deaths[rows, ] <- 0
  if (zero_exposure) {
    pop[rows, ] <- 0
  }
  mx <- ifelse(pop > 0, deaths / pop, NA)
  demogdata(mx, pop, ages, years, "mortality", "Synthetic", "female")
}

test_that("lca() fills an age with no exposure in any year from neighbouring ages", {
  d <- synthetic_mortality(5)
  expect_warning(fit <- lca(d, interpolate = TRUE), "at age 5; estimating")
  expect_true(all(is.finite(fit$ax)))
  expect_true(all(is.finite(fit$bx)))
  expect_true(fit$ax["5"] > min(fit$ax["4"], fit$ax["6"]) - 0.1)
  expect_true(fit$ax["5"] < max(fit$ax["4"], fit$ax["6"]) + 0.1)
})

test_that("lca() fills an age with exposure but no deaths in any year", {
  d <- synthetic_mortality(5, zero_exposure = FALSE)
  expect_warning(fit <- lca(d, interpolate = TRUE), "at age 5; estimating")
  expect_true(all(is.finite(fit$ax)))
})

test_that("an empty top age gets the rate of the age below", {
  d <- synthetic_mortality(99:100)
  expect_warning(fit <- lca(d, interpolate = TRUE), "at ages 99, 100;")
  expect_equal(unname(fit$ax["100"]), unname(fit$ax["98"]))
})

test_that("lca() without interpolation names the empty ages", {
  d <- synthetic_mortality(c(5, 100))
  expect_error(lca(d), "No positive mortality rates in any year at ages 5, 100")
})

test_that("fill.zero.matrix() handles edge cases", {
  mx <- matrix(c(0, 0, 0.1, 0.2, 0, 0.4), nrow = 3, byrow = TRUE)
  expect_warning(out <- fill.zero.matrix(mx, 0:2), "at age 0;")
  expect_equal(out, matrix(c(0.1, 0.2, 0.1, 0.2, 0.4, 0.4), nrow = 3, byrow = TRUE))
  expect_error(fill.zero.matrix(matrix(0, 2, 2), 0:1), "No positive rates at any age")
  mx <- matrix(c(0.1, 0.2, 0.3, 0.4), 2)
  expect_no_warning(expect_identical(fill.zero.matrix(mx, 0:1), mx))
})

test_that("compare.demogdata() interpolates missing rates", {
  fit <- fdm(extract.years(fr.sm, years = 1921:1980), order = 2)
  # Previously failed on the missing rates at the oldest ages
  err <- suppressWarnings(
    compare.demogdata(fr.mort, forecast(fit, 20), interpolate = TRUE)
  )
  expect_true(all(is.finite(err$mean.error[, "MSE"])))
})
