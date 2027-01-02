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

test_that("lca() without interpolation names ages with zero rates in some years", {
  ages <- 0:100
  years <- 1971:2020
  m0 <- 0.0003 + exp(-10 + 0.1 * ages)
  mx <- sapply(seq_along(years), function(t) m0 * exp(-0.015 * t))
  # No deaths at ages 5 and 7 in one year, with exposure as in other years
  mx[ages %in% c(5, 7), 3] <- 0
  d <- demogdata(mx, matrix(1e5, length(ages), length(years)), ages, years, "mortality", "Synthetic", "female")
  expect_error(lca(d), "Zero or missing mortality rates in some years at ages 5, 7")
  expect_warning(fit <- lca(d, interpolate = TRUE), "Replacing zero values")
  expect_true(all(is.finite(fit$kt)))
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

# Deaths rise below age 73 and fall above it, and 1990 has 20% fewer deaths,
# so no kt brings the fitted deaths in 1990 down to the observed total (#64)
no_root_mortality <- function() {
  ages <- 0:100
  years <- 1961:2020
  nt <- length(years)
  m0 <- 0.0003 + exp(-10 + 0.1 * ages)
  m0[1] <- 0.01
  pop0 <- 10000 * exp(-cumsum(c(0, utils::head(m0, -1))))
  trend <- ifelse(ages < 73, 0.02, -0.02)
  rates <- sapply(seq_len(nt), function(t) m0 * exp(trend * (t - nt / 2)))
  rates[, 30] <- 0.8 * rates[, 30]
  pop <- matrix(pop0, length(ages), nt)
  demogdata(rates, pop, ages, years, "mortality", "Synthetic", "female")
}

test_that("lca() records the years in which no kt reproduces the deaths", {
  d <- no_root_mortality()
  expect_warning(
    fit <- lca(d, adjust = "dt"),
    "No kt reproduces the observed deaths in 1 year \\(1990\\); fitted deaths differ by up to 24.4%"
  )
  expect_equal(fit$adjust.failed$year, 1990)
  expect_equal(fit$adjust.failed$kt, unname(fit$kt[30]))
  observed <- sum(d$rate$female[, 30] * d$pop$female[, 30])
  fitted <- sum(exp(fit$ax + fit$kt[30] * fit$bx) * d$pop$female[, 30])
  expect_equal(fit$adjust.failed$reldiff, fitted / observed - 1)
})

test_that("lca() records no failures when every year is adjusted", {
  fit <- expect_no_warning(lca(fr.mort, max.age = 90))
  expect_s3_class(fit$adjust.failed, "data.frame")
  expect_equal(nrow(fit$adjust.failed), 0)
})

test_that("lca() keeps the unadjusted kt when no root search succeeds", {
  d <- no_root_mortality()
  unadjusted <- lca(d, adjust = "none")
  local_mocked_bindings(findroot = function(...) NA_real_)
  expect_warning(fit <- lca(d, adjust = "dt"), "in 60 years")
  expect_equal(fit$kt, unadjusted$kt)
  expect_equal(fit$adjust.failed$year, d$year)
})

test_that("findroot() returns NA instead of stopping when every method fails", {
  expect_true(is.na(findroot(function(p) stop("undefined"), guess = 0, margin = 1)))
  expect_equal(findroot(function(p) p - 2, guess = 0, margin = 1), 2, tolerance = 1e-4)
})

test_that("findroot() finds distant roots", {
  root <- findroot(function(p) 1 - 1000 * exp(0.01 * p), guess = 0, margin = 1)
  expect_equal(root, -100 * log(1000), tolerance = 1e-5)
})

test_that("lca(chooseperiod = TRUE) keeps restype and the user's call (#56)", {
  for (method in c("bai", "bms")) {
    fit <- suppressWarnings(lca(fr.mort, chooseperiod = TRUE, breakmethod = method, restype = "deaths"))
    ref <- suppressWarnings(lca(fr.mort, years = fit$year, restype = "deaths"))
    expect_equal(fitted(fit)$y, fitted(ref)$y)
    expect_equal(residuals(fit)$y, residuals(ref)$y)
    expect_true(fit$call$chooseperiod)
  }
})

test_that("compare.demogdata() combines the oldest forecast ages as it does the data", {
  fit <- suppressWarnings(fdm(extract.years(fr.sm, 1960:2001), series = "male", order = 2))
  fc <- forecast(fit, h = 5)
  data <- extract.years(fr.mort, 2002:2006)
  # Forecasts go to age 110 but have no populations to combine ages over 100
  err <- expect_no_warning(compare.demogdata(data, fc))
  expect_equal(err$life.expectancy[, "Actual"], life.expectancy(data, series = "male"), ignore_attr = "names")
  # The forecast rates are combined using the observed populations
  fdata <- data
  fdata$rate <- list(male = fc$rate$male)
  fdata$pop <- data$pop["male"]
  expect_equal(err$life.expectancy[, "Forecast"], life.expectancy(fdata, series = "male"), ignore_attr = "names")
})

test_that("summary() gives the same error measures for every restype", {
  measures <- function(...) {
    out <- capture.output(summary(lca(fr.mort, series = "female", years = 1990:2006, ...)))
    out[grep("ERROR MEASURES", out)[1]:length(out)]
  }
  expect_no_warning(expected <- measures())
  expect_equal(measures(restype = "rates"), expected)
  expect_equal(measures(restype = "deaths"), expected)
  expect_equal(measures(restype = "deaths", scale = TRUE), expected)
})

test_that("lca() labels its output with the years of the data", {
  fit <- lca(extract.years(fr.mort, 1990:2006), years = 1980:2006)
  expect_equal(as.numeric(time(fit$kt)), 1990:2006)
  for (x in fit[c("y", "fitted", "residuals")]) {
    expect_equal(as.numeric(time(x$time)), 1990:2006)
  }
})
