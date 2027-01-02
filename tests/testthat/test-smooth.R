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

test_that("the observational variance is on the transformed scale used by fdm()", {
  x <- extract.years(fr.mort, 1950:2006)
  i <- as.character(50:90)
  for (method in c("empirical", "theoretical")) {
    sm <- smooth.demogdata(x, obs.var = method)
    actual <- rowMeans(log(x$rate$female[i, ] / sm$rate$female[i, ])^2)
    ratio <- rowMeans(sm$obs.var$female[i, ]) / actual
    expect_gt(median(ratio), 0.2)
    expect_lt(median(ratio), 5)
  }
  x.fert <- extract.years(nor.fert, 1980:2014)
  j <- as.character(20:40)
  for (method in c("empirical", "theoretical")) {
    sm <- smooth.demogdata(x.fert, obs.var = method)
    actual <- rowMeans((BoxCox(x.fert$rate$female[j, ], 0.4) - BoxCox(sm$rate$female[j, ], 0.4))^2)
    ratio <- rowMeans(sm$obs.var$female[j, ]) / actual
    expect_gt(median(ratio), 0.2)
    expect_lt(median(ratio), 5)
  }
  # Without a transformation, the variance is that of the rates
  sm <- smooth.demogdata(x)
  fc <- forecast(fdm(sm, "female", transform = FALSE), h = 5)
  actual <- rowMeans((x$rate$female[i, ] - sm$rate$female[i, ])^2)
  ratio <- fc$var$observ[match(i, fc$age)] / actual
  expect_gt(median(ratio), 0.2)
  expect_lt(median(ratio), 5)
})

test_that("smooth.demogdata() rejects unknown options", {
  expect_error(smooth.demogdata(fr.mort, method = "zzz"), "Unknown smoothing method")
  expect_error(smooth.demogdata(fr.mort, obs.var = "zzz"), "observational variance")
})

# Stationary population with no deaths in many cells
sparse_mortality <- function(births, seed, nyears = 20) {
  ages <- 0:100
  m0 <- 0.0003 + exp(-10 + 0.1 * ages)
  m0[1] <- 0.01
  pop <- matrix(births * exp(-cumsum(c(0, head(m0, -1)))), 101, nyears)
  set.seed(seed)
  deaths <- matrix(rpois(length(pop), pop * m0), 101)
  demogdata(deaths / pop, pop, ages, 2000 + seq_len(nyears), "mortality", "Synthetic", "female")
}

test_that("smoothed rates of small populations reproduce the observed deaths", {
  for (method in c("mspline", "spline", "cspline")) {
    for (seed in 1:5) {
      d <- sparse_mortality(200, seed)
      sm <- smooth.demogdata(d, method = method)
      expect_equal(
        colSums(sm$rate$female * d$pop$female), colSums(d$rate$female * d$pop$female),
        tolerance = 1e-4
      )
      expect_true(all(is.finite(sm$serate$female)))
    }
  }
})

test_that("loess smoothing of small populations does not diverge", {
  for (seed in 1:4) {
    d <- sparse_mortality(200, seed, nyears = 10)
    sm <- smooth.demogdata(d, method = "loess")
    fitted <- colSums(sm$rate$female * d$pop$female)
    expect_lt(max(abs(fitted / colSums(d$rate$female * d$pop$female) - 1)), 0.1)
  }
})

test_that("a year with no deaths gives missing smoothed rates", {
  x <- extract.years(fr.mort, 2000:2002)
  x$rate$female[, 2] <- 0
  sm <- smooth.demogdata(x)
  expect_true(all(is.na(sm$rate$female[, 2])))
  expect_true(all(is.finite(sm$rate$female[, -2])))
  expect_true(all(is.finite(sm$obs.var$female)))
})

test_that("mortality rates above 1 are included when smoothing", {
  x <- extract.years(fr.mort, 2000)
  oldest <- length(x$age)
  x$pop$female[oldest, ] <- 50
  x$rate$female[oldest, ] <- 1.2
  sm <- smooth.demogdata(x)
  expect_equal(
    sum(sm$rate$female * x$pop$female), sum(x$rate$female * x$pop$female),
    tolerance = 1e-6
  )
})

test_that("cspline smoothing of mortality rates gives concave curves", {
  # Concave on the scale of age^power for ages 30-90
  sparse <- extract.ages(sparse_mortality(200, 1, nyears = 5), 30:90, FALSE)
  for (d in list(sparse, extract.ages(extract.years(fr.mort, 2000), 30:90, FALSE))) {
    sm <- smooth.demogdata(d, method = "cspline", power = 1)
    expect_lt(max(diff(log(sm$rate$female), differences = 2)), 1e-6)
    expect_equal(
      colSums(sm$rate$female * d$pop$female), colSums(d$rate$female * d$pop$female),
      tolerance = 1e-4
    )
  }
})

test_that("smoothed fertility rates reproduce the observed births", {
  births <- function(x, rate) colSums(rate * x$pop$female) / 1000
  x <- extract.years(nor.fert, 2000:2004)
  sm <- smooth.demogdata(x)
  expect_equal(births(x, sm$rate$female), births(x, x$rate$female), tolerance = 1e-4)
  expect_lt(max(diff(log(sm$rate$female), differences = 2)), 1e-3)
  expect_true(all(is.finite(sm$rate$female)))
  # Small population, with no births at some ages
  ages <- 15:49
  rate <- extract.ages(x, ages, FALSE)$rate$female
  pop <- matrix(200, 35, 5)
  set.seed(1)
  y <- matrix(rpois(length(pop), rate * pop / 1000), 35) / pop * 1000
  expect_gt(mean(y == 0), 0.1)
  x <- demogdata(y, pop, ages, 2000:2004, "fertility", "Synthetic", "female")
  sm <- smooth.demogdata(x)
  expect_equal(births(x, sm$rate$female), births(x, y), tolerance = 1e-4)
  expect_lt(sqrt(mean((sm$rate$female - rate)^2)), sqrt(mean((y - rate)^2)) / 2)
})
