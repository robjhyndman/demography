test_that("cohort lifetables report their years", {
  lt <- lifetable(fr.mort, type = "cohort", ages = 0, years = 1900:1902)
  df <- expect_no_warning(as.data.frame(lt))
  expect_equal(unique(df$year), 1900:1902)

  lt <- lifetable(fr.mort, type = "cohort", ages = 60:62, years = 1950)
  df <- expect_no_warning(as.data.frame(lt))
  expect_equal(unique(df$year), 1950)
  expect_equal(df$x[!duplicated(df$x)][1], 60)
})

test_that("cohort lifetables from a forecast use the historical rates first", {
  fit <- lca(fr.mort, series = "male", adjust = "none")
  fc <- forecast(fit, h = 50)
  lt <- lifetable(fc, type = "cohort", ages = 0, years = 1950)

  # Same as stitching the data and forecast together by hand
  all <- combine.demogdata(extract.years(fr.mort, fit$year), fc)
  lt2 <- lifetable(all, series = "male", type = "cohort", ages = 0, years = 1950)
  expect_equal(lt$mx, lt2$mx)
  expect_equal(lt$qx, lt2$qx)
  expect_equal(lt$ex, lt2$ex)

  # Observed rates up to the last year of data, forecasts after
  last <- max(fr.mort$year)
  obs <- (1950 + 0:100) <= last
  expect_equal(
    unname(lt$mx[obs, 1]),
    unname(fr.mort$rate$male[cbind(1:sum(obs), match(1950 + which(obs) - 1, fr.mort$year))])
  )
  expect_false(anyNA(lt$mx[, 1]))

  # Default cohorts: the ages in the first forecast year
  # (the youngest cannot be followed to max.age within 50 years)
  expect_warning(ltd <- lifetable(fc, type = "cohort"), "Insufficient data")
  expect_equal(colnames(ltd$ex)[1], paste(min(fc$year), "age 0"))
})

test_that("cohort lifetables work for other series of a forecast", {
  fc <- forecast(lca(fr.mort, series = "female", adjust = "none"), h = 50)
  lt <- lifetable(fc, series = "upper", type = "cohort", ages = 0, years = 1950)
  ltm <- lifetable(fc, type = "cohort", ages = 0, years = 1950)
  obs <- (1950 + 0:100) <= max(fr.mort$year)
  expect_equal(lt$mx[obs, 1], ltm$mx[obs, 1])
  expect_true(all(lt$mx[!obs, 1] >= ltm$mx[!obs, 1]))
})

test_that("e0() explains missing age 0 and max.age can exceed 100", {
  x <- extract.ages(fr.mort, 1:110)
  expect_error(e0(x), "flife.expectancy\\(data, age = 1\\)")
  expect_equal(flife.expectancy(x, age = 1), life.expectancy(x, age = 1))
  e100 <- e0(fr.mort)
  e110 <- e0(fr.mort, max.age = 110)
  expect_equal(e100, life.expectancy(fr.mort, max.age = 100))
  expect_equal(e110, life.expectancy(fr.mort, max.age = 110))
  expect_false(isTRUE(all.equal(e100, e110)))
})

test_that("total life expectancy of a coherent forecast uses age and max.age", {
  fr <- smooth.demogdata(extract.years(fr.mort, 1980:2006))
  fc <- forecast(coherentfdm(fr), h = 3)
  set.seed(1)
  suppressWarnings({
    e65 <- flife.expectancy(fc, series = "total", age = 65, PI = TRUE, nsim = 10)
    e90 <- flife.expectancy(fc, series = "total", max.age = 90)
    female <- flife.expectancy(fc, series = "female", max.age = 90)$mean
    male <- flife.expectancy(fc, series = "male", max.age = 90)$mean
  })
  # Historical values are for age 65, as the forecasts are
  expect_lt(max(abs(diff(c(tail(e65$x, 1), e65$mean)))), 1)
  expect_true(all(e90 > male & e90 < female))
})

test_that("forecast rates above max.age are combined into the upper age group", {
  fr <- smooth.demogdata(extract.years(fr.mort, 1980:2006))
  for (fc in list(forecast(fdm(fr, series = "female"), h = 3), forecast(coherentfdm(fr), h = 3)$female)) {
    e90 <- expect_no_warning(flife.expectancy(fc, age = 65, max.age = 90))
    e110 <- flife.expectancy(fc, age = 65, max.age = 110)
    expect_equal(e90$mean, e110$mean, tolerance = 0.01)
    expect_lt(abs(e90$mean[1] - tail(e90$x, 1)), 0.5)
  }
})

test_that("total cohort life expectancy of a coherent forecast works like the other series", {
  fr <- smooth.demogdata(extract.years(fr.mort, 1950:2006))
  fc <- forecast(coherentfdm(fr), h = 40)
  set.seed(1)
  e65 <- suppressWarnings(lapply(c(total = "total", female = "female", male = "male"), function(s) {
    flife.expectancy(fc, series = s, age = 65, max.age = 100, type = "cohort", PI = TRUE, nsim = 5)
  }))
  expect_equal(tsp(e65$total$mean), tsp(e65$female$mean))
  expect_equal(tsp(e65$total$x), tsp(e65$female$x))
  expect_true(all(e65$total$mean > e65$male$mean & e65$total$mean < e65$female$mean))
  expect_true(all(e65$total$x > e65$male$x & e65$total$x < e65$female$x))
  expect_true(all(e65$total$lower <= e65$total$upper))
})

test_that("total life expectancy of a coherent forecast uses the observed sex ratios", {
  fr <- smooth.demogdata(extract.years(fr.mort, 1980:2006))
  # No one at the oldest age
  fr$pop$female[111, ] <- fr$pop$male[111, ] <- 0
  fc <- forecast(coherentfdm(fr), h = 3)
  expect_equal(fc$female$model$pop, fr$pop$female, ignore_attr = TRUE)
  expect_equal(fc$male$model$pop, fr$pop$male, ignore_attr = TRUE)
  set.seed(1)
  e65 <- suppressWarnings(flife.expectancy(fc, series = "total", age = 65, PI = TRUE, nsim = 5))
  expect_equal(tail(e65$x, 1), tail(life.expectancy(fr, "total", age = 65, max.age = 110), 1), tolerance = 0.005)
  expect_false(anyNA(e65$mean))
})

test_that("five-year lifetables that start above age 0 have the same rx", {
  ages <- c(0, 1, seq(5, 100, by = 5))
  rate <- matrix(exp(-9 + 0.08 * ages), dimnames = list(ages, 2000))
  x <- demogdata(rate, rate * 0 + 1000, ages, 2000, "mortality", "test", "female")
  full <- lifetable(x)
  adult <- lifetable(extract.ages(x, seq(20, 100, by = 5), combine.upper = FALSE))
  expect_equal(adult$rx[1, 1], adult$Lx[1, 1] / 5)
  expect_equal(adult$rx[-1, 1], full$rx[-(1:6), 1])
})

test_that("very high death rates give valid lifetables", {
  check <- function(ages, rate) {
    rate <- matrix(rate, dimnames = list(ages, 2000))
    x <- demogdata(rate, rate * 0 + 1000, ages, 2000, "mortality", "test", "female")
    lt <- lifetable(x, max.age = max(ages))
    n <- length(ages)
    expect_true(all(lt$qx[-n, 1] < 1))
    expect_true(all(lt$lx > 0))
    expect_true(all(is.finite(lt$ex)))
    expect_equal(lt$dx[, 1] / lt$Lx[, 1], rate[, 1])
  }
  check(100:110, seq(0.5, 3, by = 0.25)) # includes mx = 2, where qx would be exactly 1
  ages <- c(0, 1, seq(5, 110, by = 5))
  check(ages, exp(-9 + 0.09 * ages))
  check(ages[ages >= 20], exp(-9 + 0.09 * ages[ages >= 20]))
})

test_that("lifetables end at the last age with a positive death rate", {
  make_lt <- function(ages, rate) {
    rate <- matrix(rate, dimnames = list(ages, 2000))
    x <- demogdata(rate, rate * 0 + 1000, ages, 2000, "mortality", "test", "female")
    lifetable(x, max.age = max(ages))
  }
  for (ages in list(0:110, c(0, 1, seq(5, 110, by = 5)))) {
    rate <- exp(-9 + 0.08 * ages)
    n <- length(ages)
    rate[n - 0:1] <- 0
    zeros <- make_lt(ages, rate)
    short <- make_lt(ages[1:(n - 2)], rate[1:(n - 2)])
    for (v in c("qx", "lx", "dx", "Lx", "Tx", "ex", "rx")) {
      expect_equal(zeros[[v]][1:(n - 2), 1], short[[v]][, 1])
      expect_true(all(is.na(zeros[[v]][n - 0:1, 1])))
    }
  }
  # Zeros before the last positive rate are kept
  rate <- c(0.01, 0, 0, 0.2, 0.5)
  expect_false(anyNA(make_lt(0:4, rate)$ex))
  # No deaths at all, or only in the first few five-year groups
  expect_true(all(make_lt(0:10, rep(0, 11))$ex == Inf))
  expect_no_error(make_lt(c(0, 1, seq(5, 40, by = 5)), c(0.01, rep(0, 9))))
})
