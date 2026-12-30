fr <- extract.years(fr.mort, 2000:2006)

deaths_by_series <- function(x) {
  sapply(names(x$rate), function(s) sum(x$rate[[s]] * x$pop[[s]], na.rm = TRUE))
}

test_that("demogdata() builds an object and checks its inputs", {
  rates <- matrix(1:6 / 100, 3, 2)
  pop <- matrix(100, 3, 2)
  x <- demogdata(rates, pop, 0:2, 2001:2002, "mort", "Somewhere", "female")
  expect_s3_class(x, "demogdata")
  expect_equal(x$type, "mortality")
  expect_equal(x$lambda, 0)
  expect_equal(x$rate$female, rates, ignore_attr = TRUE)
  expect_equal(dimnames(x$pop$female), list(c("0", "1", "2"), c("2001", "2002")))

  expect_equal(demogdata(rates, pop, 0:2, 2001:2002, "fertility", "a", "female")$lambda, 0.4)
  expect_equal(demogdata(rates, pop, 0:2, 2001:2002, "migration", "a", "female")$lambda, 1)
  p <- demogdata(rates, pop, 0:2, 2001:2002, "population", "a", "female")
  expect_null(p$rate)

  expect_error(demogdata(rates, matrix(1, 3, 3), 0:2, 2001:2002, "mortality", "a", "b"), "different size")
  expect_error(demogdata(rates, pop, 0:3, 2001:2002, "mortality", "a", "b"), "Number of ages")
  expect_error(demogdata(rates, pop, 0:2, 2001, "mortality", "a", "b"), "Number of years")
  expect_warning(demogdata(rates, pop, 0:2, 2001:2002, "zzz", "a", "b", lambda = 1), "Unknown type")
})

test_that("read.demogdata() reads rates and populations written in long format", {
  x <- extract.ages(extract.years(fr.mort, 2004:2006), 0:5, combine.upper = FALSE)
  write_long <- function(mats) {
    file <- tempfile()
    grid <- expand.grid(Age = x$age, Year = x$year)
    df <- data.frame(
      Year = grid$Year, Age = grid$Age,
      Female = c(mats$female), Male = c(mats$male), Total = c(mats$total)
    )
    # Two header lines, as in HMD files
    writeLines(c("Country, rates", ""), file)
    suppressWarnings(utils::write.table(df, file, append = TRUE, row.names = FALSE, quote = FALSE))
    file
  }
  ratefile <- write_long(x$rate)
  popfile <- write_long(x$pop)
  r <- read.demogdata(ratefile, popfile, type = "mortality", label = "France")
  expect_s3_class(r, "demogdata")
  expect_equal(r$year, 2004:2006)
  expect_equal(r$age, 0:5)
  expect_setequal(names(r$rate), c("female", "male", "total"))
  for (s in names(x$rate)) {
    expect_equal(r$rate[[s]], x$rate[[s]])
    expect_equal(r$pop[[s]], x$pop[[s]])
  }

  # Rates given per 1000 are rescaled
  r1000 <- read.demogdata(write_long(lapply(x$rate, `*`, 1000)), popfile,
    type = "mortality", label = "France", max.mx = 1e4, scale = 1000
  )
  expect_equal(r1000$rate$male, x$rate$male)

  # Population names in the same order as the rates take the rate names
  popfile2 <- tempfile()
  writeLines(sub("Female Male Total", "F M T", readLines(popfile)), popfile2)
  expect_warning(
    r2 <- read.demogdata(ratefile, popfile2, type = "mortality", label = "France"),
    "Population names different"
  )
  expect_equal(r2$pop, r$pop)

  # A population file with fewer, differently named series keeps its own names
  popfile3 <- tempfile()
  pop3 <- utils::read.table(popfile, header = TRUE, skip = 2)[, c("Year", "Age", "Male", "Female")]
  writeLines(c("Country, pop", ""), popfile3)
  suppressWarnings(utils::write.table(pop3, popfile3, append = TRUE, row.names = FALSE, quote = FALSE))
  r3 <- suppressWarnings(read.demogdata(ratefile, popfile3, type = "mortality", label = "France"))
  expect_named(r3$pop, c("male", "female"))
  expect_equal(r3$pop$male, x$pop$male)
})

test_that("extract.years() and extract.ages() subset all series", {
  x <- extract.years(fr.mort, c(2001, 2003, 1700))
  expect_equal(x$year, c(2001, 2003))
  expect_equal(x$pop$female, fr.mort$pop$female[, c("2001", "2003")])
  expect_error(extract.years(fr.mort, 1700), "No data available")

  y <- extract.ages(fr, 10:20, combine.upper = FALSE)
  expect_equal(y$age, 10:20)
  expect_equal(y$rate$male, fr$rate$male[as.character(10:20), ])
  expect_equal(dim(y$pop$total), c(11, 7))
})

test_that("set.upperage() combines the oldest ages, keeping deaths and exposures", {
  y <- set.upperage(fr, 90)
  expect_equal(max(y$age), 90)
  expect_equal(rownames(y$rate$male)[nrow(y$rate$male)], "90+")
  expect_equal(colSums(y$pop$female), colSums(fr$pop$female))
  expect_equal(deaths_by_series(y), deaths_by_series(fr))
  # Below the open interval nothing changes
  expect_equal(y$rate$male[1:90, ], fr$rate$male[1:90, ])

  # extract.ages() with combine.upper does the same
  expect_equal(extract.ages(fr, 0:90), y)
  expect_identical(set.upperage(fr, 110), fr)
  expect_error(set.upperage(fr, 200), "max.age too large")

  # Smoothed data keep one observational variance per age, the open group
  # taking the variance at max.age
  sm <- extract.years(fr.sm, 2000:2006)
  y <- set.upperage(sm, 90)
  for (s in names(sm$rate)) {
    expect_equal(dim(y$obs.var[[s]]), dim(y$rate[[s]]))
    expect_equal(dimnames(y$obs.var[[s]]), dimnames(y$rate[[s]]))
    expect_equal(unname(y$obs.var[[s]]), unname(sm$obs.var[[s]][1:91, ]))
  }
  expect_equal(extract.ages(sm, 0:90), y)
})

test_that("combine.demogdata() joins consecutive years", {
  early <- extract.years(fr, 2000:2002)
  late <- extract.years(fr, 2003:2006)
  x <- combine.demogdata(late, early)
  expect_equal(x$year, fr$year)
  expect_equal(x$type, "mortality")
  for (s in names(fr$rate)) {
    expect_equal(x$rate[[s]], fr$rate[[s]], ignore_attr = TRUE)
    expect_equal(x$pop[[s]], fr$pop[[s]], ignore_attr = TRUE)
  }
  expect_error(combine.demogdata(fr, fr), "Years overlap")
  expect_error(combine.demogdata(fr, aus.fert), "same type")
  expect_error(combine.demogdata(fr, list()), "Not demogdata")
})

test_that("print() and summary() describe the data", {
  out <- capture.output(print(fr))
  expect_equal(out[1], "Mortality data for FRATNP")
  expect_match(out[2], "total female male")
  expect_match(out[3], "2000 - 2006")
  expect_match(out[4], "0 - 110")
  expect_equal(capture.output(summary(fr)), out)
  expect_match(capture.output(print(nor.pop))[1], "Population data for Norway")
})

test_that("mean() and median() average the transformed rates over years", {
  x <- extract.ages(fr, 0:100)
  m <- mean(x, series = "male")
  expect_equal(m$x, x$age)
  expect_equal(m$y, rowMeans(log(x$rate$male)))
  expect_equal(mean(x, series = "male", transform = FALSE)$y, rowMeans(x$rate$male))

  med <- median(x, series = "female")
  expect_equal(med$x, x$age)
  expect_length(med$y, length(x$age))
  # The L1 median lies within the range of the yearly curves
  lr <- log(x$rate$female)
  expect_true(all(med$y >= apply(lr, 1, min) - 1e-8 & med$y <= apply(lr, 1, max) + 1e-8))
})

test_that("sex.ratio() divides male by female rates", {
  sr <- sex.ratio(fr)
  expect_s3_class(sr, "fts")
  expect_equal(sr$y, fr$rate$male / fr$rate$female, ignore_attr = TRUE)
  expect_equal(sr$x, fr$age)

  fc <- forecast(coherentfdm(extract.years(fr.sm, 1960:2006), order1 = 2, order2 = 2), h = 5)
  sr <- sex.ratio(fc)
  expect_equal(sr$y, fc$male$rate$male / fc$female$rate$female, ignore_attr = TRUE)
  expect_error(sex.ratio(list()), "Unknown class")
})

test_that("as.data.frame() gives one row per year, age and series", {
  df <- as.data.frame(fr)
  expect_equal(nrow(df), 3 * length(fr$age) * length(fr$year))
  expect_named(df, c("Year", "Age", "Group", "Mortality", "Exposure", "Deaths"))
  row <- df[df$Year == 2003 & df$Age == 50 & df$Group == "male", ]
  expect_equal(row$Mortality, fr$rate$male["50", "2003"], ignore_attr = TRUE)
  expect_equal(row$Exposure, fr$pop$male["50", "2003"], ignore_attr = TRUE)
  expect_equal(row$Deaths, row$Mortality * row$Exposure)
})

test_that("combine.demogdata() keeps the ages in both objects", {
  early <- extract.years(fr, 2000:2002)
  late <- extract.ages(extract.years(fr, 2003:2006), 20:60, combine.upper = FALSE)
  expect_equal(
    combine.demogdata(early, late)$rate$female,
    extract.ages(fr, 20:60, combine.upper = FALSE)$rate$female
  )
  expect_error(combine.demogdata(extract.ages(early, 0:10, combine.upper = FALSE), late), "No ages in common")
  expect_error(combine.demogdata(extract.years(fr, 2000:2003), late), "Years overlap")
})
