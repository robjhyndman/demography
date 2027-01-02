# Changelog

## demography (development version)

- [`combine.demogdata()`](../reference/combine.demogdata.md) matches
  ages correctly when the two objects cover different ages, and stops
  when they share a year
  ([@CustomBooch](https://github.com/CustomBooch),
  [\#67](https://github.com/robjhyndman/demography/issues/67)).
- [`flife.expectancy()`](../reference/life.expectancy.md) of a coherent
  forecast with `series = "total"` accepts a `max.age` below the oldest
  age, and returns historical values for the requested `age` rather than
  at birth ([@CustomBooch](https://github.com/CustomBooch),
  [\#68](https://github.com/robjhyndman/demography/issues/68)).
- [`lifetable()`](../reference/lifetable.md),
  [`life.expectancy()`](../reference/life.expectancy.md) and
  [`flife.expectancy()`](../reference/life.expectancy.md) combine
  forecast rates above `max.age` using the last observed populations,
  instead of dropping them, which made life expectancy jump at the start
  of the forecasts.
- `flife.expectancy(type = "cohort", series = "total")` of a coherent
  forecast follows cohorts back into the fitted data, as for the other
  series, and works with `PI = TRUE`.
- [`coherentfdm()`](../reference/coherentfdm.md) keeps the population of
  each group, not their sum. Life expectancy of a coherent forecast with
  `series = "total"` now uses the observed sex ratios; it previously
  assumed equal numbers of females and males at every age, making it too
  low.
- Prediction intervals for each group in
  [`coherentfdm()`](../reference/coherentfdm.md) forecasts, including
  after [`update()`](../reference/update.md), are no longer twice as
  wide as they should be on the transformed (usually log) scale
  ([@tomo3141592653](https://github.com/tomo3141592653),
  [\#70](https://github.com/robjhyndman/demography/issues/70)).
- [`pop.sim()`](../reference/pop.sim.md) uses the deaths at age 1, not
  those at age 0 a second time, for the cohort moving from age 0 to
  age 1. It previously removed too many infants
  ([@SpiliosDimakopoulos](https://github.com/SpiliosDimakopoulos),
  [\#71](https://github.com/robjhyndman/demography/issues/71)).
- [`summary()`](https://rdrr.io/r/base/summary.html) of an
  [`lca()`](../reference/lca.md) or [`bms()`](../reference/lca.md) fit
  gives the same error measures for every `restype`. With
  `restype = "rates"` or `"deaths"` it previously treated the fitted
  rates or deaths as log rates
  ([@SpiliosDimakopoulos](https://github.com/SpiliosDimakopoulos),
  [\#72](https://github.com/robjhyndman/demography/issues/72)).
- [`lca()`](../reference/lca.md) and [`bms()`](../reference/lca.md)
  label `kt`, the log rates, fitted values and residuals with the years
  used in the fit. The labels could previously start at the first value
  of `years`, even if the data start later
  ([@SpiliosDimakopoulos](https://github.com/SpiliosDimakopoulos),
  [\#73](https://github.com/robjhyndman/demography/issues/73)).
- [`lifetable()`](../reference/lifetable.md) gives the right `rx` for
  data in five-year age groups that start above age 0
  ([@SpiliosDimakopoulos](https://github.com/SpiliosDimakopoulos),
  [\#74](https://github.com/robjhyndman/demography/issues/74)).
- [`lifetable()`](../reference/lifetable.md) assumes a constant force of
  mortality in age groups where the death rate is so high that `qx`
  would be 1 or more. This previously gave negative `lx` and missing
  life expectancies at the oldest ages, most often with five-year age
  groups or `max.age` above 100.
- [`lifetable()`](../reference/lifetable.md) ends at the last age with a
  positive death rate, and later ages are missing. A death rate of 0 in
  the final age group previously gave infinite life expectancy at every
  age.

## demography 3.0.0

CRAN release: 2026-12-18

### Breaking changes

- [`lca()`](../reference/lca.md) and [`bms()`](../reference/lca.md) fits
  now store log rates, not rates, in their `y` component. The rates are
  still stored in the component named after the series (e.g., `total`).
- [`pop.sim()`](../reference/pop.sim.md) labels each simulated year by
  the year of the population it gives, so the first is one year later
  than before. The female array is now labelled by year too
  ([\#30](https://github.com/robjhyndman/demography/issues/30)).
- `smooth.demogdata(weight = TRUE)` smooths mortality rates by Poisson
  likelihood, keeping cells with no deaths or with rates above 1. This
  removes the upward bias in smoothed rates of small populations
  ([@sinafala](https://github.com/sinafala),
  [\#62](https://github.com/robjhyndman/demography/issues/62)). With
  `method = "cspline"`, the smoothing parameter is then chosen
  automatically and `lambda` is ignored.
- [`smooth.demogdata()`](../reference/smooth.demogdata.md) also smooths
  fertility rates by Poisson likelihood by default, keeping ages with no
  births and reproducing the observed number of births. `lambda` is then
  ignored; use `weight = FALSE` for the previous method.
- `smooth.demogdata(method = "msplinecobs")` is deprecated; use
  `method = "mspline"` instead.

### New features

- New datasets `nor.mort`, `nor.pop` and `nor.fert` contain Norwegian
  mortality (1900-2024), population (1900-2025) and fertility
  (1967-2024) data.
- New vignette introduces the package
  ([@antagomir](https://github.com/antagomir),
  [\#15](https://github.com/robjhyndman/demography/issues/15)).
- New [`hfd.fx()`](../reference/hfd.fx.md) reads fertility data from the
  Human Fertility Database, as [`hmd.mx()`](../reference/hmd.md) does
  for mortality data from the Human Mortality Database
  ([\#1](https://github.com/robjhyndman/demography/issues/1)).

### Minor improvements and fixes

- forecast 9.1.0 or later is now required, so that
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) works for all
  [`coherentfdm()`](../reference/coherentfdm.md) forecasts instead of
  sometimes stopping with “‘ar’ part of model is not stationary”
  ([@sinafala](https://github.com/sinafala),
  [\#63](https://github.com/robjhyndman/demography/issues/63)).
- ftsa 6.4 or later is now required, so that `fdm(method = "M")` fits
  can be forecast ([@zjyap88](https://github.com/zjyap88),
  [\#55](https://github.com/robjhyndman/demography/issues/55)).
- [`compare.demogdata()`](../reference/compare.demogdata.md) combines
  forecast rates above age 100 using the observed populations, as it
  does for the data, instead of warning and cutting them off at age 100.
- [`e0()`](../reference/life.expectancy.md) explains that it needs data
  from age 0 and points to `flife.expectancy(age = )` for other ages
  ([\#9](https://github.com/robjhyndman/demography/issues/9)).
- `fdm(transform = FALSE)` forecasts stay on the scale of the data; they
  were previously back-transformed, making them far too large.
  [`coherentfdm()`](../reference/coherentfdm.md) stops with an error for
  `transform = FALSE`.
- `forecast.fdm(pimethod = "nonparametric")` reverses the model’s
  Box-Cox transformation rather than always taking exponentials.
- [`hfd.fx()`](../reference/hfd.fx.md),
  [`hmd.mx()`](../reference/hmd.md), [`hmd.pop()`](../reference/hmd.md)
  and [`hmd.e0()`](../reference/hmd.md) download each dataset only once
  per session.
- `lca(adjust = "dt")` and `lca(adjust = "e0")` record years where no
  k_t can be found in a new `adjust.failed` component, with one summary
  warning, and use the closest k_t found there instead of stopping
  ([@sinafala](https://github.com/sinafala),
  [\#64](https://github.com/robjhyndman/demography/issues/64)).
- `lca(chooseperiod = TRUE)` and [`bms()`](../reference/lca.md) return
  fitted values and residuals of the type set by `restype`, and the
  user’s call ([@HoxD](https://github.com/HoxD),
  [\#56](https://github.com/robjhyndman/demography/issues/56)).
- `lca(interpolate = TRUE)` and `compare.demogdata(interpolate = TRUE)`
  estimate ages with no positive rate in any year from neighbouring
  ages, with a warning. Without interpolation,
  [`lca()`](../reference/lca.md) stops with an error naming any ages
  with zero or missing rates
  ([\#5](https://github.com/robjhyndman/demography/issues/5)).
- `lifetable(type = "cohort")` of a forecast from
  [`forecast.fdm()`](../reference/forecast.fdm.md) or
  [`forecast.lca()`](../reference/forecast.lca.md) follows each cohort
  back into the fitted data, so cohorts born before the forecast period
  can be completed ([@spedygiorgio](https://github.com/spedygiorgio),
  [\#17](https://github.com/robjhyndman/demography/issues/17)).
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) for functional
  model forecasts uses its `seed` argument, and simulates nearly
  constant coefficients without noise instead of failing
  ([@sinafala](https://github.com/sinafala),
  [\#65](https://github.com/robjhyndman/demography/issues/65)).
- [`summary()`](https://rdrr.io/r/base/summary.html) of
  [`fdm()`](../reference/fdm.md) and
  [`coherentfdm()`](../reference/coherentfdm.md) forecasts computes
  error measures on matching scales, rather than comparing log rates
  with rates, and labels coherent results by component.
- Bug fixes.
- Documentation improvements.

## demography 2.0.1

CRAN release: 2025-10-06

- Updated HMDHFDplus dependency to v2.08+.

## demography 2.0

CRAN release: 2023-02-08

- Updated hmd functions due to changes at mortality.org. Now using
  HMDHFDplus for downloads.
- Added functions to convert `lifetable` and `demogdata` objects to data
  frames.
- Added pkgdown site.

## demography 1.22

CRAN release: 2019-04-22

- Made compatible with latest rainbow and ftsa packages.

## demography 1.21

CRAN release: 2019-01-18

- Using https for HMD.
- Roxygenized all documentation.
- Made compatible with latest forecast package.

## demography 1.20

CRAN release: 2017-04-25

- Removed dependency on ftsa now that we no longer need a special median
  function.

## demography 1.19

CRAN release: 2017-02-16

- Lots of clean up to conform to CRAN policy.
- Fixed conflicts with some packages.
- Added total life expectancy for
  [`coherentfdm()`](../reference/coherentfdm.md).
- Added PI for coherent total life expectancy.

## demography 1.18

CRAN release: 2014-09-15

- Updated [`lca()`](../reference/lca.md) with “fertility” data.
- Modified handling of warnings in
  [`forecast.fdm()`](../reference/forecast.fdm.md).
- Fixed problem in [`simulate()`](https://rdrr.io/r/stats/simulate.html)
  when there are too many missing values in residuals. Now all missing
  residuals are set to 0.
- Better handling of weights in
  [`forecast.fdm()`](../reference/forecast.fdm.md).
- Allowed [`lca()`](../reference/lca.md) to handle data that is observed
  less frequently than annually.

## demography 1.17

CRAN release: 2014-02-01

- Fix for [`smooth.demogdata()`](../reference/smooth.demogdata.md)
  caused by changes in mgcv package.

## demography 1.16

CRAN release: 2013-12-17

- Fixed bug in [`pop.sim()`](../reference/pop.sim.md) when no migration
  data was used.
- Added [`hmd.pop()`](../reference/hmd.md) to read population data from
  www.mortality.org.
- Fixed a bug in [`forecast.fdm()`](../reference/forecast.fdm.md) when
  the time series frequency is greater than 1.
- Added `scale` argument to
  [`read.demogdata()`](../reference/read.demogdata.md).
- Fixed problems in forecasting cohort life expectancy.
- Improved documentation for
  [`read.demogdata()`](../reference/read.demogdata.md).
- Corrected a bug in
  [`smooth.demogdata()`](../reference/smooth.demogdata.md) in the
  default definition of `age.grid`.

## demography 1.15

CRAN release: 2013-08-21

- [`smooth.demogdata()`](../reference/smooth.demogdata.md) will no
  longer return NAs for fertility data. Instead, the fertility rate for
  the nearest age with positive rate is used.
- Fixed occasional bug in computing life expectancy prediction intervals
  from coherent fdm model.
- Changed the way missing values are handled at the ends of the age
  range when smoothing.
- Allowed missing values when using [`fdm()`](../reference/fdm.md).

## demography 1.14

CRAN release: 2012-10-26

- Minor changes to lifetable calculation.
- Replaced [`cm.spline()`](../reference/cm.spline.md) and
  [`cm.splinefun()`](../reference/cm.spline.md) with wrappers to
  [`spline()`](https://rdrr.io/r/stats/splinefun.html) and
  [`splinefun()`](https://rdrr.io/r/stats/splinefun.html), now that
  these include hyman filtering.

## demography 1.13

CRAN release: 2012-08-06

- Generalized [`lca()`](../reference/lca.md) with e0 adjustment to allow
  starting ages other than 0.
- Modified [`forecast.fdmpr()`](../reference/forecast.fdmpr.md) to allow
  better control of fractional differencing parameter.
- Modified [`tfr()`](../reference/tfr.md) to be more robust to series
  names other than “female”.
- Fixed bug in production of prediction intervals in
  [`flife.expectancy()`](../reference/life.expectancy.md) from an `lca`
  object.
- Added Simon Wood and R Core Team as contributing authors.

## demography 1.12

CRAN release: 2012-04-24

- Removed partial arg matching throughout.
- Added updating methods for `fmforecast` and `fmforecast2` classes.

## demography 1.11

CRAN release: 2012-01-31

- Added `warnings` option to
  [`forecast.fdm()`](../reference/forecast.fdm.md).
- Fixed rare error in [`forecast.fdm()`](../reference/forecast.fdm.md).
- Fixed incorrect label returned by
  [`sex.ratio()`](../reference/sex.ratio.md).

## demography 1.10

CRAN release: 2011-10-18

- `show.labels` argument dropped from
  [`plot.demogdata()`](../reference/plot.demogdata.md) as the facility
  has been dropped by `plot.fds()` in the rainbow package.
- Fixed a bug in [`lifetable()`](../reference/lifetable.md) when dealing
  with age groups of more than 1 year.
- Fixed bug in [`plot.demogdata()`](../reference/plot.demogdata.md) when
  logarithms of zero rates are calculated.

## demography 1.09-1

CRAN release: 2011-02-17

- Extended [`flife.expectancy()`](../reference/life.expectancy.md) for
  use when there is insufficient historical data to compute cohort life
  expectancy.
- Fixed a bug in [`flife.expectancy()`](../reference/life.expectancy.md)
  when `type = "cohort"`.

## demography 1.08

CRAN release: 2011-02-15

- Fixed bug in [`plot.fmforecast()`](../reference/plot.fmforecast.md)
  when plotting coefficients from `lca` object.
- Fixed several bugs in
  [`flife.expectancy()`](../reference/life.expectancy.md) for
  forecasting cohort life expectancy.
- Fixed bug in [`lifetable()`](../reference/lifetable.md) when
  `type = "cohort"` and ages of length 1 to give one additional year.

## demography 1.07

CRAN release: 2010-11-04

- Modified signs of basis functions and coefficients in
  [`fdm()`](../reference/fdm.md) to make interpretation easier. This
  does not affect final forecasts as the signs cancel.
- Fixed bug in [`forecast.fdm()`](../reference/forecast.fdm.md) after
  fitting with `weight = TRUE`.
- In [`forecast.fdmpr()`](../reference/forecast.fdmpr.md), restricted
  ARFIMA forecasts for coherent models to use data only from the last
  `K` years where `K` can be specified.

## demography 1.06

CRAN release: 2010-10-14

- Fixed errors in help file for [`hmd.e0()`](../reference/hmd.md).
- Fixed bug in [`forecast.fdm()`](../reference/forecast.fdm.md) after
  fitting with `weight = TRUE`.

## demography 1.05

CRAN release: 2010-09-30

- Modified [`lifetable()`](../reference/lifetable.md) for
  `type = "cohort"` to prevent partial lifetables being produced unless
  explicitly requested.
- Added [`hmd.e0()`](../reference/hmd.md) function.

## demography 1.04

CRAN release: 2010-09-22

- Fixed bugs in the use of weights in [`fdm()`](../reference/fdm.md) and
  [`smooth.demogdata()`](../reference/smooth.demogdata.md).
- Lifetable functions rewritten to remove bugs and add additional
  functionality for cohort lifetables.
- Improved speed of PI calculations in
  [`e0()`](../reference/life.expectancy.md).
- Added [`flife.expectancy()`](../reference/life.expectancy.md).

## demography 1.03

CRAN release: 2010-08-24

- Improved documentation for [`hmd.mx()`](../reference/hmd.md).

## demography 1.02

CRAN release: 2010-08-14

- Changed some examples in the help file for
  [`bms()`](../reference/lca.md) to enable the CRAN checks to run
  faster.

## demography 1.0

CRAN release: 2010-08-12

- First version on CRAN.
- Added [`summary()`](https://rdrr.io/r/base/summary.html) functions for
  `fmforecast`, `fmforecast2`, `fdmpr` and `demogdata` objects.
- Added e0 prediction intervals for `lca` objects.
- Added `model()` functions.
- Fixed [`coherentfdm()`](../reference/coherentfdm.md) to allow use with
  migration data.
- Fixed `forecast.fmforecast2()` to allow use with migration data.
- Fixed [`simulate.fmforecast2()`](../reference/simulate.fmforecast.md)
  to allow use with migration data.
- Updated [`pop.sim()`](../reference/pop.sim.md) to take coherent inputs
  for mortality and migration.
- Added simulation of `lca` objects.
- Fixed lots of bugs.
- Changed name of [`hmd()`](../reference/hmd.md) to
  [`hmd.mx()`](../reference/hmd.md) to anticipate other `hmd.xx()`
  functions in the future.

## demography v0.999 (30 July 2010)

- [`e0()`](../reference/life.expectancy.md) rewritten to allow
  calculation from [`coherentfdm()`](../reference/coherentfdm.md)
  results, and to correct the computation of prediction intervals. These
  are now done using simulations which are much slower than what was
  done previously, but they are correct (unlike in previous versions).
  Set the argument `PI = TRUE` to compute prediction intervals.
- [`tfr()`](../reference/tfr.md) rewritten to correct the computation of
  prediction intervals. These are now done using simulations which are
  much slower than what was done previously, but they are correct
  (unlike in previous versions). Set the argument `PI = TRUE` to compute
  prediction intervals.

## demography v0.998 (21 May 2010)

- Bug fixes in [`coherentfdm()`](../reference/coherentfdm.md) and to
  make [`hmd()`](../reference/hmd.md) visible.

## demography v0.997 (12 May 2010)

- The package now depends on the ftsa and rainbow packages. All
  duplicate functions have been omitted.
- A new function [`hmd()`](../reference/hmd.md) allows data to be
  downloaded directly from the Human Mortality Database.
- A new function [`coherentfdm()`](../reference/coherentfdm.md) and an
  associated forecast method allows coherent forecasting for groups of
  functional data.
- Some minor bug fixes.

## demography v0.996 (29 March 2010)

- Fixed bug in [`lca()`](../reference/lca.md) and added warning to
  [`lifetable()`](../reference/lifetable.md).

## demography v0.995 (4 March 2009)

- Fixed bug in [`pop.sim()`](../reference/pop.sim.md).

## demography v0.994 (26 February 2009)

- Corrected lifetable calculations to work when the sex is unknown.

## demography v0.993 (4 August 2008)

- Corrected [`combine.demogdata()`](../reference/combine.demogdata.md)
  to produce a “pop” object when possible, and modified associated help
  file accordingly.
- Updated the [`lifetable()`](../reference/lifetable.md) function to
  allow five-year age groups.

## demography v0.992 (3 July 2008)

- Allowed greater flexibility in fitting stationary coefficients to only
  some components, and using [`ar()`](https://rdrr.io/r/stats/ar.html)
  for stationary models.
- Changed the default number of terms in an
  [`fdm()`](../reference/fdm.md) or `ftsm()` model to 6 rather than 3.
- Bug in [`smooth.demogdata()`](../reference/smooth.demogdata.md) fixed
  and made compatible with latest version of mgcv package.
- Added color control in `plot.ftsm()` and `plot.fdm()`.

## demography v0.991 (12 May 2008)

- Prediction intervals for `fdm` objects now allowed using structural
  time series and random walks with drift.
- Changed default forecasting method to “arima” in
  [`forecast.fdm()`](../reference/forecast.fdm.md) and
  `forecast.ftsm()`.
- Corrected time component of coefficients from
  [`forecast.fdm()`](../reference/forecast.fdm.md).

## demography v0.99

- Bug fixes in [`smooth.demogdata()`](../reference/smooth.demogdata.md).
- Bug fix in [`forecast.fdm()`](../reference/forecast.fdm.md) to allow
  `method = "ets.na"` to work again.

## demography v0.98

- Updated documentation to conform to new CRAN rules.
- Added population forecasting functions as described in Hyndman and
  Booth (2007).
- Modified the internals of
  [`smooth.demogdata()`](../reference/smooth.demogdata.md) to take
  account of changes in the R base and stats packages.
- A few bug fixes.

## demography v0.97

- Many changes to documentation and functions to satisfy CRAN checks.
- Updated all forecasting functions to work with v1.0 of the forecast
  package. Check help files as some syntax has changed.
- Various bug fixes.

## demography v0.96

- [`smooth.demogdata()`](../reference/smooth.demogdata.md) slightly
  modified to give better results.
- Bug fixes in various functions.
- [`smooth.demogdata()`](../reference/smooth.demogdata.md) handles
  age-grouping better.
- [`smooth.demogdata()`](../reference/smooth.demogdata.md) no longer
  crashes if all age groups have zero population in a year.

## demography v0.95

- Most data have now been taken out of the package (as it is now
  publicly available). The only data sets in the demography package are
  `fr.mort` (French mortality) and `aus.fert` (Australian fertility).
- The package now handles fertility, mortality and migration data. The
  basic data class is “demogdata” and `demogdata$type` indicates the
  type of demographic data.
- Many functions have been revised to handle the new data structures.
  However, I’ve tried to keep the calling syntax the same. If existing
  code no longer works, check the help files first.
- `fmm()` has been renamed as [`fdm()`](../reference/fdm.md) as it now
  fits functional demographic models (and not only functional mortality
  models).
- `read.mortality()` has been renamed as
  [`read.demogdata()`](../reference/read.demogdata.md). Similarly, other
  functions of the form `xxx.mortality()` are now called
  `xxx.demogdata()`.
- [`smooth.demogdata()`](../reference/smooth.demogdata.md) now handles
  various types of smoothing and smoothing constraints. See the help
  file for details. It tries to do something appropriate depending on
  the type of data passed. At the moment, it only handles mortality and
  fertility data.
- I’ve added [`tfr()`](../reference/tfr.md) to compute total fertility
  rates, and [`isfe()`](../reference/isfe.md) to compute the Integrated
  Squared Forecast Error for different model orders.
- The documentation has been revised in many places, and several
  references added.
- All these changes have almost certainly introduced new errors.
