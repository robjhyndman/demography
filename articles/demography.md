# Introduction to the demography package

The demography package provides functions for demographic analysis,
including life tables, Lee-Carter models, functional data models for
mortality, fertility and migration, and stochastic population
forecasting.

For a tidy interface to similar methods, see the
[vital](https://pkg.robjhyndman.com/vital/) package, which works with
[tsibble](https://tsibble.tidyverts.org) and
[fable](https://fable.tidyverts.org).

``` r

library(demography)
```

## demogdata objects

The basic data object is a `demogdata` object, which contains
age-specific rates (mortality, fertility or migration) along with the
corresponding population numbers, for a set of years. Each series (such
as `female`, `male` and `total`) is stored as a matrix with one row per
age and one column per year.

We will use Norwegian data in the following examples. `nor.mort`
contains mortality rates and exposures to risk for ages 0–110 from 1900
to 2024, and `nor.pop` contains the populations on 1 January from 1900
to 2025. First, let’s collapse the upper ages into a final age group of
100+.

``` r

nor <- set.upperage(nor.mort, 100)
pop <- set.upperage(nor.pop, 100)
nor
#> Mortality data for Norway
#>     Series: total female male
#>     Years: 1900 - 2024
#>     Ages:  0 - 100
```

The rates and populations are stored as lists of matrices.

``` r

names(nor$rate)
#> [1] "total"  "female" "male"
nor$rate$female[1:5, 1:5]
#>       1900     1901     1902     1903     1904
#> 0 0.077791 0.078279 0.063792 0.067009 0.061677
#> 1 0.029012 0.029061 0.023032 0.026030 0.023448
#> 2 0.012284 0.011294 0.009657 0.011186 0.009638
#> 3 0.007857 0.006749 0.006634 0.007455 0.006207
#> 4 0.006237 0.005731 0.004871 0.005903 0.005221
```

Subsets of a `demogdata` object can be obtained with
[`extract.years()`](../reference/extract.years.md) and
[`extract.ages()`](../reference/extract.ages.md), and two objects
covering different years can be joined with
[`combine.demogdata()`](../reference/combine.demogdata.md). The
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) method
converts a `demogdata` object to a data frame in long format, for use
with other packages.

``` r

nor |>
  extract.years(2024) |>
  as.data.frame() |>
  head()
#>   Year Age  Group Mortality Exposure    Deaths
#> 1 2024   0 female  0.001729 26032.62 45.010400
#> 2 2024   1 female  0.000311 25695.91  7.991428
#> 3 2024   2 female  0.000110 27221.60  2.994376
#> 4 2024   3 female  0.000216 27823.15  6.009800
#> 5 2024   4 female  0.000073 27489.56  2.006738
#> 6 2024   5 female  0.000071 28031.62  1.990245
```

## Plots

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
produces rainbow plots (Hyndman and Shang 2010) where each line
represents data for one year, and the variable is plotted against age.
The colours follow the order of the years, from red for the earliest
years to violet for the most recent. Mortality rates are plotted on a
log scale by default.

``` r

plot(nor, series = "female")
```

![Rainbow plot of female mortality rates in Norway,
1900-2024.](demography_files/figure-html/rainbow-1.png)

Plotting against year instead of age, with `plot.type = "time"`, gives
one line per age.

``` r

plot(nor, series = "female", plot.type = "time", xlab = "Year")
```

![Female mortality rates in Norway plotted against year, one line per
age.](demography_files/figure-html/time-1.png)

The populations on 1 January can be used to draw a population pyramid.
Here is the pyramid for 2025.

``` r

pop2025 <- lapply(extract.years(pop, 2025)$pop, drop)
xmax <- max(pop2025$female, pop2025$male)
barplot(-pop2025$female, horiz = TRUE, space = 0, border = NA, col = sexcol["female"],
  xlim = c(-1, 1) * xmax, axes = FALSE, axisnames = FALSE,
  xlab = "Population", ylab = "Age", main = "Norway, 2025")
barplot(pop2025$male, horiz = TRUE, space = 0, border = NA, col = sexcol["male"], add = TRUE, axes = FALSE, axisnames = FALSE)
axis(1, at = pretty(c(-xmax, xmax)), labels = abs(pretty(c(-xmax, xmax))))
axis(2, at = seq(0, 100, by = 20) + 0.5, labels = seq(0, 100, by = 20))
legend("topright", legend = c("Female", "Male"), fill = sexcol, border = NA)
```

![Population pyramid for Norway in
2025.](demography_files/figure-html/pyramid-1.png)

## Life tables and life expectancy

Life tables (Chiang 1984) are produced using the
[`lifetable()`](../reference/lifetable.md) function. By default, a
period life table is computed for each year in the data.

``` r

# Life table for females in Norway in 2000
lifetable(nor, series = "female", years = 2000) |>
  as.data.frame() |>
  head()
#>   year x       mx           qx        lx           dx        Lx       Tx
#> 1 2000 0 0.003282 3.271929e-03 1.0000000 3.271929e-03 0.9969316 81.37541
#> 2 2000 1 0.000277 2.769616e-04 0.9967281 2.760554e-04 0.9965900 80.37848
#> 3 2000 2 0.000309 3.089523e-04 0.9964520 3.078561e-04 0.9962981 79.38189
#> 4 2000 3 0.000133 1.329912e-04 0.9961442 1.324784e-04 0.9960779 78.38559
#> 5 2000 4 0.000168 1.679859e-04 0.9960117 1.673159e-04 0.9959280 77.38952
#> 6 2000 5 0.000033 3.299946e-05 0.9958444 3.286232e-05 0.9958279 76.39359
#>         ex
#> 1 81.37541
#> 2 80.64234
#> 3 79.66454
#> 4 78.68901
#> 5 77.69941
#> 6 76.71238
```

Life expectancy ($`e_x`$ with $`x = 0`$ by default) is computed using
[`life.expectancy()`](../reference/life.expectancy.md), and returned as
a time series.

``` r

e0f <- life.expectancy(nor, series = "female")
e0m <- life.expectancy(nor, series = "male")
plot(e0f, ylim = range(e0f, e0m), col = sexcol["female"], xlab = "Year", ylab = "Life expectancy at birth")
lines(e0m, col = sexcol["male"])
legend("bottomright", legend = c("Female", "Male"), col = sexcol, lty = 1)
```

![Life expectancy at birth for females and males in Norway,
1900-2024.](demography_files/figure-html/e0-1.png)

Cohort life tables follow a birth cohort (or a cohort of a given age in
a given year) through time, using `type = "cohort"`. Here is life
expectancy at age 60 for those who were aged 60 in each year from 1900
to 1984. Each cohort needs to be followed for 40 years to reach age 100,
so later cohorts cannot yet be completed.

``` r

plot(na.omit(life.expectancy(nor, series = "female", type = "cohort", age = 60)),
  xlab = "Year cohort was aged 60", ylab = "Cohort life expectancy at 60", col = sexcol["female"])
```

![Cohort life expectancy at age 60 for Norwegian females, by year in
which the cohort was aged
60.](demography_files/figure-html/cohort-1.png)

## Smoothing

The [`smooth.demogdata()`](../reference/smooth.demogdata.md) function
smooths the rates across age for each year, using penalized regression
splines as in Hyndman and Ullah (2007), but fitted by Poisson likelihood
to the numbers of deaths or births. Mortality rates are smoothed with
monotonic constraints at the older ages by default.

``` r

nor.sm <- smooth.demogdata(nor)
plot(nor, series = "male", years = 1967, type = "p", pch = 1, col = "gray")
lines(nor.sm, series = "male", years = 1967, col = sexcol["male"])
```

![Observed and smoothed mortality rates for males in Norway in
1967.](demography_files/figure-html/smoothing-1.png)

## Lee-Carter models

Lee-Carter models (Lee and Carter 1992) are estimated using the
[`lca()`](../reference/lca.md) function. The model is fitted to one
series at a time. Some young ages had no female deaths in some recent
years, so we use `interpolate = TRUE` to replace the zero rates by
values estimated from neighbouring years.

``` r

lc <- lca(nor, series = "female", interpolate = TRUE)
#> Warning: Replacing zero values with estimates
lc
#> Lee-Carter analysis
#> 
#> Call: lca(data = nor, series = "female", interpolate = TRUE) 
#> 
#> Adjustment method: dt
#> Region: Norway
#> Years in fit: 1900 - 2024
#> Ages in fit: 0 - 100 
#> 
#> Percentage variation explained: 93.6%
```

By default, the time component $`k_t`$ is adjusted so that the fitted
deaths match the observed deaths in each year. Other adjustments are
available via the `adjust` argument. The fitted components can be
plotted.

``` r

plot(lc)
```

![Components from the Lee-Carter model for female mortality in
Norway.](demography_files/figure-html/lc2-1.png)

Forecasts are obtained using the
[`forecast()`](https://generics.r-lib.org/reference/forecast.html)
function, which uses a random walk with drift for $`k_t`$.

``` r

fc_lc <- forecast(lc, h = 20)
plot(fc_lc)
```

![Forecast female mortality rates for Norway from the Lee-Carter model,
2025-2044.](demography_files/figure-html/lc3-1.png)

The forecast mortality rates are stored in a `demogdata` object, so they
can be used with the same functions as the data. For example, the life
expectancy forecasts with 80% prediction intervals are obtained using
[`e0()`](../reference/life.expectancy.md).

``` r

plot(e0(fc_lc, PI = TRUE, nsim = 200), xlab = "Year", ylab = "Life expectancy at birth")
```

![Forecast life expectancy at birth for Norwegian females from the
Lee-Carter model.](demography_files/figure-html/lc4-1.png)

Cohort life tables from a forecast follow each cohort back into the
historical data, so they use observed rates up to the last year of data,
and forecast rates after that. Here are the cohort mortality rates for
females aged 60 in 2004, who will reach age 100 in 2044.

``` r

clt <- lifetable(fc_lc, type = "cohort", ages = 60, years = 2004)
plot(as.numeric(rownames(clt$mx)), clt$mx[, 1],
  log = "y", type = "l", xlab = "Age", ylab = "Mortality rate",
  col = sexcol["female"], main = "Females aged 60 in 2004"
)
abline(v = 60 + 2024 - 2004, lty = 2)
```

![Cohort mortality rates for Norwegian females aged 60 in 2004, observed
to 2024 and forecast after.](demography_files/figure-html/lc5-1.png)

The dashed line shows the end of the observed data. Variations of the
Lee-Carter method are available via [`bms()`](../reference/lca.md)
(Booth et al. 2002) and [`lca()`](../reference/lca.md) with different
values of the `adjust` argument.

## Functional data models

Functional data models (Hyndman and Ullah 2007) are like Lee-Carter
models with more components, applied to the smoothed rates. They are
estimated using [`fdm()`](../reference/fdm.md).

``` r

fit_fdm <- fdm(nor.sm, series = "male", order = 3)
plot(fit_fdm)
```

![Basis functions and coefficients from the functional data model for
male mortality in Norway.](demography_files/figure-html/fdm-1.png)

The top row shows the mean function and the first three basis functions,
and the bottom row shows the corresponding coefficients. By default, six
basis functions are used, although we have chosen three here. Forecasts
are obtained by forecasting each coefficient using a time series model
(ARIMA by default).

``` r

fc_fdm <- forecast(fit_fdm, h = 20)
plot(fc_fdm)
```

![Forecast male mortality rates for Norway from the functional data
model, 2025-2044.](demography_files/figure-html/fdm2-1.png)

The [`models()`](../reference/models.md) function shows the time series
models used for the coefficients, and
[`summary()`](https://rdrr.io/r/base/summary.html) gives accuracy
measures of the fitted model.

``` r

models(fc_fdm)
#> 
#> -- Coefficient 1 --
#> Series: xx[, i] 
#> ARIMA(1,1,0) with drift 
#> 
#> Coefficients:
#>           ar1    drift
#>       -0.1662  -0.1865
#> s.e.   0.0906   0.0537
#> 
#> sigma^2 = 0.4927:  log likelihood = -131.06
#> AIC=268.13   AICc=268.33   BIC=276.59
#> 
#> -- Coefficient 2 --
#> Series: xx[, i] 
#> ARIMA(1,1,0) 
#> 
#> Coefficients:
#>           ar1
#>       -0.4174
#> s.e.   0.0824
#> 
#> sigma^2 = 0.1434:  log likelihood = -55.14
#> AIC=114.27   AICc=114.37   BIC=119.91
#> 
#> -- Coefficient 3 --
#> Series: xx[, i] 
#> ARIMA(1,0,2) with zero mean 
#> 
#> Coefficients:
#>          ar1      ma1     ma2
#>       0.9550  -0.5990  0.1703
#> s.e.  0.0302   0.1003  0.1079
#> 
#> sigma^2 = 0.1383:  log likelihood = -53.04
#> AIC=114.08   AICc=114.41   BIC=125.39
```

## Coherent functional data models

Forecasting each sex separately can lead to diverging forecasts, which
is implausible. A coherent functional data model (Hyndman et al. 2013)
avoids this by modelling the geometric mean of the sex-specific rates
(the “product”) and the ratios of each sex-specific rate to the
geometric mean. The ratios are modelled with stationary time series
models, so the forecast ratios do not diverge.

``` r

fit_coherent <- coherentfdm(nor.sm)
fc_coherent <- forecast(fit_coherent, h = 20)
names(fc_coherent)
#> [1] "female"  "male"    "product" "ratio"
```

The result contains forecasts for each sex, along with the forecasts of
the product and ratios. The forecast life expectancies for females and
males move together.

``` r

e0f_fc <- e0(fc_coherent, series = "female")$mean
e0m_fc <- e0(fc_coherent, series = "male")$mean
plot(e0f, xlim = c(1900, 2044), ylim = range(e0f, e0m, e0f_fc, e0m_fc),
  col = sexcol["female"], xlab = "Year", ylab = "Life expectancy at birth")
lines(e0m, col = sexcol["male"])
lines(e0f_fc, col = sexcol["female"], lty = 2)
lines(e0m_fc, col = sexcol["male"], lty = 2)
legend("bottomright", legend = c("Female", "Male"), col = sexcol, lty = 1)
```

![Life expectancy at birth in Norway, observed to 2024 and coherent
forecasts to 2044, for females and
males.](demography_files/figure-html/coherent2-1.png)

## Fertility

The same models can be applied to fertility rates. `nor.fert` contains
Norwegian fertility rates (births per 1000 women) for ages 12–55 from
1967 to 2024. Fertility rates are smoothed with concavity constraints,
and modelled on a Box-Cox transformed scale ($`\lambda = 0.4`$ by
default).

``` r

fert.sm <- smooth.demogdata(nor.fert)
plot(fert.sm)
```

![Smoothed fertility rates for Norway,
1967-2024.](demography_files/figure-html/fertility-1.png)

The total fertility rate (the average number of children per woman, here
per 1000 women) is computed using [`tfr()`](../reference/tfr.md). Here
are forecasts of the total fertility rate from a functional data model
fitted to the smoothed rates from 2000, with 80% prediction intervals.

``` r

fit_fert <- fdm(extract.years(fert.sm, 2000:2024))
fc_fert <- forecast(fit_fert, h = 20)
plot(tfr(fc_fert, PI = TRUE, nsim = 200), xlab = "Year", ylab = "Total fertility rate (per 1000 women)")
```

![Total fertility rate for Norway from 2000, with forecasts and 80%
prediction intervals to 2044.](demography_files/figure-html/tfr-1.png)

## Stochastic population forecasting

The functions above can be combined to give stochastic population
forecasts with coherent components, as described in Hyndman and Booth
(2008). Following Hyndman and Booth (2008), we use the demographic
growth-balance equations for each sex:
``` math
\begin{aligned}
P_{t+1}(x+1) &= P_t(x) - D_t(x,x+1) + G_t(x,x+1), \qquad x = 0,1,\dots,p-2,\\
P_{t+1}(p+) &= P_t(p-1) + P_t(p+) - D_t(p-1+,p+) + G_t(p-1+,p+),\\
P_{t+1}(0) &= B_t - D_t(B,0) + G_t(B,0),
\end{aligned}
```
where

- $`P_t(x)`$ is the population aged $`x`$ on 1 January of year $`t`$,
  and $`p+`$ denotes the open-ended upper age group;
- $`B_t`$ is the number of births in year $`t`$;
- $`D_t(x,x+1)`$ is the number of deaths in year $`t`$ of persons aged
  $`x`$ at the beginning of year $`t`$, $`D_t(p-1+,p+)`$ is the number
  of deaths in year $`t`$ of persons aged $`p-1`$ and older at the
  beginning of year $`t`$, and $`D_t(B,0)`$ is the number of deaths in
  year $`t`$ of births during year $`t`$;
- $`G_t(x,x+1)`$, $`G_t(p-1+,p+)`$ and $`G_t(B,0)`$ are the
  corresponding numbers of net migrants.

The deaths are estimated from the survivorship ratios of the life table,
and the births from the fertility rates and the female population. Net
migration is then estimated as the residual from the growth-balance
equations, using [`netmigration()`](../reference/netmigration.md).
Future births, deaths and net migrants are simulated from three
functional data models, for mortality, fertility and migration. The
models for mortality and migration are coherent, so that the rates for
males and females do not diverge over time.

The mortality and fertility data end in 2024, so we fit all three models
to data up to 2024, and start the simulation from the population on 1
January 2025.

### Mortality model

We use a coherent functional data model for the smoothed mortality rates
from 1950.

``` r

fit_mortality <- coherentfdm(extract.years(nor.sm, 1950:2024))
```

### Fertility model

For fertility, we use the functional data model fitted above to the
smoothed fertility rates from 2000.

### Net migration model

Net migration is estimated from the mortality and fertility data and the
populations on 1 January, for each year from 1967 to 2024.

``` r

mig <- netmigration(nor, nor.fert, startyearpop = pop)
plot(mig, series = "female", ylab = "Net migration")
```

![Estimated net migration to Norway by age for females,
1967-2024.](demography_files/figure-html/migration-1.png)

Because net migration can be positive or negative, the coherent model
for migration uses the mean and the differences between the sexes,
rather than products and ratios.

``` r

fit_migration <- coherentfdm(mig)
```

### Population simulation

The [`pop.sim()`](../reference/pop.sim.md) function takes the forecasts
from the three models and a starting population, and simulates future
age-sex-specific population numbers. Here we produce 200 sample paths of
the population for the next ten years.

``` r

set.seed(2025)
h <- 10
future <- pop.sim(
  mort = forecast(fit_mortality, h = h),
  fert = forecast(fit_fert, h = h),
  mig = forecast(fit_migration, h = h),
  firstyearpop = pop,
  N = 200
)
dim(future$female)
#> [1] 101  10 200
```

The result contains an array for each sex, with dimensions age
$`\times`$ year $`\times`$ sample path. One sample path is plotted
below, along with the populations from 2010 to 2025 in grey.

``` r

recent <- extract.years(pop, 2010:2025)
matplot(nor$age, recent$pop$female, type = "l", lty = 1, col = "gray",
  xlab = "Age", ylab = "Population", main = "Females")
matlines(nor$age, future$female[, , 1], lty = 1, col = rainbow(h * 1.25)[seq(h)])
```

![Simulated female population by age for one sample path, 2026-2035,
with observed populations from 2010 to 2025 in
grey.](demography_files/figure-html/population_plot-1.png)

The simulated populations can be used to compute any quantities that can
be derived from population numbers by sex and age. For example, here is
the mean age of the population for each future year, averaged over the
sample paths.

``` r

mean_age <- function(x) {
  apply(x, c(2, 3), function(p) sum(p * (nor$age + 0.5)) / sum(p)) |>
    rowMeans()
}
rbind(female = mean_age(future$female), male = mean_age(future$male)) |>
  round(2)
#>         2026  2027  2028  2029  2030  2031  2032  2033  2034  2035
#> female 42.44 42.63 42.84 43.04 43.24 43.44 43.63 43.83 44.02 44.21
#> male   41.08 41.28 41.48 41.68 41.88 42.07 42.26 42.44 42.63 42.81
```

Prediction intervals for the population can be obtained from the
quantiles of the sample paths. For example, here is the population
pyramid for 2035 with a 95% prediction interval.

``` r

pyramid <- function(x, sign) {
  q <- apply(x[, "2035", ], 1, quantile, prob = c(0.025, 0.5, 0.975))
  polygon(sign * c(q[1, ], rev(q[3, ])), c(nor$age, rev(nor$age)), col = adjustcolor("#c14b14", 0.2), border = NA)
  lines(sign * q[2, ], nor$age, col = "#c14b14")
}
xmax <- max(future$female[, "2035", ], future$male[, "2035", ])
plot(NULL, xlim = c(-1, 1) * xmax, ylim = range(nor$age), xaxt = "n",
  xlab = "Population", ylab = "Age", main = "Norway, 2035")
axis(1, at = pretty(c(-xmax, xmax)), labels = abs(pretty(c(-xmax, xmax))))
pyramid(future$female, -1)
pyramid(future$male, 1)
text(c(-1, 1) * xmax * 0.8, 95, c("Female", "Male"))
```

![Population pyramid for Norway in 2035 with 95% prediction
intervals.](demography_files/figure-html/population_pyramid-1.png)

## References

Booth, Heather, John Maindonald, and Len Smith. 2002. “Applying
Lee-Carter Under Conditions of Variable Mortality Decline.” *Population
Studies* 56 (3): 325–36.

Chiang, Chin Long. 1984. *The Life Table and Its Applications*. Robert E
Krieger Publishing Company.

Hyndman, Rob J, and Heather Booth. 2008. “Stochastic Population
Forecasts Using Functional Data Models for Mortality, Fertility and
Migration.” *International J Forecasting* 24 (3): 323–42.
<https://robjhyndman.com/publications/stochastic-population-forecasts/>.

Hyndman, Rob J, Heather Booth, and Farah Yasmeen. 2013. “Coherent
Mortality Forecasting: The Product-Ratio Method with Functional Time
Series Models.” *Demography* 50 (1): 261–83.
<https://robjhyndman.com/publications/coherentfdm/>.

Hyndman, Rob J, and Han Lin Shang. 2010. “Rainbow Plots, Bagplots, and
Boxplots for Functional Data.” *Journal of Computational and Graphical
Statistics* 19 (1): 29–45.
<https://robjhyndman.com/publications/rainbow-fda/>.

Hyndman, Rob J, and Md Shahid Ullah. 2007. “Robust Forecasting of
Mortality and Fertility Rates: A Functional Data Approach.”
*Computational Statistics & Data Analysis* 51 (10): 4942–56.
<https://robjhyndman.com/publications/funcfor/>.

Lee, Ronald D, and Lawrence R Carter. 1992. “Modeling and Forecasting US
Mortality.” *Journal of the American Statistical Association* 87 (419):
659–71.
