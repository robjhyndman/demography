# Create smooth demogdata functions

Smooth demogdata data using one of four methods depending on the value
of `method`

## Usage

``` r
smooth.demogdata(
  data,
  method = switch(data$type, mortality = "mspline", fertility = "cspline", migration =
    "loess"),
  age.grid,
  power = switch(data$type, mortality = 0.4, fertility = 1, migration = 1),
  b = 65,
  k = 30,
  span = 0.2,
  lambda = 1e-10,
  interpolate = FALSE,
  weight = data$type != "migration",
  obs.var = "empirical"
)
```

## Arguments

- data:

  Demogdata object such as created using
  [`read.demogdata()`](read.demogdata.md).

- method:

  Method of smoothing. Possibilities: `"mspline"` (monotonic regression
  splines), `"cspline"` (concave regression splines), `"spline"`
  (unconstrained regression splines), `"loess"` (local quadratic using
  [`loess()`](https://rdrr.io/r/stats/loess.html)).

- age.grid:

  Ages to use for smoothed curves. Default is single years over a
  slightly greater range than the unsmoothed data.

- power:

  Power transformation for age variable before smoothing. Default is 0.4
  for mortality data and 1 (no transformation) for fertility or
  migration data.

- b:

  Lower age for monotonicity if `method=="mspline"`. Above this, the
  smooth curve is assumed to be monotonically increasing.

- k:

  Number of knots to use for penalized regression spline estimate.
  Ignored if `method=="loess"`.

- span:

  Span for loess smooth if `method=="loess"`.

- lambda:

  Penalty for constrained regression spline if `method=="cspline"` and
  `weight=FALSE`.

- interpolate:

  If `interpolate==TRUE`, a linear interpolation is used instead of
  smoothing.

- weight:

  If TRUE, uses weighted smoothing.

- obs.var:

  Method for computing observational variance. Possible values:
  “empirical” or “theoretical”.

## Value

Demogdata object identical to `data` except all rate matrices are
replaced with smooth versions and pop matrices are replaced with
disaggregated population estimates obtained using monotonic spline
interpolation applied to the cumulative population data. Weight matrices
are also added to the object showing the inverse variances of the
estimated smooth curves.

## Details

The value of `method` determines the type of smoothing used.

- method="mspline":

  Weighted penalized regression splines with a monotonicity constraint.
  The curves are monotonically increasing for age greater than b.
  Smoothness controlled by `k`. Methodology based on Wood (1994). Code
  calls [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) for the
  basic computations.

- method="cspline":

  Regression splines with a concavity constraint. If `weight=TRUE`,
  penalized regression splines are fitted by Poisson likelihood as
  described below. Otherwise, unweighted regression B-splines are used,
  with smoothness controlled by `lambda`, based on He and Ng (1999).
  Code then calls
  [`cobs::cobs()`](https://rdrr.io/pkg/cobs/man/cobs.html) for the basic
  computations.

- method="spline":

  Unconstrained weighted penalized regression splines. Equivalent to
  "mspline" but with `b=Inf`.

- method="loess":

  Weighted locally quadratic regression. Smoothness controlled by span.
  Code calls [`loess()`](https://rdrr.io/r/stats/loess.html) for the
  basic computations.

For mortality data with `weight=TRUE`, and for fertility data with
`weight=TRUE` and `method="cspline"`, the log rates are smoothed by
maximising the Poisson likelihood of the deaths or births given the
population exposures. Cells with no deaths or births are therefore
retained in the fit. For `"mspline"`, `"spline"` and `"cspline"`,
penalized regression splines are used with the relevant constraint, and
the smoothing parameter is chosen by REML, so `lambda` is ignored. For
`"loess"`, iteratively reweighted least squares is used around the loess
smoother.

## Author

Rob J Hyndman

## Examples

``` r
france.sm <- smooth.demogdata(extract.years(fr.mort, 1980:1997))
plot(france.sm)

plot(fr.mort, years = 1980, type = "p", pch = 1)
lines(france.sm, years = 1980, col = 2)
```
