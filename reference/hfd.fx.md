# Read data from HFD and construct a fertility demogdata object

`hfd.fx` reads period age-specific fertility rates ("asfrRR") and female
exposures ("exposRR") by calendar year and single year of age from the
Human Fertility Database (HFD <https://www.humanfertility.org>), and
constructs a demogdata object suitable for plotting using
[`plot.demogdata()`](plot.demogdata.md) and fitting an FDA model using
[`fdm()`](fdm.md).

## Usage

``` r
hfd.fx(country, username, password, label = country)
```

## Arguments

- country:

  Country abbreviation from the HFD. For instance, Norway = "NOR".

- username:

  HFD username (case-sensitive)

- password:

  HFD password (case-sensitive)

- label:

  Character string giving name of country from which the data are taken.

## Value

An object of class `demogdata` with the following components:

- year:

  Vector of years

- age:

  Vector of ages. The lowest and highest ages are open intervals (for
  example, 12 means 12 and under, and 55 means 55 and over).

- rate:

  A list containing one matrix, `female`, of fertility rates per 1000
  women, with one age group per row and one column per year.

- pop:

  A list of the same form as `rate` but containing female exposures
  instead of fertility rates.

- type:

  “fertility”

- label:

  label

- lambda:

  0.4

## Details

In order to read the data, users are required to create their account
via the HFD website (<https://www.humanfertility.org>), and obtain a
valid username and password. HFD accounts are separate from HMD
accounts.

Downloaded data are kept in the R session's temporary directory, so
repeated calls for the same country in a session do not download the
data again.

## See also

[`hmd()`](hmd.md), [`demogdata()`](demogdata.md),
[`plot.demogdata()`](plot.demogdata.md), [`tfr()`](tfr.md),
[`nor.fert()`](nor.mort.md)

## Author

Rob J Hyndman

## Examples

``` r
if (FALSE) { # \dontrun{
norway <- hfd.fx("NOR", username, password, "Norway")
summary(norway)
} # }
```
