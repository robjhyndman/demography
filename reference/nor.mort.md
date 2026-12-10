# Norwegian mortality, population and fertility data

Age-specific mortality rates, fertility rates and populations for
Norway.

## Usage

``` r
nor.mort

nor.pop

nor.fert
```

## Format

Objects of class `demogdata` containing the following components:

- year:

  Vector of years

- age:

  Vector of ages

- rate:

  List of matrices containing rates with one age group per row and one
  column per year. Matrices: `total`, `female`, `male` for `nor.mort`;
  `female` for `nor.fert`. Not present in `nor.pop`.

- pop:

  Exposures to risk (`nor.mort`, `nor.fert`) or populations on 1 January
  (`nor.pop`) in same form as `rate`.

- type:

  Type of object: "mortality", "population" or "fertility".

- label:

  Character string giving area from which data are taken. In this case,
  "Norway".

## Source

The Human Mortality Database (<https://www.mortality.org>) and the Human
Fertility Database (<https://www.humanfertility.org>).

## Details

`nor.mort` contains Norwegian mortality rates and exposures to risk
(1900-2024) for ages 0-110, in the same form as returned by
[`hmd.mx()`](hmd.md).

`nor.pop` contains Norwegian populations on 1 January (1900-2025) for
ages 0-110, in the same form as returned by [`hmd.pop()`](hmd.md).

`nor.fert` contains Norwegian fertility rates (births per 1000 women)
for 1967-2024 and ages 12-55, along with the female exposures at those
ages from `nor.mort`. Ages 12 and 55 are open-ended age groups (12 and
under, 55 and over).

Mortality and population data are from the Human Mortality Database
(files last modified 9 September 2025). Fertility data are from the
Human Fertility Database (file last modified 9 March 2026).

## Author

Rob J Hyndman

## Examples

``` r
plot(nor.mort, series = "female", years = 1950:2024)

plot(nor.pop, series = "female", years = 2000:2025)

plot(nor.fert)
```
