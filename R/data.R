#' Australian fertility data
#'
#' Age-specific fertility rates and female child-bearing population for
#' Australia.
#'
#' Australian fertility rates and populations (1921-2002) for age groups (<20,
#' 20-24, 25-29, 30-34, 35-39, 40-44, 45+). Data taken from v3.2b of the
#' Australian Demographic Data Bank released 10 February 2005.
#'
#' @format Object of class `demogdata` containing the following components:
#' \describe{
#' \item{year}{Vector of years}
#' \item{age}{Vector of ages}
#' \item{rate}{List containing one matrix with one age group per row and one
#'   column per year.}
#' \item{pop}{Population data in same form as `rate`.}
#' \item{type}{Type of object. In this case, "fertility".}
#' \item{label}{Character string giving area from which data are taken. In
#'   this case, "Australia".}
#' }
#' @source The Australian Demographic Data Bank (courtesy of Len Smith).
#' @author Rob J Hyndman
#' @examples
#' plot(aus.fert)
"aus.fert"

#' French mortality data
#'
#' Age-specific mortality rates and population for France.
#'
#' `fr.mort` contains French mortality rates and populations (1899-2005)
#' for ages 0-110. Data taken from the Human Mortality Database on 20 February
#' 2008. `fr.sm` contains a smoothed version of `fr.mort` obtained
#' using the [smooth.demogdata()] function.
#'
#' @format Object of class `demogdata` containing the following components:
#' \describe{
#' \item{year}{Vector of years}
#' \item{age}{Vector of ages}
#' \item{rate}{List of matrices containing rates with one age group per row
#'   and one column per year. Matrices: `total`, `female`,
#'   `male`.}
#' \item{pop}{Population data in same form as `rate`.}
#' \item{type}{Type of object. In this case, "mortality".}
#' \item{label}{Character string giving area from which data are taken. In
#'   this case, "France".}
#' }
#' @source The Human Mortality Database (<https://www.mortality.org>).
#' @author Rob J Hyndman
#' @examples
#' plot(fr.mort, years = 1950:1997)
#'
#' plot(fr.mort, years = 1990, type = "p", pch = 1)
#' lines(fr.sm, years = 1990)
"fr.mort"

#' @rdname fr.mort
#' @format NULL
"fr.sm"

#' Norwegian mortality, population and fertility data
#'
#' Age-specific mortality rates, fertility rates and populations for Norway.
#'
#' `nor.mort` contains Norwegian mortality rates and exposures to risk
#' (1900-2024) for ages 0-110, in the same form as returned by
#' [hmd.mx()].
#'
#' `nor.pop` contains Norwegian populations on 1 January (1900-2025) for
#' ages 0-110, in the same form as returned by [hmd.pop()].
#'
#' `nor.fert` contains Norwegian fertility rates (births per 1000 women)
#' for 1967-2024 and ages 12-55, along with the female exposures at those ages
#' from `nor.mort`. Ages 12 and 55 are open-ended age groups (12 and
#' under, 55 and over).
#'
#' Mortality and population data are from the Human Mortality Database (files
#' last modified 9 September 2025). Fertility data are from the Human
#' Fertility Database (file last modified 9 March 2026).
#'
#' @format Objects of class `demogdata` containing the following
#' components:
#' \describe{
#' \item{year}{Vector of years}
#' \item{age}{Vector of ages}
#' \item{rate}{List of matrices containing rates with one age group per row
#'   and one column per year. Matrices: `total`, `female`,
#'   `male` for `nor.mort`; `female` for `nor.fert`. Not
#'   present in `nor.pop`.}
#' \item{pop}{Exposures to risk (`nor.mort`, `nor.fert`) or
#'   populations on 1 January (`nor.pop`) in same form as `rate`.}
#' \item{type}{Type of object: "mortality", "population" or
#'   "fertility".}
#' \item{label}{Character string giving area from which data are taken. In
#'   this case, "Norway".}
#' }
#' @source The Human Mortality Database (<https://www.mortality.org>) and
#' the Human Fertility Database (<https://www.humanfertility.org>).
#' @author Rob J Hyndman
#' @examples
#' plot(nor.mort, series = "female", years = 1950:2024)
#' plot(nor.pop, series = "female", years = 2000:2025)
#' plot(nor.fert)
"nor.mort"

#' @rdname nor.mort
#' @format NULL
"nor.pop"

#' @rdname nor.mort
#' @format NULL
"nor.fert"
