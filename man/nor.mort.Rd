\name{nor.mort}
\alias{nor.mort}
\alias{nor.pop}
\alias{nor.fert}

\docType{data}

\title{Norwegian mortality, population and fertility data}

\description{Age-specific mortality rates, fertility rates and populations for Norway.}

\details{\code{nor.mort} contains Norwegian mortality rates and exposures to risk (1900-2024) for ages 0-110,
in the same form as returned by \code{\link{hmd.mx}}.

\code{nor.pop} contains Norwegian populations on 1 January (1900-2025) for ages 0-110, in the same form as returned by \code{\link{hmd.pop}}.

\code{nor.fert} contains Norwegian fertility rates (births per 1000 women) for 1967-2024 and ages 12-55,
along with the female exposures at those ages from \code{nor.mort}. Ages 12 and 55 are open-ended age groups (12 and under, 55 and over).

Mortality and population data are from the Human Mortality Database (files last modified 9 September 2025).
Fertility data are from the Human Fertility Database (file last modified 9 March 2026).
}

\format{Objects of class \code{demogdata} containing the following components:
\describe{
\item{year}{Vector of years}
\item{age}{Vector of ages}
\item{rate}{List of matrices containing rates with one age group per row and one column per year.
    Matrices: \code{total}, \code{female}, \code{male} for \code{nor.mort}; \code{female} for \code{nor.fert}. Not present in \code{nor.pop}.}
\item{pop}{Exposures to risk (\code{nor.mort}, \code{nor.fert}) or populations on 1 January (\code{nor.pop}) in same form as \code{rate}.}
\item{type}{Type of object: \dQuote{mortality}, \dQuote{population} or \dQuote{fertility}.}
\item{label}{Character string giving area from which data are taken. In this case, \dQuote{Norway}.}
}}

\source{The Human Mortality Database (\url{https://www.mortality.org}) and
the Human Fertility Database (\url{https://www.humanfertility.org}).}

\author{Rob J Hyndman}

\examples{
plot(nor.mort, series = "female", years = 1950:2024)
plot(nor.pop, series = "female", years = 2000:2025)
plot(nor.fert)
}
\keyword{data}
