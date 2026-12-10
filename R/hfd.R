#' Read data from HFD and construct a fertility demogdata object
#'
#' \code{hfd.fx} reads period age-specific fertility rates ("asfrRR") and female
#' exposures ("exposRR") by calendar year and single year of age from the
#' Human Fertility Database (HFD \url{https://www.humanfertility.org}), and
#' constructs a demogdata object suitable for plotting using
#' \code{\link{plot.demogdata}} and fitting an FDA model using
#' \code{\link{fdm}}.
#'
#' In order to read the data, users are required to create their account via
#' the HFD website (\url{https://www.humanfertility.org}), and obtain a valid
#' username and password. HFD accounts are separate from HMD accounts.
#'
#' Downloaded data are kept in the R session's temporary directory, so
#' repeated calls for the same country in a session do not download the data
#' again.
#'
#' @param country Country abbreviation from the HFD. For instance, Norway =
#'   "NOR".
#' @param username HFD username (case-sensitive)
#' @param password HFD password (case-sensitive)
#' @param label Character string giving name of country from which the data are
#'   taken.
#'
#' @return An object of class \code{demogdata} with the following components:
#' \item{year}{Vector of years}
#' \item{age}{Vector of ages. The lowest and highest ages are open intervals
#'   (for example, 12 means 12 and under, and 55 means 55 and over).}
#' \item{rate}{A list containing one matrix, \code{female}, of fertility rates
#'   per 1000 women, with one age group per row and one column per year.}
#' \item{pop}{A list of the same form as \code{rate} but containing female
#'   exposures instead of fertility rates.}
#' \item{type}{\dQuote{fertility}}
#' \item{label}{label}
#' \item{lambda}{0.4}
#'
#' @seealso \code{\link{hmd}}, \code{\link{demogdata}},
#'   \code{\link{plot.demogdata}}, \code{\link{tfr}}, \code{\link{nor.fert}}
#' @author Rob J Hyndman
#' @examples
#' \dontrun{
#' norway <- hfd.fx("NOR", username, password, "Norway")
#' summary(norway)
#' }
#' @keywords manip
#' @export
hfd.fx <- function(country, username, password, label = country) {
  fx <- read_hmdhfd("hfd", country,
    item = "asfrRR",
    username = username, password = password, fixup = TRUE
  )
  pop <- read_hmdhfd("hfd", country,
    item = "exposRR",
    username = username, password = password, fixup = TRUE
  )

  years <- sort(unique(fx$Year))
  ages <- sort(unique(fx$Age))
  as_matrix <- function(x, value) {
    m <- matrix(NA_real_, nrow = length(ages), ncol = length(years))
    m[cbind(match(x$Age, ages), match(x$Year, years))] <- x[[value]]
    m[m < 0] <- NA
    m
  }
  pop <- pop[pop$Year %in% years & pop$Age %in% ages, ]

  demogdata(1000 * as_matrix(fx, "ASFR"),
    pop = as_matrix(pop, "Exposure"), ages = ages, years = years,
    type = "fertility", label = label, name = "female"
  )
}
