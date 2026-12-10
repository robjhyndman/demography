# Norwegian mortality, population and fertility data.
# HMD files (Mx_1x1.txt, Exposures_1x1.txt, Population.txt) downloaded from mortality.org
# (last modified 9 September 2025). HFD file (NORasfrRR.txt) downloaded from humanfertility.org
# (last modified 9 March 2026).
# The objects have the same form as those returned by hmd.mx() and hmd.pop().
# Only data from 1900 onwards are kept, to keep the size down.
# Run from the package root: Rscript data-raw/norway.R

devtools::load_all(quiet = TRUE)

first_year <- 1900
series <- c("total", "female", "male")

# Read an HMD file into a list of age x year matrices, one per series
read_hmd <- function(file) {
  x <- utils::read.table(file, header = TRUE, na.strings = ".", skip = 2)
  x <- x[x$Year >= first_year, ]
  years <- sort(unique(x$Year))
  ages <- unique(x$Age)
  out <- lapply(x[, -(1:2)], function(v) {
    m <- matrix(v, nrow = length(ages), ncol = length(years))
    m[m < 0] <- NA
    dimnames(m) <- list(as_age(ages), years)
    m
  })
  names(out) <- tolower(names(out))
  list(year = years, age = as_age(ages), mat = out[series])
}
as_age <- function(age) as.numeric(sub("[+-]$", "", age))

# Mortality rates with exposures, as from hmd.mx()
mx <- read_hmd("data-raw/Mx_1x1.txt")
ex <- read_hmd("data-raw/Exposures_1x1.txt")
stopifnot(identical(mx$year, ex$year), identical(mx$age, ex$age))
nor.mort <- structure(
  list(
    type = "mortality", label = "Norway", lambda = 0,
    year = mx$year, age = mx$age, rate = mx$mat, pop = ex$mat
  ),
  class = "demogdata"
)

# Populations on 1 January, as from hmd.pop()
pop <- read_hmd("data-raw/Population.txt")
nor.pop <- structure(
  list(
    type = "population", label = "Norway", lambda = 0,
    year = pop$year, age = pop$age, pop = pop$mat
  ),
  class = "demogdata"
)

# Fertility rates (per 1000 women) with female exposures at the same ages
fx <- utils::read.table("data-raw/NORasfrRR.txt", header = TRUE, skip = 2)
fyears <- sort(unique(fx$Year))
fages <- unique(fx$Age)
frate <- matrix(1000 * fx$ASFR, nrow = length(fages), ncol = length(fyears))
fages <- as_age(fages)
stopifnot(all(fyears %in% nor.mort$year))
fpop <- nor.mort$pop$female[match(fages, nor.mort$age), match(fyears, nor.mort$year)]
nor.fert <- demogdata(frate,
  pop = fpop, ages = fages, years = fyears,
  type = "fertility", label = "Norway", name = "female"
)

usethis::use_data(nor.mort, nor.pop, nor.fert, overwrite = TRUE, compress = "xz", version = 2)
