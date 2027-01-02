## SMOOTH FTS
smooth.fts <- function(data, k = -1, xgrid = data$x, se.fit = FALSE, w = rep(1, nrow(data$y))) {
  result <- seresult <- data
  x <- data$x
  result$x <- seresult$x <- xgrid
  ny <- ncol(data$y)
  result$y <- seresult$y <- matrix(NA, ncol = ny, nrow = length(xgrid))
  kvec <- numeric(ny)
  meany <- mean(data)$y
  data$y <- sweep(data$y, 1, meany)
  if (is.null(dim(w))) {
    w <- matrix(rep(w, ny), ncol = ny)
  }

  # Find optimal k
  if (k < 0) {
    for (j in 1:ny)
    {
      fit <- mgcv::gam(data$y[, j] ~ s(x, k = k), weights = w[, j])
      kvec[j] <- sum(fit$edf)
    }
    k <- round(median(kvec) + .5)
  }
  # Smooth using chosen k
  for (j in 1:ny)
  {
    fit <- mgcv::gam(data$y[, j] ~ s(x, k = k), weights = w[, j])
    smooth.fit <- mgcv::predict.gam(fit, newdata = data.frame(x = xgrid), se.fit = se.fit)
    if (se.fit) {
      result$y[, j] <- smooth.fit$fit
      seresults$y[, j] <- smooth.fit$se.fit
    } else {
      result$y[, j] <- smooth.fit
    }
  }
  interp <- stats::spline(x, meany, n = 500)
  interp <- stats::approx(interp$x, interp$y, xout = xgrid)$y
  result$y <- sweep(result$y, 1, interp, "+")
  if (se.fit) {
    return(list(result, seresult))
  } else {
    return(result)
  }
}

## Function to smooth mortality curves
## Divides age into three sections: 0-a, a-b and b+
## Will interpolate first period (0-a)
## Will smooth second period (a-b)
## For third period (b+) it uses montonically increasing smooths if monotonic TRUE
## Number of knots for smoothing set by k
#' Create smooth demogdata functions
#'
#' Smooth demogdata data using one of four methods depending on the value of `method`
#'
#'
#'
#' The value of `method` determines the type of smoothing used.
#'   \describe{
#'     \item{method="mspline"}{Weighted penalized regression splines with a monotonicity constraint. The curves are monotonically
#'       increasing for age greater than b. Smoothness controlled by `k`. Methodology based on Wood (1994). Code calls [mgcv::gam()] for the basic
#'       computations.}
#'     \item{method="cspline"}{Regression splines with a concavity constraint. If `weight=TRUE`, penalized regression splines are
#'       fitted by Poisson likelihood as described below. Otherwise, unweighted regression B-splines are used, with smoothness
#'       controlled by `lambda`, based on He and Ng (1999). Code then calls [cobs::cobs()] for the basic computations.}
#'     \item{method="spline"}{Unconstrained weighted penalized regression splines. Equivalent to "mspline" but with `b=Inf`.}
#'     \item{method="loess"}{Weighted locally quadratic regression. Smoothness controlled by span. Code calls
#'       [loess()] for the basic computations.}
#'   }
#'
#' For mortality data with `weight=TRUE`, and for fertility data with `weight=TRUE` and `method="cspline"`, the log rates are smoothed by maximising the Poisson likelihood of the
#' deaths or births given the population exposures. Cells with no deaths or births are therefore retained in the fit.
#' For `"mspline"`, `"spline"` and `"cspline"`, penalized regression splines are used with the relevant constraint,
#' and the smoothing parameter is chosen by REML, so `lambda` is ignored. For `"loess"`, iteratively reweighted least
#' squares is used around the loess smoother.
#' @param data Demogdata object such as created using [read.demogdata()].
#' @param method Method of smoothing. Possibilities: `"mspline"` (monotonic regression splines),
#'   `"cspline"` (concave regression splines),
#'   `"spline"` (unconstrained regression splines),
#'   `"loess"` (local quadratic using [loess()]).
#' @param age.grid Ages to use for smoothed curves. Default is single years over a slightly greater range than the unsmoothed data.
#' @param power Power transformation for age variable before smoothing. Default is 0.4 for mortality data and 1 (no transformation) for fertility or migration data.
#' @param b Lower age for monotonicity if `method=="mspline"`. Above this, the smooth curve
#'   is assumed to be monotonically increasing.
#' @param k Number of knots to use for penalized regression spline estimate. Ignored if `method=="loess"`.
#' @param span Span for loess smooth if `method=="loess"`.
#' @param lambda Penalty for constrained regression spline if `method=="cspline"` and `weight=FALSE`.
#' @param interpolate If `interpolate==TRUE`, a linear interpolation is used instead of smoothing.
#' @param weight If TRUE, uses weighted smoothing.
#' @param obs.var Method for computing observational variance. Possible values: \dQuote{empirical} or \dQuote{theoretical}.
#'

#'
#' @return Demogdata object identical to `data` except all
#' rate matrices are replaced with smooth versions and pop matrices are replaced with disaggregated population estimates obtained
#' using monotonic spline interpolation applied to the cumulative population data.
#' Weight
#' matrices are also added to the object showing the inverse
#' variances of the estimated smooth curves.
#'
#' @keywords smooth
#' @author Rob J Hyndman
#' @examples
#' france.sm <- smooth.demogdata(extract.years(fr.mort, 1980:1997))
#' plot(france.sm)
#' plot(fr.mort, years = 1980, type = "p", pch = 1)
#' lines(france.sm, years = 1980, col = 2)
#' @export
smooth.demogdata <- function(
    data, method = switch(data$type,
      mortality = "mspline",
      fertility = "cspline",
      migration = "loess"
    ), age.grid,
    power = switch(data$type,
      mortality = 0.4,
      fertility = 1,
      migration = 1
    ),
    b = 65, k = 30, span = 0.2, lambda = 1e-10, interpolate = FALSE, weight = data$type != "migration",
    obs.var = "empirical") {
  method <- c("mspline", "msplinecobs", "cspline", "spline", "loess")[pmatch(method, c("mspline", "msplinecobs", "cspline", "spline", "loess"))]
  if (is.na(method)) {
    stop("Unknown smoothing method")
  }
  if (method == "msplinecobs") {
    warning("method = \"msplinecobs\" is deprecated and will be removed in a future version. Use method = \"mspline\" instead.", call. = FALSE)
  }
  obs.var <- c("empirical", "theoretical")[pmatch(obs.var, c("empirical", "theoretical"))]
  if (is.na(obs.var)) {
    stop("Unknown method for observational variance")
  }

  # Smooth logged fertility and mortality data
  dlambda <- data$lambda
  if (data$type != "migration") {
    data$lambda <- 0
  } # Ensure smooth curves are positive.

  minx <- min(data$age)
  maxx <- max(data$age)
  nx <- length(data$age)
  delta1 <- data$age[2] - data$age[1]
  delta2 <- data$age[nx] - data$age[nx - 1]

  ## Construct upper ages for each group
  xmin <- minx + 0.5 - 0.5 * delta1
  xmax <- maxx + 0.5 + 0.5 * delta2
  upperage <- c(xmin, 0.5 * (data$age[1:(nx - 1)] + data$age[2:nx] + 1), xmax) - 1

  # Construct age.grid if missing
  if (missing(age.grid)) {
    xmin <- minx - 0.5 * delta1 + 0.5
    xmax <- maxx + 0.5 * delta2 - 0.5
  } else {
    xmin <- min(age.grid)
    xmax <- max(age.grid)
  }
  xmin <- floor(xmin)
  xmax <- ceiling(xmax)
  age.grid <- seq(xmin, xmax, by = 1)

  if (method == "spline") {
    method <- "mspline"
    b <- 1000
    a <- -1000
  }

  n <- length(data$rate)

  if (data$type == "migration" | interpolate) {
    weight <- FALSE
  }
  if (weight) {
    data$wt <- use.weight(data)
  }
  if (obs.var == "theoretical") {
    datawt <- use.weight(data, FALSE)
  }
  fred <- matrix(1, nrow = length(age.grid), ncol = ncol(data$rate[[1]]))
  data$serate <- data$rate
  x <- data$age^power
  data$obs.var <- list()
  for (i in 1:n)
  {
    mx <- as.matrix(data$rate[[i]])
    y <- BoxCox(mx, data$lambda)
    if (weight) {
      y[y < -1e20] <- -10
    }
    data$obs.var[[i]] <- y * NA

    ny <- ncol(y)
    p <- nrow(y)
    newpop <- newy <- se.y <- matrix(NA, ncol = ny, nrow = length(age.grid))
    err <- y * NA
    for (j in 1:ny)
    {
      if (weight) {
        w <- as.matrix(data$wt[[i]])[, j]
      } else {
        w <- ww <- rep(1, p)
      }
      w[y[, j] < -1e20] <- 0
      # Mortality: cells with no deaths, or with rates of 1 or more due to small
      # exposures, have zero weight but are informative, so keep them and fit by
      # Poisson likelihood (see below)
      # Likewise for concave smoothing of fertility, where counts are births
      use.poisson <- weight && (data$type == "mortality" || (data$type == "fertility" && method == "cspline"))
      if (use.poisson) {
        rate <- as.matrix(data$rate[[i]])[, j]
        expo <- as.matrix(data$pop[[i]])[, j]
        if (data$type == "fertility") {
          expo <- expo / 1000 # Fertility rates are per 1000 women
        }
        keep <- !is.na(rate) & !is.na(expo) & expo > 0
      } else {
        keep <- w > 0
      }
      xx <- x[keep]
      yy <- y[keep, j]
      ww <- w[keep]
      nknots <- max(min(round(length(xx) * .8), k), 4)
      if (use.poisson && method == "cspline") {
        # Allow the curve to follow grouped data closely
        nknots <- max(min(length(xx), k), 4)
      }
      fit.smooth <- function(xx, yy, ww, newx) {
        if (method == "loess") {
          fit <- loess(yy ~ xx, span = span, degree = 2, weights = ww, surface = "direct")
          stats::predict(fit, newdata = data.frame(xx = newx), se = TRUE)
        } else if (method == "mspline") {
          smooth.monotonic(xx, yy, b^power, nknots, ww, newx)
        } else if (method == "msplinecobs") {
          smooth.monotonic.cobs(xx, yy, b^power, lambda = lambda, w = ww, newx = newx, nknots = k)
        } else if (method == "cspline") {
          fert.curve(xx, yy, ww, newx, lambda = lambda, interpolate = interpolate, tlambda = data$lambda)
        }
      }
      if (sum(is.na(y[, j]) | y[, j] == 0) == p) {
        smooth.fit <- list(fit = rep(NA, length(age.grid)), se = rep(NA, length(age.grid)))
      } else if (interpolate) {
        smooth.fit <- list(fit = stats::approx(xx, yy, xout = age.grid^power, rule = 1)$y, se = rep(0, length(age.grid)))
      } else if (use.poisson) {
        deaths <- rate[keep] * expo[keep]
        if (method %in% c("mspline", "cspline")) {
          smooth.fit <- smooth_poisson(xx, deaths, expo[keep], b^power, nknots, age.grid^power,
            constraint = if (method == "mspline") "increasing" else "concave"
          )
        } else {
          # cobs fits by least absolute deviations, so the IRLS need not converge,
          # and its fixed point is not the Poisson MLE. A second fit, weighted by
          # the fitted deaths, removes much of the bias with sparse counts but not all.
          maxit <- if (method == "msplinecobs") 2 else 25
          smooth.fit <- poisson.smooth(xx, deaths, expo[keep], age.grid^power, fit.smooth, maxit = maxit)
        }
      } else {
        smooth.fit <- fit.smooth(xx, yy, ww, age.grid^power)
      }
      newy[, j] <- smooth.fit$fit
      se.y[, j] <- smooth.fit$se
      newpop[, j] <- diff(cm.spline(upperage, cumsum(c(0, data$pop[[i]][, j])), xmin = xmin - 1, xmax = xmax, n = xmax - xmin + 2)$y)
      if (sum(!is.na(newy[, j])) > 2) {
        err[, j] <- y[, j] - stats::approx(age.grid, newy[, j], xout = data$age)$y
      }
      if (obs.var == "theoretical") {
        fred[, j] <- stats::approx(data$age, datawt[[i]][, j], xout = age.grid, rule = 2)$y
      }
    }
    dimnames(newy) <- dimnames(newpop) <- dimnames(se.y) <- list(age.grid, data$year)
    data$rate[[i]] <- InvBoxCox(newy, data$lambda)
    if (interpolate) {
      data$serate[[i]] <- data$obs.var[[i]] <- matrix(0, ncol = ny, nrow = length(age.grid))
    } else if (obs.var == "theoretical") {
      data$serate[[i]] <- se.y / data$rate[[i]] # Needs fixing if lambda != 0
      data$obs.var[[i]] <- 1 / fred
      data$obs.var[[i]][abs(data$obs.var[[i]]) > 1e9] <- max(data$obs.var[[i]][data$obs.var[[i]] < 1e9])
      data$obs.var[[i]] <- data$obs.var[[i]] * data$rate[[i]]^(2 * dlambda)
    } else {
      data$serate[[i]] <- se.y
      yy <- y
      for (j in 1:ny) {
        # Years with no deaths have no smooth curve
        yy[, j] <- if (all(is.na(newy[, j]))) NA else stats::approx(age.grid, newy[, j], xout = data$age)$y
      }
      yy <- InvBoxCox(yy, data$lambda)
      xx <- data$age
      # Divide by the smooth rates to get errors on the scale used by fdm(), keeping cells with no deaths
      err.fdm <- (mx - yy) * yy^(dlambda - 1)
      ov <- exp(stats::predict(loess(log(rowMeans(err.fdm^2, na.rm = TRUE)) ~ xx, span = 2 / sqrt(length(data$age)), degree = 2, surface = "direct"), newdata = data.frame(xx = age.grid)))
      data$obs.var[[i]] <- matrix(ov, length(age.grid), ny)
    }
    dimnames(data$obs.var[[i]]) <- list(age.grid, data$year)
    data$pop[[i]] <- newpop
    data$err[[i]] <- err
  }
  names(data$obs.var) <- names(data$rate)
  data$age <- age.grid
  data$lambda <- dlambda
  return(data)
}


# Smooth log rates against x by maximising the penalized Poisson
# likelihood of the deaths (or births) given the exposures, with the curve constrained to
# be increasing for x > b, or to be concave everywhere (when b is ignored).
# Returns the fit and its standard errors at newx.
smooth_poisson <- function(x, deaths, exposure, b, k = -1, newx = x,
                           constraint = c("increasing", "concave")) {
  constraint <- match.arg(constraint)
  keep <- !is.na(deaths) & !is.na(exposure) & exposure > 0
  x <- x[keep]
  deaths <- deaths[keep]
  exposure <- exposure[keep]
  if (sum(deaths) <= 0) {
    # Log rates cannot be estimated without any deaths
    return(list(fit = rep(NA_real_, length(newx)), se = rep(NA_real_, length(newx))))
  }

  # Unconstrained fit, with the smoothing parameter chosen by REML. Deaths are
  # rates times population, so need not be integers as poisson() requires.
  # With scale = 1, quasipoisson() has the same likelihood.
  fit <- mgcv::gam(
    deaths ~ s(x, k = k) + offset(log(exposure)),
    family = stats::quasipoisson(),
    scale = 1,
    method = "REML"
  )
  # With no offset, so these give the log rates
  lpmatrix <- function(x) {
    mgcv::predict.gam(fit, data.frame(x = x, exposure = 1), type = "lpmatrix")
  }
  # Each row of A multiplied by the coefficients must be non-negative
  if (constraint == "concave") {
    # Minus the second derivatives of the curve, and a concave starting curve
    h <- diff(range(x)) / 1000
    xc <- seq(min(x) + h, max(x) - h, length.out = 201)
    A <- (2 * lpmatrix(xc) - lpmatrix(xc - h) - lpmatrix(xc + h)) / h^2
    start <- -((x - mean(x)) / diff(range(x)))^2
  } else if (max(x) > b) {
    # Gradients of the curve, and an increasing starting line
    xc <- seq(b, max(x), length.out = 201)
    A <- (lpmatrix(xc + 1e-6) - lpmatrix(xc)) / 1e-6
    start <- (x - mean(x)) / diff(range(x))
  } else {
    A <- NULL
  }
  if (!is.null(A) && any(A %*% fit$coefficients < 0)) {
    fit$coefficients <- constrain_poisson(fit, deaths, exposure, A, start)
  }
  X <- lpmatrix(newx)
  list(
    fit = drop(X %*% fit$coefficients),
    se = sqrt(rowSums((X %*% fit$Vp) * X))
  )
}

# Coefficients of a Poisson gam with a single smooth of x, refitted with the same
# smoothing parameter subject to A %*% coefficients >= 0. The curve given by
# start must satisfy the constraints.
# Uses iteratively reweighted least squares, halving any step that does not
# reduce the penalized deviance, so that it cannot diverge.
constrain_poisson <- function(fit, deaths, exposure, A, start) {
  X <- stats::model.matrix(fit)
  smooth <- fit$smooth[[1]]
  penalized <- smooth$first.para:smooth$last.para
  penalized_deviance <- function(p) {
    mu <- exposure * exp(drop(X %*% p))
    log_ratio <- ifelse(deaths > 0, deaths * log(deaths / mu), 0)
    2 * sum(log_ratio - (deaths - mu)) +
      fit$sp * drop(p[penalized] %*% smooth$S[[1]] %*% p[penalized])
  }
  # Feasible starting parameters
  start <- qr.coef(qr(X), log(sum(deaths) / sum(exposure)) + start)
  start[is.na(start)] <- 0
  p <- start
  objective <- penalized_deviance(p)
  for (iter in seq_len(100)) {
    eta <- drop(X %*% p)
    mu <- exposure * exp(eta)
    proposal <- mgcv::pcls(list(
      y = eta + (deaths - mu) / mu,
      w = mu,
      X = X,
      C = matrix(0, 0, 0),
      S = smooth$S,
      off = smooth$first.para - 1,
      sp = fit$sp,
      p = start,
      Ain = A,
      bin = rep(0, NROW(A))
    ))
    # Any point between two feasible points is also feasible
    step <- proposal - p
    improvement <- -Inf
    for (halving in 0:20) {
      new_p <- p + step / 2^halving
      new_objective <- penalized_deviance(new_p)
      if (is.finite(new_objective) && new_objective < objective) {
        improvement <- objective - new_objective
        break
      }
    }
    if (improvement <= 0) {
      break
    }
    p <- new_p
    objective <- new_objective
    if (improvement < 1e-7 * (abs(objective) + 0.1)) {
      break
    }
  }
  p
}

# Smooth log mortality rates by iteratively reweighted least squares around the
# given smoother, approximately maximising the Poisson likelihood of deaths d
# given exposure e. smoother(x, z, w, newx) smooths z against x with weights w and
# predicts at newx. Each step applies it to the working response
# z = eta + (d - mu)/mu with weights w = mu, where mu = e*exp(eta).
# Cells with no deaths stay in the fit (z = eta - 1), unlike a fit to log(d/e).
# The last good fit is kept if a step fails or makes the fit much worse.
poisson.smooth <- function(x, d, e, newx, smoother, maxit = 25, tol = 1e-3) {
  if (sum(d) <= 0) {
    # Log rates cannot be estimated without any deaths
    return(list(fit = rep(NA_real_, length(newx)), se = rep(NA_real_, length(newx))))
  }
  # Predict on the sorted union of newx and x (some smoothers need sorted newx)
  allx <- sort(unique(c(newx, x)))
  inew <- match(newx, allx)
  ix <- match(x, allx)
  deviance <- function(eta) {
    mu <- e * exp(eta)
    2 * sum(ifelse(d > 0, d * log(d / mu), 0) - (d - mu))
  }
  # Starting values: log rates with half a death added
  eta <- log((d + 0.5) / e)
  z <- eta
  w <- d + 0.5
  fit <- NULL
  dev <- Inf
  for (iter in seq_len(maxit)) {
    newfit <- try(smoother(x, z, w / mean(w), allx), silent = !is.null(fit))
    if (inherits(newfit, "try-error")) {
      if (is.null(fit)) {
        stop("Unable to smooth the mortality rates")
      }
      break
    }
    eta.new <- newfit$fit[ix]
    newdev <- deviance(eta.new)
    if (!is.null(fit) && (!is.finite(newdev) || newdev > 1.5 * dev + 1)) {
      break
    }
    fit <- newfit
    dev <- newdev
    converged <- max(abs(eta.new - eta)) < tol
    if (is.na(converged) || converged) {
      break
    }
    eta <- eta.new
    mu <- e * exp(eta)
    z <- eta + (d - mu) / mu
    w <- mu
  }
  list(fit = fit$fit[inew], se = fit$se[inew])
}

# Smooth interpolation of data

fert.curve <- function(x, y, w, age.grid, lambda = 1, interpolate = TRUE, tlambda, ...) {
  #    if(min(age.grid) < min(x))
  #    {
  #        x <- c(13,x)
  #        y <- c(BoxCox(0.001,tlambda),y)
  #        w <- c(max(w),w)
  #    }
  #    if(max(age.grid) > max(x))
  #    {
  #        x <- c(x,52)
  #        y <- c(y,BoxCox(0.001,tlambda))
  #        w <- c(w,max(w))
  #    }
  w <- w / sum(w)
  # Transformation
  xx <- x # sign(x-30)*abs(x-30)^1.8

  oldwarn <- options(warn = -1)
  # Unweighted smoothing as there seems to be a problem with the cobs function when weights specified
  if (interpolate) {
    fred <- stats::predict(cobs(xx, y,
      constraint = "concave", pointwise = cbind(rep(0, length(xx)), xx, y),
      lambda = lambda, print.warn = FALSE, print.mesg = FALSE, maxiter = 1e4
    ), interval = "conf", nz = 200)
  } else {
    fred <- stats::predict(cobs(xx, y,
      constraint = "concave",
      lambda = lambda, print.warn = FALSE, print.mesg = FALSE, maxiter = 1e4
    ), interval = "conf", nz = 200)
  }
  options(warn = oldwarn$warn)

  #    fred[,1] <- abs(fred[,1])^(5/9)*sign(fred[,1])+30

  fit <- stats::approx(fred[, 1], fred[, 2], xout = age.grid, rule = 1)$y
  se <- stats::approx(fred[, 1], (fred[, 4] - fred[, 3]) / 2 / 1.96, xout = age.grid, rule = 1)$y
  return(list(fit = fit, se = se))
}

## Function to calculate the weight

standardize <- function(x, sumx = 1) {
  return(x / sum(x, na.rm = TRUE) * sumx)
}

use.weight <- function(data, standardize = TRUE) {
  w <- list()
  n <- length(data$rate)
  for (i in 1:n)
  {
    # Extract rate and population matrices
    rate.dim <- dim(data$rate[[i]])
    rate <- data$rate[[i]]
    pop <- data$pop[[i]]
    if (standardize) {
      pop <- pop / max(pop, na.rm = TRUE)
    }
    if (data$type == "fertility") {
      rate <- rate / 1000
      w[[i]] <- pop * rate^(1 - 2 * data$lambda)
    } else if (data$type == "mortality") {
      w[[i]] <- pop * rate^(1 - 2 * data$lambda)
    } else {
      stop("I shouldn't be here!")
    }
    # if(mean(w[[i]],na.rm=TRUE) > 1)
    # 	stop("There's a problem. It looks like your rates are all too large.")
    # else
    if (mean(w[[i]], na.rm = TRUE) < 0) {
      stop("There's a problem. Do you have negative rates?")
    }
    w[[i]][w[[i]] > 1e9] <- 0
    w[[i]][w[[i]] < 0] <- 0
    # w[[i]][rate < 1e-9] <- 0
    # w[[i]][BoxCox(rate,data$lambda) < -1e9] <- 0
    if (data$type == "mortality") {
      w[[i]][log(rate) > -1e-9] <- 0
    }
    if (standardize) {
      w[[i]] <- apply(w[[i]], 2, standardize, sumx = rate.dim[1])
    }
    w[[i]][is.na(w[[i]])] <- 0
    colnames(w[[i]]) <- colnames(pop)
    rownames(w[[i]]) <- rownames(pop)
  }
  names(w) <- names(data$rate)
  return(w)
}
