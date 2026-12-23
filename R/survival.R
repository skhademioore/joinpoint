# Joinpoint models for survival by year of diagnosis (Yu et al. 2009):
# life tables, likelihood, search and model fitting. The accessors and methods
# are in survival-methods.R.

#' Life tables by year of diagnosis
#'
#' Turns individual records into actuarial life tables, one for each year of
#' diagnosis, as data for [jp_survival()].
#'
#' Follow-up is divided into intervals of length `width`: interval `j` holds
#' the times from `(j - 1) * width` up to, but not including, `j * width`.
#' A death at exactly `j * width` therefore belongs to interval `j + 1`. A
#' patient whose follow-up ends alive inside an interval is a loss of that
#' interval; one whose follow-up ends alive exactly at `j * width` has
#' completed interval `j`, is not a loss, and is not at risk in the next one.
#' Patients without any follow-up are left out, with a message.
#'
#' Patients diagnosed late in the study have a shorter follow-up. When the
#' study ends, the last interval of each year of diagnosis was completed only
#' by those diagnosed early in the year; its patients still alive are losses,
#' and count as at risk for half of the interval. With `end` these incomplete
#' intervals are left out.
#'
#' @param data A data frame with one row per patient.
#' @param time Follow-up time from diagnosis (column name), in years or in
#'   the unit of `width`.
#' @param status 1 or `TRUE` for a death (from the cause of interest for
#'   cause specific survival, from any cause otherwise), 0 or `FALSE` for the
#'   end of follow-up alive (or a death from another cause).
#' @param year Calendar year of diagnosis (column name).
#' @param by Optional character vector of by-variables.
#' @param width Length of an interval.
#' @param intervals Optional number of intervals to keep.
#' @param end Optional last calendar year with complete follow-up. Interval
#'   `j` of the patients diagnosed in year `x` is kept only when
#'   `x + j * width <= end`, so that all of them could complete it.
#' @return A data frame with the by-variables, the year of diagnosis,
#'   `interval`, `at_risk` (number at the start of the interval), `deaths`
#'   and `losses`.
#' @seealso [jp_survival()]
#' @export
#' @examples
#' # Simulated patients: exponential survival, follow-up to the end of 2020
#' set.seed(1)
#' d <- data.frame(year = sample(2001:2019, 4000, replace = TRUE))
#' dead <- rexp(4000, 0.25 * 0.97^(d$year - 2001))
#' followed <- 2021 - d$year - runif(4000)
#' d$time <- pmin(dead, followed)
#' d$status <- as.integer(dead <= followed)
#' lt <- jp_life_table(d, time, status, year, intervals = 5, end = 2020)
#' head(lt)
jp_life_table <- function(data, time, status, year, by = NULL, width = 1,
                          intervals = NULL, end = NULL) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  tn <- jp_col(substitute(time), data, "time")
  sn <- jp_col(substitute(status), data, "status")
  yn <- jp_col(substitute(year), data, "year")
  byn <- if (is.null(by)) NULL else jp_col(by, data, "by")
  if (is.null(tn) || is.null(sn) || is.null(yn)) {
    stop("`time`, `status` and `year` are needed.", call. = FALSE)
  }
  one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!one(width) || width <= 0) {
    stop("`width` must be a positive number.", call. = FALSE)
  }
  if (!is.null(intervals) &&
      !(one(intervals) && intervals >= 1 && intervals == round(intervals))) {
    stop("`intervals` must be a positive whole number.", call. = FALSE)
  }
  if (!is.null(end) && !one(end)) {
    stop("`end` must be a calendar year.", call. = FALSE)
  }
  jp_surv_names(c(byn, yn), c("interval", "at_risk", "deaths", "losses"))
  miss <- !stats::complete.cases(data[c(tn, sn, yn, byn)])
  if (any(miss)) {
    warning(sum(miss), " rows with missing values are left out.",
            call. = FALSE)
    data <- data[!miss, , drop = FALSE]
  }
  tm <- data[[tn]]
  st <- data[[sn]]
  if (!is.numeric(tm) || any(tm < 0) || any(!is.finite(tm))) {
    stop("`time` must be a nonnegative number.", call. = FALSE)
  }
  if (!all(st %in% c(0, 1))) {
    stop("`status` must be 0 or 1 (or FALSE or TRUE).", call. = FALSE)
  }
  if (!is.numeric(data[[yn]])) {
    stop("`year` must be numeric.", call. = FALSE)
  }
  dead <- st == 1
  # Times such as 0.1 * 3 / 0.1 must count as whole intervals.
  u <- tm / width
  whole <- round(u)
  on <- abs(u - whole) < 1e-8 * pmax(1, u)
  done <- ifelse(on, whole, floor(u))
  # Last interval at risk: a death and a loss inside an interval take part
  # in it, a follow-up that ends at its start does not.
  last <- done + (dead | !on)
  if (any(last == 0)) {
    message(sum(last == 0), " patients without follow-up are left out.")
  }
  use <- last > 0
  data <- data[use, , drop = FALSE]
  last <- last[use]
  dead <- dead[use]
  lost <- !dead & !on[use]
  if (!nrow(data)) stop("No patient has any follow-up.", call. = FALSE)
  out <- lapply(unname(jp_split_keys(data[c(byn, yn)])), function(i) {
    x <- data[[yn]][i[1L]]
    J <- max(last[i])
    if (!is.null(intervals)) J <- min(J, intervals)
    if (!is.null(end)) J <- min(J, floor((end - x) / width + 1e-8))
    if (J < 1) {
      return(NULL)
    }
    j <- seq_len(J)
    key <- data[rep(i[1L], J), c(byn, yn), drop = FALSE]
    cbind(key, data.frame(
      interval = j,
      at_risk = vapply(j, function(v) sum(last[i] >= v), numeric(1)),
      deaths = vapply(j, function(v) sum(last[i] == v & dead[i]), numeric(1)),
      losses = vapply(j, function(v) sum(last[i] == v & lost[i]), numeric(1))
    ))
  })
  out <- do.call(rbind, out)
  if (is.null(out)) {
    stop("No interval was completed by the year `end`.", call. = FALSE)
  }
  rownames(out) <- NULL
  out
}

# By-variables and the year must not take the names of result columns.
jp_surv_names <- function(nm, taken) {
  clash <- intersect(nm, taken)
  if (length(clash)) {
    stop("Columns cannot be named like columns of the result; rename ",
         toString(clash), ".", call. = FALSE)
  }
}

# Life table of one series as matrices (intervals in rows, years of diagnosis
# in columns): deaths D, effective number at risk R (0 where not observed),
# expected interval survival E, and the numbers at the start N.
jp_surv_table <- function(year, interval, n, d, l, e, J) {
  if (any(interval != round(interval)) || any(interval < 1)) {
    stop("`interval` must number the intervals since diagnosis from 1.",
         call. = FALSE)
  }
  if (anyDuplicated(cbind(year, interval))) {
    stop("More than one row for the same year of diagnosis and interval; ",
         "are by-variables missing?", call. = FALSE)
  }
  if (any(n < 0) || any(d < 0) || any(l < 0)) {
    stop("Numbers at risk, deaths and losses must not be negative.",
         call. = FALSE)
  }
  if (any(d + l > n * (1 + 1e-8))) {
    stop("Deaths and losses exceed the number at risk.", call. = FALSE)
  }
  if (any(e <= 0) || any(e > 1)) {
    stop("`expected` must be the expected probability of surviving the ",
         "interval, above 0 and at most 1",
         if (all(e > 1 & e <= 100)) " (the values look like percents)", ".",
         call. = FALSE)
  }
  if (!is.null(J)) {
    keep <- interval <= J
  } else {
    J <- max(interval)
    keep <- rep(TRUE, length(interval))
  }
  # Intervals without anybody at risk hold no information.
  keep <- keep & n - l / 2 > 0
  if (!all(seq_len(J) %in% interval[keep])) {
    stop("The intervals must run from 1 to ", J, " without gaps; none of ",
         "the years of diagnosis has data for interval ",
         toString(setdiff(seq_len(J), interval[keep])), ".", call. = FALSE)
  }
  x <- sort(unique(year[keep]))
  at <- cbind(interval, match(year, x))[keep, , drop = FALSE]
  fill <- function(v, none) {
    M <- matrix(none, J, length(x))
    M[at] <- v[keep]
    M
  }
  R <- fill(n - l / 2, 0)
  if (any(diff(rbind(fill(n, NA))) > 0, na.rm = TRUE)) {
    warning("The number at risk increases from one interval to the next in ",
            "at least one year of diagnosis.", call. = FALSE)
  }
  list(x = x, J = J, D = fill(d, 0), R = R, E = fill(e, 1), seen = R > 0)
}

# Log of the cumulative hazard of an interval is kept inside these limits: at
# the lower one the interval has no (excess) hazard, the limit reached when
# there are no (excess) deaths.
jp_surv_lim <- c(-25, 6)

# Excess deaths of each cell per unit of its hazard: the derivative of the log
# likelihood by exp(eta) where that is zero, d E / (1 - E) - (r - d) =
# (d - r (1 - E)) / (1 - E). Values within the rounding error of r (1 - E)
# count as zero. Infinite for deaths where none are expected.
jp_surv_excess <- function(t) {
  q <- 1 - t$E
  z <- (t$D - t$R * q) / q
  z[abs(t$D - t$R * q) <= 1e-10 * t$R] <- 0
  sure <- q == 0
  z[sure] <- ifelse(t$D[sure] > 0, Inf, -t$R[sure])
  z
}

# Intervals whose (excess) hazard is estimated as zero in the fit f. The log
# likelihood is concave in exp(a_j), so with the trend h of the fit this holds
# when its derivative at zero is not positive.
jp_surv_none <- function(f, t) {
  u <- t$x - mean(t$x)
  h <- drop(jp_design(u, f$tau - mean(t$x))[, -1L, drop = FALSE] %*% f$b)
  z <- jp_surv_excess(t)
  z[!t$seen] <- 0
  which(f$a <= jp_surv_lim[1L] + 5 | drop(z %*% exp(h - max(h))) <= 0)
}

# Life table without the information of the intervals `out`, and without the
# years of diagnosis that then hold none.
jp_surv_drop <- function(t, out) {
  t$seen[out, ] <- FALSE
  t$D[out, ] <- 0
  t$R[out, ] <- 0
  t$E[out, ] <- 1
  use <- colSums(t$seen) > 0
  t$x <- t$x[use]
  t[c("D", "R", "E", "seen")] <- lapply(
    t[c("D", "R", "E", "seen")], function(M) M[, use, drop = FALSE]
  )
  t
}

# Deviance, and working quantities, of linear predictors `eta` (a matrix like
# D). The probability of dying in an interval is mu = 1 - E exp(-exp(eta)):
# the expected survival E multiplies the survival, so it is not an offset.
jp_surv_mean <- function(eta, t) {
  h <- exp(pmin(pmax(eta, jp_surv_lim[1L]), jp_surv_lim[2L]))
  # mu keeps its precision when E = 1 and the hazard is small.
  mu <- (1 - t$E) - t$E * expm1(-h)
  q <- t$E * exp(-h)
  list(mu = pmax(mu, 1e-300), q = q, slope = h * q)
}

jp_surv_loglik <- function(m, t) sum(t$D * log(m$mu) + (t$R - t$D) * log(m$q))

# Log likelihood of the saturated model; the deviance is measured from it.
jp_surv_sat <- function(t) {
  xl <- function(a, b) ifelse(a > 0, a * log(a / b), 0)
  s <- t$seen
  sum(xl(t$D[s], t$R[s]) + xl((t$R - t$D)[s], t$R[s]))
}

# Maximum likelihood fit of eta = a_j + T b by Fisher scoring, with one
# effect per interval and the design T of the years. The information of the
# interval effects is diagonal, so they are eliminated from each step and only
# a system of the size of b is solved. Returns NULL for a singular design.
jp_surv_score <- function(t, design, a, b, tol = 1e-11, maxit = 100L) {
  J <- nrow(t$D)
  lim <- function(a) pmin(pmax(a, jp_surv_lim[1L]), jp_surv_lim[2L])
  at <- function(a, b) {
    m <- jp_surv_mean(a + rep(drop(design %*% b), each = J), t)
    m$l <- jp_surv_loglik(m, t)
    m
  }
  cur <- at(a, b)
  done <- FALSE
  for (it in seq_len(maxit)) {
    v <- cur$mu * cur$q
    s <- (t$D - t$R * cur$mu) * cur$slope / v
    w <- t$R * cur$slope^2 / v
    A <- pmax(rowSums(w), 1e-12)
    wt <- w %*% design
    sa <- rowSums(s)
    db <- tryCatch(solve(crossprod(design * colSums(w), design) -
                           crossprod(wt, wt / A),
                         crossprod(design, colSums(s)) -
                           crossprod(wt, sa / A)),
                   error = function(e) NULL)
    if (is.null(db)) {
      return(NULL)
    }
    # An interval without excess deaths runs to the lower limit; its steps
    # are bounded so that the others are not disturbed.
    da <- pmin(pmax((sa - drop(wt %*% db)) / A, -5), 5)
    f <- 1
    repeat {
      a1 <- lim(a + f * da)
      b1 <- b + f * drop(db)
      new <- at(a1, b1)
      if (isTRUE(new$l >= cur$l - 1e-10 * abs(cur$l)) || f < 1e-5) break
      f <- f / 2
    }
    if (!is.finite(new$l)) {
      return(NULL)
    }
    inc <- new$l - cur$l
    a <- a1
    b <- b1
    cur <- new
    if (abs(inc) <= tol * (abs(cur$l) + 1)) {
      done <- TRUE
      break
    }
  }
  list(loglik = cur$l, a = a, b = b, converged = done, m = cur)
}

# Starting values: interval effects of a constant survival; the lower limit
# for an interval that is left out.
jp_surv_start <- function(t) {
  a <- rep(jp_surv_lim[1L], t$J)
  use <- rowSums(t$seen) > 0
  t[c("D", "R", "E")] <- lapply(t[c("D", "R", "E")], function(M) {
    M[use, , drop = FALSE]
  })
  r <- rowSums(t$R)
  e <- rowSums(t$E * t$R) / r
  p <- (1 - (rowSums(t$D) + 0.5) / (r + 1)) / e
  a[use] <- log(-log(pmin(p, 0.999)))
  a
}

# Exhaustive search for k joinpoints over the placements allowed by `cons`,
# which counts years of diagnosis. `col` is an extra column of the design
# (used for the limits of the joinpoint intervals).
jp_surv_search <- function(t, cand, cons, k, col = NULL) {
  u <- t$x - mean(t$x)
  base <- cbind(u, col)
  f0 <- jp_surv_score(t, base, jp_surv_start(t), numeric(ncol(base)))
  sat <- jp_surv_sat(t)
  if (k == 0L) {
    if (is.null(f0)) return(NULL)
    f0$tau <- numeric(0)
    f0$deviance <- max(0, 2 * (sat - f0$loglik))
    return(f0)
  }
  cf <- jp_configs(cons, k)
  if (!ncol(cf)) {
    return(NULL)
  }
  a <- if (is.null(f0)) jp_surv_start(t) else f0$a
  b <- c(if (is.null(f0)) numeric(ncol(base)) else f0$b, numeric(k))
  H <- outer(t$x, cand, function(x, tau) pmax(x - tau, 0))
  dev <- vapply(seq_len(ncol(cf)), function(i) {
    f <- jp_surv_score(t, cbind(base, H[, cf[, i], drop = FALSE]), a, b)
    if (is.null(f)) Inf else max(0, 2 * (sat - f$loglik))
  }, numeric(1))
  if (!any(is.finite(dev))) {
    return(NULL)
  }
  best <- which.min(dev)
  f <- jp_surv_score(t, cbind(base, H[, cf[, best], drop = FALSE]), a, b)
  f$tau <- cand[cf[, best]]
  f$deviance <- dev[best]
  f$profile <- jp_config_profile(dev, cf, length(cand))
  f
}

# The fit in the form of jp_glm_fit(): one row per observed cell, with the
# common effects of the intervals as centered indicators. Intervals without
# excess hazard (`none`) do not depend on the trend and are left out here.
jp_surv_cells <- function(f, t) {
  none <- jp_surv_none(f, t)
  keep <- setdiff(seq_len(t$J), none)
  seen <- t$seen
  seen[none, ] <- FALSE
  cell <- which(seen, arr.ind = TRUE)
  x <- t$x[cell[, 2L]]
  ctr <- mean(x)
  k <- length(f$tau)
  ind <- outer(cell[, 1L], keep[-1L], `==`) + 0
  shift <- colMeans(ind)
  ind <- sweep(ind, 2L, shift)
  colnames(ind) <- if (length(keep) > 1L) paste0("interval", keep[-1L])
  X <- jp_design(x - ctr, f$tau - ctr, if (ncol(ind)) ind)
  g <- f$a[keep[-1L]] - f$a[keep[1L]]
  b <- c(f$a[keep[1L]] + f$b[1L] * (ctr - mean(t$x)) + sum(g * shift), f$b, g)
  names(b) <- colnames(X)
  coef <- b
  coef[1L] <- b[1L] - b[2L] * ctr
  eta <- drop(X %*% b)
  tc <- list(D = t$D[seen], R = t$R[seen], E = t$E[seen])
  m <- jp_surv_mean(eta, tc)
  V <- m$mu * m$q
  # Rows of the interval indicators of every interval, for predictions.
  each <- matrix(0, t$J, length(keep) - 1L)
  each[cbind(keep[-1L], seq_along(keep[-1L]))] <- 1
  list(coef = coef, coef_c = b, eta = eta, W = tc$R * m$slope^2 / V,
       z = eta + (tc$D / tc$R - m$mu) / m$slope, deviance = f$deviance,
       X = X, ctr = ctr, tau = f$tau, ok = f$converged, x = x,
       profile = f$profile, none = none, keep = keep,
       each = sweep(each, 2L, shift), cell = cell,
       expected = tc$R * m$mu, resid = tc$D - tc$R * m$mu, var = tc$R * V)
}

# Pearson dispersion of the cells and of the yearly totals. Variation of the
# hazard from one year of diagnosis to the next moves all intervals of a
# year together; it hardly shows in the single cells, but adds up in their
# yearly sums, which are what the trend is estimated from.
jp_surv_dispersion <- function(ft, k) {
  yr <- ft$cell[, 2L]
  ny <- length(unique(yr))
  df <- c(cells = length(yr) - ncol(ft$X) - k, years = ny - 2 * (k + 1))
  tot <- function(v) as.vector(tapply(v, yr, sum))
  chi <- c(sum(ft$resid^2 / ft$var), sum(tot(ft$resid)^2 / tot(ft$var)))
  list(phi = ifelse(df > 0, chi / df, NA_real_), df = df)
}

#' Joinpoint models for survival by year of diagnosis
#'
#' Fits the joinpoint model for grouped survival data of Yu et al. (2009): the
#' trend of patient survival over the calendar year of diagnosis is a
#' segmented line on the scale of the log hazard. The hazard is that of death
#' from the cause of interest, from any cause, or, with `expected`, the
#' excess hazard of relative survival.
#'
#' @section Model:
#' The data are life tables, one for each year of diagnosis `x`, over the
#' intervals `j` since diagnosis. The probability `p_j(x)` of surviving
#' interval `j` when alive at its start follows
#'
#' `log(-log p_j(x)) = a_j + h(x)`,
#'
#' with one effect `a_j` for each interval and a segmented linear trend `h`
#' common to all intervals. This is the proportional hazards model for grouped
#' times: a slope `b` of `h` is an annual percent change of the hazard of
#' `100 (exp(b) - 1)`. For small probabilities it is close to the annual
#' percent change of the probability of dying in an interval. Test the
#' assumption of a common trend with [jp_proportionality()].
#'
#' The number of deaths is binomial out of the effective number at risk,
#' the number at the start less half of the losses (the actuarial
#' assumption: losses are spread evenly over the interval and unrelated to
#' the risk of dying). When losses leave earlier or later than that, the level
#' of survival is biased, with 1% losses by less than 1% of the hazard.
#'
#' With `expected` the probability of dying in the interval is `1 - E p_j(x)`,
#' where `E` is the expected survival, and `p_j(x)` is the relative survival.
#' The fitted relative survival never exceeds 1, although observed values may.
#'
#' Recent years of diagnosis have fewer intervals. They enter with the
#' intervals they have; their later survival is an extrapolation by the
#' model and is marked as projected in tables and figures.
#'
#' An interval without any death, or whose deaths over all years of diagnosis
#' do not exceed those expected, has no hazard to estimate. Its survival is 1,
#' without limits, and it is left out: it does not contribute to the trend, the
#' placement of the joinpoints, the criteria or the degrees of freedom. A note
#' in the printed result names it. A series is not analyzed when no other
#' interval is left in one of the models compared.
#'
#' Years of diagnosis with such intervals only, often the most recent ones, do
#' not contribute either; the note names the years that do. [apc()] and
#' [aapc()] still cover the whole range of years: the first and the last
#' segment are continued to its ends with their slopes. The change reported
#' for the years without information is thus that of the model, not one seen
#' in the data. Limit the analysis with `years`, or give `ranges`, when it is
#' not wanted.
#'
#' @section Number of joinpoints:
#' Every placement of the joinpoints allowed by the placement rules of
#' `control`, which count years of diagnosis, is fitted by maximum
#' likelihood. `method = "bic"` minimizes `D + (J + 1 + 2 k) log(n)`, equation
#' 9 of Yu et al. (2009), where `D` is the deviance (minus twice the log
#' likelihood up to a constant), `J` the number of intervals and `k` the
#' number of joinpoints. `n` is the number of cells of the life tables: the
#' paper calls it the total number of follow-up years for all diagnosis years
#' and counts the intervals of all years. `"aic"` replaces `log(n)` by 2 and
#' finds more joinpoints, also false ones. In simulated life tables without
#' a change of trend, 28 years of diagnosis and no variation beyond the
#' binomial, `"bic"` found a false joinpoint in 1% of the samples with five
#' intervals and in 5% with a single interval.
#'
#' The JPSurv tool of the National Cancer Institute can select another
#' number: the criteria printed in Table 3 of Mariotto et al. (2021) correspond
#' to one parameter for each joinpoint and a much larger `n`.
#'
#' @section Variation between years of diagnosis:
#' By default the results differ from those of Yu et al. (2009), who take the
#' binomial distribution as given. The hazard can also vary from one year of
#' diagnosis to the next, in all intervals together, and with many patients
#' this exceeds the binomial variation. With
#' `overdispersion = TRUE` the dispersion is estimated in the largest model
#' in two ways, from the cells of the life table and from the yearly sums of
#' observed less expected deaths, on the number of years less `2 (kmax + 1)`
#' degrees of freedom. The larger one, and at least 1, multiplies the
#' variances and divides the deviance in the criteria, and the tests and
#' intervals use t and F quantiles with its degrees of freedom.
#'
#' The evidence is simulated life tables with 28 years of diagnosis, five
#' intervals and 250 samples for each setting, in which the hazard varied by
#' 5% (standard deviation) between years of diagnosis:
#'
#' * With 500, 2000 and 10,000 patients a year and no change of trend, the
#'   published method found false joinpoints in 6%, 26% and 92% of the samples,
#'   the default in 2% to 3%.
#' * With one change of trend and one joinpoint fitted, 95% intervals of the
#'   published method (percent changes, survival and its change) covered 84% to
#'   94% with 500 patients a year, 70% to 84% with 2000 and 41% to 62% with
#'   10,000. Those of the default covered, over all three, 88% to 94% for
#'   the percent changes of the segments, 92% to 97% for survival and 88% to
#'   99% for its change: better, but some still too short.
#'
#' The price is a small loss of power where there is no such variation. A weak
#' change, from -1% to -3% a year, was found with 500 patients a year in 27% of
#' the samples (published method 34%), and with 2000 and 10,000 patients in
#' 97% and 100% (the same). With the variation between years the default
#' found it in 28%, 64% and 80%. A weak change can thus stay undetected with
#' few patients, and more patients do not make up for few years when the
#' years differ. In samples where a weak change was selected, coverage was as
#' low as 84%, because all intervals condition on the selected number.
#'
#' `overdispersion = FALSE` gives the published method, with normal
#' quantiles.
#'
#' @section Intervals:
#' The standard errors allow for the estimated joinpoints: they come from
#' separate lines in the segments with common effects of the intervals,
#' without the years of diagnosis on a joinpoint, as Yu et al. (2009)
#' describe. The interval of a joinpoint holds the locations accepted by the
#' profile likelihood, with a cutoff for all joinpoints of the model
#' together (the paper uses one degree of freedom for each); as in
#' [joinpoint()] its limits lie where the profile crosses the cutoff, see
#' `tau_limits` in [jp_control()]. All intervals condition on the selected
#' number of joinpoints.
#'
#' @section Expected and relative survival:
#' The package does not calculate expected survival. It is the probability
#' that comparable people of the general population survive the interval,
#' from life tables by age, sex, calendar year and other characteristics;
#' registry software reports it beside the observed survival. Give it as a
#' probability for the single interval, not cumulatively.
#'
#' Earlier diagnosis, for example by screening, lengthens survival after
#' diagnosis without any delay of death. A trend of survival is therefore best
#' read together with those of incidence and mortality.
#'
#' @param data A data frame with one row for each year of diagnosis and
#'   interval since diagnosis (and series), for example from
#'   [jp_life_table()].
#' @param year Calendar year of diagnosis (column name, bare or quoted).
#' @param interval Interval since diagnosis, numbered from 1.
#' @param at_risk Number of patients alive at the start of the interval.
#' @param deaths Number of deaths in the interval: from the cause of interest
#'   for cause specific survival, from any cause with `expected`.
#' @param losses Optional number of patients whose follow-up ended in the
#'   interval (for cause specific survival including deaths from other
#'   causes); none when missing.
#' @param expected Optional expected probability of surviving the interval,
#'   between 0 and 1, for relative survival.
#' @param by Optional character vector of by-variables; each combination of
#'   values is analyzed separately.
#' @param intervals Optional number of intervals used, for example 5 when
#'   only survival to five years matters.
#' @param years Optional first and last year of diagnosis used.
#' @param times Intervals since diagnosis for which survival and its change
#'   are reported; those beyond the data are left out.
#' @param ranges Optional list of ranges `c(start, end)` of years of diagnosis
#'   for average changes, besides the full range.
#' @param kmin,kmax Minimum and maximum number of joinpoints. `kmax = NULL`
#'   allows 3, or fewer for less than 17 years of diagnosis (the recommended
#'   maximum of [joinpoint()]).
#' @param method `"bic"` (default) or `"aic"`; see below.
#' @param overdispersion Estimate the variation beyond the binomial (`TRUE`,
#'   default) or take the binomial variance as given; see below.
#' @param control Settings from [jp_control()]. Used are the placement rules
#'   (`min_obs_end`, `min_obs_between`, `n_grid`, all in years of diagnosis),
#'   the significance levels `alpha_apc`, `alpha_aapc` (also for the changes
#'   of survival) and `alpha_joinpoint`, `tau_limits`, `aapc_variance`, the
#'   ranges `aapc_full`, `aapc_last` and `aapc_ranges`, and `cores`, the number
#'   of processes that fit the series given by `by` at the same time. The
#'   other settings have no effect here.
#' @return An object of class `jp_survival`. [apc()] gives the annual percent
#'   change of the hazard in each segment, [aapc()] its average over a range,
#'   [joinpoints()] the joinpoints, [survival_change()] the annual change of
#'   survival in percentage points, [predict()][predict.jp_survival] the
#'   observed and fitted survival, and [model_selection()] the criteria.
#' @references
#' Yu B, Huang L, Tiwari RC, Feuer EJ, Johnson KA (2009). Modelling
#' population-based cancer survival trends using join point models for grouped
#' survival data. Journal of the Royal Statistical Society Series A
#' 172:405-425. \doi{10.1111/j.1467-985X.2009.00580.x}
#'
#' Mariotto AB, Zhang F, Buckman DW, Miller D, Cho H, Feuer EJ (2021).
#' Characterizing trends in cancer patients' survival using the JPSurv
#' software. Cancer Epidemiology, Biomarkers and Prevention 30:2001-2009.
#' \doi{10.1158/1055-9965.EPI-21-0423}
#' @seealso [jp_life_table()], [survival_change()], [jp_proportionality()],
#'   [autoplot.jp_survival()]
#' @export
#' @examples
#' # Simulated life tables; see ?simulated_survival
#' local <- subset(simulated_survival, stage == "Local")
#' fit <- jp_survival(local, year, interval, at_risk, deaths, losses,
#'                    expected = expected, kmax = 2)
#' fit
#' apc(fit)
#' survival_change(fit, times = 5)
jp_survival <- function(data, year, interval, at_risk, deaths, losses = NULL,
                        expected = NULL, by = NULL, intervals = NULL,
                        years = NULL, times = c(1, 3, 5), ranges = NULL,
                        kmin = 0, kmax = NULL, method = c("bic", "aic"),
                        overdispersion = TRUE, control = jp_control()) {
  cl <- match.call()
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  col <- list(year = jp_col(substitute(year), data, "year"),
              interval = jp_col(substitute(interval), data, "interval"),
              at_risk = jp_col(substitute(at_risk), data, "at_risk"),
              deaths = jp_col(substitute(deaths), data, "deaths"),
              losses = jp_col(substitute(losses), data, "losses"),
              expected = jp_col(substitute(expected), data, "expected"))
  byn <- if (is.null(by)) NULL else jp_col(by, data, "by")
  if (any(vapply(col[1:4], is.null, logical(1)))) {
    stop("`year`, `interval`, `at_risk` and `deaths` are needed.",
         call. = FALSE)
  }
  jp_surv_names(byn, c(jp_reserved_names, "time", "projected", "interval",
                       "loglik", "parameters", "aic"))
  method <- match.arg(method)
  if (!inherits(control, "jp_control")) {
    stop("`control` must be created by jp_control().", call. = FALSE)
  }
  whole <- function(v, lo) {
    is.numeric(v) && all(is.finite(v)) && all(v == round(v)) && all(v >= lo)
  }
  if (!(isTRUE(overdispersion) || isFALSE(overdispersion))) {
    stop("`overdispersion` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!(whole(kmin, 0) && length(kmin) == 1L) ||
      !(is.null(kmax) || (whole(kmax, 0) && length(kmax) == 1L))) {
    stop("`kmin` and `kmax` must be nonnegative whole numbers.", call. = FALSE)
  }
  if (!is.null(kmax) && kmin > kmax) {
    stop("`kmin` must not exceed `kmax`.", call. = FALSE)
  }
  if (!is.null(intervals) && !(whole(intervals, 1) && length(intervals) == 1L)) {
    stop("`intervals` must be a positive whole number.", call. = FALSE)
  }
  if (!whole(times, 1) || !length(times)) {
    stop("`times` must be intervals since diagnosis, numbered from 1.",
         call. = FALSE)
  }
  if (!is.null(years) &&
      !(is.numeric(years) && length(years) == 2L && isTRUE(years[1L] < years[2L]))) {
    stop("`years` must be the first and the last year of diagnosis.",
         call. = FALSE)
  }
  if (!is.null(ranges)) {
    if (!is.list(ranges)) ranges <- list(ranges)
    control <- do.call(jp_control, utils::modifyList(
      unclass(control), list(aapc_ranges = ranges)
    ))
  }
  used <- unlist(col, use.names = FALSE)
  num <- vapply(data[used], is.numeric, logical(1))
  if (!all(num)) {
    stop("Column `", used[!num][1L], "` must be numeric.", call. = FALSE)
  }
  if (!is.null(years)) {
    yr <- data[[col$year]]
    data <- data[which(yr >= years[1L] & yr <= years[2L]), , drop = FALSE]
  }
  miss <- !stats::complete.cases(data[c(used, byn)])
  if (any(miss)) {
    warning(sum(miss), " rows with missing values are left out.",
            call. = FALSE)
    data <- data[!miss, , drop = FALSE]
  }
  if (!nrow(data)) stop("No data to analyze.", call. = FALSE)
  groups <- if (is.null(byn)) list(seq_len(nrow(data))) else {
    unname(jp_split_keys(data[byn]))
  }
  keys <- if (is.null(byn)) {
    data.frame(cohort = "All")[, 0, drop = FALSE]
  } else {
    do.call(rbind, lapply(groups, function(i) data[i[1L], byn, drop = FALSE]))
  }
  rownames(keys) <- NULL
  settings <- list(columns = col, x = col$year, relative = !is.null(col$expected),
                   intervals = intervals, years = years,
                   times = sort(unique(times)), kmin = kmin, kmax = kmax,
                   method = method, overdispersion = overdispersion,
                   control = control)
  fit_one <- jp_parallel(groups, function(i) {
    get <- function(nm, none) if (is.null(col[[nm]])) {
      rep(none, length(i))
    } else {
      data[[col[[nm]]]][i]
    }
    list(year = get("year"), interval = get("interval"), n = get("at_risk"),
         d = get("deaths"), l = get("losses", 0), e = get("expected", 1),
         settings = settings)
  }, jp_surv_task, control$cores)
  errs <- rep(NA_character_, length(groups))
  fits <- lapply(seq_along(groups), function(g) {
    tryCatch(fit_one(g), error = function(e) {
      errs[g] <<- conditionMessage(e)
      NULL
    })
  })
  if (all(!is.na(errs))) stop(unique(errs), call. = FALSE)
  for (g in which(!is.na(errs))) {
    warning("Cohort ", jp_cohort_label(list(by = byn, cohorts = keys), g),
            " skipped: ", errs[g], call. = FALSE)
  }
  structure(list(call = cl, fits = fits, cohorts = keys, by = byn,
                 settings = settings), class = "jp_survival")
}

# One task of jp_parallel(): the life table of one series and its models.
jp_surv_task <- function(a) {
  jp_surv_fit(jp_surv_table(a$year, a$interval, a$n, a$d, a$l, a$e,
                            a$settings$intervals), a$settings)
}

# All models of one series and the selected number of joinpoints.
jp_surv_fit <- function(t, s) {
  ctrl <- s$control
  if (sum(t$D) == 0) stop("There are no deaths.", call. = FALSE)
  few <- function(ny, kmax) {
    stop("The variation between years cannot be estimated: ", ny,
         " years of diagnosis", if (ny < length(full$x)) " with information",
         " leave no degrees of freedom with ", kmax,
         " joinpoints. Lower `kmax`, or use `overdispersion = FALSE`.",
         call. = FALSE)
  }
  full <- t
  # Intervals without excess deaths in any year have no hazard whatever the
  # trend. Others turn out to have none given the trend, and are left out when
  # this holds in every model. Only years with some information count for the
  # placement of joinpoints and the degrees of freedom.
  out <- which(rowSums(t$seen & jp_surv_excess(t) > 0) == 0)
  repeat {
    t <- jp_surv_drop(full, out)
    if (!any(t$seen)) {
      stop("There are no excess deaths in any interval.", call. = FALSE)
    }
    ny <- length(t$x)
    if (ny < 3L) {
      stop("At least three years of diagnosis ",
           if (length(out)) paste0(
             "with information are needed, not ", ny, " (no ",
             if (s$relative) "excess ", "deaths in interval ", toString(out),
             ")."
           ) else "are needed.", call. = FALSE)
    }
    cand <- jp_candidates(t$x, ctrl$n_grid)
    cons <- jp_constraints(t$x, cand, ctrl$min_obs_end, ctrl$min_obs_between)
    kmax <- s$kmax %||% max(s$kmin, min(3L, jp_recommended_kmax(ny)))
    if (s$overdispersion && ny - 2 * (kmax + 1) <= 0) few(ny, kmax)
    fs <- lapply(s$kmin:kmax, function(k) jp_surv_search(t, cand, cons, k))
    ok <- !vapply(fs, is.null, logical(1))
    if (!any(ok)) {
      stop("No admissible placement of ", s$kmin, " joinpoints for ", ny,
           " years of diagnosis", if (ny < length(full$x)) " with information",
           ".", call. = FALSE)
    }
    none <- lapply(fs[ok], jp_surv_none, t = t)
    empty <- lengths(none) == t$J
    if (any(empty)) {
      stop("There are no excess deaths in any interval, taken over the years ",
           "of diagnosis with the trend of a model with ",
           toString((s$kmin:kmax)[ok][empty]), " joinpoints.", call. = FALSE)
    }
    none <- Reduce(intersect, none)
    if (length(none) == length(out)) break
    out <- none
  }
  if (!all(ok)) {
    warning("No admissible model with ", toString((s$kmin:kmax)[!ok]),
            " joinpoints; left out of the selection.", call. = FALSE)
  }
  ks <- (s$kmin:kmax)[ok]
  cells <- lapply(fs[ok], jp_surv_cells, t = t)
  bad <- ks[!vapply(cells, `[[`, logical(1), "ok")]
  if (length(bad)) {
    warning("The likelihood was not maximized with ", toString(bad),
            " joinpoints; intervals withheld.", call. = FALSE)
  }
  last <- length(ks)
  disp <- jp_surv_dispersion(cells[[last]], ks[last])
  use <- which.max(disp$phi)
  if (s$overdispersion && !length(use)) few(ny, ks[last])
  phi <- if (s$overdispersion) max(1, disp$phi[[use]]) else 1
  df <- if (s$overdispersion) disp$df[[use]] else Inf
  n <- sum(t$seen)
  models <- lapply(cells, function(ft) {
    m <- jp_glm_model(ft, ft$x, "survival", phi, df = df)
    m$link <- "cloglog"
    m$ci_method <- "parametric"
    m$cells <- ft[c("none", "keep", "each", "cell", "expected", "resid", "var")]
    # The trend covers all years of diagnosis, also those without information.
    m$bounds <- c(min(full$x), m$tau, max(full$x))
    m$apc <- jp_apc_table(m, ctrl$alpha_apc, "parametric")
    m$aapc <- jp_aapc_table(
      m, jp_aapc_ranges(full$x, rep(TRUE, length(full$x)), ctrl$aapc_full,
                        ctrl$aapc_last, ctrl$aapc_ranges),
      ctrl$alpha_aapc, "parametric", variance = ctrl$aapc_variance
    )
    if (m$k) {
      m$joinpoints <- jp_tau_table(m, ctrl$alpha_joinpoint, "parametric",
                                   cand = cand)
      if (ft$ok && !identical(ctrl$tau_limits, "nci")) {
        m$joinpoints <- jp_tau_limits(
          m$joinpoints, m, t$x, cand, jp_tau_crit(m, ctrl$alpha_joinpoint),
          ctrl, function(pl, extra) {
            f <- jp_surv_search(t, pl$cand, pl$cons, m$k - 1L, extra)
            if (is.null(f)) Inf else f$deviance
          }
        )
      }
    }
    m
  })
  names(models) <- ks
  dev <- vapply(models, `[[`, numeric(1), "sse")
  par <- sum(rowSums(t$seen) > 0) + 1 + 2 * ks
  tab <- data.frame(joinpoints = ks, deviance = dev,
                    loglik = jp_surv_sat(t) - dev / 2, parameters = par,
                    dispersion = phi, bic = dev / phi + par * log(n),
                    aic = dev / phi + 2 * par)
  rownames(tab) <- NULL
  k <- ks[which.min(tab[[s$method]])]
  none <- models[[as.character(k)]]$cells$none
  list(table = full, data = data.frame(x = full$x, included = TRUE),
       models = models, criteria = tab, k_selected = k, kmin = s$kmin,
       kmax = kmax, method = s$method, n_cells = n, dispersion = disp,
       dispersion_from = if (s$overdispersion) names(disp$df)[use] else "none",
       notes = if (length(none)) {
         paste0("no ", if (s$relative) "excess ", "deaths in interval ",
                toString(none), ": survival 1, no part in the trend",
                if (ny < length(full$x)) {
                  paste0("; the trend is estimated from ", ny, " of ",
                         length(full$x), " years of diagnosis (", min(t$x),
                         "-", max(t$x), ") and continued to the others")
                }, ".")
       })
}
