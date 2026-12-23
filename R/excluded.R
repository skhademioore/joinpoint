# Observed against expected values of excluded observations.

#' Observed and expected values of excluded observations
#'
#' For the observations left out of a fit (`exclude` in [joinpoint()]), the
#' observed value, the value expected from the trend of the other
#' observations, their difference in percent and a prediction interval.
#'
#' A year with an exceptional event, such as 2020 with its missed cancer
#' diagnoses, distorts the trend when it is fitted with the other years.
#' Mariotto et al. (2023) found that joinpoint models of cancer incidence fit
#' worse with 2020 included, and describe that year by its change from 2019.
#' This function compares the excluded year with the fitted trend instead of
#' the year before, so that a rise or fall that was under way anyway is not counted
#' as part of the event, and the variation of the year before does not enter.
#'
#' The prediction interval is where the observed value would be expected, with
#' the given probability, if the year had followed the trend. It is computed
#' as in [jp_project()] and allows for the uncertainty of the trend, the
#' joinpoints and the residual variance and for the variation of a single
#' observation. With autocorrelated errors the residuals of the neighboring
#' observations enter the expected value. An excluded observation after the
#' last (or before the first) included one is compared with a projection of the
#' trend, with the limits described there. For excluded observations with a
#' supplied standard error or a population these are used. With a supplied
#' covariance matrix (`vcov`) the excluded observation has its own variance
#' there, and its covariances with the other observations bring their residuals
#' into the expected value. For log-linear models the variances and
#' covariances are converted to the log scale with the expected value of the
#' excluded observation.
#'
#' The comparison is meant for years excluded for a reason known in advance.
#' When a year is excluded because it looks unusual, it will be outside its
#' interval more often than the level suggests. The interval also holds for
#' one year at a time, not for several excluded years together.
#'
#' In simulated series of 25 observations, 95% intervals covered 93% to 96%
#' of excluded observations that followed the trend, also next to a joinpoint,
#' at the end of the series and with the number of joinpoints selected. For
#' an excluded year at the end, a change of trend shortly before it cannot be
#' told from the event itself: see [jp_project()].
#'
#' @param object A `joinpoint` object.
#' @param model `"final"` or a number of joinpoints.
#' @param level Probability of the prediction intervals.
#' @return A data frame with one row per excluded observation: the cohort
#'   keys, `x`, `observed`, `expected`, `percent_difference` (of the observed
#'   from the expected value; missing if that is not positive), the limits `lower` and `upper` of the
#'   prediction interval, and `outside`, whether the observed value lies
#'   outside it; for rates and proportions calculated from counts also the
#'   observed `count` and the `expected_count`. `NULL` when no observation is
#'   excluded.
#' @references
#' Mariotto AB, Feuer EJ, Howlader N, Chen HS, Negoita S, Cronin KA (2023).
#' Interpreting cancer incidence trends: challenges due to the COVID-19
#' pandemic. Journal of the National Cancer Institute 115:1109-1111.
#' \doi{10.1093/jnci/djad086}
#' @seealso [jp_project()]
#' @examples
#' flu <- subset(us_mortality, cause == "Influenza and Pneumonia")
#' fit <- joinpoint(flu, year, rate, kmax = 2, exclude = 1918,
#'                  control = jp_control(n_resample = 500))
#' jp_excluded(fit)
#' @export
jp_excluded <- function(object, model = "final", level = 0.95) {
  stopifnot(inherits(object, "joinpoint"))
  jp_projection_level(level)
  out <- lapply(seq_along(object$fits), function(g) {
    f <- object$fits[[g]]
    if (is.null(f) || all(f$data$included)) {
      return(NULL)
    }
    m <- jp_pick(f, model)
    i <- which(!f$data$included)
    d <- f$data[i, ]
    Z <- if (!is.null(f$covariates)) f$covariates[i, , drop = FALSE]
    p <- data.frame(estimate = rep(NA_real_, length(i)), lower = NA_real_,
                    upper = NA_real_, count = NA_real_)
    # Without its covariates an observation has no expected value.
    ok <- if (is.null(Z)) rep(TRUE, length(i)) else rowSums(is.na(Z)) == 0
    if (any(ok)) {
      # A zero standard error, as of a rate without cases, is no information.
      own <- function(v) ifelse(v > 0, v, NA_real_)
      q <- jp_predict_new(object, g, m, d$x[ok], level,
                          Z = if (!is.null(Z)) Z[ok, , drop = FALSE],
                          pop = d$population[ok],
                          se = if (is.null(object$settings$se)) NA_real_ else {
                            own(d$se[ok])
                          }, v = own(d$v[ok]), obs = i[ok])
      p[ok, intersect(names(p), names(q))] <- q[intersect(names(p), names(q))]
    }
    key <- object$cohorts[rep(g, length(i)), , drop = FALSE]
    rownames(key) <- NULL
    res <- data.frame(
      x = d$x, observed = d$r, expected = p$estimate,
      percent_difference = ifelse(p$estimate > 0,
                                  100 * (d$r / p$estimate - 1), NA_real_),
      lower = p$lower, upper = p$upper,
      outside = d$r < p$lower | d$r > p$upper
    )
    if (object$settings$type %in% c("crude_rate", "proportion", "percent")) {
      res$count <- d$count
      res$expected_count <- p$count
    }
    cbind(key, res)
  })
  out <- do.call(rbind, out)
  if (!is.null(out)) rownames(out) <- NULL
  out
}
