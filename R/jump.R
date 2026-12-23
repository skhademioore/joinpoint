# Inference on the jump of a coding change with estimated joinpoints.
#
# A jump and a change of slope next to the coding change can stand for each
# other: with observations at x_a < x_b on either side of the change,
# (x - x_a)_+ - (x - x_b)_+ = (x_b - x_a) I(x >= x_b) at every observation,
# so moving a joinpoint from x_a to x_b is offset exactly by the jump.
# Intervals that take the joinpoints as known are then wrong. The interval
# below is that of the profile of the jump g over all placements,
#   {g : min_tau SSE(g, tau) <= SSE_min (1 + F(1 - alpha; 1, df) / df)},
# with df = n - 2 (k + 1) less the extra coefficients. For fixed joinpoints
# (or none) it is the t interval of the jump. When the variances are known,
# SSE / df is not estimated but 1, and F has their degrees of freedom.

# Smallest SSE of k joinpoint models with the jump fixed at each value in
# `g`: the jump is subtracted from the response, one response per value.
# Continuous fits use the candidates of their search (the observations and
# one point inside each gap).
jp_jump_sse <- function(g, m, y, S, cand, cons, covars, engine = "compiled") {
  step <- as.numeric(m$x >= m$jump)
  Y <- y - outer(step, g)
  jp_grid_batch(m$x, Y, S, cand, cons, m$k, covars,
                engine = engine)$sse[, m$k + 1L]
}

# Profile limits, signed root statistic and p value; NULL when they reduce to
# those of the fixed joinpoints (no joinpoints) or cannot be calculated.
jp_jump_profile <- function(m, y, S, cand, cons, covars, alpha,
                            engine = "compiled") {
  df <- jp_resid_df(m)
  known <- !is.null(m$variance_df)
  if (m$k == 0L || df <= 0 || (!known && m$sse <= (m$sse_floor %||% 0))) {
    return(NULL)
  }
  s2 <- if (known) 1 else m$sse / df
  if (known) df <- m$variance_df
  sse <- function(g) jp_jump_sse(g, m, y, S, cand, cons, covars, engine)
  g0 <- m$coef[["jump"]]
  crit <- m$sse + s2 * stats::qf(1 - alpha, 1, df)
  # Half width for the estimated joinpoints, the unit of the scan.
  U <- jp_whiten_mat(S)
  X <- jp_design(m$x - m$ctr, m$tau - m$ctr, covars)
  j <- drop(jp_apply_whiten(U, as.numeric(m$x >= m$jump)))
  r0 <- sqrt((crit - m$sse) / sum(qr.resid(qr(jp_apply_whiten(U, X)), j)^2))
  limit <- function(side) {
    if (!is.finite(r0)) return(NA_real_)
    # Outermost accepted value on a scan that ends outside the interval;
    # without an end the data do not bound the jump and the limit is infinite.
    width <- 8 * r0
    for (it in 1:12) {
      if (sse(g0 + side * width) > crit) break
      if (it == 12) return(side * Inf)
      width <- 2 * width
    }
    at <- g0 + side * seq(0, width, length.out = 21)
    for (it in 1:5) {
      q <- sse(at)
      # The estimate itself is accepted whatever the rounding of its SSE.
      a <- max(1L, which(q <= crit))
      if (a == length(at)) return(at[a])
      if (it < 5) at <- seq(at[a], at[a + 1L], length.out = 11)
    }
    at[a] + (at[a + 1L] - at[a]) *
      min(1, max(0, (crit - q[a]) / (q[a + 1L] - q[a])))
  }
  t <- sign(g0) * sqrt(max(0, sse(0) - m$sse) / s2)
  list(lower = limit(-1), upper = limit(1), statistic = t,
       p_value = 2 * stats::pt(-abs(t), df))
}

# The same for Poisson and binomial fits, with the deviance D in place of the
# residual sum of squares: {g : min_tau D(g, tau) <= D_min + phi F}, F with 1
# and the degrees of freedom of the dispersion phi (chi-square when it is
# fixed). A jump of g is an offset. For fixed joinpoints D is convex in g, so
# each placement accepts an interval, and it accepts nothing when its own
# minimum over g (`m$dev`, from the search) is above the cutoff: only the
# other placements are fitted again. The limits are the outermost ones over
# the placements. They are infinite when a side has no end, as with no events
# on one side of the coding change, or when two joinpoints around the change
# take the place of the jump.
jp_glm_jump_profile <- function(m, gd, family, cand, cons, covars, alpha,
                                reach = 30) {
  fam <- jp_glm_family(family)
  cf <- jp_configs(cons, m$k)
  step <- as.numeric(m$x >= m$jump)
  design <- function(i) {
    jp_design(m$x - m$ctr, cand[cf[, i]] - m$ctr, covars)
  }
  dev_at <- function(X, g) jp_glm_dev(X, gd, fam, gd$off + g * step)$deviance
  crit <- m$sse + m$mse * stats::qf(1 - alpha, 1, m$df)
  # Placements left out of the search because the jump is a combination of
  # the hinges: every value of the jump fits equally well.
  free <- vapply(which(!is.finite(m$dev)), function(i) {
    X <- design(i)
    ft <- jp_glm_dev(X, gd, fam)
    if (ft$rank < ncol(X)) Inf else ft$deviance
  }, numeric(1))

  # Smallest deviance without a jump. That of a placement is at least its
  # deviance with the jump, so the search ends when those exceed the best.
  d0 <- min(free, Inf)
  for (i in order(m$dev)) {
    if (m$dev[i] >= d0) break
    d0 <- min(d0, dev_at(design(i), 0))
  }
  t <- sign(m$coef[["jump"]]) * sqrt(max(0, d0 - m$sse) / m$mse)

  lim <- c(Inf, -Inf)
  if (any(free <= crit)) {
    lim <- c(-Inf, Inf)
  } else {
    for (i in which(m$dev <= crit)) {
      X <- design(i)
      ft <- jp_glm_dev(cbind(X, step), gd, fam)
      # Estimates that do not exist are stopped somewhere on the flat side.
      g <- max(-reach, min(reach, ft$coefficients[[ncol(X) + 1L]]))
      for (j in 1:2) {
        side <- c(-1, 1)[j]
        # Nothing to gain when the limit so far lies beyond this interval.
        if (is.infinite(lim[j]) && lim[j] == side * Inf) next
        if (is.finite(lim[j]) && side * (lim[j] - g) >= 0 &&
            dev_at(X, lim[j]) > crit) next
        lim[j] <- jp_glm_jump_limit(function(v) dev_at(X, v), g, side,
                                    m$dev[i], crit, reach)
      }
    }
  }
  list(lower = lim[1L], upper = lim[2L], statistic = t,
       p_value = 2 * stats::pt(-abs(t), m$df))
}

# Where the deviance `dev(v)` of one placement, smallest (`low`) at `g`,
# passes `crit` on one side; infinite when it does not within `reach`, a
# ratio of exp(30). The root of the deviance is nearly linear in v.
jp_glm_jump_limit <- function(dev, g, side, low, crit, reach) {
  f <- function(v) sqrt(max(0, dev(v) - low)) - sqrt(crit - low)
  a <- g
  fa <- -sqrt(crit - low)
  h <- 0.1
  repeat {
    b <- g + side * h
    fb <- f(b)
    if (fb > 0) break
    if (side * b >= reach) return(side * Inf)
    a <- b
    fa <- fb
    h <- 2 * h
  }
  if (fa >= 0) return(a)
  stats::uniroot(f, sort(c(a, b)), tol = 1e-8,
                 f.lower = if (side > 0) fa else fb,
                 f.upper = if (side > 0) fb else fa)$root
}

# TRUE when the interval of a joinpoint reaches the observations on either
# side of the coding change: the jump and that change of slope can then
# stand for each other, and the estimate of the jump depends on the
# placement chosen among fits that are equally good, or nearly so.
jp_jump_confounded <- function(m, cand, alpha) {
  if (m$k == 0L) {
    return(FALSE)
  }
  side <- c(max(m$x[m$x < m$jump]), min(m$x[m$x > m$jump]))
  near <- cand >= side[1L] & cand <= side[2L]
  crit <- jp_tau_crit(m, alpha)
  any(m$tau >= side[1L] & m$tau <= side[2L]) ||
    (is.finite(crit) && any(m$profile[near, ] <= crit * (1 + 1e-12)))
}

# Jump value and comparability ratio estimated by the jump model. A jump of 0
# and a ratio of 1 are the same hypothesis, so the ratio has the test of the
# jump and the exponentiated limits of its interval; its standard error is
# that of the delta method. `profile` is the result of jp_jump_profile().
jp_jump_table <- function(m, alpha, profile = NULL, confounded = FALSE) {
  if (is.null(m$jump)) {
    return(NULL)
  }
  g <- m$coef[["jump"]]
  se <- sqrt(m$vcov_gp[2L * (m$k + 1L) + 1L, 2L * (m$k + 1L) + 1L])
  tq <- if (m$df > 0) stats::qt(1 - alpha / 2, m$df) else NA_real_
  p <- profile %||% list(
    lower = g - tq * se, upper = g + tq * se, statistic = g / se,
    p_value = if (m$df > 0) 2 * stats::pt(-abs(g / se), m$df) else NA_real_
  )
  data.frame(
    statistic = c("Jump value", if (identical(m$link, "logit")) {
      "Odds ratio"
    } else {
      "Comparability ratio"
    }),
    estimate = c(g, exp(g)),
    se = c(se, exp(g) * se),
    lower = c(p$lower, exp(p$lower)),
    upper = c(p$upper, exp(p$upper)),
    test_statistic = p$statistic,
    p_value = p$p_value,
    confounded = confounded
  )
}

# Test of a supplied comparability ratio against 1 and its interval, both
# normal on the scale of the ratio, on which its variance is given. Without
# a variance there is no test.
jp_cr_table <- function(cr, cr_var, alpha) {
  if (is.null(cr)) {
    return(NULL)
  }
  se <- if (cr_var > 0) sqrt(cr_var) else NA_real_
  z <- (cr - 1) / se
  q <- stats::qnorm(1 - alpha / 2)
  data.frame(
    statistic = "Supplied comparability ratio", estimate = cr, se = se,
    lower = cr - q * se, upper = cr + q * se, test_statistic = z,
    p_value = 2 * stats::pnorm(-abs(z)), confounded = FALSE
  )
}
