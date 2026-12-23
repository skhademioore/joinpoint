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
#
# For one placement SSE(g, tau) = a + b (g - c)^2, with a, b and c from the
# regressions of the response and of the step on the other columns. The
# accepted values are the union of the intervals of all placements with
# a <= cutoff, which need not touch each other; the limits are the outermost
# ones. The p value is the level at which these limits reach 0: that of the
# smallest SSE among the jumps that are 0 or on the other side of 0 from the
# estimate. It is attained at 0 unless another placement has its best jump
# there.

# Limits, signed root statistic and p value; NULL when they reduce to those
# of the fixed joinpoints (no joinpoints) or cannot be calculated.
# `continuous` is NULL for joinpoints on the candidates, or the smallest
# numbers of observations beyond and between continuous joinpoints.
jp_jump_profile <- function(m, y, S, cand, cons, covars, alpha,
                            engine = "compiled", continuous = NULL) {
  df <- jp_resid_df(m)
  known <- !is.null(m$variance_df)
  if (m$k == 0L || df <= 0 || (!known && m$sse <= (m$sse_floor %||% 0))) {
    return(NULL)
  }
  s2 <- if (known) 1 else m$sse / df
  if (known) df <- m$variance_df
  crit <- m$sse + s2 * stats::qf(1 - alpha, 1, df)
  g0 <- m$coef[["jump"]]
  r <- if (is.null(continuous)) {
    jp_jump_grid(m, y, S, cand, cons, covars, crit, g0, engine)
  } else {
    jp_jump_continuous(m, y, S, cand, cons, covars, crit, g0, continuous)
  }
  t <- sign(g0) * sqrt(max(0, r$other - m$sse) / s2)
  list(lower = min(g0, r$lower), upper = max(g0, r$upper), statistic = t,
       p_value = 2 * stats::pt(-abs(t), df))
}

# Joinpoints on the candidates. Only placements whose joinpoints all have a
# profile SSE, with or without the jump, below the larger of the cutoff and
# the smallest SSE without a jump can matter (without: placements in which
# the jump is a combination of the hinges are not in the search with it).
jp_jump_grid <- function(m, y, S, cand, cons, covars, crit, g0,
                         engine = "compiled", max_exact = 5000) {
  k <- m$k
  none <- jp_grid_search(m$x, y, jp_weights(S), cand, cons, k, covars,
                         profile = TRUE, engine = engine)
  sse0 <- none$sse[1L, k + 1L]
  top <- max(crit, sse0) * (1 + 1e-8)
  use <- m$profile <= top | none$profile[[k + 1L]] <= top

  # Whitened columns with the intercept, slope and covariates projected out,
  # and the shorter side of each hinge, as in jp_grid_search().
  U <- jp_whiten_mat(S)
  u <- (m$x - mean(m$x)) / stats::sd(m$x)
  v <- (cand - mean(m$x)) / stats::sd(m$x)
  qb <- qr(jp_apply_whiten(U, cbind(1, u, covars)))
  H <- jp_apply_whiten(U, outer(u, v, function(a, b) pmax(a - b, 0)))
  L <- jp_apply_whiten(U, outer(u, v, function(a, b) pmax(b - a, 0)))
  left <- colSums(L^2) < colSums(H^2)
  H[, left] <- L[, left]
  hn <- colSums(H^2)
  H <- qr.resid(qb, H)
  H[, colSums(H^2) <= 1e-14 * hn] <- 0
  R <- jp_apply_whiten(U, cbind(y, as.numeric(m$x >= m$jump)))
  jj <- sum(R[, 2L]^2)
  R <- qr.resid(qb, R)

  # Regressions for each placement, unless there are very many; cross
  # products then serve, if the cutoff is not lost in their rounding error.
  many <- jp_node_counts(cons, k)$models[k] > max_exact
  if (many && crit > 1e8 * .Machine$double.eps * sum(R[, 1L]^2)) {
    return(jp_jump_crossprod(H, R, jj, cons, use, crit, g0, sse0))
  }
  cf <- jp_configs(cons, k)
  for (j in seq_len(k)) cf <- cf[, use[cf[j, ], j], drop = FALSE]
  q <- vapply(seq_len(ncol(cf)), function(i) {
    ft <- stats::.lm.fit(H[, cf[, i], drop = FALSE], R, tol = 1e-5)
    if (ft$rank < k) c(Inf, 0, 0) else jp_jump_sums(ft$residuals)
  }, numeric(3))
  q <- q[, is.finite(q[1L, ]), drop = FALSE]
  jp_jump_accept(list(lower = Inf, upper = -Inf, other = sse0),
                 q[1L, ], q[2L, ], q[3L, ], jj, crit, g0)
}

# Sums of squares and products of the residuals of the response and the step.
jp_jump_sums <- function(r) {
  c(sum(r[, 1L]^2), sum(r[, 1L] * r[, 2L]), sum(r[, 2L]^2))
}

# Best jump `c`, its SSE `a` and the curvature `b` from those sums. A step in
# the span of the other columns (`jj`: its own sum of squares) has b = 0.
jp_jump_parabola <- function(yy, yj, rr, jj) {
  free <- rr <= 1e-10 * jj
  c <- ifelse(free, 0, yj / rr)
  list(a = ifelse(free, yy, pmax(0, yy - c * yj)), b = ifelse(free, 0, rr),
       c = c)
}

# Widens the accepted interval in `acc` by those of further placements, and
# lowers `other`, the smallest SSE of a jump that is 0 or has not the sign of
# the estimate `g0`.
jp_jump_accept <- function(acc, yy, yj, rr, jj, crit, g0) {
  if (!length(yy)) {
    return(acc)
  }
  p <- jp_jump_parabola(yy, yj, rr, jj)
  ok <- p$a <= crit
  h <- ifelse(p$b[ok] > 0, sqrt((crit - p$a[ok]) / p$b[ok]), Inf)
  list(lower = min(acc$lower, p$c[ok] - h), upper = max(acc$upper, p$c[ok] + h),
       other = min(acc$other, ifelse(p$c * sign(g0) <= 0, p$a, yy)))
}

# The same from cross products, for large numbers of placements: all joinpoints
# but the last two are taken in turn and eliminated, the last two are solved
# for all pairs at once.
jp_jump_crossprod <- function(H, R, jj, cons, use, crit, g0, sse0) {
  k <- ncol(use)
  m <- ncol(H)
  norm <- colSums(H^2)
  acc <- list(lower = Inf, upper = -Inf, other = sse0)
  add <- function(yy, yj, rr) {
    acc <<- jp_jump_accept(acc, yy, yj, rr, jj, crit, g0)
  }
  from <- outer(seq_len(m), cons$next_min, ">")
  # G: hinges, C: hinges with response and step, E: response and step, after
  # elimination of the first d - 1 joinpoints; `at`: candidates for the next.
  visit <- function(G, C, E, d, at) {
    s <- diag(G)
    at <- at & use[, d] & norm > 0 & s > 1e-10 * norm
    if (d == k) {
      i <- which(at & cons$last_ok == 1L)
      add(E[1L, 1L] - C[i, 1L]^2 / s[i],
          E[1L, 2L] - C[i, 1L] * C[i, 2L] / s[i],
          E[2L, 2L] - C[i, 2L]^2 / s[i])
      return()
    }
    if (d < k - 1L) {
      for (i in which(at)) {
        g <- G[, i] / s[i]
        visit(G - tcrossprod(g, G[, i]), C - tcrossprod(g, C[i, ]),
              E - tcrossprod(C[i, ]) / s[i], d + 1L, from[, i])
      }
      return()
    }
    i <- which(at)
    j <- which(use[, k] & cons$last_ok == 1L & norm > 0)
    if (!length(i) || !length(j)) return()
    # Second hinge with the first one eliminated.
    g <- G[i, j, drop = FALSE] / s[i]
    left <- rep(s[j], each = length(i)) - g * G[i, j, drop = FALSE]
    ok <- t(from[j, i, drop = FALSE]) &
      left > 1e-10 * rep(norm[j], each = length(i))
    if (!any(ok)) return()
    rest <- function(v) {
      (rep(C[j, v], each = length(i)) - g * C[i, v])[ok]
    }
    c1 <- rest(1L)
    c2 <- rest(2L)
    first <- function(v, w) (C[i, v] * C[i, w] / s[i])[row(ok)[ok]]
    add(E[1L, 1L] - first(1L, 1L) - c1^2 / left[ok],
        E[1L, 2L] - first(1L, 2L) - c1 * c2 / left[ok],
        E[2L, 2L] - first(2L, 2L) - c2^2 / left[ok])
  }
  visit(crossprod(H), crossprod(H, R), crossprod(R), 1L, cons$first_ok == 1L)
  acc
}

# Continuous joinpoints, placed again for every value of the jump. In the
# notation of jp_continuous_search() a joinpoint inside a gap is a hinge and a
# step at its right end x_b, tau = x_b - step / hinge. Both coefficients are
# linear in the jump g, so tau reaches either end of the gap at one value of g
# each. Between these values the placement stands or not as a whole, with the
# parabola of its regression; elsewhere its best joinpoint is an observation,
# which is another placement. No search over g or tau is needed.
jp_jump_continuous <- function(m, y, S, cand, cons, covars, crit, g0, need) {
  k <- m$k
  x <- m$x
  ux <- sort(unique(x))
  gap <- !(cand %in% ux)
  left <- findInterval(cand, ux)
  right <- ux[left + gap]
  width <- right - ux[left]
  U <- jp_whiten_mat(S)
  Z <- jp_apply_whiten(U, cbind(1, x - mean(x), covars))
  H <- jp_apply_whiten(U, outer(x, right, function(a, b) pmax(a - b, 0)))
  St <- jp_apply_whiten(U, outer(x, right, function(a, b) as.numeric(a >= b)))
  R <- jp_apply_whiten(U, cbind(y, as.numeric(x >= m$jump)))
  jj <- sum(R[, 2L]^2)
  cf <- jp_configs(cons, k)
  cf <- cf[, jp_continuous_ok(x, cand, cf, need[1L], need[2L]), drop = FALSE]

  acc <- list(lower = Inf, upper = -Inf, other = Inf)
  q <- matrix(c(Inf, 0, 0), 3L, ncol(cf))
  coefs <- vector("list", ncol(cf))
  for (i in seq_len(ncol(cf))) {
    j <- cf[, i]
    g <- gap[j]
    X <- cbind(Z, H[, j, drop = FALSE], St[, j[g], drop = FALSE])
    ft <- stats::.lm.fit(X, R)
    if (ft$rank < ncol(X)) next
    q[, i] <- jp_jump_sums(ft$residuals)
    if (any(g)) {
      p0 <- ncol(Z)
      b <- ft$coefficients
      step <- b[p0 + k + seq_len(sum(g)), , drop = FALSE]
      # tau <= x_b and tau >= x_a: the products of these with the hinge.
      coefs[[i]] <- list(
        step = step,
        room = b[p0 + which(g), , drop = FALSE] * width[j[g]] - step
      )
    }
  }
  fixed <- vapply(coefs, is.null, logical(1)) & is.finite(q[1L, ])
  acc <- jp_jump_accept(acc, q[1L, fixed], q[2L, fixed], q[3L, fixed], jj,
                        crit, g0)
  p <- jp_jump_parabola(q[1L, ], q[2L, ], q[3L, ], jj)
  for (i in order(p$a)) {
    if (p$a[i] > crit && p$a[i] >= acc$other) break
    if (is.null(coefs[[i]])) next
    a <- p$a[i]
    b <- p$b[i]
    r <- jp_jump_ranges(coefs[[i]]$step, coefs[[i]]$room)
    if (a <= crit) {
      h <- if (b > 0) sqrt((crit - a) / b) else Inf
      lo <- pmax(r[1L, ], p$c[i] - h)
      hi <- pmin(r[2L, ], p$c[i] + h)
      ok <- lo <= hi
      acc$lower <- min(acc$lower, lo[ok])
      acc$upper <- max(acc$upper, hi[ok])
    }
    # The part of the ranges at 0 or beyond it, seen from the estimate.
    if (g0 >= 0) r[2L, ] <- pmin(r[2L, ], 0) else r[1L, ] <- pmax(r[1L, ], 0)
    r <- r[, r[1L, ] <= r[2L, ], drop = FALSE]
    if (ncol(r)) {
      # A flat placement has the same SSE throughout, also in endless ranges.
      d <- if (b > 0) pmin(pmax(p$c[i], r[1L, ]), r[2L, ]) - p$c[i] else 0
      acc$other <- min(acc$other, a + b * d^2)
    }
  }
  acc
}

# Ranges of the jump g (one per column) for which every joinpoint of a
# placement lies inside its gap: `step` and `room` hold the coefficients of
# the response and of the jump, s = s1 - g s2, and s and room have the same
# sign.
jp_jump_ranges <- function(step, room) {
  # Both are on the scale of the jump, whose coefficients are 0 when the
  # joinpoint does not depend on it: what is left of them is rounding error.
  step[abs(step[, 2L]) < 1e-9, 2L] <- 0
  room[abs(room[, 2L]) < 1e-9, 2L] <- 0
  ends <- c(step[, 1L] / step[, 2L], room[, 1L] / room[, 2L])
  ends <- sort(unique(ends[is.finite(ends)]))
  n <- length(ends)
  mid <- if (n) {
    c(ends[1L] - 1 - abs(ends[1L]), (ends[-1L] + ends[-n]) / 2,
      ends[n] + 1 + abs(ends[n]))
  } else {
    0
  }
  inside <- vapply(mid, function(g) {
    all((step[, 1L] - g * step[, 2L]) * (room[, 1L] - g * room[, 2L]) > 0)
  }, logical(1))
  rbind(c(-Inf, ends), c(ends, Inf))[, inside, drop = FALSE]
}

# Placements (columns of `cf`) with enough observations in every segment when
# those on a joinpoint count for one of its two segments, the left one if it
# needs them: the rule of jp_continuous_search().
jp_continuous_ok <- function(x, cand, cf, min_end, min_between) {
  k <- nrow(cf)
  lt <- findInterval(cand, sort(x), left.open = TRUE)
  le <- findInterval(cand, sort(x))
  ok <- rep(TRUE, ncol(cf))
  spare <- 0
  for (s in seq_len(k + 1L)) {
    upto <- if (s <= k) lt[cf[s, ]] else length(x)
    after <- if (s > 1L) le[cf[s - 1L, ]] else 0
    short <- (if (s %in% c(1L, k + 1L)) min_end else min_between) -
      (upto - after)
    on <- if (s <= k) le[cf[s, ]] - lt[cf[s, ]] else 0
    ok <- ok & short <= spare + on
    spare <- ifelse(short <= spare, on, 0)
  }
  ok
}

# The same for Poisson and binomial fits, with the deviance D in place of the
# residual sum of squares: {g : min_tau D(g, tau) <= D_min + phi F}, F with 1
# and the degrees of freedom of the dispersion phi (chi-square when it is
# fixed). A jump of g is an offset. For fixed joinpoints D is convex in g, so
# each placement accepts an interval, and it accepts nothing when its own
# minimum over g (`m$dev`, from the search) is above the cutoff: only the
# other placements are fitted again. On a side where D has no end (see
# jp_glm_open()) it never increases, and tends to that minimum: the interval
# of a placement that accepts anything is then infinite there.
jp_glm_jump_profile <- function(m, gd, family, cand, cons, covars, alpha) {
  cf <- jp_configs(cons, m$k)
  step <- as.numeric(m$x >= m$jump)
  design <- function(i) {
    jp_design(m$x - m$ctr, cand[cf[, i]] - m$ctr, covars)
  }
  crit <- m$sse + m$mse * stats::qf(1 - alpha, 1, m$df)
  g0 <- m$coef[["jump"]]
  # Placements left out of the search because the jump is a combination of
  # the hinges, so that every value of it fits equally well, or because the
  # weights of a fit without finite estimates vanish.
  dev <- m$dev
  for (i in which(!is.finite(dev))) {
    X <- design(i)
    if (qr(X)$rank < ncol(X)) next
    dev[i] <- jp_glm_newton(cbind(X, step), gd, family)$deviance
  }

  # Smallest deviance of the jumps that are 0 or on the other side of 0 from
  # the estimate. That of a placement is at least its minimum, so the search
  # ends when the minima exceed the best.
  other <- if (g0 == 0) m$sse else Inf
  for (i in order(dev)) {
    if (dev[i] >= other) break
    X <- design(i)
    open <- jp_glm_open(X, step, gd, family)
    beyond <- if (g0 > 0) open[1L] else open[2L]
    if (!any(open)) {
      g <- jp_glm_newton(cbind(X, step), gd, family)$coef[[ncol(X) + 1L]]
      beyond <- g * g0 <= 0
    }
    other <- min(other, if (beyond) dev[i] else {
      max(dev[i], jp_glm_newton(X, gd, family)$deviance)
    })
  }
  t <- sign(g0) * sqrt(max(0, other - m$sse) / m$mse)

  lim <- c(Inf, -Inf)
  for (i in which(dev <= crit)) {
    if (all(is.infinite(lim)) && lim[1L] < lim[2L]) break
    X <- design(i)
    open <- jp_glm_open(X, step, gd, family)
    lim[open] <- c(-Inf, Inf)[open]
    if (all(open)) break
    ft <- jp_glm_newton(cbind(X, step), gd, family)
    b <- ft$coef[seq_len(ncol(X))]
    g <- ft$coef[[ncol(X) + 1L]]
    for (j in which(!open)) {
      side <- c(-1, 1)[j]
      if (lim[j] == side * Inf) next
      # Nothing to gain when the limit so far lies beyond this interval.
      if (is.finite(lim[j]) && side * (lim[j] - g) >= 0 &&
          jp_glm_newton(X, gd, family, lim[j] * step)$deviance > crit) next
      new <- jp_glm_jump_limit(X, step, gd, family, b, g, side, dev[i], crit)
      lim[j] <- side * max(side * lim[j], side * new)
    }
  }
  list(lower = min(g0, lim[1L]), upper = max(g0, lim[2L]), statistic = t,
       p_value = 2 * stats::pt(-abs(t), m$df))
}

# Where the deviance of one placement (design `X`), smallest (`low`) at the
# jump `g` with coefficients `b`, passes `crit` on a side on which it has no
# bound. Each fit starts from the one before. The root of the deviance is
# nearly linear in the jump.
jp_glm_jump_limit <- function(X, step, gd, family, b, g, side, low, crit) {
  f <- function(v) {
    ft <- jp_glm_newton(X, gd, family, v * step, b)
    b <<- ft$coef
    sqrt(max(0, ft$deviance - low)) - sqrt(crit - low)
  }
  a <- g
  fa <- f(a)
  if (fa >= 0) return(a)
  h <- 0.1
  repeat {
    z <- a + side * h
    fz <- f(z)
    if (fz > 0) break
    a <- z
    fa <- fz
    h <- 2 * h
  }
  stats::uniroot(f, sort(c(a, z)), tol = 1e-8,
                 f.lower = if (side > 0) fa else fz,
                 f.upper = if (side > 0) fz else fa)$root
}

# Smallest deviance of the design `X` with an additional offset, by Newton
# steps (canonical links) that are halved until the deviance decreases. Unlike
# glm.fit() it does not fail when the estimates do not exist or the offset is
# extreme: the deviance then approaches its limit.
jp_glm_newton <- function(X, gd, family, offset = 0, start = NULL) {
  off <- gd$off + offset
  y <- gd$y
  w <- gd$w
  if (family == "poisson") {
    top <- ifelse(y > 0, y * log(y) - y, 0)
    dev <- function(e) 2 * sum(top - y * e + exp(e))
    init <- log(y + 0.5)
  } else {
    top <- ifelse(y > 0, y * log(y), 0) + ifelse(y < 1, (1 - y) * log1p(-y), 0)
    dev <- function(e) {
      2 * sum(w * (top - y * e - stats::plogis(e, lower.tail = FALSE,
                                               log.p = TRUE)))
    }
    init <- stats::qlogis((w * y + 0.5) / (w + 1))
  }
  b <- start
  if (is.null(b)) {
    b <- qr.coef(qr(X), init - off)
    b[is.na(b)] <- 0
  }
  e <- drop(X %*% b) + off
  d <- dev(e)
  for (it in seq_len(200L)) {
    mu <- if (family == "poisson") exp(e) else stats::plogis(e)
    v <- if (family == "poisson") mu else {
      w * mu * stats::plogis(e, lower.tail = FALSE)
    }
    # Far from the solution the weight of an observation can vanish while its
    # residual does not. The bound keeps its own step below 10 units.
    r <- w * (y - mu)
    s <- sqrt(pmax(v, abs(r) / 10, 1e-200))
    q <- qr(X * s, tol = 1e-11)
    r <- r / s
    z <- qr.coef(q, r)
    z[is.na(z)] <- 0
    # Twice the expected decrease of half the deviance.
    gain <- sum(qr.fitted(q, r)^2)
    if (!is.finite(gain) || gain <= 1e-11 * (abs(d) + 0.1)) break
    h <- 1
    repeat {
      b1 <- b + h * z
      e1 <- drop(X %*% b1) + off
      d1 <- dev(e1)
      if (is.finite(d1) && d1 < d) break
      h <- h / 2
      if (h < 1e-10) break
    }
    if (h < 1e-10) break
    b <- b1
    e <- e1
    d <- d1
  }
  list(coef = b, deviance = max(0, d))
}

# Sides (below, above) on which the deviance of a placement never increases
# with the jump. This is so when some change of the other coefficients that
# goes with the change of the jump, X b + step (X b - step), is zero at every
# observation whose fitted mean is held by the data, at most zero where there
# are no events and at least zero where all are events. Otherwise the deviance
# increases without bound.
jp_glm_open <- function(X, step, gd, family) {
  X <- sweep(X, 2L, apply(abs(X), 2L, max), "/")
  if (sum(qr.resid(qr(X), step)^2) <= 1e-14 * sum(step^2)) {
    return(c(TRUE, TRUE))
  }
  none <- gd$y == 0
  all <- family == "binomial" & gd$y == 1
  held <- !none & !all
  if (all(held)) {
    return(c(FALSE, FALSE))
  }
  # b = p + N z: p solves the equalities, N spans the changes they allow.
  p <- numeric(ncol(X))
  N <- diag(ncol(X))
  if (any(held)) {
    qh <- qr(X[held, , drop = FALSE], tol = 1e-9)
    if (max(abs(qr.resid(qh, step[held]))) > 1e-8) {
      return(c(FALSE, FALSE))
    }
    p <- qr.coef(qh, -step[held])
    p[is.na(p)] <- 0
    qn <- qr(t(X[held, , drop = FALSE]), tol = 1e-9)
    N <- qr.Q(qn, complete = TRUE)[, -seq_len(qn$rank), drop = FALSE]
  }
  sgn <- ifelse(none, -1, 1)[!held]
  G <- sgn * (X[!held, , drop = FALSE] %*% N)
  h <- sgn * (drop(X[!held, , drop = FALSE] %*% p) + step[!held])
  # G z >= -h for a rising jump; all signs change for a falling one.
  c(jp_feasible(G, h), jp_feasible(G, -h))
}

# Is there a z with G z >= h? By the least distance problem of Lawson and
# Hanson (1974, chapter 23): its dual is a nonnegative least squares problem
# whose residual is zero when there is none.
jp_feasible <- function(G, h, tol = 1e-8) {
  G[abs(G) < 1e-10] <- 0
  if (all(h <= tol)) {
    return(TRUE)
  }
  if (!ncol(G) || any(rowSums(abs(G)) == 0 & h > tol)) {
    return(FALSE)
  }
  E <- t(cbind(G, h) / sqrt(rowSums(G^2) + h^2 + 1e-300))
  f <- c(numeric(ncol(G)), 1)
  r <- drop(E %*% jp_nnls(E, f)) - f
  n <- length(r)
  if (abs(r[n]) <= 1e-12) {
    return(FALSE)
  }
  z <- -r[-n] / r[n]
  all(G %*% z >= h - tol * (1 + sum(abs(z))))
}

# Nonnegative least squares by the active set method of Lawson and Hanson
# (1974, chapter 23).
jp_nnls <- function(A, b) {
  n <- ncol(A)
  u <- numeric(n)
  set <- logical(n)
  for (it in seq_len(10L * n)) {
    w <- drop(crossprod(A, b - A %*% u))
    w[set] <- -Inf
    if (max(w) <= 1e-12) break
    set[which.max(w)] <- TRUE
    repeat {
      s <- numeric(n)
      s[set] <- qr.coef(qr(A[, set, drop = FALSE]), b)
      s[is.na(s)] <- 0
      low <- set & s <= 0
      if (!any(low)) break
      a <- min((u / (u - s))[low], 1, na.rm = TRUE)
      u <- u + a * (s - u)
      set <- set & u > 1e-15
      u[!set] <- 0
      if (!any(set)) break
    }
    if (!any(set)) break
    u <- s
  }
  u
}

# TRUE when the interval of a joinpoint reaches the observations on either
# side of the coding change: the jump and that change of slope can then
# stand for each other, and the estimate of the jump depends on the
# placement chosen among fits that are equally good, or nearly so. `form` is
# the rule of the joinpoint interval.
jp_jump_confounded <- function(m, cand, alpha, form = "lerman") {
  if (m$k == 0L) {
    return(FALSE)
  }
  side <- c(max(m$x[m$x < m$jump]), min(m$x[m$x > m$jump]))
  near <- cand >= side[1L] & cand <= side[2L]
  crit <- jp_tau_crit(m, alpha, form)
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
