# Limits of parametric joinpoint intervals between the grid points. The
# profile SSE (or deviance) is known at the candidates; the accepted region
# ends somewhere between the outermost accepted candidate and its neighbor.

# Placements of the other k - 1 joinpoints of a model whose joinpoint j lies
# between two neighboring candidates (at `mid`, say; the placement rules are
# the same everywhere between them). The other joinpoints stay on the
# candidates. The result has the form expected by the exhaustive searches:
# one copy of the candidates for each joinpoint, in order, and constraints
# that lead from copy to copy, so that every set of k - 1 joinpoints found has
# exactly j - 1 of them to the left. NULL when there is no such placement.
jp_beside <- function(x, cand, mid, j, k, min_end, min_between) {
  all <- sort(c(cand, mid))
  p <- match(mid, all)
  cons <- jp_constraints(x, all, min_end, min_between)
  if ((j == 1L && !cons$first_ok[p]) || (j == k && !cons$last_ok[p])) {
    return(NULL)
  }
  i <- seq_along(all)
  sets <- lapply(seq_len(k)[-j], function(r) {
    if (r < j) {
      i[i < p & (r < j - 1L | cons$next_min < p) &
          (r > 1L | cons$first_ok == 1L)]
    } else {
      i[i > p & (r > j + 1L | i > cons$next_min[p]) &
          (r < k | cons$last_ok == 1L)]
    }
  })
  size <- lengths(sets)
  if (any(size == 0L)) {
    return(NULL)
  }
  from <- cumsum(c(0L, size))
  nxt <- lapply(seq_along(sets), function(r) {
    s <- sets[[r]]
    if (r == length(sets)) {
      rep(from[r + 1L], length(s))
    } else {
      from[r + 1L] + findInterval(cons$next_min[s], sets[[r + 1L]])
    }
  })
  copy <- rep(seq_along(sets), size)
  list(cand = all[unlist(sets)],
       cons = list(first_ok = as.integer(copy == 1L),
                   last_ok = as.integer(copy == k - 1L),
                   next_min = as.integer(unlist(nxt))))
}

# Column of a change of slope at t. A hinge and its mirror image span the same
# model; towards the first or last observation the shorter one tends (after
# scaling) to an indicator of that observation.
jp_hinge_at <- function(x, t) {
  h <- if (t >= mean(x)) pmax(x - t, 0) else pmax(t - x, 0)
  if (any(h > 0)) h else as.numeric(x == t)
}

# Moves the limits of the joinpoint intervals from the outermost accepted
# candidates to the points where the profile crosses the cutoff `crit`.
# `search(pl, extra)` returns the smallest SSE (deviance) over the placements
# `pl` with the design column `extra` added.
jp_tau_limits <- function(tab, m, x, cand, crit, ctrl, search) {
  if (!is.finite(crit)) {
    return(tab)
  }
  for (j in seq_len(m$k)) {
    ok <- which(m$profile[, j] <= crit * (1 + 1e-12))
    if (!length(ok)) next
    for (side in c(-1L, 1L)) {
      e <- if (side < 0L) ok[1L] else ok[length(ok)]
      o <- e + side
      if (o < 1L || o > length(cand)) next
      lim <- jp_crossing(cand[e], cand[o], x, cand, j, m$k, crit, ctrl, search)
      if (is.null(lim)) next
      if (side < 0L) {
        tab$lower[j] <- min(tab$lower[j], lim)
      } else {
        tab$upper[j] <- max(tab$upper[j], lim)
      }
    }
  }
  tab
}

# Where the profile of joinpoint j crosses `crit` between the accepted
# candidate `inner` and its neighbor `outer` (which is returned when the whole
# gap is accepted); NULL when no joinpoint may lie between them.
jp_crossing <- function(inner, outer, x, cand, j, k, crit, ctrl, search) {
  pl <- jp_beside(x, cand, (inner + outer) / 2, j, k, ctrl$min_obs_end,
                  ctrl$min_obs_between)
  if (is.null(pl)) {
    return(NULL)
  }
  f <- function(t) search(pl, jp_hinge_at(x, t)) - crit
  fo <- f(outer)
  if (fo <= 0) {
    return(outer)
  }
  fi <- f(inner)
  if (fi >= 0) {
    return(inner)
  }
  # An infinite value (a rank deficient design) only gives the sign.
  top <- abs(crit) + abs(fi) + 1
  g <- function(t) min(f(t), top)
  ends <- c(fi, min(fo, top))
  if (inner > outer) ends <- rev(ends)
  stats::uniroot(g, range(inner, outer), f.lower = ends[1L],
                 f.upper = ends[2L], tol = 1e-4 * abs(outer - inner))$root
}

# Searches for jp_tau_limits(): least squares and likelihood fits.
jp_sse_beside <- function(x, y, S, k, extra, engine = "compiled") {
  W <- jp_weights(S)
  function(pl, col) {
    g <- tryCatch(
      jp_grid_search(x, y, W, pl$cand, pl$cons, k - 1L, cbind(extra, col),
                     engine = engine),
      error = function(e) {
        # A joinpoint there cannot be told from the other columns.
        if (!grepl("linearly dependent", conditionMessage(e))) stop(e)
        NULL
      }
    )
    if (is.null(g)) Inf else g$sse[1L, k]
  }
}

jp_deviance_beside <- function(x, gd, family, k, extra) {
  function(pl, col) {
    ft <- jp_glm_search(x, gd, family, pl$cand, pl$cons, k - 1L,
                        cbind(extra, col))
    if (is.null(ft)) Inf else ft$deviance
  }
}
