# Grid search engine in R.
#
# jp_grid_r() returns what the compiled jp_grid_cpp() returns, from the same
# cross products, with the same constraints, rank rule and tie rule, using
# vectorised R arithmetic only. It enumerates the admissible placements one
# level (number of joinpoints) at a time instead of depth first, so that the
# work on all placements of a level, and on all responses, is done by a few
# operations on long vectors and matrices.
#
# The recursion that makes this cheap. Write S for a placement, Sc for S
# with candidate c added as its last joinpoint, and lrow(Sc) for the row of
# the Cholesky factor of the Gram matrix of Sc that belongs to c. The
# leading entries of a Cholesky row depend only on the earlier pivots, so
# lrow(Scc') starts with lrow(Sc') and adds one new entry
#   l = (G[c, c'] - <lrow(Sc), lrow(Sc')>) / d(Sc),
# its pivot is d2(Scc') = d2(Sc') - l^2, and the projected cross product with
# every response is q(Scc') = q(Sc') - l z(Sc), with z = q / d and the
# explained sum of squares ss(Scc') = ss(Sc) + z(Scc')^2. Every new placement
# is therefore computed from its parent Sc and its sibling Sc' (same parent
# S, last joinpoint c'), each per response in a constant number of
# operations, whatever the number of joinpoints. The quantities are those of
# the compiled search, in the same order of operations, so the two agree to
# rounding.
#
# A placement whose new pivot fails the rank rule is dropped with all its
# descendants, as in the compiled search. Its would-be descendants that use
# it as a sibling fail the rule as well (their pivot is no larger), so no
# needed sibling is ever missing.
#
# Memory is bounded by splitting the enumeration into subtrees whose
# placements, times the number of responses, number about `budget` at most
# (a subtree too large on its own is split again one level down). Subtrees
# are visited in enumeration order and placements within a level are kept
# in lexicographic order, which is the order in which the depth first
# search meets the placements of one level; the first minimum of each level
# is therefore the same placement.
jp_grid_r <- function(G, Bt, yy, p0, kmax, first_ok, last_ok, next_min,
                      profile = FALSE, tol = 1e-10,
                      budget = 2^18) {
  G <- as.matrix(G)
  Bt <- as.matrix(Bt)
  q <- nrow(G)
  if (ncol(G) != q || p0 < 0 || p0 > q || ncol(Bt) != q ||
      length(yy) != nrow(Bt)) {
    stop("inconsistent cross product dimensions", call. = FALSE)
  }
  nd <- nrow(Bt)
  if (nd < 1L) stop("at least one response is needed", call. = FALSE)
  m <- q - p0
  if (length(first_ok) != m || length(last_ok) != m ||
      length(next_min) != m) {
    stop("constraint vectors must have one entry per candidate",
         call. = FALSE)
  }
  if (anyNA(next_min) || any(next_min <= seq_len(m) - 1L) ||
      any(next_min > m)) {
    stop("invalid next_min constraint", call. = FALSE)
  }
  kmax <- max(0L, min(as.integer(kmax), m))
  first_ok <- first_ok != 0
  last_ok <- last_ok != 0
  next_min <- as.integer(next_min)

  best <- matrix(Inf, nd, kmax + 1L)
  idx <- c(list(matrix(integer(0), nd, 0L)),
           lapply(seq_len(kmax), function(k) matrix(NA_integer_, nd, k)))
  prof <- vector("list", kmax + 1L)
  if (profile) {
    for (k in seq_len(kmax)) prof[[k + 1L]] <- matrix(Inf, m, k)
  }

  # Base model: the fixed columns are factored once, in order, and their
  # Cholesky rows become the leading entries of every candidate's row.
  Lb <- matrix(0, p0, p0)
  Zb <- matrix(0, nd, p0)
  for (cc in seq_len(p0)) {
    for (r in seq_len(cc - 1L)) {
      v <- G[r, cc]
      for (t in seq_len(r - 1L)) v <- v - Lb[r, t] * Lb[cc, t]
      Lb[cc, r] <- v / Lb[r, r]
    }
    d2 <- G[cc, cc]
    for (t in seq_len(cc - 1L)) d2 <- d2 - Lb[cc, t] * Lb[cc, t]
    if (!isTRUE(d2 > tol * G[cc, cc])) {
      stop("base design columns are linearly dependent", call. = FALSE)
    }
    Lb[cc, cc] <- sqrt(d2)
    v <- Bt[, cc]
    for (t in seq_len(cc - 1L)) v <- v - Lb[cc, t] * Zb[, t]
    Zb[, cc] <- v / Lb[cc, cc]
  }
  ss0 <- numeric(nd)
  for (t in seq_len(p0)) ss0 <- ss0 + Zb[, t] * Zb[, t]

  # Running minimum of one level over a group of placements in enumeration
  # order. The compiled search replaces its record whenever a new SSE is
  # below the stored one, and stores a negative SSE (rounding) as zero; a
  # negative value thus beats an earlier zero, and the last negative SSE
  # of a level is kept. The same rule is applied here group by group.
  record <- function(lv, rows) {
    if (!length(rows)) {
      return(invisible())
    }
    k <- lv$k
    nr <- length(rows)
    # Responses in rows: max.col() then finds, for every response, the first
    # placement of largest ss - yy, which is exactly minus the SSE.
    SS <- if (nr == nrow(lv$SS)) lv$SS else lv$SS[rows, , drop = FALSE]
    A <- t(SS) - yy
    w <- max.col(A, "first")
    bad <- which(is.na(w))
    for (d in bad) {
      a <- A[d, ]
      a[is.na(a)] <- -Inf
      w[d] <- which.max(a)
    }
    v <- -A[cbind(seq_len(nd), w)]
    cur <- best[, k + 1L]
    upd <- !is.na(v) & v < cur
    for (d in which(v < 0)) w[d] <- max(which(A[d, ] > 0))
    if (any(upd)) {
      best[upd, k + 1L] <<- pmax(v[upd], 0)
      idx[[k + 1L]][upd, ] <<- lv$path[rows[w[upd]], , drop = FALSE]
    }
    if (profile && k > 0L) {
      s1 <- pmax(-A[1L, ], 0)
      o <- order(s1)
      s1 <- s1[o]
      pk <- prof[[k + 1L]]
      for (r in seq_len(k)) {
        at <- match(seq_len(m), lv$path[rows[o], r])
        hit <- !is.na(at)
        pk[hit, r] <- pmin(pk[hit, r], s1[at[hit]])
      }
      prof[[k + 1L]] <<- pk
    }
    invisible()
  }

  # Number of placements below a placement whose last joinpoint is c, at
  # each further depth, ignoring the rank rule: used to size the subtrees.
  below <- matrix(0, m + 1L, kmax)
  if (kmax > 0L) {
    below[seq_len(m), 1L] <- pmax(m - next_min, 0)
    for (r in seq_len(kmax - 1L)) {
      suffix <- rev(cumsum(rev(below[seq_len(m), r])))
      below[seq_len(m), r + 1L] <- ifelse(next_min < m,
                                          c(suffix, 0)[next_min + 1L], 0)
    }
  }

  # Children of the placements `pick` of level `lv`: the siblings of each
  # (same parent, so a contiguous block) whose last joinpoint satisfies its
  # spacing constraint.
  expand <- function(lv, pick) {
    k <- lv$k
    nm <- next_min[lv$last[pick]]
    key <- lv$blk * (m + 1) + lv$last
    from <- findInterval(lv$blk[pick] * (m + 1) + nm, key) + 1L
    nk <- pmax(lv$blkend[pick] - from + 1L, 0L)
    par <- rep.int(pick, nk)
    sib <- sequence(nk, from = from)
    cp <- p0 + lv$last[par]
    cs <- p0 + lv$last[sib]
    J <- length(lv$lrow)
    l <- G[cbind(cp, cs)]
    for (t in seq_len(J - 1L)) {
      l <- l - lv$lrow[[t]][par] * lv$lrow[[t]][sib]
    }
    l <- l / lv$lrow[[J]][par]
    d2 <- lv$d2[sib] - l * l
    keep <- which(is.finite(d2) & d2 > tol * G[cbind(cs, cs)])
    if (length(keep) < length(d2)) {
      par <- par[keep]
      sib <- sib[keep]
      l <- l[keep]
      d2 <- d2[keep]
    }
    dg <- sqrt(d2)
    inv <- 1 / dg
    lrow <- c(lapply(lv$lrow[seq_len(J - 1L)], function(v) v[sib]),
              list(l, dg))
    Qn <- lv$Q[sib, , drop = FALSE] - l * lv$Z[par, , drop = FALSE]
    Zn <- Qn * inv
    SS <- lv$SS[par, , drop = FALSE] + Zn * Zn
    n <- length(par)
    first <- c(TRUE, par[-1L] != par[-n])
    start <- which(first)
    len <- diff(c(start, n + 1L))
    list(k = k + 1L, last = lv$last[sib], lrow = lrow, d2 = d2, Q = Qn,
         Z = Zn, SS = SS, path = cbind(lv$path[par, , drop = FALSE],
                                       lv$last[sib], deparse.level = 0),
         blk = rep.int(start, len), blkend = rep.int(start + len - 1L, len),
         spawn = rep(TRUE, n))
  }

  run <- function(lv) {
    k <- lv$k
    if (k >= kmax) {
      return(invisible())
    }
    pick <- which(lv$spawn & next_min[lv$last] < m)
    if (!length(pick)) {
      return(invisible())
    }
    size <- rowSums(below[lv$last[pick], seq_len(kmax - k), drop = FALSE])
    cap <- max(1, budget / nd)
    # Consecutive placements are grouped while their subtrees fit.
    grp <- if (sum(size) <= cap) {
      rep(1L, length(pick))
    } else {
      g <- integer(length(pick))
      acc <- 0
      id <- 1L
      for (i in seq_along(pick)) {
        if (acc > 0 && acc + size[i] > cap) {
          id <- id + 1L
          acc <- 0
        }
        acc <- acc + size[i]
        g[i] <- id
      }
      g
    }
    for (pk in split(pick, grp)) {
      ch <- expand(lv, pk)
      if (!length(ch$last)) next
      record(ch, which(last_ok[ch$last]))
      run(ch)
    }
    invisible()
  }

  # Level 0, then level 1 for every candidate. A candidate that cannot be
  # the first joinpoint is still kept at level 1: its quantities are the
  # sibling terms of the placements of level 2.
  lv0 <- list(k = 0L, SS = matrix(ss0, 1L),
              path = matrix(integer(0), 1L, 0L))
  record(lv0, 1L)
  if (kmax > 0L) {
    cand <- p0 + seq_len(m)
    lrow <- vector("list", p0 + 1L)
    d2 <- diag(G)[cand]
    Q <- t(Bt[, cand, drop = FALSE])
    for (r in seq_len(p0)) {
      v <- G[r, cand]
      for (t in seq_len(r - 1L)) v <- v - Lb[r, t] * lrow[[t]]
      lrow[[r]] <- v / Lb[r, r]
      d2 <- d2 - lrow[[r]] * lrow[[r]]
      Q <- Q - outer(lrow[[r]], Zb[, r])
    }
    keep <- which(is.finite(d2) & d2 > tol * diag(G)[cand])
    if (length(keep)) {
      dg <- sqrt(d2[keep])
      lrow <- c(lapply(lrow[seq_len(p0)], function(v) v[keep]), list(dg))
      Q <- Q[keep, , drop = FALSE]
      Z <- Q * (1 / dg)
      n1 <- length(keep)
      lv1 <- list(k = 1L, last = keep, lrow = lrow, d2 = d2[keep], Q = Q,
                  Z = Z, SS = rep(ss0, each = n1) + Z * Z,
                  path = matrix(keep, ncol = 1L),
                  blk = rep(1L, n1), blkend = rep(n1, n1),
                  spawn = first_ok[keep])
      record(lv1, which(first_ok[keep] & last_ok[keep]))
      run(lv1)
    }
  }
  list(sse = best, idx = idx, profile = prof)
}
