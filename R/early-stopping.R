# Early stopping of the Monte Carlo tests by the boundaries of Fay, Kim and
# Hachey (2007) and Kim (2010).

# Boundaries already calculated in this session, by rule, size and level.
jp_mc_bounds <- new.env(parent = emptyenv())

# The boundary of the `early_stop` setting (absent in settings saved before
# the option existed), or NULL for a test without one.
jp_mc_rule <- function(early_stop, m, level) {
  # Too few simulations to reject at all: every one is used for the p value.
  if (is.null(early_stop) || early_stop == "none" || 1 / (m + 1) >= level) {
    return(NULL)
  }
  jp_mc_bound(early_stop, m, level)
}

# Stopping boundary of a test with at most `m` simulations that rejects when
# its p value is below `level`. With S_n of the first n simulated statistics
# reaching the observed one, simulation stops as soon as S_n equals
# `upper[n]` (not significant) or `lower[n]` (significant).
#
# "curtailed" stops when the decision of all m simulations is certain. With
# r1 the smallest count that is not significant after m simulations, that is
# at S_n = r1 or at n - S_n = m - r1 + 1. "bvalue" stops as well when the
# B-value (S_n - n level) / sqrt(m level (1 - level)) leaves (-z, z). The
# value z = qnorm(0.95) is the smallest one that Kim (2010, Table 2) uses
# with 3620 simulations: a smaller z stops sooner, and at this one the
# resampling risk is still that of all simulations.
jp_mc_bound <- function(rule, m, level, z = stats::qnorm(0.95)) {
  id <- paste(rule, m, format(level, digits = 17), z)
  if (!is.null(jp_mc_bounds[[id]])) return(jp_mc_bounds[[id]])
  n <- seq_len(m)
  # The same comparison as in the test with all simulations.
  r1 <- sum((0:m + 1) / (m + 1) < level)
  upper <- rep(r1, m)
  lower <- n - (m - r1 + 1)
  if (rule == "bvalue") {
    width <- z * sqrt(m * level * (1 - level))
    upper <- pmin(upper, ceiling(n * level + width))
    lower <- pmax(lower, floor(n * level - width))
  }
  out <- list(upper = upper, lower = lower, r1 = r1)
  out <- c(out, jp_mc_bound_pvalues(out, m))
  jp_mc_bounds[[id]] <- out
  out
}

# Valid p values of the stopping points of a boundary (Fay et al. 2007): the
# probability, for a uniformly distributed true p value, of stopping at a
# proportion S_n / n that is no larger. For a fixed number of simulations
# this is the usual (r + 1) / (m + 1).
#
# With a uniform true p value the next simulated statistic reaches the
# observed one with probability (s + 1) / (n + 2) after s of n did so, which
# gives the probability of every stopping point by one pass over n.
jp_mc_bound_pvalues <- function(b, m) {
  top <- max(b$r1, 1)
  s <- 0:top
  q <- c(1, numeric(top))
  up <- lo <- numeric(m)
  for (n in seq_len(m)) {
    q <- (q * (n - s) + c(0, q[-(top + 1)]) * s) / (n + 1)
    i <- b$upper[n] + 1
    if (i <= n + 1) {
      up[n] <- q[i]
      q[i] <- 0
    }
    i <- b$lower[n] + 1
    if (i >= 1) {
      lo[n] <- q[i]
      q[i] <- 0
    }
  }
  n <- rep(seq_len(m), 2)
  ratio <- c(b$upper, b$lower) / n
  mass <- c(up, lo)
  o <- order(ratio)
  # Points with the same proportion share the p value of the last of them.
  cum <- cumsum(mass[o])
  last <- !duplicated(ratio[o], fromLast = TRUE)
  p <- cum[last][match(ratio, ratio[o][last])]
  # The probabilities are discrete, so the first points of the upper boundary
  # could fall just below the level although all m simulations would not
  # reject; they get at least the p value of that count.
  list(p_upper = pmin(1, pmax(p[seq_len(m)], (b$r1 + 1) / (m + 1))),
       p_lower = pmin(1, p[m + seq_len(m)]), mass_upper = up, mass_lower = lo)
}

# The first simulation at which the counts `s` (after simulations `n`) are on
# the boundary, or NA.
jp_mc_stop <- function(b, n, s) {
  which(s >= b$upper[n] | s <= b$lower[n])[1L]
}
