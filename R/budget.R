# Estimated computing time of the exhaustive searches: operation counts times
# fixed seconds per operation. The constants are about twice the times
# measured on a 2024 laptop, a margin for slower computers. They are not
# measured on the computer at hand, so that the same call chooses the same
# number of joinpoints everywhere.

# Grid search from cross products over `nodes` placements: one search of the
# data (4e-8 s per placement) and searches of simulated responses in batches
# (2e-9 s per placement and response).
jp_grid_seconds <- function(nodes, simulated = 0) {
  nodes * (4e-8 + 2e-9 * simulated)
}

# Seconds of the searches of one series with up to k = 0, 1, ... joinpoints
# (one value per k from 0 to the depth of `cnt`, see jp_node_counts()). Tests
# are counted at their longest: every null hypothesis is rejected and no
# simulation stops early.
#
# Each limit of a parametric joinpoint interval is located by about 7 to 10
# searches for the other joinpoints (jp_tau_limits()). The two limits of all j
# joinpoints of a model together visit up to about 20 times the placements of
# j - 1 joinpoints.
jp_budget_seconds <- function(cnt, n, spec, ctrl) {
  nodes <- c(1, 1 + cumsum(cnt$nodes))
  models <- c(1, cnt$models)
  # Empirical intervals of the final model leave parametric ones for the rest.
  limits <- !identical(ctrl$tau_limits, "nci") &&
    (spec$ci_method != "empirical" || ctrl$eq_final_only)
  vapply(seq_along(nodes) - 1L, function(k) {
    tests <- max(0, k - spec$kmin)
    located <- if (limits && k > 0) seq(max(1, min(spec$kmin, k)), k)
    if (spec$family != "gaussian") {
      # Every model is an iterative fit to n observations; a test fits all
      # models of both of its hypotheses to each simulated series.
      fits <- sum(models[0:k + 1L]) + 20 * sum(models[located])
      if (spec$method == "lrt" && tests > 0) {
        null <- seq(spec$kmin, k - 1)
        fits <- fits + ctrl$n_perm * (sum(models[null + 1L]) +
                                        tests * models[k + 1L])
      }
      return(fits * (2e-4 + 1.2e-6 * n))
    }
    if (spec$continuous) {
      return(sum(models[0:k + 1L]) * 3.5e-5)
    }
    # Resamples of a model with j joinpoints are searched up to j.
    j <- if (ctrl$eq_final_only) k else seq(min(spec$kmin, k), k)
    eq <- (spec$ci_method == "empirical") * ctrl$n_resample *
      sum(nodes[j + 1L])
    perm <- (spec$method == "permutation") * ctrl$n_perm * tests
    jp_grid_seconds(nodes[k + 1L], perm) + eq * 2e-9 +
      jp_grid_seconds(20 * sum(nodes[located]))
  }, numeric(1))
}

# What was lowered, why, and how to override it. `secs` is the estimate for
# one joinpoint more than the `kmax` that is used.
jp_budget_message <- function(rec, kmax, secs, budget, what = "") {
  sprintf(paste0(
    "recommended maximum of %d joinpoints lowered to %d: searching up to %d%s ",
    "is estimated to take about %s, over the time budget of %s. To override, ",
    "set `kmax`, or raise `time_budget` in jp_control()."
  ), rec, kmax, kmax + 1L, what, jp_duration(secs), jp_duration(budget))
}

jp_duration <- function(secs) {
  unit <- findInterval(secs, c(120, 7200, 172800)) + 1L
  value <- signif(secs / c(1, 60, 3600, 86400)[unit], 2)
  paste(format(value, big.mark = ",", scientific = value < 1e-3 || value >= 1e6),
        c("seconds", "minutes", "hours", "days")[unit])
}
