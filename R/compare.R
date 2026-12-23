# Pairwise comparison of joinpoint regression functions (Kim et al. 2004)
# and comparison of AAPCs between independent groups.

# Light fits with fixed joinpoints for every k, used where only SSEs and
# coefficients are needed (comparisons and clustering). `g` is the grid search
# of several data sets of which y is number `row`, or by default that of y.
jp_light_models <- function(x, y, S, cand, cons, kmin, kmax, extra = NULL,
                            engine = "compiled",
                            g = jp_grid_batch(x, y, S, cand, cons, kmax,
                                              extra, engine = engine),
                            row = 1L) {
  ks <- (kmin:kmax)[is.finite(g$sse[row, kmin:kmax + 1L])]
  models <- lapply(ks, function(k) {
    tau <- if (k) cand[g$idx[[k + 1L]][row, ]] else numeric(0)
    ft <- jp_fit_fixed(x, y, S, tau, extra)
    n <- length(x)
    p <- 2 * (k + 1) + if (is.null(extra)) 0 else ncol(extra)
    c(ft, list(k = k, slopes = jp_slopes(ft$coef, k), n = n,
               mse = ft$sse / (n - p)))
  })
  names(models) <- ks
  models
}

# Selects the number of joinpoints among light models.
jp_light_select <- function(x, y, S, models, method, ctrl, cand, cons,
                            extra = NULL, seed = NULL) {
  if (method == "permutation") {
    ks <- as.numeric(names(models))
    r <- jp_with_seed(seed, jp_permutation_select(
      x, S, models, cand, cons, min(ks), max(ks), ctrl$alpha, ctrl$n_perm,
      extra, ctrl$n_exceed, ctrl$engine, ctrl$early_stop
    ))
    return(r$k)
  }
  crit <- jp_criteria(x, y, S, models, method, extra)
  switch(method,
    dds = jp_select_dds(x, y, S, models, crit, ctrl$dds_cutoffs[1L],
                        ctrl$dds_cutoffs[2L], extra)$k,
    crit$joinpoints[which.min(crit[[method]])]
  )
}

#' Pairwise comparison of joinpoint trends
#'
#' Tests whether the joinpoint regression functions of two cohorts are
#' identical (test of coincidence) or parallel (test of parallelism, equal
#' joinpoints and slopes with different intercepts), using the permutation
#' test of Kim et al. (2004). Every pair of levels of the innermost
#' by-variable is compared within each combination of the other
#' by-variables. The test is carried out with
#' `K = max(K0, K1, K2)` joinpoints, the choice that Kim et al. recommend,
#' where `K1` and `K2` are the numbers selected for each cohort and `K0` the
#' number selected for the two cohorts fitted together under the null
#' hypothesis. For each pair whose test
#' rejects the null hypothesis (after any p value adjustment), or for every
#' pair with `aapc_pairs = "all"`, the AAPCs of the two cohorts of a
#' log-linear fit are compared. Equal AAPCs are equal average slopes on the
#' log scale, so these are compared by a t test with the parametric AAPC
#' variances (also when the fit used empirical quantile intervals) and
#' Satterthwaite's degrees of freedom. The difference and its confidence
#' interval are given in percentage points; the interval is the transformed
#' interval of the log scale difference, so it contains zero exactly when the
#' test does not reject. With `aapc_variance = "nci"` the comparison is the z
#' test of the difference in percentage points with the variances of Clegg et
#' al. (2009), as in the NCI Joinpoint program.
#'
#' The p values of the AAPC comparisons are not adjusted. The t test keeps
#' its level approximately when the change of slope is clear; with weak
#' changes, or when the number of joinpoints is misjudged, it rejects true
#' equality too often: at the 5% level, in up to 11% of simulated samples
#' with the number of joinpoints known and up to 15% with it selected. By
#' default the AAPCs are compared
#' only after the first test has rejected; the error rate of the comparison
#' after that step has not been established. `aapc_pairs = "all"` avoids it.
#'
#' The comparison of AAPCs assumes independent groups, which must not share
#' people: a state and the whole nation are not independent, nor are a group
#' and the total that contains it. Its error rates are then wrong. For linear trends over
#' the same period Li and Tiwari (2008) show that a test that ignores the
#' overlap is too conservative, so it misses differences; when the periods
#' overlap only in part it can also reject too often. Compare a state with
#' the rest of the nation instead.
#'
#' @param object A `joinpoint` object with at least one by-variable,
#'   fitted with uncorrelated errors (a diagonal `vcov` is accepted).
#' @param type `"parallel"` or `"coincidence"`.
#' @param alpha Significance level of the test.
#' @param n_perm Number of permuted data sets.
#' @param seed Random number seed.
#' @param p_adjust Method of [stats::p.adjust()] applied to the p values of
#'   the tests of all pairs, for example `"holm"` when many pairs are
#'   compared; the unadjusted p values are kept in `p_unadjusted`.
#' @param permute How the residuals of the null model are permuted:
#'   `"nci"` exchanges the residuals of the two groups at each time point
#'   with probability 1/2 (Kim et al. 2004), `"all"` permutes them over
#'   groups and time points (the scheme of version 0.1.0). See the section
#'   on permutation.
#' @param aapc_pairs Pairs whose AAPCs are compared: `"rejected"` (default),
#'   those whose test rejects the null hypothesis, or `"all"`, whatever the
#'   outcome of that test.
#' @param aapc_variance Variance of the AAPCs in their comparison,
#'   `"first-last"` or `"nci"` (see [jp_control()]); `NULL` uses the setting
#'   of the fit.
#' @param cores Number of processes that compare the pairs. `NULL` (default)
#'   uses the setting of the fit; the results do not depend on it (see the
#'   section on parallel computing of [jp_control()]).
#' @section Permutation of the residuals:
#' The null model is fitted to both groups, its residuals are permuted and
#' added back to its fitted values, and the test statistic is recalculated.
#'
#' With `permute = "nci"` a residual never leaves its time point: the two
#' residuals of each time point are exchanged or not, as in section 2.3 of Kim
#' et al. (2004). This needs the two residuals of a time point to be
#' exchangeable, the assumption that the documentation of the NCI Joinpoint
#' software also states for the test of parallelism, but not that the variance
#' is the same at all time points, nor that the two series are independent as
#' long as their errors have equal variances after weighting. `permute =
#' "all"` assumes that all standardized residuals of both groups are
#' exchangeable. In simulations with 15 and 30 time points both schemes kept
#' the level of the test similarly well for equal variances, where `"all"` had
#' 2 to 10 percentage points more power. `"nci"` was closer to the level when
#' the variance changed over time or between the groups without being modeled,
#' and more powerful for positively correlated series. In weighted fits of
#' groups whose standard errors differ severalfold `"all"` was closer to the
#' level, and `"nci"` rejected somewhat too often. Choosing the number of
#' joinpoints from the same data makes both slightly liberal.
#'
#' Kim et al. permute unweighted residuals. This package extends the test to
#' groups with different supplied or Poisson variances: residuals are divided
#' by their standard errors before they are permuted and multiplied by those
#' of their new position afterwards. Exchanging the raw residuals of such
#' groups would reject far too often.
#'
#' With `n` time points there are `2^n` exchanges within time points. When
#' the groups have equal variances, exchanging every pair only mirrors the
#' two groups, so p values cannot be much smaller than `2^(1 - n)`: 0.06 for
#' 5 time points and 0.002 for 10. With different variances the limit is
#' `2^(-n)`. A warning is given when this is not below
#' `alpha`; adjusted p values of many pairs need longer series.
#' Excluded observations take no part in the test, and both groups must have
#' the same time points.
#' @return An object of class `jp_comparison`: a data frame with one row per
#'   pair and the attributes `aapc` (AAPC comparisons), `fits` (null model
#'   fits) and `p_adjust`. In the AAPC comparisons `se` is the delta method
#'   standard error of `difference`, in percentage points. The t test and its
#'   `statistic` are on the log scale, so `difference / se` need not equal
#'   `statistic`; with `aapc_variance = "nci"` it does.
#' @references Kim HJ, Fay MP, Yu B, Barrett MJ, Feuer EJ (2004).
#'   Comparability of segmented line regression models. Biometrics
#'   60:1005-1014. \doi{10.1111/j.0006-341X.2004.00256.x}
#'
#'   National Cancer Institute. Joinpoint Help System: Correlation in two
#'   series.
#'   <https://surveillance.cancer.gov/help/joinpoint/tech-help/frequently-asked-questions/correlation-in-two-series>
#'
#'   Li Y, Tiwari RC (2008). Comparing trends in cancer rates across
#'   overlapping regions. Biometrics 64:1280-1286.
#'   \doi{10.1111/j.1541-0420.2008.01002.x}
#' @export
#' @examples
#' d <- subset(us_mortality, cause %in% c("Stroke", "Heart Disease"))
#' fit <- joinpoint(d, year, rate, by = "cause", kmax = 2,
#'                  ci_method = "parametric")
#' cmp <- jp_compare(fit, n_perm = 199)
#' cmp
jp_compare <- function(object, type = c("parallel", "coincidence"),
                       alpha = 0.05, n_perm = 4499, seed = 7160,
                       p_adjust = "none", permute = c("nci", "all"),
                       aapc_pairs = c("rejected", "all"),
                       aapc_variance = NULL, cores = NULL) {
  stopifnot(inherits(object, "joinpoint"))
  type <- match.arg(type)
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  permute <- match.arg(permute)
  aapc_pairs <- match.arg(aapc_pairs)
  aapc_variance <- match.arg(
    aapc_variance %||% object$settings$control$aapc_variance,
    c("first-last", "nci")
  )
  if (!(is.numeric(alpha) && length(alpha) == 1L && isTRUE(alpha > 0 &&
                                                          alpha < 1))) {
    stop("`alpha` must be a number in (0, 1).", call. = FALSE)
  }
  if (!(is.numeric(n_perm) && length(n_perm) == 1L && is.finite(n_perm) &&
        n_perm >= 1 && n_perm == round(n_perm))) {
    stop("`n_perm` must be a positive whole number.", call. = FALSE)
  }
  if (!(is.null(seed) || (is.numeric(seed) && length(seed) == 1L &&
                          is.finite(seed) && seed == round(seed) &&
                          abs(seed) <= .Machine$integer.max))) {
    stop("`seed` must be NULL or a whole number.", call. = FALSE)
  }
  if (!(is.null(cores) || (is.numeric(cores) && length(cores) == 1L &&
                           is.finite(cores) && cores >= 1 &&
                           cores == round(cores)))) {
    stop("`cores` must be NULL or a positive whole number.", call. = FALSE)
  }
  s <- object$settings
  if (is.null(object$by)) {
    stop("Pairwise comparison needs at least one by-variable.", call. = FALSE)
  }
  # A diagonal matrix holds independent errors. The supplied matrix also
  # gives the covariance between the groups, which the fits do not use.
  correlated <- function(S) is.matrix(S) && any(S[row(S) != col(S)] != 0)
  if (correlated(s$vcov) ||
      any(vapply(object$fits, function(f) correlated(f$S), logical(1)))) {
    stop("Pairwise comparison requires uncorrelated errors.", call. = FALSE)
  }
  if (!is.null(s$jump) || s$family != "gaussian" || !is.null(s$covariates) ||
      s$continuous) {
    stop("Pairwise comparison is available for least squares fits with grid ",
         "joinpoints and without jumps or covariates.", call. = FALSE)
  }
  ctrl <- s$control
  keys <- object$cohorts
  inner <- utils::tail(object$by, 1L)
  outer <- setdiff(object$by, inner)
  strata <- if (length(outer)) {
    jp_key_factor(keys[outer])
  } else {
    factor(rep("All", nrow(keys)))
  }
  rows <- list()
  nulls <- list()
  pairs <- unlist(lapply(levels(strata), function(st) {
    ids <- which(strata == st & !vapply(object$fits, is.null, logical(1)))
    if (length(ids) > 1L) utils::combn(ids, 2L, simplify = FALSE)
  }), recursive = FALSE)
  compare_one <- jp_parallel(pairs, function(pr) {
    list(object = list(fits = object$fits[pr], settings = s), type = type,
         alpha = alpha, n_perm = n_perm, seed = seed, ctrl = ctrl,
         permute = permute)
  }, jp_compare_task, cores %||% ctrl$cores, is.null(seed))
  for (i in seq_along(pairs)) {
    pr <- pairs[[i]]
    r <- compare_one(i)
    lab <- c(group1 = as.character(keys[[inner]][pr[1L]]),
             group2 = as.character(keys[[inner]][pr[2L]]))
    key <- keys[pr[1L], outer, drop = FALSE]
    rows[[i]] <- cbind(key, as.data.frame(as.list(lab)), r$test)
    nulls[[i]] <- c(r$null, list(
      cohorts = pr,
      outer = if (length(outer)) paste(unlist(lapply(key, as.character)),
                                       collapse = ", ")
    ))
  }
  if (!length(rows)) {
    stop("No pair of fitted cohorts to compare.", call. = FALSE)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  if (permute == "nci") {
    # The observed arrangement is one of 2^n. With equal variances swapping
    # every pair mirrors the two groups, so at least 2 of them reach the
    # observed statistic.
    np <- vapply(nulls, function(m) length(m$x) / 2, numeric(1))
    low <- 2^(vapply(nulls, `[[`, logical(1), "mirror") - np)
    i <- which.max(low)
    if (low[i] >= alpha) {
      warning("With ", np[i], " time points the smallest p value of the ",
              "permutation within time points is about ",
              signif(low[i], 2), ", so the test cannot reject reliably ",
              "at `alpha = ", alpha, "`; see `permute`.", call. = FALSE)
    }
  }
  if (p_adjust != "none") {
    out$p_unadjusted <- out$p_value
    out$p_value <- stats::p.adjust(out$p_value, p_adjust)
  }
  rej <- out$p_value < alpha
  out$result <- if (type == "parallel") {
    ifelse(rej, "Not parallel", "Parallelism not rejected")
  } else {
    ifelse(rej, "Not coincident", "Coincidence not rejected")
  }
  aapcs <- lapply(which((rej | aapc_pairs == "all") & s$log), function(i) {
    pr <- nulls[[i]]$cohorts
    a <- jp_compare_aapc(object$fits[[pr[1L]]], object$fits[[pr[2L]]],
                         ctrl$alpha_aapc, aapc_variance)
    if (!is.null(a)) {
      cbind(out[rep(i, nrow(a)), c(outer, "group1", "group2"), drop = FALSE], a)
    }
  })
  aapc <- do.call(rbind, aapcs)
  if (!is.null(aapc)) rownames(aapc) <- NULL
  structure(out, class = c("jp_comparison", "data.frame"), type = type,
            aapc = aapc, fits = nulls, p_adjust = p_adjust, permute = permute,
            object = object)
}

# Permuted whitened null residuals of two groups observed at the same time
# points, one column per data set. "nci" swaps the two residuals of each
# time point with probability 1/2 (Kim et al. 2004, section 2.3, for
# unweighted residuals); "all" permutes over groups and time.
jp_permute_pair <- function(ew, n_perm, permute) {
  n <- length(ew)
  if (permute == "all") {
    return(vapply(seq_len(n_perm), function(b) ew[sample.int(n)], numeric(n)))
  }
  m <- n / 2
  swap <- matrix(stats::runif(m * n_perm) < 0.5, m, n_perm)
  e1 <- ew[seq_len(m)]
  e2 <- ew[m + seq_len(m)]
  rbind(ifelse(swap, e2, e1), ifelse(swap, e1, e2))
}

# One task of jp_parallel(): `object` holds only the two fits of the pair.
jp_compare_task <- function(a) {
  jp_compare_pair(a$object, 1L, 2L, a$type, a$alpha, a$n_perm, a$seed, a$ctrl,
                  a$permute)
}

jp_compare_pair <- function(object, i1, i2, type, alpha, n_perm, seed,
                            ctrl, permute) {
  # Only independent errors get here: a covariance matrix is diagonal.
  as_variances <- function(f) {
    if (is.matrix(f$S)) f$S <- unname(diag(f$S))
    f
  }
  f1 <- as_variances(object$fits[[i1]])
  f2 <- as_variances(object$fits[[i2]])
  if (length(f1$x) != length(f2$x) || any(f1$x != f2$x)) {
    stop("Compared cohorts must have the same independent variable values.",
         call. = FALSE)
  }
  x <- c(f1$x, f2$x)
  y <- c(f1$y, f2$y)
  S <- c(f1$S, f2$S)
  grp <- rep(0:1, c(length(f1$x), length(f2$x)))
  extra <- if (type == "parallel") cbind(group = grp)
  cand <- f1$candidates
  cons <- f1$constraints
  method <- object$settings$method
  kmax <- min(f1$kmax, f2$kmax)

  kmin <- min(f1$kmin, f2$kmin)
  null_models <- jp_light_models(x, y, S, cand, cons, kmin, kmax, extra,
                                 ctrl$engine)
  if (isTRUE(object$settings$known_variance)) {
    S <- jp_known_variance(S, object$settings$variance_df)
  }
  k0 <- jp_light_select(x, y, S, null_models, method, ctrl, cand, cons, extra,
                        seed)
  K <- min(max(k0, f1$k_selected, f2$k_selected),
           max(as.numeric(names(null_models))))
  sep_fit <- function(yy, xx, SS) {
    jp_grid_batch(xx, yy, SS, cand, cons, K,
                  engine = ctrl$engine)$sse[, K + 1L]
  }
  m0 <- null_models[[as.character(K)]]
  rss0 <- m0$sse
  rss1 <- sep_fit(f1$y, f1$x, f1$S) + sep_fit(f2$y, f2$x, f2$S)
  n <- length(y)
  d1 <- if (type == "parallel") 2 * K + 1 else 2 * K + 2
  d2 <- n - 2 * (2 * K + 2)
  if (d2 <= 0) {
    stop("Too few observations to compare models with ", K,
         " joinpoints.", call. = FALSE)
  }
  U <- jp_whiten_mat(S)
  tol <- jp_tiny(U, y, x, extra)
  # Statistics are compared as ratios of sums of squares: F = 0 is a ratio of
  # 1, whose rounding error is not small against F. `rtol` bounds the relative
  # error of a ratio: that of the search on cross products, about
  # 100 eps (variation left by the base model, at most tol / 1e-10) / rss1,
  # and, for responses far from zero, that of residuals with the rounding
  # error of the responses.
  zero <- jp_tiny(U, y, rel = 0)
  low <- max(rss1, zero)
  rtol <- min(max(1e-10, 1e12 * .Machine$double.eps * tol / low,
                  2 * sqrt(zero / low)), 1e-6)
  ratio <- function(r0, r1) {
    r <- jp_ratio(r0, r1, tol)
    ifelse(r <= 1 + rtol, 1, r)
  }
  stat <- ratio(rss0, rss1)
  ew <- drop(jp_apply_whiten(U, m0$resid))
  mirror <- isTRUE(all.equal(as.vector(f1$S), as.vector(f2$S),
                             tolerance = 1e-12))
  pstat <- jp_with_seed(seed, {
    E <- jp_permute_pair(ew, n_perm, permute)
    Ys <- m0$fitted + jp_unwhiten(U, E)
    r0 <- jp_grid_batch(x, Ys, S, cand, cons, K, extra,
                        engine = ctrl$engine)$sse[, K + 1L]
    r1 <- sep_fit(Ys[grp == 0, , drop = FALSE], f1$x, f1$S) +
      sep_fit(Ys[grp == 1, , drop = FALSE], f2$x, f2$S)
    ps <- ratio(r0, r1)
    if (permute == "nci") {
      # Swapping no pair gives the observed data and, with equal variances
      # of the two groups, swapping every pair mirrors them; swapping a pair
      # of equal residuals changes nothing. These ties are exact and must not
      # depend on the rounding of the residuals or of the simulated data.
      m <- length(f1$x)
      tie <- colSums((E - ew)^2) <= zero
      if (mirror) {
        tie <- tie | colSums((E - ew[c(m + seq_len(m), seq_len(m))])^2) <= zero
      }
      ps[tie] <- stat
    }
    ps
  })
  pstat <- pstat[!is.na(pstat)]
  p <- (sum(jp_reaches(pstat, stat, rtol)) + 1) / (length(pstat) + 1)
  test <- data.frame(
    test = type, joinpoints = K, k_null = k0, k_group1 = f1$k_selected,
    k_group2 = f2$k_selected, statistic = (stat - 1) * d2 / d1, df1 = d1,
    df2 = d2, p_value = p, alpha = alpha
  )
  list(test = test,
       null = list(model = m0, x = x, grp = grp, mirror = mirror))
}

# AAPC comparison of two independent groups over the same ranges. Equal AAPCs
# are equal average log slopes mu, so the test is Welch's t test of
# mu1 - mu2. The interval of the difference in percentage points comes from
# the t interval of mu1 - mu2: for every value of mu1 - mu2 the most likely
# pair (mu1, mu2), which moves each estimate in proportion to its variance,
# gives a difference of AAPCs. That difference increases with mu1 - mu2 and
# is zero with it, so the interval contains zero exactly when the test does
# not reject. The "nci" comparison is the z test of the difference in
# percentage points with its delta method standard error.
jp_compare_aapc <- function(f1, f2, alpha, variance = "first-last") {
  m1 <- jp_pick(f1, "final")
  m2 <- jp_pick(f2, "final")
  a1 <- jp_aapc_table(m1, f1$ranges, alpha, "parametric", variance = variance)
  a2 <- jp_aapc_table(m2, f2$ranges, alpha, "parametric", variance = variance)
  if (is.null(a1) || is.null(a2)) {
    return(NULL)
  }
  common <- intersect(a1$range, a2$range)
  if (!length(common)) {
    return(NULL)
  }
  a1 <- a1[match(common, a1$range), ]
  a2 <- a2[match(common, a2$range), ]
  d <- a1$estimate - a2$estimate
  # From the estimates, in which exact zero trends are zero.
  mu1 <- log1p(a1$estimate / 100)
  mu2 <- log1p(a2$estimate / 100)
  v1 <- a1$se_log^2
  v2 <- a2$se_log^2
  # Delta method standard error of the difference in percentage points.
  se <- 100 * sqrt(exp(2 * mu1) * v1 + exp(2 * mu2) * v2)
  if (variance == "nci") {
    df <- rep(Inf, length(d))
    stat <- d / se
    lim <- d + outer(se * stats::qnorm(1 - alpha / 2), c(-1, 1))
  } else {
    # Share of the first variance; two exact fits have none.
    w <- ifelse(v1 + v2 > 0, v1 / (v1 + v2), 0.5)
    df <- 1 / (w^2 / m1$df + (1 - w)^2 / m2$df)
    se_mu <- sqrt(v1 + v2)
    stat <- ifelse(mu1 == mu2, 0, (mu1 - mu2) / se_mu)
    h <- outer(se_mu * stats::qt(1 - alpha / 2, df), c(-1, 1))
    lim <- 100 * (exp(mu1 + w * h) - exp(mu2 - (1 - w) * h))
  }
  p <- 2 * stats::pt(-abs(stat), df)
  data.frame(
    range = common, aapc1 = a1$estimate, aapc2 = a2$estimate,
    difference = d, se = se, lower = lim[, 1L], upper = lim[, 2L],
    statistic = stat, df = df, p_value = p, significant = p < alpha,
    ci_method = "parametric"
  )
}

#' @export
print.jp_comparison <- function(x, ...) {
  cat("Pairwise comparison: test of", attr(x, "type"))
  adj <- attr(x, "p_adjust")
  if (!is.null(adj) && adj != "none") {
    cat(";", adj, "adjusted p values")
  }
  cat("\nResiduals permuted",
      if (identical(attr(x, "permute"), "nci")) {
        "between the groups within time points"
      } else {
        "over groups and time points"
      })
  cat("\n\n")
  print(jp_plain(x), digits = 4, row.names = FALSE)
  if (!is.null(attr(x, "aapc"))) {
    cat("\nAAPC comparisons (group 1 minus group 2):\n")
    print(attr(x, "aapc"), digits = 4, row.names = FALSE)
  }
  invisible(x)
}

#' Plot a pairwise comparison
#'
#' Observed values of the compared cohorts with their separately fitted
#' models (solid) and the model fitted under the null hypothesis of
#' parallelism or coincidence (dashed), one panel per pair.
#'
#' @param object A `jp_comparison` object.
#' @param log_y Use a logarithmic y axis.
#' @param ... Ignored.
#' @return A ggplot object.
#' @examples
#' d <- subset(us_mortality, cause %in% c("Stroke", "Heart Disease"))
#' fit <- joinpoint(d, year, rate, by = "cause", kmax = 2,
#'                  ci_method = "parametric")
#' ggplot2::autoplot(jp_compare(fit, n_perm = 99))
#' @export
autoplot.jp_comparison <- function(object, log_y = FALSE, ...) {
  fit <- attr(object, "object")
  nf <- attr(object, "fits")
  pd <- lapply(seq_along(nf), function(i) {
    pr <- nf[[i]]$cohorts
    panel <- paste0(if (!is.null(nf[[i]]$outer)) paste0(nf[[i]]$outer, ": "),
                    object$group1[i], " vs ", object$group2[i], "\n",
                    object$result[i], ", p ", jp_pformat(object$p_value[i]))
    one <- function(g) {
      f <- fit$fits[[g]]
      cv <- jp_curve(f, jp_pick(f, "final"), band = FALSE)
      list(
        pts = data.frame(panel = panel, cohort = jp_cohort_label(fit, g),
                         x = f$data$x, y = f$data$r),
        crv = data.frame(panel = panel, cohort = jp_cohort_label(fit, g),
                         x = cv$x, fit = cv$fit, piece = cv$piece)
      )
    }
    a <- one(pr[1L])
    b <- one(pr[2L])
    m <- nf[[i]]$model
    nul <- data.frame(panel = panel,
                      cohort = rep(c(a$pts$cohort[1L], b$pts$cohort[1L]),
                                   table(nf[[i]]$grp)),
                      x = nf[[i]]$x,
                      fit = if (fit$settings$log) exp(m$fitted) else m$fitted)
    list(pts = rbind(a$pts, b$pts), crv = rbind(a$crv, b$crv), nul = nul)
  })
  pts <- do.call(rbind, lapply(pd, `[[`, "pts"))
  crv <- do.call(rbind, lapply(pd, `[[`, "crv"))
  nul <- do.call(rbind, lapply(pd, `[[`, "nul"))
  g <- ggplot2::ggplot(mapping = ggplot2::aes(x = .data$x,
                                              color = .data$cohort)) +
    ggplot2::geom_point(data = pts, ggplot2::aes(y = .data$y), size = 1.4,
                        alpha = 0.55) +
    ggplot2::geom_line(data = crv, ggplot2::aes(
      y = .data$fit, group = interaction(.data$cohort, .data$piece)
    ), linewidth = 0.9) +
    ggplot2::geom_line(data = nul, ggplot2::aes(y = .data$fit,
                                                group = .data$cohort),
                       linewidth = 0.6, linetype = "22") +
    scale_color_joinpoint(name = NULL) +
    ggplot2::facet_wrap(~panel, scales = "free_y") +
    ggplot2::labs(x = jp_title(fit$settings$x), y = jp_ylab(fit$settings),
                  caption = paste("Solid: separately selected fits; dashed: fit under",
                                  "the null hypothesis, with the joinpoints",
                                  "of the test.")) +
    theme_joinpoint()
  if (log_y) g <- g + ggplot2::scale_y_log10()
  g
}

# The comparison table without its class and attributes.
jp_plain <- function(x) {
  structure(x, class = "data.frame", type = NULL, aapc = NULL, fits = NULL,
            permute = NULL, object = NULL)
}
