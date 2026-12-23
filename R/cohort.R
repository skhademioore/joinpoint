# Fitting one cohort (one combination of by-variable values).

jp_fit_cohort <- function(d, spec, cohort_index = 1L) {
  ctrl <- spec$control
  inc <- d[d$included, , drop = FALSE]
  x <- inc$x
  y <- inc$y
  n <- length(x)
  log <- spec$log

  # Coding change: jump location halfway between the last old coding
  # observation and the first new coding observation, both included.
  jump_at <- NULL
  if (!is.null(spec$jump)) {
    pos <- match(spec$jump, d$x)
    pos_in <- match(spec$jump, x)
    if (is.na(pos) || pos == nrow(d) || !all(d$included[pos + 0:1]) ||
        pos_in < 3L || pos_in > n - 2L) {
      stop("The last old coding observation and the next observation must ",
           "be included, at least two observations from either end.",
           call. = FALSE)
    }
    jump_at <- (x[pos_in] + x[pos_in + 1L]) / 2
  }
  model_jump <- if (!is.null(jump_at) && is.null(spec$comparability_ratio)) {
    jump_at
  }
  covars <- if (!is.null(spec$covariates)) {
    spec$covariates[d$included, , drop = FALSE]
  }
  extra <- cbind(if (!is.null(model_jump)) cbind(jump = as.numeric(x >= jump_at)),
                 covars)
  glm <- spec$family != "gaussian"

  # Continuous joinpoints: the observations and one point inside each gap.
  # Without joinpoints (kmax = 0) no candidates are searched, so the points
  # between observations are not built.
  no_jp <- identical(as.numeric(spec$kmax), 0)
  cand <- jp_candidates(x, if (no_jp) 0L else if (spec$continuous) 1L else
                          ctrl$n_grid)
  cons <- jp_constraints(x, cand, ctrl$min_obs_end, ctrl$min_obs_between,
                         closed = spec$continuous)
  lim <- jp_kmax(spec, ctrl, cons, n, NCOL(extra) * !is.null(extra))
  kmin <- lim$kmin
  kmax <- lim$kmax
  notes <- lim$notes

  V <- if (!is.null(spec$vcov)) spec$vcov[d$included, d$included, drop = FALSE]
  pos <- which(d$included)
  # Best joinpoints of the models with `ks` joinpoints under the error
  # structure S0 (NULL without an admissible placement).
  search_all <- function(S0, ks) {
    g <- if (!spec$continuous) {
      jp_grid_batch(x, y, S0, cand, cons, max(ks), extra,
                    engine = ctrl$engine)
    }
    lapply(ks, function(k) {
      tau <- if (k == 0) {
        numeric(0)
      } else if (spec$continuous) {
        jp_continuous_search(x, y, S0, cand, cons, k, extra, NULL,
                             ctrl$min_obs_end, ctrl$min_obs_between)$tau
      } else {
        cand[g$idx[[k + 1L]][1L, ]]
      }
      if (length(tau) == k && !anyNA(tau)) tau
    })
  }
  # Preliminary fit of the largest model under the error structure S0, by
  # the same (grid or continuous) search as the final fit.
  prelim <- function(S0) {
    tau0 <- numeric(0)
    for (k in rev(seq_len(kmax))) {
      tau0 <- if (spec$continuous) {
        jp_continuous_search(x, y, S0, cand, cons, k, extra, NULL,
                             ctrl$min_obs_end, ctrl$min_obs_between)$tau
      } else {
        g0 <- jp_grid_batch(x, y, S0, cand, cons, k, extra,
                            engine = ctrl$engine)
        cand[g0$idx[[k + 1L]][1L, ]]
      }
      if (length(tau0) == k && !anyNA(tau0)) break
      tau0 <- numeric(0)
    }
    jp_fit_fixed(x, y, S0, tau0, extra)
  }
  # Comparability ratio: every old coding observation is multiplied by the
  # same estimated ratio, so its uncertainty adds v = Var(log CR) to every
  # pair of old coding observations (a rank one term; delta method). The
  # covariance is s R + v u u', with R the relative covariance of the
  # observations (constant, supplied standard errors, autocorrelation or a
  # supplied matrix), s its unknown scale and v known. s is estimated from
  # the largest model so that its weighted residual sum of squares equals
  # its residual degrees of freedom (jp_kmax leaves at least one). This
  # covariance is common to all models in the search and the selection; the
  # standard errors of a model use the scale estimated from its own
  # residuals (jp_unconstrained), as with a covariance known up to scale.
  shared <- if (!is.null(spec$comparability_ratio) && spec$cr_variance > 0 &&
                identical(spec$cr_covariance, "shared")) {
    list(v = spec$cr_variance / spec$comparability_ratio^2,
         u = as.numeric(x < jump_at))
  }
  share <- function(S) {
    if (is.null(shared)) {
      return(S)
    }
    u <- shared$u
    vl <- shared$v
    R0 <- if (is.matrix(S)) S else diag(S, length(S))
    R0 <- R0 / mean(diag(R0))
    ft0 <- prelim(S)
    df0 <- n - 2L * (length(ft0$tau) + 1L) - NCOL(extra) * !is.null(extra)
    sc <- jp_fit_fixed(x, y, R0, ft0$tau, extra)$sse / df0
    # The best joinpoints depend on s: they are searched again under each new
    # covariance until they stay the same. s decreases at every step, so
    # this ends at the s with min over tau of SSE(tau; s) = df0.
    repeat {
      sc <- jp_shared_scale(function(s) {
        jp_fit_fixed(x, y, jp_shared_cov(s, R0, vl, u), ft0$tau, extra)$sse
      }, df0, sc, vl)
      if (is.na(sc)) break
      sse0 <- jp_fit_fixed(x, y, jp_shared_cov(sc, R0, vl, u), ft0$tau,
                           extra)$sse
      ft0 <- prelim(jp_shared_cov(sc, R0, vl, u))
      if (ft0$sse >= sse0 * (1 - 1e-8)) break
    }
    if (is.na(sc)) {
      stop("The shared comparability ratio covariance is degenerate: the ",
           "residual variance of the largest model is zero or negligible ",
           "against the variance of the log comparability ratio (an exact ",
           "fit). Use cr_covariance = \"nci\" or cr_variance = 0.",
           call. = FALSE)
    }
    S <- jp_shared_cov(sc, R0, vl, u)
    attr(S, "known_scale") <- TRUE
    attr(S, "shared") <- list(s = sc, R = R0, v = vl, u = u)
    S
  }
  rho <- 0
  ar <- spec$autocorrelation
  if (identical(ar, "nci")) {
    # Lags count observations, as in 0.1.0.
    if (length(unique(round(diff(d$x), 8))) > 1L) {
      warning("autocorrelation = \"nci\" counts observations and assumes ",
              "that they are equally spaced; \"estimate\" uses the elapsed ",
              "time.", call. = FALSE)
    }
    S0 <- jp_covariance(inc$v, 0, V, inc$r, log)
    rho <- jp_estimate_rho(prelim(S0)$wresid,
                           jp_tiny(jp_whiten_mat(S0), y, x, extra),
                           gaps = diff(pos))
  } else if (!identical(ar, 0)) {
    pos <- jp_time_pos(d$x)[d$included]
    if (identical(ar, "estimate")) {
      if (n < 24L) {
        msg <- paste("the autocorrelation is estimated from fewer than 24",
                     "observations and is imprecise; compare fixed values.")
        message("Cohort ", spec$label, ": ", msg)
        notes <- c(notes, msg)
      }
      rho <- jp_fit_rho(x, y, inc$v, inc$r, log, pos, extra, kmin, kmax,
                        search_all, share, shared)
      if (rho > 0.9) {
        msg <- sprintf(paste("the estimated autocorrelation is %.2f: errors",
                             "this persistent cannot be told apart from",
                             "changes of trend, and the results depend on",
                             "`kmax`."), rho)
        warning("Cohort ", spec$label, ": ", msg, call. = FALSE)
        notes <- c(notes, msg)
      }
    } else {
      if (ar < 0 && any(pos != round(pos))) {
        stop("A negative autocorrelation needs observations at whole ",
             "multiples of the usual spacing.", call. = FALSE)
      }
      rho <- ar
    }
  }
  S <- share(jp_covariance(inc$v, rho, V, inc$r, log, pos))

  if (isTRUE(spec$known_variance)) {
    S <- jp_known_variance(S, spec$variance_df)
  }

  if (glm) {
    gd <- jp_glm_data(inc, spec$family, spec$rate_per)
    models <- jp_glm_models(x, gd, spec$family, cand, cons, kmin, kmax, extra,
                            model_jump, spec$overdispersion)
    if (!spec$overdispersion && isTRUE(attr(models, "pearson") > 1.5)) {
      notes <- c(notes, sprintf(paste(
        "the Pearson dispersion of the largest model is %.2f; consider",
        "overdispersion = TRUE."), attr(models, "pearson")))
    }
    ks <- as.numeric(names(models))
    kmax <- max(ks)
    if (spec$type == "percent") for (i in seq_along(models)) models[[i]]$scale <- 100
  } else {
    g <- if (!spec$continuous) {
      jp_grid_search(x, y, jp_weights(S), cand, cons, kmax, extra,
                     profile = TRUE, engine = ctrl$engine)
    }
    fit_k <- function(k) {
      if (spec$continuous) {
        cs <- jp_continuous_search(x, y, S, cand, cons, k, extra, NULL,
                                   ctrl$min_obs_end, ctrl$min_obs_between)
        if (is.null(cs)) {
          return(NULL)
        }
      } else {
        if (!is.finite(g$sse[1L, k + 1L])) {
          return(NULL)
        }
        cs <- list(tau = if (k) cand[g$idx[[k + 1L]][1L, ]] else numeric(0),
                   profile = g$profile[[k + 1L]])
      }
      m <- jp_build_model(x, y, S, cs$tau, log, jump = model_jump,
                          covars = covars)
      m$profile <- cs$profile
      m$profile_at <- cs$profile_at
      m
    }
    models <- lapply(kmin:kmax, fit_k)
    names(models) <- kmin:kmax
    models <- Filter(Negate(is.null), models)
    # Every placement of the requested numbers of joinpoints gives a rank
    # deficient design (for example a covariate equal to every candidate
    # hinge): the requested model space cannot be fitted.
    if (!length(models)) {
      stop("No identifiable model with ", kmin, " to ", kmax, " joinpoints: ",
           "every placement gives a rank deficient design (are covariates ",
           "linearly dependent on the joinpoint terms?). Lower `kmin`.",
           call. = FALSE)
    }
    ks <- as.numeric(names(models))
    if (min(ks) > kmin || max(ks) < kmax) {
      msg <- sprintf(paste("no admissible fit with more than %d joinpoints;",
                           "models with %d to %d joinpoints are compared."),
                     max(ks), min(ks), max(ks))
      warning("Cohort ", spec$label, ": ", msg, call. = FALSE)
      notes <- c(notes, msg)
    }
    kmin <- min(ks)
    kmax <- max(ks)
    # Known variances leave no room for other sources of variation.
    if (isTRUE(spec$known_variance)) {
      m <- models[[length(models)]]
      df <- jp_resid_df(m)
      if (df > 0 && stats::pf(m$sse / df, df, spec$variance_df,
                              lower.tail = FALSE) < 0.05) {
        msg <- sprintf(paste(
          "the values vary more around the trend than their standard errors",
          "allow (residual variance %.1f times the sampling variance);",
          "consider known_variance = FALSE."), m$sse / df)
        warning("Cohort ", spec$label, ": ", msg, call. = FALSE)
        notes <- c(notes, msg)
      }
    }
  }

  # Model selection.
  method <- spec$method
  crit <- if (glm) {
    jp_glm_criteria(x, models, method, extra)
  } else {
    jp_criteria(x, y, S, models, method, extra)
  }
  perm <- NULL
  dds <- NULL
  k_sel <- switch(method,
    bic = crit$joinpoints[which.min(crit$bic)],
    bic3 = crit$joinpoints[which.min(crit$bic3)],
    wbic = crit$joinpoints[which.min(crit$wbic)],
    wbic_alt = crit$joinpoints[which.min(crit$wbic_alt)],
    mbic = {
      if (all(is.na(crit$mbic))) {
        stop("The modified BIC is not defined for ", n, " observations: it ",
             "needs more than k + 3 observations for k joinpoints. Use ",
             "another method.", call. = FALSE)
      }
      crit$joinpoints[which.min(crit$mbic)]
    },
    dds = {
      dds <- jp_select_dds(x, y, S, models, crit, ctrl$dds_cutoffs[1L],
                           ctrl$dds_cutoffs[2L], extra)
      dds$k
    },
    permutation = {
      seed <- jp_cohort_seed(ctrl$perm_seed, cohort_index, ctrl$seed_mode)
      perm <- jp_with_seed(seed, jp_permutation_select(
        x, S, models, cand, cons, kmin, kmax, ctrl$alpha, ctrl$n_perm, extra,
        ctrl$n_exceed, ctrl$engine, ctrl$early_stop
      ))
      perm$k
    },
    lrt = {
      seed <- jp_cohort_seed(ctrl$perm_seed, cohort_index, ctrl$seed_mode)
      perm <- jp_with_seed(seed, jp_glm_lrt(
        x, gd, spec$family, models, cand, cons, kmin, kmax, ctrl$alpha,
        ctrl$n_perm, extra, ctrl$n_exceed, ctrl$early_stop
      ))
      perm$k
    }
  )
  k_stat <- k_sel
  madwd <- NULL
  if (!is.null(ctrl$madwd) && ctrl$madwd > 0) {
    madwd <- jp_madwd(models, k_sel, ctrl$madwd, kmin, log)
    k_sel <- madwd$k
  }

  # Inference for every model: parametric always; empirical quantile for the
  # final model (or all models).
  ci_method <- spec$ci_method
  eq_for <- if (ci_method == "empirical") {
    if (ctrl$eq_final_only) k_sel else ks
  } else {
    integer(0)
  }
  x_all <- d$x
  ranges <- jp_aapc_ranges(x_all, d$included, ctrl$aapc_full, ctrl$aapc_last,
                           ctrl$aapc_ranges)
  eq_seed <- jp_cohort_seed(ctrl$eq_seed, cohort_index, ctrl$seed_mode)
  sse_floor <- if (identical(spec$family %||% "gaussian", "gaussian")) {
    jp_tiny(jp_whiten_mat(S), y, x, extra, rel = 0)
  }
  for (i in seq_along(models)) {
    m <- models[[i]]
    m$sse_floor <- sse_floor
    eq <- NULL
    if (m$k %in% eq_for && jp_resid_df(m) > 0) {
      eq <- jp_with_seed(eq_seed, jp_eq_resample(x, S, m, cand, cons,
                                                 ctrl$n_resample, extra,
                                                 ctrl$engine,
                                                 jp_eq_support(ctrl)))
    }
    method_i <- if (is.null(eq)) "parametric" else "empirical"
    m$ci_method <- method_i
    m$apc <- jp_apc_table(m, ctrl$alpha_apc, method_i, eq)
    m$aapc <- jp_aapc_table(m, ranges, ctrl$alpha_aapc, method_i, eq,
                            ctrl$aapc_variance)
    m$joinpoints <- jp_tau_table(m, ctrl$alpha_joinpoint, method_i, eq, cand,
                                 ctrl$tau_interval)
    if (spec$continuous && m$k) {
      m$joinpoints <- jp_continuous_limits(
        m$joinpoints, m, x, y, S, cand, cons, extra,
        jp_tau_crit(m, ctrl$alpha_joinpoint, ctrl$tau_interval), ctrl
      )
    } else if (m$k && method_i == "parametric" && !isFALSE(m$converged) &&
               !identical(ctrl$tau_limits, "nci")) {
      m$joinpoints <- jp_tau_limits(
        m$joinpoints, m, x, cand,
        jp_tau_crit(m, ctrl$alpha_joinpoint, ctrl$tau_interval),
        ctrl,
        if (glm) {
          jp_deviance_beside(x, gd, spec$family, m$k, extra)
        } else {
          jp_sse_beside(x, y, S, m$k, extra, ctrl$engine)
        }
      )
    }
    if (is.null(m$jump)) {
      m$jump_table <- jp_cr_table(spec$comparability_ratio, spec$cr_variance,
                                  ctrl$alpha_jump)
    } else {
      conf <- jp_jump_confounded(m, cand, ctrl$alpha_joinpoint)
      m$jump_table <- jp_jump_table(
        m, ctrl$alpha_jump,
        if (!glm) {
          jp_jump_profile(m, y, S, cand, cons, covars, ctrl$alpha_jump,
                          ctrl$engine)
        },
        conf
      )
      if (conf && m$k == k_sel) {
        msg <- paste("a joinpoint cannot be told apart from the coding change;",
                     "the jump and the comparability ratio depend on where it",
                     "is placed. A ratio from another source",
                     "(`comparability_ratio`) avoids this.")
        warning("Cohort ", spec$label, ": ", msg, call. = FALSE)
        notes <- c(notes, msg)
      }
    }
    m$eq <- eq
    models[[i]] <- m
  }

  if (!spec$continuous && ctrl$n_grid == 0L) {
    ks_fit <- vapply(models, function(m) as.numeric(m$k), numeric(1))
    gap <- jp_gap_near(x, models[[match(k_sel, ks_fit)]]$tau)
    if (length(gap)) {
      msg <- paste0("a joinpoint lies near the gap ", gap, " in the ",
                    "observations. The change may have happened inside it: ",
                    "allow this with jp_control(n_grid = 9)",
                    if (!glm) " or continuous = TRUE", ".")
      message("Cohort ", spec$label, ": ", msg)
      notes <- c(notes, msg)
    }
  }

  f <- structure(list(
    data = d, x = x, y = y, S = S, rho = rho, models = models,
    k_selected = k_sel, k_statistical = k_stat, kmin = kmin, kmax = kmax,
    criteria = crit, permutation = perm, dds = dds, madwd = madwd,
    method = method, ci_method = ci_method, candidates = cand,
    constraints = cons, jump_at = jump_at, extra = extra,
    comparability_ratio = spec$comparability_ratio, notes = notes,
    ranges = ranges, covariates = spec$covariates,
    covariate_info = spec$covariate_info
  ), class = "jp_cohort")
  # Fitted values on the original scale for every observation (excluded
  # points are predicted from the model).
  f$fitted <- lapply(models, function(m) jp_fitted_at(f, m, d$x))
  f
}

# Gaps of at least three times the usual (median) spacing with one of the
# joinpoints `tau` at an end or within half the length of the gap from it, as
# text; character(0) if none. A change inside a gap often moves the joinpoints
# to observations a little beyond its end.
jp_gap_near <- function(x, tau) {
  ux <- sort(unique(x))
  i <- which(diff(ux) >= 3 * stats::median(diff(ux)) * (1 - 1e-8))
  near <- vapply(i, function(j) {
    len <- ux[j + 1L] - ux[j]
    any(pmax(ux[j] - tau, tau - ux[j + 1L]) <= len / 2)
  }, logical(1))
  i <- i[near]
  toString(paste(ux[i], "to", ux[i + 1L]))[length(i) > 0L]
}

# Linear predictor at `xs`: the trend with the jump, plus the effect of the
# centered covariates `Z` (NULL for the trend at their average).
jp_linear <- function(m, xs, Z = NULL) {
  ex <- if (!is.null(m$jump)) cbind(as.numeric(xs >= m$jump))
  eta <- if (is.null(m$coef_c)) {
    jp_eval(m$coef, m$tau, xs, ex)
  } else {
    jp_eval(m$coef_c, m$tau, xs, ex, m$ctr)
  }
  if (is.null(Z)) eta else eta + drop(Z %*% m$coef[colnames(Z)])
}

# Fitted values on the original response scale at `xs`, with the
# comparability ratio back transformation applied.
jp_fitted_at <- function(f, m, xs, Z = NULL) {
  out <- jp_linkinv(m, jp_linear(m, xs, Z))
  cr <- f$comparability_ratio
  if (!is.null(cr)) out[xs < f$jump_at] <- out[xs < f$jump_at] / cr
  out
}

# Number of joinpoints to search. An explicit `kmax` that the placement
# constraints cannot accommodate is handled by the `infeasible` setting; a
# recommended `kmax` is lowered when the exhaustive search would exceed the
# time budget.
jp_kmax <- function(spec, ctrl, cons, n, n_extra = 0) {
  notes <- character(0)
  rec <- jp_recommended_kmax(n)
  cnt <- jp_node_counts(cons, max(rec, spec$kmax))
  nodes <- c(1, 1 + cumsum(cnt$nodes))
  # Feasible: admissible placements exist and at least one residual degree
  # of freedom is left (2k + 2 trend parameters plus extra coefficients).
  feasible <- min(sum(cumprod(cnt$models > 0)),
                  max(0, floor((n - 3 - n_extra) / 2)))
  say <- function(msg) {
    warning("Cohort ", spec$label, ": ", msg, call. = FALSE)
    notes <<- c(notes, msg)
  }
  if (is.null(spec$kmax)) {
    kmax <- min(rec, feasible)
    # The estimate is the same for both engines, so that the engine never
    # changes the models compared; the R engine takes longer for the same
    # search (see jp_control()).
    # Seconds per node of the compiled search (single response, and per
    # response in the batched searches of resampling and permutation), and
    # per model fitted by the likelihood and continuous searches (growing
    # with n), which the likelihood ratio test repeats for every simulated
    # data set. Early stopping is not counted.
    cost <- function(k) {
      nd <- nodes[k + 1L]
      tests <- max(1, k - spec$kmin)
      if (spec$family != "gaussian" || spec$continuous) {
        fits <- 1 + sum(cnt$models[seq_len(k)])
        per <- n * if (spec$continuous) 3e-6 else 1.5e-5
        per * fits * (1 + (spec$method == "lrt") * 2 * ctrl$n_perm * tests)
      } else {
        eq <- (spec$ci_method == "empirical") *
          if (ctrl$eq_final_only) 1 else k - spec$kmin + 1
        nd * 2.5e-7 + nd * 1.5e-8 * (
          eq * ctrl$n_resample +
            (spec$method == "permutation") * ctrl$n_perm * tests
        )
      }
    }
    k0 <- kmax
    while (kmax > spec$kmin && cost(kmax) > ctrl$time_budget) kmax <- kmax - 1
    if (kmax < k0) {
      msg <- sprintf(paste(
        "recommended maximum of %d joinpoints lowered to %d to keep the",
        "exhaustive search within about %s seconds; set kmax to override."
      ), k0, kmax, format(signif(ctrl$time_budget, 2)))
      if (kmax == spec$kmin && spec$method %in% c("permutation", "lrt")) {
        say(paste(msg, "No test is performed; set kmax, or lower n_perm or",
                  "set n_exceed in jp_control()."))
      } else {
        message("Cohort ", spec$label, ": ", msg)
        notes <- c(notes, msg)
      }
    }
  } else {
    kmax <- spec$kmax
    if (kmax > feasible) {
      if (ctrl$infeasible == "skip") {
        stop("too few observations for ", kmax, " joinpoints.", call. = FALSE)
      }
      new <- if (ctrl$infeasible == "recommended") min(rec, feasible) else feasible
      say(sprintf("too few observations for %d joinpoints; using %d.", kmax,
                  new))
      kmax <- new
    }
  }
  # A requested minimum is a requirement: it is not lowered.
  kmin <- spec$kmin
  if (kmin > kmax) {
    stop(sprintf(paste("kmin = %d joinpoints is not feasible: at most %d",
                       "fit the observations, placement constraints and",
                       "parameters; lower `kmin`."), kmin, kmax),
         call. = FALSE)
  }
  list(kmin = kmin, kmax = kmax, notes = notes)
}

jp_cohort_seed <- function(seed, g, mode) {
  if (is.null(seed)) {
    return(NULL)
  }
  # Computed in double precision: seed * g can exceed the integer range.
  seed <- as.numeric(seed)
  if (identical(mode, "vary")) (seed * g + (g - 1)) %% .Machine$integer.max else seed
}

# Residual degrees of freedom of a fitted model: observations less the
# intercept, slopes, joinpoints and extra coefficients.
jp_resid_df <- function(m) {
  m$n - 2 * (m$k + 1) - length(m$extra_names)
}

# Inverse link: identity, exp (log-linear and Poisson models) or the
# logistic function scaled to proportions or percents.
jp_linkinv <- function(m, eta) {
  switch(m$link, identity = eta, log = exp(eta),
         logit = (m$scale %||% 1) * stats::plogis(eta))
}
