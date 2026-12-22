# Likelihood based joinpoint models for counts: Poisson regression with log
# link and the population as exposure, or binomial regression with logit
# link (Czajkowski et al. 2008). The maximum likelihood joinpoints are found
# by fitting every admissible set of joinpoints.

# Response, prior weights and offset of the generalized linear model. The
# Poisson offset makes exp(eta) the rate per `rate_per`.
jp_glm_data <- function(inc, family, rate_per) {
  if (family == "poisson") {
    list(y = inc$count, w = rep(1, nrow(inc)),
         off = log(inc$population / rate_per))
  } else {
    list(y = inc$count / inc$population, w = inc$population,
         off = rep(0, nrow(inc)))
  }
}

# Maximum likelihood fit with fixed joinpoints; coefficients refer to the
# original x. `ok` is FALSE when the estimates do not exist or were not
# found: no convergence, a singular design, or a likelihood that keeps
# increasing along some direction (as under complete separation), detected
# by `jp_glm_diverges()`.
jp_glm_fit <- function(x, gd, family, tau, extra = NULL) {
  ctr <- mean(x)
  X <- jp_design(x - ctr, tau - ctr, extra)
  fam <- jp_glm_family(family)
  ft <- suppressWarnings(stats::glm.fit(X, gd$y, weights = gd$w,
                                        offset = gd$off, family = fam))
  if (!ft$converged && ft$rank == ncol(X)) {
    st <- ft$coefficients
    st[is.na(st)] <- 0
    ft2 <- suppressWarnings(stats::glm.fit(
      X, gd$y, weights = gd$w, offset = gd$off, family = fam, start = st,
      control = stats::glm.control(maxit = 200L)
    ))
    if (ft2$rank == ncol(X) && ft2$deviance <= ft$deviance) ft <- ft2
  }
  b <- ft$coefficients
  b[is.na(b)] <- 0
  eta <- drop(X %*% b)
  mu_eta <- fam$mu.eta(eta + gd$off)
  mu <- fam$linkinv(eta + gd$off)
  found <- ft$converged && !ft$boundary && ft$rank == ncol(X)
  names(b) <- colnames(X)
  coef <- b
  coef[1L] <- b[1L] - b[2L] * ctr
  list(coef = coef, coef_c = b, eta = eta, W = gd$w * mu_eta^2 / fam$variance(mu),
       z = eta + (gd$y - mu) / mu_eta, deviance = ft$deviance,
       pearson = sum(gd$w * (gd$y - mu)^2 / fam$variance(mu)), X = X,
       ctr = ctr, tau = tau,
       ok = found && !jp_glm_diverges(X, gd, fam, b))
}

# A finite maximum likelihood estimate is a fixed point of the scoring
# iterations; without one (a likelihood that increases towards a boundary,
# as under complete separation) further iterations keep moving the linear
# predictor, by about one unit each. Small fitted means alone do not mean
# that the estimate does not exist.
jp_glm_diverges <- function(X, gd, fam, b, steps = 5L) {
  more <- suppressWarnings(stats::glm.fit(
    X, gd$y, weights = gd$w, offset = gd$off, family = fam, start = b,
    control = stats::glm.control(epsilon = 1e-300, maxit = steps)
  ))
  b2 <- more$coefficients
  if (anyNA(b2)) {
    return(TRUE)
  }
  max(abs(X %*% (b2 - b))) > 0.5
}

jp_glm_family <- function(family) {
  if (family == "poisson") stats::poisson() else stats::binomial()
}

# Exhaustive search for k joinpoints: the deviance of every admissible set.
# Sets whose design is rank deficient (a hinge equal to a covariate, for
# example) do not identify the model and are left out, whatever their
# deviance; NULL when no set is left. The profile holds the smallest
# deviance with each joinpoint at each candidate.
jp_glm_search <- function(x, gd, family, cand, cons, k, extra = NULL) {
  cf <- jp_configs(cons, k)
  if (!ncol(cf)) {
    return(NULL)
  }
  fam <- jp_glm_family(family)
  u <- x - mean(x)
  base <- cbind(1, u, extra)
  H <- outer(u, cand - mean(x), function(a, b) pmax(a - b, 0))
  dev <- vapply(seq_len(ncol(cf)), function(i) {
    X <- cbind(base, H[, cf[, i], drop = FALSE])
    ft <- suppressWarnings(stats::glm.fit(X, gd$y, weights = gd$w,
                                          offset = gd$off, family = fam))
    if (ft$rank < ncol(X)) {
      return(Inf)
    }
    # Candidates that stop short of convergence within the default
    # iterations continue from where they stopped, so that every deviance
    # compared is (as far as it exists) the maximum of the likelihood.
    if (!ft$converged) {
      st <- ft$coefficients
      st[is.na(st)] <- 0
      ft2 <- suppressWarnings(stats::glm.fit(
        X, gd$y, weights = gd$w, offset = gd$off, family = fam, start = st,
        control = stats::glm.control(maxit = 200L)
      ))
      if (ft2$rank == ncol(X) && ft2$deviance <= ft$deviance) ft <- ft2
    }
    ft$deviance
  }, numeric(1))
  if (!any(is.finite(dev))) {
    return(NULL)
  }
  ft <- jp_glm_fit(x, gd, family, cand[cf[, which.min(dev)]], extra)
  ft$profile <- jp_config_profile(dev, cf, length(cand))
  ft
}

# Model object with Wald inference (dispersion `phi` on `df` degrees of
# freedom, Inf when it is fixed) in the same form as the least squares
# models. All tests and intervals use t and F quantiles with `df`, which are
# normal and chi-square quantiles when it is infinite. The joinpoints are
# parameters of the likelihood too: d eta / d tau_j = -delta_j I(x > tau_j).
# The hinge columns and these steps together span a separate line in every
# segment, so the block of the inverse information (phi (Z'WZ)^-1 with Z the
# hinge design and the steps) for the segment intercepts, slopes and common
# coefficients is that of separate weighted regressions with the weights W of
# the joint fit. In this form it does not involve delta_j, and stays defined
# when delta_j is near zero. An observation on a joinpoint, where the
# derivative does not exist, is left out as in the least squares fits.
jp_glm_model <- function(ft, x, family, phi, jump = NULL, df = Inf) {
  k <- length(ft$tau)
  tau <- ft$tau
  p <- ncol(ft$X)
  nseg <- k + 1L
  extra <- if (p > 2L + k) ft$X[, -seq_len(2L + k), drop = FALSE]
  un <- if (ft$ok) {
    jp_unconstrained(x, ft$z, 1 / ft$W, tau, covars = extra, scale = phi)
  } else {
    none <- matrix(NA_real_, p + k, p + k)
    list(vcov = none, vcov_c = none, ctr = ft$ctr)
  }
  V <- un$vcov
  si <- 2L * seq_len(nseg)
  n <- length(x)
  list(
    k = k, tau = tau, coef = ft$coef, coef_c = ft$coef_c, ctr = ft$ctr,
    slopes = jp_slopes(ft$coef, k),
    intercepts = jp_intercepts(ft$coef, tau),
    se_slopes = sqrt(diag(V)[si]), se_intercepts = sqrt(diag(V)[si - 1L]),
    vcov_gp = V, vcov_slopes = V[si, si, drop = FALSE],
    vcov_ends = list(V = un$vcov_c, ctr = un$ctr), df = df,
    sse = ft$deviance, mse = phi, fitted = ft$eta,
    resid = ft$z - ft$eta, wresid = (ft$z - ft$eta) * sqrt(ft$W), n = n, x = x,
    bounds = c(min(x), tau, max(x)), jump = jump,
    extra_names = colnames(ft$X)[-seq_len(2L + k)], log = TRUE,
    link = if (family == "poisson") "log" else "logit", z = ft$z, W = ft$W,
    profile = ft$profile, converged = ft$ok
  )
}

# Standard error of the average slope over [a, e] with estimated joinpoints.
# The fitted trend is continuous, so the average is (f(e) - f(a)) / (e - a):
# its weights move with the joinpoints, but only the lines of the segments
# that hold a and e matter (the first-last form of Kim et al. 2017). A limit
# on a joinpoint belongs to the segment inside the range. `ends` holds the
# covariance of the segment lines with their intercepts at x = ctr.
jp_ends_se <- function(ends, tau, a, e) {
  ja <- findInterval(a, tau) + 1L
  je <- findInterval(e, tau, left.open = TRUE) + 1L
  g <- numeric(ncol(ends$V))
  if (ja == je) {
    g[2L * ja] <- 1
  } else {
    g[2L * je - 1:0] <- c(1, e - ends$ctr) / (e - a)
    g[2L * ja - 1:0] <- -c(1, a - ends$ctr) / (e - a)
  }
  nz <- g != 0
  sqrt(drop(g[nz] %*% ends$V[nz, nz, drop = FALSE] %*% g[nz]))
}

# Best fitting models for kmin..kmax with a common dispersion: estimated
# from the Pearson statistic of the largest model, or 1.
jp_glm_models <- function(x, gd, family, cand, cons, kmin, kmax, extra,
                          jump, overdispersion) {
  fits <- lapply(kmin:kmax, function(k) {
    jp_glm_search(x, gd, family, cand, cons, k, extra)
  })
  ok <- !vapply(fits, is.null, logical(1))
  if (!any(ok)) {
    stop("No identifiable model with ", kmin, " to ", kmax, " joinpoints: ",
         "every placement gives a rank deficient design (are covariates ",
         "linearly dependent on the joinpoint terms?). Lower `kmin`.",
         call. = FALSE)
  }
  if (!all(ok)) {
    warning("No identifiable model with ",
            paste((kmin:kmax)[!ok], collapse = ", "), " joinpoints: every ",
            "placement gives a rank deficient design. Those numbers of ",
            "joinpoints are left out of the selection.", call. = FALSE)
  }
  fits <- fits[ok]
  ks <- (kmin:kmax)[ok]
  bad <- ks[!vapply(fits, `[[`, logical(1), "ok")]
  if (length(bad)) {
    warning("No maximum likelihood estimate for ", paste(bad, collapse = ", "),
            " joinpoints (no convergence, or a likelihood that keeps ",
            "increasing, as under complete separation); Wald and joinpoint ",
            "intervals withheld.",
            call. = FALSE)
  }
  last <- fits[[length(fits)]]
  # Pearson dispersion of the largest model; its degrees of freedom also
  # count the estimated joinpoint locations.
  df <- length(x) - ncol(last$X) - max(ks)
  if (overdispersion && df <= 0) {
    stop("The dispersion cannot be estimated: the largest model leaves no ",
         "residual degrees of freedom. Lower `kmax`.", call. = FALSE)
  }
  pearson <- if (df > 0) last$pearson / df else NA_real_
  phi <- if (overdispersion) max(1, pearson) else 1
  # The degrees of freedom are those of the dispersion, for every model.
  models <- lapply(fits, jp_glm_model, x = x, family = family, phi = phi,
                   jump = jump, df = if (overdispersion) df else Inf)
  names(models) <- ks
  attr(models, "pearson") <- pearson
  models
}

# Information criteria with the deviance divided by n and by the dispersion
# in place of ln(SSE / n).
jp_glm_criteria <- function(x, models, method, extra) {
  n <- length(x)
  ks <- vapply(models, `[[`, numeric(1), "k")
  dev <- vapply(models, `[[`, numeric(1), "sse")
  sc <- dev / models[[1L]]$mse
  tab <- data.frame(joinpoints = ks, deviance = dev,
                    bic = sc / n + 2 * (ks + 1) * log(n) / n,
                    bic3 = sc / n + (3 * ks + 2) * log(n) / n)
  if (method == "wbic") {
    tab$weight <- vapply(models, function(m) {
      if (m$k == 0) NA_real_ else {
        max(jp_local_stats(x, m$z, 1 / m$W, m, extra = extra)$r2)
      }
    }, numeric(1))
    tab$wbic <- ifelse(is.na(tab$weight), tab$bic,
                       (1 - tab$weight) * tab$bic + tab$weight * tab$bic3)
  }
  tab
}

# Sequential Monte Carlo likelihood ratio test: as the permutation test, with
# data sets simulated from the fitted null model (parametric bootstrap) and
# fitted by the same exhaustive search.
jp_glm_lrt <- function(x, gd, family, models, cand, cons, kmin, kmax, alpha,
                       B, extra, n_exceed = NULL) {
  ks <- vapply(models, `[[`, numeric(1), "k")
  a <- kmin
  b <- kmax
  rows <- list()
  while (a < b) {
    m0 <- models[[which(ks == a)]]
    if (!isTRUE(m0$converged)) {
      warning("The likelihood ratio test of ", a, " against ", b,
              " joinpoints was not performed: the null model has no maximum ",
              "likelihood estimate to simulate from. Selection stops at ", a,
              " joinpoints.", call. = FALSE)
      rows[[length(rows) + 1L]] <- data.frame(
        null = a, alternative = b, statistic = NA_real_, p_value = NA_real_,
        alpha = alpha / (kmax - a), reject = FALSE, simulations = 0
      )
      break
    }
    stat <- m0$sse - models[[which(ks == b)]]$sse
    mu <- jp_glm_family(family)$linkinv(m0$fitted + gd$off)
    mc <- jp_mc_pvalue(stat, function(nb) vapply(seq_len(nb), function(i) {
      gs <- gd
      gs$y <- if (family == "poisson") {
        stats::rpois(length(mu), mu)
      } else {
        stats::rbinom(length(mu), gd$w, mu) / gd$w
      }
      f0 <- jp_glm_search(x, gs, family, cand, cons, a, extra)
      f1 <- jp_glm_search(x, gs, family, cand, cons, b, extra)
      if (is.null(f0) || is.null(f1)) NA_real_ else f0$deviance - f1$deviance
    }, numeric(1)), B, n_exceed, batch = if (is.null(n_exceed)) B else 1L)
    lev <- alpha / (kmax - a)
    jp_mc_check(mc, a, b)
    reject <- isTRUE(mc[["p"]] < lev)
    rows[[length(rows) + 1L]] <- data.frame(
      null = a, alternative = b, statistic = stat, p_value = mc[["p"]],
      alpha = lev, reject = reject, simulations = mc[["n"]]
    )
    if (reject) a <- a + 1 else b <- b - 1
  }
  list(k = a, table = do.call(rbind, rows))
}
