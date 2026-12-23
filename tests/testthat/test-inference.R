L <- function(d, ...) {
  joinpoint(d, x, y, log = FALSE, type = "other", ci_method = "parametric",
            ...)
}
one <- function(f) f$fits[[1]]

test_that("an exactly zero trend is not significant", {
  for (lg in c(TRUE, FALSE)) {
    f <- joinpoint(data.frame(x = 1:12, y = if (lg) 1 else 0), x, y, log = lg,
                   kmax = 0, control = jp_control(n_resample = 50))
    expect_equal(c(apc(f)$p_value, aapc(f)$p_value), c(1, 1))
    expect_false(apc(f)$significant)
  }
  expect_equal(joinpoint:::jp_eq_pvalue(c(-1, 0, 0, 1)), 1)
  expect_equal(joinpoint:::jp_eq_pvalue(c(1, 2, 3, -1)), 0.5)
})

test_that("empirical resampling keeps weighted trends unbiased", {
  x <- 1:12
  s <- rep(c(1, 8), each = 6)
  z <- qr.resid(qr(cbind(1, x) / s), rep(1, 12))
  d <- data.frame(x, s, y = s * z)
  f <- joinpoint(d, x, y, se = s, type = "other", log = FALSE, kmax = 0)
  sl <- one(f)$models[[1]]$eq$slopes
  expect_lt(abs(mean(sl)), 3 * stats::sd(sl) / sqrt(length(sl)))
})

test_that("Poisson variance is computed for supplied crude rates", {
  d <- data.frame(x = 1:9, n = 1:9, p = 100, y = 1000 * (1:9))
  f <- joinpoint(d, x, y, count = n, population = p, type = "crude_rate",
                 variance = "poisson", kmax = 0, ci_method = "parametric")
  expect_equal(one(f)$S, 1 / (1:9))
  expect_error(joinpoint(transform(d, s = 1), x, y, se = s, count = n,
                         population = p, type = "crude_rate",
                         variance = "poisson", kmax = 0), "Poisson")
})

test_that("the comparability ratio uncertainty is shared or per observation", {
  # Old coding values are half the new coding ones (CR = 2).
  x <- 1:12
  d <- data.frame(x, y = exp(1 + .1 * x + .01 * rep(c(-1, 1), 6)) /
                    ifelse(x <= 6, 2, 1), se = .1)
  fit <- function(v, ...) {
    joinpoint(d, x, y, kmax = 0, jump = 6, comparability_ratio = 2,
              cr_variance = v, ci_method = "parametric", ...)
  }
  expect_gt(sqrt(vcov(fit(.4))[2, 2]), sqrt(vcov(fit(0))[2, 2]))
  S <- one(fit(.4, se = se))$S
  expect_equal(S[1, 2], .4 / 4)
  expect_equal(S[1, 12], 0)
  # The NCI form for each old coding observation: the delta method,
  # CR^2 Var(r) + r^2 Var(CR), over (CR r)^2; no covariance, and nothing with
  # constant variance.
  S <- one(fit(.4, se = se, cr_covariance = "nci"))$S
  r <- d$y
  vr <- (d$se[1:6] / r[1:6])^2
  expect_equal(S[1:6], vr + .4 / 4)
  expect_equal(S[7:12], (d$se[7:12] / r[7:12])^2)
  expect_equal(vcov(fit(.4, cr_covariance = "nci")), vcov(fit(0)))
})

test_that("the jump covariance uses the global step", {
  x <- 1:20
  d <- data.frame(x, y = exp(.03 * x + .4 * pmax(x - 14, 0) + .3 * (x > 5) +
                               .05 * sin(x)))
  f <- joinpoint(d, x, y, kmin = 1, kmax = 1, jump = 5,
                 ci_method = "parametric")
  t <- joinpoints(f)$estimate
  g <- as.numeric(x > t)
  X <- cbind(1 - g, (1 - g) * x, g, g * x, as.numeric(x > 5))
  ref <- lm(log(y) ~ X - 1, data = d, subset = x != t)
  expect_equal(vcov(f)[3, 3], vcov(ref)[3, 3], ignore_attr = TRUE)
})

test_that("coefficients and their covariance share names and order", {
  tb <- subset(us_mortality, cause == "Tuberculosis")
  f <- joinpoint(tb, year, rate, kmin = 1, kmax = 1, ci_method = "parametric")
  expect_equal(names(coef(f)), rownames(vcov(f)))
  est <- model_estimates(f)
  expect_equal(unname(coef(f)[c("Intercept 2", "Slope 2")]),
               est$estimate[match(c("Intercept 2", "Slope 2"), est$parameter)])
  expect_named(coef(f, type = "hinge"), c("intercept", "slope", "delta1"))
})

test_that("likelihood fits detect a missing maximum, not small means", {
  d <- data.frame(x = 1:10, n = 10, p = 10)
  expect_warning(f <- joinpoint(d, x, count = n, population = p,
                                family = "binomial", kmax = 0),
                 "No maximum likelihood")
  expect_false(one(f)$models[[1]]$converged)
  d <- data.frame(x = 1:12, n = c(rep(0, 10), 1, 89), p = 1e5)
  f <- suppressWarnings(joinpoint(d, x, count = n, population = p,
                                  family = "poisson", kmax = 0))
  expect_true(one(f)$models[[1]]$converged)
  ref <- suppressWarnings(glm(n ~ x + offset(log(p)), family = poisson(),
                              data = d))
  expect_equal(model_estimates(f)$se, unname(sqrt(diag(vcov(ref)))),
               tolerance = 1e-5)
})

test_that("a rank deficient likelihood design does not win the search", {
  x <- 1:20
  d <- data.frame(x, z = pmax(x - 3, 0), cnt = 100, pop = 1000)
  f <- suppressWarnings(joinpoint(d, x, count = cnt, population = pop,
                                  family = "poisson", kmin = 1, kmax = 1,
                                  method = "bic", covariates = ~ z))
  m <- one(f)$models[[1]]
  X <- cbind(1, x, pmax(x - m$tau, 0), d$z)
  expect_equal(qr(X)$rank, 4L)
  expect_true(isTRUE(m$converged))
})

test_that("an inestimable dispersion is refused, not used", {
  d <- data.frame(x = 1:5, cnt = c(32, 35, 30, 25, 22), pop = 100,
                  z = c(0, 1, 0, 1, 0))
  res <- tryCatch(suppressWarnings(
    joinpoint(d, x, count = cnt, population = pop, family = "poisson",
              kmax = 1, method = "bic", overdispersion = TRUE,
              covariates = ~ z)), error = identity)
  if (inherits(res, "error")) {
    expect_match(conditionMessage(res), "dispersion|degrees of freedom")
  } else {
    disp <- vapply(one(res)$models, `[[`, numeric(1), "mse")
    expect_true(all(is.finite(disp) & disp > 0))
  }
})

test_that("covariance rows follow the data rows", {
  d <- data.frame(x = 1:10, y = 1:10 + sin(1:10), g = c(NA, rep("A", 9)))
  expect_warning(f <- L(d, by = "g", vcov = diag(1:10), kmax = 0),
                 "missing by-variable")
  expect_equal(diag(one(f)$S), 2:10)
  expect_error(L(d[-1, ], vcov = diag(10), kmax = 0), "one row and column")
  expect_error(L(d[-1, ], vcov = diag(9), autocorrelation = .5, kmax = 0),
               "autocorrelation")
})

test_that("AR(1) lags keep the place of excluded observations", {
  f <- L(data.frame(x = 1:10, y = 1:10 + sin(1:10)), kmax = 0, exclude = 5,
         autocorrelation = .5)
  expect_equal(one(f)$S[4, 5], .25)
})

test_that("excluded responses are not validated or transformed", {
  f <- joinpoint(data.frame(x = 1:6, y = c(1, 2, 0, 3, 4, 5)), x, y,
                 exclude = 3, kmax = 0, ci_method = "parametric")
  expect_equal(nobs(f), 5)
  expect_error(joinpoint(data.frame(x = 1:10, y = 1:10), x, y,
                         variance = "glm", kmax = 0))
})

test_that("the known comparability ratio variance is not rescaled", {
  x <- 1:20
  d <- data.frame(x, y = exp(2 + .03 * x + .2 * pmax(x - 10, 0) +
                               .001 * sin(x)) / ifelse(x <= 10, 2, 1))
  d$s <- .1 * d$y
  f <- joinpoint(d, x, y, se = s, jump = 10, comparability_ratio = 2,
                 cr_variance = .4, kmin = 1, kmax = 1,
                 ci_method = "parametric")
  expect_equal(joinpoints(f)$estimate, 10)
  # Every old coding observation shares the log ratio variance .4 / 2^2.
  expect_gte(vcov(f)["Intercept 1", "Intercept 1"], .1)
  # An exact fit leaves no residual variance to combine it with.
  d$y <- exp(2 + .03 * x) / ifelse(x <= 10, 2, 1)
  expect_error(joinpoint(d, x, y, jump = 10, comparability_ratio = 2,
                         cr_variance = .4, kmax = 0, ci_method = "parametric"),
               "degenerate")
})

test_that("the shared ratio covariance estimates its scale as other fits do", {
  set.seed(7)
  x <- 1:20
  d <- data.frame(x, y = exp(2 + .03 * x - .1 * pmax(x - 10, 0) +
                               rnorm(20, sd = .05)))
  fit <- function(v, ...) {
    joinpoint(d, x, y, jump = 7, comparability_ratio = 1, cr_variance = v,
              method = "bic", ci_method = "parametric", ...)
  }
  # The scale leaves the largest model a residual sum of squares equal to its
  # degrees of freedom, n - 2 (k + 1).
  f <- one(fit(.02^2, kmax = 3))
  expect_equal(f$models[["3"]]$sse, 12, tolerance = 1e-6)
  # Also when the ratio uncertainty moves its joinpoints.
  f <- one(fit(.5^2, kmax = 2, control = jp_control(n_grid = 3)))
  expect_equal(f$models[["2"]]$sse, 14, tolerance = 1e-6)
  # Whatever the largest model, a negligible ratio variance changes nothing.
  for (k in c("0", "1", "2", "3")) {
    m0 <- one(fit(0, kmax = 3))$models[[k]]
    m1 <- one(fit(1e-12, kmax = 3))$models[[k]]
    expect_equal(m1$se_slopes, m0$se_slopes, tolerance = 1e-5)
    expect_equal(m1$apc$p_value, m0$apc$p_value, tolerance = 1e-4)
  }
  # The shortest series for one joinpoint has one residual degree of freedom.
  d <- d[1:7, ]
  s <- joinpoint(d, x, y, jump = 4, comparability_ratio = 1,
                 cr_variance = .02^2, kmin = 1, kmax = 1, method = "bic",
                 ci_method = "parametric")
  expect_true(is.finite(apc(s)$estimate[1]))
})

test_that("the ratio of a jump model agrees with its jump", {
  set.seed(3)
  d <- data.frame(x = 1:12, y = exp(2 + .02 * (1:12) + .1 * (1:12 > 6) +
                                      rnorm(12, sd = .05)))
  f <- joinpoint(d, x, y, jump = 6, kmax = 0, ci_method = "parametric",
                 control = jp_control(alpha_jump = .1))
  j <- jump_estimates(f)
  ref <- summary(lm(log(y) ~ x + I(x > 6), d))$coefficients[3, ]
  lim <- ref[[1]] + c(-1, 1) * qt(.95, 9) * ref[[2]]
  expect_equal(c(j$lower[1], j$upper[1]), lim)
  expect_equal(c(j$lower[2], j$upper[2]), exp(lim))
  expect_equal(j$se[2], exp(ref[[1]]) * ref[[2]])
  expect_equal(j$p_value, rep(ref[[4]], 2))
  expect_false(any(j$confounded))
})

test_that("the jump interval allows for the estimated joinpoints", {
  set.seed(11)
  x <- 1:20
  J <- as.numeric(x > 14)
  y <- 2 + .03 * x - .1 * pmax(x - 6, 0) + .2 * J + rnorm(20, sd = .05)
  f <- joinpoint(data.frame(x, y = exp(y)), x, y, jump = 14, kmin = 1,
                 kmax = 1, ci_method = "parametric")
  j <- jump_estimates(f)
  # Reference: the smallest SSE over the placements, with the jump fixed.
  sse <- function(g) {
    min(vapply(3:18, function(t) {
      deviance(lm(y - g * J ~ x + pmax(x - t, 0)))
    }, numeric(1)))
  }
  m <- one(f)$models[[1]]
  crit <- m$sse * (1 + qf(.95, 1, 15) / 15)
  expect_equal(sse(j$lower[1]), crit, tolerance = 1e-6)
  expect_equal(sse(j$upper[1]), crit, tolerance = 1e-6)
  expect_equal(j$test_statistic[1]^2, (sse(0) - m$sse) / (m$sse / 15),
               tolerance = 1e-6)
  expect_equal(j$lower[2], exp(j$lower[1]))
  expect_false(any(j$confounded))
})

test_that("a joinpoint next to the coding change is flagged", {
  set.seed(4)
  x <- 1:24
  d <- data.frame(x, y = exp(.03 * x - .3 * pmax(x - 12, 0) +
                               .2 * (x > 12) + rnorm(24, sd = .05)))
  expect_warning(
    f <- joinpoint(d, x, y, jump = 12, kmin = 1, kmax = 1,
                   ci_method = "parametric"),
    "cannot be told apart from the coding change")
  j <- jump_estimates(f)
  expect_true(all(j$confounded))
  expect_true(is.na(j$se[1]))
  # Joinpoints at 12 and 13 fit equally well with jumps that differ by the
  # change of slope; the interval contains both.
  J <- as.numeric(x > 12)
  g <- vapply(12:13, function(t) {
    coef(lm(log(y) ~ x + pmax(x - t, 0) + J, d))[["J"]]
  }, numeric(1))
  expect_gt(abs(diff(g)), .2)
  expect_true(all(g >= j$lower[1] & g <= j$upper[1]))
})

test_that("a supplied comparability ratio is tested against 1", {
  d <- data.frame(x = 1:12, y = exp(.1 * 1:12 + .01 * sin(1:12)))
  fit <- function(v) {
    joinpoint(d, x, y, jump = 6, comparability_ratio = 1.05, cr_variance = v,
              kmax = 1, ci_method = "parametric")
  }
  j <- jump_estimates(fit(.02^2))
  expect_equal(nrow(j), 1L)
  expect_equal(j$test_statistic, 2.5)
  expect_equal(j$p_value, 2 * pnorm(-2.5))
  expect_equal(c(j$lower, j$upper), 1.05 + c(-1, 1) * qnorm(.975) * .02)
  expect_equal(nrow(jump_estimates(fit(.02^2), model = "all")), 2L)
  # Without a variance the ratio is shown untested.
  j <- jump_estimates(fit(0))
  expect_equal(j$estimate, 1.05)
  expect_true(is.na(j$p_value))
})

test_that("autocorrelation follows the elapsed time", {
  x <- c(1:6, 8, 11, 12, 13.5)
  d <- data.frame(x, y = x + sin(x))
  S <- one(L(d, kmax = 0, autocorrelation = .5))$S
  expect_equal(S[6, 7], .5^2)
  expect_equal(S[7, 8], .5^3)
  expect_equal(S[1, 10], .5^12.5)
  # The usual spacing is the unit, whatever that of x.
  S2 <- one(L(transform(d, x = x * 5), kmax = 0, autocorrelation = .5))$S
  expect_equal(S2, S)
  expect_error(L(d, kmax = 0, autocorrelation = -.5), "negative")
  # "nci" counts observations.
  expect_warning(f <- L(d, kmax = 0, autocorrelation = "nci"), "elapsed")
  f <- one(f)
  expect_equal(f$S[6, 7], f$rho)
})

test_that("the restricted likelihood estimate agrees with a direct maximum", {
  set.seed(5)
  x <- c(1:12, 14:20, 23:32)
  e <- drop(t(chol(.6^abs(outer(x, x, "-")))) %*% rnorm(length(x)))
  s <- rep(c(1, 2), length.out = length(x))
  y <- .1 * x + s * e
  # The textbook form: residual likelihood with log |X' V^-1 X|.
  X <- cbind(1, x)
  nll <- function(r) {
    V <- outer(s, s) * r^abs(outer(x, x, "-"))
    W <- solve(V)
    A <- crossprod(X, W %*% X)
    res <- y - X %*% solve(A, crossprod(X, W %*% y))
    c(determinant(V)$modulus + determinant(A)$modulus) +
      (length(x) - 2) * log(c(crossprod(res, W %*% res)))
  }
  ref <- optimize(nll, c(0, .99))$minimum
  f <- L(data.frame(x, y, s), se = "s", kmax = 0, autocorrelation = "estimate")
  expect_equal(one(f)$rho, ref, tolerance = 1e-3)
  expect_equal(joinpoint:::jp_reml_rho(x, y, s, numeric(0), NULL, x), ref,
               tolerance = 1e-3)
  # Both search engines give the same estimate.
  rho <- vapply(c("compiled", "R"), function(e) {
    one(L(data.frame(x, y, s), se = "s", kmax = 2,
          autocorrelation = "estimate", control = jp_control(engine = e)))$rho
  }, numeric(1))
  expect_equal(rho[["R"]], rho[["compiled"]], tolerance = 1e-6)
})

test_that("the estimate allows for the shared error of a comparability ratio", {
  set.seed(9)
  x <- 1:30
  u <- as.numeric(x <= 14)
  e <- drop(t(chol(.5^abs(outer(x, x, "-")))) %*% rnorm(30)) * .02
  y <- 2 + .03 * x + e
  reml <- joinpoint:::jp_reml_rho
  # A shift of all old observations by five standard deviations.
  v <- .1^2
  est <- reml(x, y + .1 * u, rep(1, 30), numeric(0), NULL, x,
              shared = list(v = v, u = u))
  # The textbook form, maximized over the correlation and the scale.
  X <- cbind(1, x)
  nll <- function(p) {
    V <- exp(p[2]) * p[1]^abs(outer(x, x, "-")) + v * tcrossprod(u)
    W <- solve(V)
    A <- crossprod(X, W %*% X)
    res <- y + .1 * u - X %*% solve(A, crossprod(X, W %*% (y + .1 * u)))
    c(determinant(V)$modulus + determinant(A)$modulus + crossprod(res, W %*% res))
  }
  ref <- vapply(seq(.05, .95, .05), function(r) {
    optimize(function(l) nll(c(r, l)), c(-12, 0))$objective
  }, numeric(1))
  i <- seq(.05, .95, .05)[which.min(ref)]
  ref <- optimize(function(r) {
    optimize(function(l) nll(c(r, l)), c(-12, 0), tol = 1e-8)$objective
  }, i + c(-.05, .05))$minimum
  expect_equal(est, ref, tolerance = 1e-3)
  # Ignored, the shift passes for autocorrelation.
  expect_gt(reml(x, y + .1 * u, rep(1, 30), numeric(0), NULL, x), est + .1)
  # A negligible variance changes nothing, also through joinpoint().
  expect_equal(reml(x, y, rep(1, 30), 9, NULL, x,
                    shared = list(v = 1e-12, u = u)),
               reml(x, y, rep(1, 30), 9, NULL, x), tolerance = 1e-4)
  fit <- function(v) {
    one(joinpoint(data.frame(x, y = exp(y)), x, y, jump = 14, kmax = 2,
                  comparability_ratio = 1, cr_variance = v,
                  autocorrelation = "estimate", ci_method = "parametric"))$rho
  }
  expect_equal(fit(1e-12), fit(0), tolerance = 1e-4)
})

test_that("the estimate is less biased than \"nci\" and not negative", {
  set.seed(8)
  R <- chol(.5^abs(outer(1:30, 1:30, "-")))
  r <- replicate(25, {
    d <- data.frame(x = 1:30, y = drop(rnorm(30) %*% R))
    vapply(c("estimate", "nci"), function(a) {
      one(suppressWarnings(L(d, kmax = 3, autocorrelation = a)))$rho
    }, numeric(1))
  })
  expect_true(all(r["estimate", ] >= 0))
  expect_lt(abs(mean(r["estimate", ]) - .5), abs(mean(r["nci", ]) - .5))
  # Alternating residuals have a negative correlation, truncated at zero.
  d <- data.frame(x = 1:30, y = rep(c(-1, 1), 15) + .1 * sin(1:30))
  expect_equal(one(L(d, kmax = 1, autocorrelation = "estimate"))$rho, 0)
  expect_lt(one(L(d, kmax = 1, autocorrelation = "nci"))$rho, -.8)
  expect_message(L(d[1:15, ], kmax = 1, autocorrelation = "estimate"),
                 "fewer than 24")
})

test_that("estimated autocorrelation respects the gaps of excluded rows", {
  set.seed(20261121)
  x <- 1:300
  e <- as.numeric(stats::arima.sim(list(ar = .8), n = 300, sd = sqrt(1 - .64)))
  d <- data.frame(x, y = 100 + .001 * x + e)
  ex <- seq(1, 300, by = 2)
  adj <- function(S) S[1, 2] / sqrt(S[1, 1] * S[2, 2])
  for (a in c("estimate", "nci")) {
    fit <- function(dd, ...) {
      one(L(dd, kmax = 0, method = "bic", autocorrelation = a, ...))$S
    }
    S1 <- fit(d, exclude = ex)
    S2 <- fit(d[!d$x %in% ex, ])
    expect_lt(abs(adj(S1) - adj(S2)), .05)
  }
})

test_that("the comparability ratio fit does not depend on the units of se", {
  x <- 1:12
  d <- data.frame(x, y = exp(2 + .1 * x + ifelse(x > 6, .3, -.3) +
                               .05 * sin(x)))
  d$s <- .01 * d$y
  d$t <- 10 * d$s
  fit <- function(s) do.call(joinpoint, list(
    d, quote(x), quote(y), se = as.name(s), jump = 6, comparability_ratio = 2,
    cr_variance = .01, method = "bic", kmax = 0, ci_method = "parametric"))
  expect_equal(apc(fit("t"))$estimate, apc(fit("s"))$estimate)
  expect_equal(vcov(fit("t")), vcov(fit("s")))
})

test_that("the parallelism test does not depend on the cohort levels", {
  cmp <- function(offset) {
    x <- 1:10
    d <- rbind(data.frame(x, g = "A", y = x + .01 * sin(x)),
               data.frame(x, g = "B", y = offset + 1.1 * x + .01 * cos(x)))
    fit <- joinpoint(d, x, y, by = "g", log = FALSE, kmax = 0,
                     ci_method = "parametric")
    jp_compare(fit, n_perm = 199)$p_value
  }
  expect_equal(cmp(1e6), cmp(0))
})

test_that("Monte Carlo tests need usable simulations and a null estimate", {
  mc <- joinpoint:::jp_mc_pvalue(2, function(n) rep(NA_real_, n), 20)
  expect_true(is.na(mc[["p"]]))
  expect_equal(mc[["failed"]], 20)
  d <- data.frame(x = 1:10, n = rep(c(0, 100), each = 5), pop = 100)
  expect_warning(expect_warning(
    f <- joinpoint(d, x, count = n, population = pop, family = "binomial",
                   method = "lrt", kmax = 1, control = jp_control(n_perm = 19)),
    "No maximum likelihood"), "not performed")
  expect_true(is.na(model_selection(f)$tests$p_value))
})

test_that("joinpoint intervals contain the estimate at any level", {
  x <- 1:12
  j <- joinpoints(L(data.frame(x, y = x + 2 * pmax(x - 6.4, 0) + .02 * sin(x)),
                    kmin = 1, kmax = 1, continuous = TRUE,
                    control = jp_control(tau_interval = "literal",
                                         alpha_joinpoint = .5)))
  expect_true(j$lower <= j$estimate && j$estimate <= j$upper)
})

test_that("a comparison without common AAPC ranges keeps its test", {
  x <- 1:14
  d <- rbind(data.frame(x, g = "A", y = exp(.02 * x + .01 * sin(x))),
             data.frame(x, g = "B", y = exp(.3 * x - .02 * sin(x))))
  d <- d[!(d$g == "B" & d$x == 12), ]
  f <- joinpoint(d, x, y, by = "g", kmax = 0, exclude = 12,
                 ci_method = "parametric",
                 control = jp_control(aapc_full = FALSE, aapc_last = 3))
  cmp <- jp_compare(f, n_perm = 99)
  expect_true(is.finite(cmp$p_value))
})

pair_data <- function(n, slope = 0, level = 1, seed = 2) {
  set.seed(seed)
  x <- seq_len(n)
  rbind(data.frame(g = "a", x, y = 5 + .2 * x + rnorm(n)),
        data.frame(g = "b", x, y = 5 + level + (.2 + slope) * x + rnorm(n)))
}

test_that("the permutation within time points exchanges pairs only", {
  e <- c(1:6, 101:106)
  E <- joinpoint:::jp_with_seed(1, joinpoint:::jp_permute_pair(e, 400, "nci"))
  expect_equal(dim(E), c(12L, 400L))
  # Every time point keeps its two residuals, one in each group.
  expect_true(all(E[1:6, ] + E[7:12, ] == e[1:6] + e[7:12]))
  expect_true(all(E[1:6, ] == e[1:6] | E[1:6, ] == e[7:12]))
  # Each pair is swapped about half of the time, independently of the others.
  swapped <- E[1:6, ] > 100
  expect_true(all(abs(rowMeans(swapped) - .5) < .12))
  expect_gt(nrow(unique(t(swapped))), 55)
  # The other scheme moves residuals across time points as well.
  A <- joinpoint:::jp_with_seed(1, joinpoint:::jp_permute_pair(e, 50, "all"))
  expect_true(all(apply(A, 2, sort) == sort(e)))
  expect_false(all(A[1:6, ] + A[7:12, ] == e[1:6] + e[7:12]))
})

test_that("permuting over groups and time keeps the original draws", {
  e <- sin(1:10)
  E <- joinpoint:::jp_with_seed(7, joinpoint:::jp_permute_pair(e, 3, "all"))
  ref <- joinpoint:::jp_with_seed(7, sapply(1:3, function(b) e[sample.int(10)]))
  expect_equal(E, ref)
})

test_that("the coincidence p value within time points matches enumeration", {
  # With equal variances and no joinpoint the test is the exact sign flip
  # test of the differences: all 2^n arrangements of the data are compared.
  n <- 8
  d <- pair_data(n, level = .9, seed = 5)
  f <- L(d, by = "g", kmax = 0)
  y1 <- d$y[1:n]
  y2 <- d$y[n + 1:n]
  x <- 1:n
  rss <- function(y, x) sum(lm.fit(cbind(1, x), y)$residuals^2)
  stat <- function(s) {
    a <- ifelse(s, y2, y1)
    b <- ifelse(s, y1, y2)
    rss(c(a, b), c(x, x)) / (rss(a, x) + rss(b, x))
  }
  all_s <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), n)))
  t_all <- apply(all_s, 1, stat)
  t0 <- stat(rep(FALSE, n))
  exact <- mean(t_all >= t0 * (1 - 1e-8))
  # Swapping every pair gives the observed statistic again.
  expect_equal(stat(rep(TRUE, n)), t0)
  p <- jp_compare(f, "coincidence", n_perm = 4000, permute = "nci")$p_value
  expect_lt(abs(p - exact), 5 * sqrt(exact * (1 - exact) / 4000))
})

test_that("both permutation schemes see the same statistic", {
  f <- L(pair_data(15, slope = .6), by = "g", kmax = 1)
  w <- jp_compare(f, n_perm = 199, permute = "nci")
  a <- jp_compare(f, n_perm = 199, permute = "all")
  expect_equal(w$statistic, a$statistic)
  expect_true(w$p_value < .05 && a$p_value < .05)
  expect_equal(attr(w, "permute"), "nci")
  expect_output(print(w), "within time points")
  expect_output(print(a), "over groups and time points")
  expect_equal(jp_compare(f, n_perm = 199, permute = "nci")$p_value,
               w$p_value)
  expect_error(jp_compare(f, n_perm = 9, permute = "group"), "nci")
})

test_that("too few time points for the permutation within them are reported", {
  short <- L(pair_data(5, slope = 3), by = "g", kmax = 0)
  expect_warning(p <- jp_compare(short, n_perm = 999, permute = "nci"),
                 "5 time points")
  expect_gt(p$p_value, .03)
  expect_no_warning(jp_compare(short, n_perm = 99, permute = "all"))
  expect_no_warning(jp_compare(L(pair_data(6), by = "g", kmax = 0),
                               n_perm = 99, permute = "nci"))
})

test_that("parallel and identical series give p = 1 on every scale", {
  y <- c(3, 5, 10, 13, 6, 16, 4, 17)
  for (engine in c("compiled", "R")) {
    for (scale in c(1, .1, 1e-9, 1e7)) {
      fit <- function(shift) {
        L(data.frame(x = 1:8, g = rep(1:2, each = 8),
                     y = c(y, y + shift) * scale), by = "g", kmax = 1,
          control = jp_control(engine = engine))
      }
      p <- jp_compare(fit(3), n_perm = 199)
      expect_identical(c(p$statistic, p$p_value), c(0, 1))
      p <- jp_compare(fit(0), "coincidence", n_perm = 199)
      expect_identical(c(p$statistic, p$p_value), c(0, 1))
    }
  }
})

test_that("pairs of equal residuals are ties whatever the scale", {
  # The series are 3.3 apart but for the last three points, so most swaps
  # change nothing.
  y <- c(3, 5, 10, 13, 6, 16, 4, 17)
  p <- vapply(c(1, .1, 1e-9, 3.7), function(scale) {
    d <- data.frame(x = 1:8, g = rep(1:2, each = 8),
                    y = c(y, y + 3.3 + c(0, 0, 0, 0, 0, .7, -1.4, .7)) * scale)
    vapply(c("compiled", "R"), function(engine) {
      jp_compare(L(d, by = "g", kmax = 0,
                   control = jp_control(engine = engine)),
                 n_perm = 499)$p_value
    }, numeric(1))
  }, numeric(2))
  expect_equal(diff(range(p)), 0)
})

test_that("a diagonal covariance matrix is compared like standard errors", {
  d <- data.frame(x = 1:6, g = rep(1:2, each = 6), s = 4,
                  y = c(3, 1, 4, 1, 5, 9, 2, 7, 1, 8, 2, 8))
  for (known in c(TRUE, FALSE)) {
    fit <- function(...) L(d, by = "g", kmax = 0, known_variance = known, ...)
    v <- jp_compare(fit(vcov = 16 * diag(12)), n_perm = 99)
    s <- jp_compare(fit(se = "s"), n_perm = 99)
    expect_equal(v$statistic, s$statistic)
    expect_equal(v$p_value, s$p_value)
  }
  # Correlation within or between the groups.
  for (at in list(c(1, 2), c(1, 7))) {
    V <- 16 * diag(12)
    V[at[1], at[2]] <- V[at[2], at[1]] <- 4
    expect_error(jp_compare(L(d, by = "g", kmax = 0, vcov = V), n_perm = 9),
                 "uncorrelated")
  }
})

test_that("the smallest p value allows for different variances", {
  d <- data.frame(x = 1:5, g = rep(1:2, each = 5), s = c(rep(1, 5), 2:6),
                  y = c(2, 4, 6, 8, 10, 11, 9, 7, 5, 3))
  f <- L(d, by = "g", se = "s", kmax = 0)
  # Only one of the 32 exchanges reaches the observed statistic.
  expect_no_warning(p <- jp_compare(f, n_perm = 1999)$p_value)
  expect_lt(abs(p - 1 / 32), .02)
  expect_warning(jp_compare(f, n_perm = 99, alpha = .03), "0.031")
})

test_that("known variances need no residual degrees of freedom", {
  # Without the observation on the joinpoint each segment has two values.
  d <- data.frame(x = 1:5, y = c(1, 2, 3, 2, 1), s = .1)
  f <- L(d, se = "s", known_variance = TRUE, kmin = 1, kmax = 1)
  a <- apc(f)
  expect_equal(a$upper - a$estimate, rep(qnorm(.975) * .1 * sqrt(2), 2))
  e <- model_estimates(f)
  expect_equal(e$se[grepl("^Slope [12]$", e$parameter)], rep(.1 * sqrt(2), 2))
  expect_true(all(is.infinite(e$df)))
  f <- L(d, se = "s", kmin = 1, kmax = 1)
  expect_true(all(is.na(apc(f)$lower)))
})

# Generalized least squares line z ~ x with the covariance s R + v u u' whose
# scale s makes the weighted residual sum of squares equal n - 2.
shared_gls <- function(x, z, R, v, u) {
  X <- cbind(1, x)
  gls <- function(s) {
    W <- solve(s * R + v * tcrossprod(u))
    C <- solve(t(X) %*% W %*% X)
    b <- C %*% t(X) %*% W %*% z
    e <- z - X %*% b
    list(b = b, C = C, rss = drop(t(e) %*% W %*% e))
  }
  s <- uniroot(function(l) gls(exp(l))$rss - (length(x) - 2), c(-25, 5),
               tol = 1e-12)$root
  g <- gls(exp(s))
  c(g$b[2], sqrt(g$C[2, 2]))
}

test_that("the shared ratio scale is found when it hardly changes the fit", {
  x <- 1:12
  u <- as.numeric(x <= 6)
  z <- sqrt(.1) * u + .001 * sin(x)
  f <- joinpoint(data.frame(x, y = exp(z)), x, y, jump = 6,
                 comparability_ratio = 1, cr_variance = .01, kmax = 0,
                 ci_method = "parametric")
  expect_equal(model_selection(f)$criteria$sse, 10, tolerance = 1e-6)
  e <- model_estimates(f)[2, ]
  expect_equal(c(e$estimate, e$se), shared_gls(x, z, diag(12), .01, u),
               tolerance = 1e-6)
})

test_that("a supplied covariance is combined with a shared ratio", {
  x <- 1:14
  u <- as.numeric(x <= 6)
  r <- exp(2 + .05 * x + .02 * sin(3 * x))
  R <- .03^2 * outer(1 + x / 10, 1 + x / 10) * .5^abs(outer(x, x, "-"))
  # The covariance of the rates before they are multiplied by the ratio.
  d <- data.frame(x, y = r)
  fit <- function(V, ...) {
    joinpoint(d, x, y, vcov = V, jump = 6, comparability_ratio = 1.1,
              cr_variance = .002, kmax = 0, ci_method = "parametric", ...)
  }
  f <- fit(R * outer(r, r))
  e <- model_estimates(f)[2, ]
  expect_equal(c(e$estimate, e$se),
               shared_gls(x, log(r) + u * log(1.1), R, .002 / 1.1^2, u),
               tolerance = 1e-6)
  # As with relative standard errors, only relative values matter.
  expect_equal(model_estimates(fit(100 * R * outer(r, r)))$se,
               model_estimates(f)$se, tolerance = 1e-6)
  expect_error(fit(diag(14), cr_covariance = "nci"), "shared")
})

test_that("\"nci\" finds the best correlation on either side of zero", {
  i <- c(1, 6, 10, 13, 14, 17, 22, 24)
  d <- data.frame(x = 1:24, y = NA_real_)
  d$y[i] <- c(8, 3, 3, 7, 7, 7, 7, 8)
  f <- L(d, exclude = setdiff(1:24, i), autocorrelation = "nci", kmax = 0)
  e <- resid(lm(d$y[i] ~ i))
  nll <- function(r) {
    R <- r^abs(outer(i, i, "-"))
    as.numeric(determinant(R)$modulus) +
      8 * log(drop(crossprod(e, solve(R, e))) / 8)
  }
  rho <- model_selection(f)$selected$rho
  expect_lt(rho, 0)
  grid <- seq(-.99, .99, by = .01)
  expect_lte(nll(rho), min(vapply(grid, nll, numeric(1))) + 1e-8)
})

test_that("zero autocorrelation can be an integer", {
  d <- data.frame(x = 1:8, y = c(3, 5, 4, 6, 8, 7, 9, 11), s = 1, p = 100)
  for (zero in list(0L, c(rho = 0))) {
    f <- L(d, se = "s", known_variance = TRUE, autocorrelation = zero,
           kmax = 0)
    expect_equal(one(f)$rho, 0)
    f <- joinpoint(d, x, count = y, population = p, family = "poisson",
                   autocorrelation = zero, kmax = 0)
    expect_equal(one(f)$rho, 0)
  }
})

test_that("likelihood fits allow for joinpoints in the jump or withhold it", {
  x <- 1:24
  fit <- function(tau) {
    mu <- 400 * exp(.03 * x + .2 * (x > 16) - .15 * pmax(x - tau, 0))
    d <- data.frame(x, n = round(mu * (1 + .02 * sin(7 * x))), pop = 1e5)
    joinpoint(d, x, count = n, population = pop, family = "poisson",
              jump = 16, kmin = 1, kmax = 1)
  }
  f <- fit(7)
  m <- one(f)$models[[1]]
  j <- jump_estimates(f)
  expect_false(j$confounded[1])
  # Reference: a separate line in every segment with the weights of the fit.
  on <- !(x %in% m$tau)
  s2 <- as.numeric(x > m$tau)
  X <- cbind(1, x, s2, s2 * x, x > 16)[on, ]
  w <- fitted(f)[on]
  expect_equal(j$se[1], sqrt(solve(crossprod(X, w * X))[5, 5]),
               tolerance = 1e-3)
  # A joinpoint next to the coding change is not separable from the jump: the
  # interval has the jumps of both placements.
  expect_warning(f <- fit(16), "cannot be told apart")
  j <- jump_estimates(f)
  expect_true(all(j$confounded))
  m <- one(f)$models[[1]]
  g <- vapply(16:17, function(t) {
    coef(glm(one(f)$data$count ~ x + pmax(x - t, 0) + I(x > 16),
             family = poisson()))[[4]]
  }, numeric(1))
  expect_gt(abs(diff(g)), .1)
  expect_true(all(g >= j$lower[1] & g <= j$upper[1]))
})

test_that("the jump interval of likelihood fits profiles the deviance", {
  x <- 1:20
  J <- as.numeric(x > 12)
  eta <- .03 * x - .1 * pmax(x - 8, 0) + .25 * J + .05 * sin(5 * x)
  d <- data.frame(x, pop = 4000, n = round(200 * exp(eta)))
  for (family in c("poisson", "binomial")) for (od in c(FALSE, TRUE)) {
    f <- suppressWarnings(joinpoint(
      d, x, count = n, population = pop, family = family, jump = 12,
      kmin = 0, kmax = 1, overdispersion = od))
    # Reference: glm() for every placement, with the jump as an offset.
    dev <- function(g, taus) {
      min(vapply(taus, function(t) {
        z <- pmax(x - t, 0)
        if (family == "poisson") {
          deviance(glm(n ~ x + z + offset(g * J), poisson(), d))
        } else {
          deviance(glm(cbind(n, pop - n) ~ x + z + offset(g * J), binomial(),
                       d))
        }
      }, numeric(1)))
    }
    for (k in 0:1) {
      m <- one(f)$models[[k + 1]]
      # A hinge at the last observation is no hinge.
      taus <- if (k) 3:18 else 20
      j <- jump_estimates(f, model = k)
      crit <- m$sse + m$mse * qf(.95, 1, m$df)
      expect_equal(dev(j$lower[1], taus), crit, tolerance = 1e-6)
      expect_equal(dev(j$upper[1], taus), crit, tolerance = 1e-6)
      expect_gt(dev(j$lower[1] - .01, taus), crit)
      expect_gt(dev(j$upper[1] + .01, taus), crit)
      expect_equal(j$test_statistic[1]^2, (dev(0, taus) - m$sse) / m$mse,
                   tolerance = 1e-6)
      expect_equal(j$p_value[1],
                   pf(j$test_statistic[1]^2, 1, m$df, lower.tail = FALSE))
      expect_equal(j$lower[2], exp(j$lower[1]))
    }
  }
})

test_that("a jump that the data do not limit has an open interval", {
  # No events under the old coding: the ratio has a lower limit only.
  d <- data.frame(x = 1:16, pop = 1e4,
                  n = c(rep(0, 8), 20, 18, 23, 21, 19, 25, 22, 24))
  fit <- function(...) {
    joinpoint(d, x, count = n, population = pop, family = "poisson",
              jump = 8, ...)
  }
  w <- capture_warnings(f <- fit(kmax = 0))
  expect_match(w, "do not limit the jump from above", all = FALSE)
  expect_match(one(f)$notes, "from above", all = FALSE)
  j <- jump_estimates(f)
  expect_equal(j$upper, c(Inf, Inf))
  expect_true(all(is.na(j$se)))
  expect_gt(j$lower[1], 0)
  expect_lt(j$p_value[1], 1e-6)
  # Two joinpoints around the change take the place of any jump.
  d$n <- round(100 * exp(.05 * d$x + .4 * (d$x > 8) + .02 * sin(5 * d$x)))
  ctrl <- jp_control(min_obs_between = 0)
  w <- capture_warnings(f <- fit(kmin = 2, kmax = 2, control = ctrl))
  expect_match(w, "on either side", all = FALSE)
  j <- jump_estimates(f)
  expect_equal(c(j$lower, j$upper), c(-Inf, 0, Inf, Inf))
  w <- capture_warnings(f <- joinpoint(d, x, n, jump = 8, kmin = 2, kmax = 2,
                                       control = ctrl,
                                       ci_method = "parametric"))
  expect_match(w, "on either side", all = FALSE)
  expect_equal(jump_estimates(f)$upper, c(Inf, Inf))
})

test_that("AAPCs are compared by a t test with Satterthwaite degrees of freedom", {
  set.seed(21)
  x <- 1:20
  hinge <- 0.08 * pmax(x - 10, 0)
  d <- rbind(data.frame(x, g = "A", y = exp(hinge + rnorm(20, sd = 0.02))),
             data.frame(x, g = "B", y = exp(1.1 * hinge + 0.1 +
                                              rnorm(20, sd = 0.05))),
             data.frame(x, g = "C", y = exp(hinge + 1 + rnorm(20, sd = 0.03))))
  f <- joinpoint(d, x, y, by = "g", kmin = 1, kmax = 1,
                 ci_method = "parametric")
  cmp <- function(...) attr(jp_compare(f, n_perm = 19, ...), "aapc")
  all <- cmp(aapc_pairs = "all")
  expect_equal(paste(all$group1, all$group2), c("A B", "A C", "B C"))
  a <- aapc(f)
  v <- a$se_log^2
  nu <- sapply(f$fits, function(z) z$models[["1"]]$df)
  i <- c(1, 1, 2)
  j <- c(2, 3, 3)
  df <- (v[i] + v[j])^2 / (v[i]^2 / nu[i] + v[j]^2 / nu[j])
  stat <- (a$log_estimate[i] - a$log_estimate[j]) / sqrt(v[i] + v[j])
  expect_equal(all$df, df)
  expect_equal(all$statistic, stat)
  expect_equal(all$p_value, 2 * pt(-abs(stat), df))
  # The interval excludes zero exactly when the test rejects.
  expect_equal(all$difference, a$estimate[i] - a$estimate[j])
  for (p in all$p_value) {
    for (al in p * c(0.999, 1.001)) {
      f$settings$control$alpha_aapc <- al
      z <- cmp(aapc_pairs = "all")
      expect_equal(z$significant, z$lower > 0 | z$upper < 0)
      expect_true(all(z$lower < z$difference & z$difference < z$upper))
    }
  }
  f$settings$control$alpha_aapc <- 0.05
  # Close to the delta method interval in percentage points.
  se <- 100 * sqrt(exp(2 * a$log_estimate[i]) * v[i] +
                     exp(2 * a$log_estimate[j]) * v[j])
  expect_equal(all$se, se)
  half <- qt(0.975, df) * se
  expect_equal((all$upper - all$lower) / 2, half, tolerance = 0.01)
  # Pairs whose test does not reject are left out by default; the option
  # does not change the tests themselves.
  r <- jp_compare(f, n_perm = 19, alpha = 0.01)
  expect_null(attr(r, "aapc"))
  expect_equal(jp_compare(f, n_perm = 19, alpha = 0.01,
                          aapc_pairs = "all")$p_value, r$p_value)

  nci <- cmp(aapc_pairs = "all", aapc_variance = "nci")
  expect_equal(nci$difference, all$difference)
  expect_true(all(nci$df == Inf))
  b <- apc(f)
  se <- with(model_estimates(f), se[grepl("^Slope [12]$", parameter)])
  w <- (b$end - b$start) / 19
  vn <- tapply((w * se)^2, b$g, sum) * exp(2 * a$log_estimate)
  expect_equal(nci$upper - nci$difference,
               as.vector(qnorm(0.975) * 100 * sqrt(vn[i] + vn[j])))
  expect_equal(nci$se, as.vector(100 * sqrt(vn[i] + vn[j])))
  expect_equal(nci$difference / nci$se, nci$statistic)
  td <- joinpoint:::tidy.jp_comparison(
    jp_compare(f, n_perm = 19, aapc_pairs = "all"), what = "aapc")
  expect_equal(td$std.error, all$se)
  # The setting of the fit is the default.
  f$settings$control$aapc_variance <- "nci"
  expect_equal(cmp(aapc_pairs = "all"), nci)
})

test_that("AAPCs of two constant series are equal", {
  d <- data.frame(x = rep(1:12, 2), g = rep(c("A", "B"), each = 12),
                  y = rep(c(3, 7), each = 12))
  f <- joinpoint(d, x, y, by = "g", kmax = 0, ci_method = "parametric")
  a <- attr(jp_compare(f, n_perm = 19, aapc_pairs = "all"), "aapc")
  expect_equal(c(a$difference, a$statistic), c(0, 0))
  expect_false(a$significant)
})

test_that("AAPCs of likelihood fits use either variance", {
  set.seed(8)
  x <- 1:20
  d <- data.frame(x, pop = 1e5)
  d$n <- rpois(20, d$pop * exp(-5 + .04 * x - .09 * pmax(x - 10, 0)))
  f <- function(v) {
    joinpoint(d, x, count = n, population = pop, family = "poisson",
              kmin = 1, kmax = 1, control = jp_control(aapc_variance = v))
  }
  m <- f("nci")$fits[[1]]$models[["1"]]
  w <- c(m$tau - 1, 20 - m$tau) / 19
  mu <- sum(w * m$slopes)
  se <- c(sqrt(sum(w^2 * diag(m$vcov_slopes))),
          joinpoint:::jp_ends_se(m$vcov_ends, m$tau, 1, 20))
  for (i in 1:2) {
    a <- aapc(f(c("nci", "first-last")[i]))
    expect_equal(c(a$lower, a$upper),
                 100 * expm1(mu + c(-1, 1) * qnorm(.975) * se[i]))
  }
})

test_that("the resampled residuals end where each support rule says", {
  ends <- function(z, rule) joinpoint:::jp_eq_ends(sort(z), rule)
  # Quartiles 2 and 6, IQR 4.
  z <- c(3, 0, 5, 1, 8, 3, 7)
  expect_equal(unname(quantile(z, c(.25, .75))), c(2, 6))
  expect_equal(ends(z, "kim2022"), c(2 - 6, 6 + 6))
  expect_equal(ends(z, "kim2017"), c(0, 8) + c(-1, 1) * log(3 + log(7)) * 4)
  # An outlier on one side only moves the end point of that side.
  z[z == 8] <- 100
  expect_equal(ends(z, "kim2022"), c(-4, 100 + 2 / 7 * 4))
  expect_equal(ends(-z, "kim2022"), -rev(ends(z, "kim2022")))
  # A residual exactly on its end point counts as beyond it.
  expect_equal(ends(c(-4, 1, 3, 3, 5, 7, 8), "kim2022")[1], -4 - 2 / 7 * 4)
})

test_that("the support is finite and covers the residuals in edge cases", {
  cases <- list(
    zero = rep(0, 6), ties = c(0, 0, 0, 1, 1), iqr0 = c(-5, rep(0, 9), 3),
    two = c(-1, 1), three = c(-1, 0, 1), tiny = c(-1, 2, -1) * 1e-300
  )
  for (z in cases) {
    for (rule in c("kim2017", "kim2022")) {
      e <- joinpoint:::jp_eq_ends(sort(z), rule)
      expect_true(all(is.finite(e)))
      expect_true(e[1] <= min(z) && e[2] >= max(z))
      set.seed(1)
      expect_true(all(is.finite(joinpoint:::jp_eq_residuals(z, 20, rule))))
    }
  }
})

test_that("the resampled residuals average zero under an asymmetric support", {
  z <- c(-1, -.8, -.5, -.3, -.1, 0, .2, .4, 1.1, 9)
  for (rule in c("kim2017", "kim2022")) {
    set.seed(1)
    e <- joinpoint:::jp_eq_residuals(z, 20000, rule)
    expect_lt(abs(mean(e)), 4 * stats::sd(e) / sqrt(length(e)))
    ends <- joinpoint:::jp_eq_ends(z, rule)
    expect_lte(diff(range(e)), diff(ends) * (1 + 1e-12))
  }
})

test_that("the rule of Kim et al. (2017) gives the intervals of version 0.1.0", {
  # Computed with joinpoint 0.1.0, same data and default seeds.
  tb <- subset(us_mortality, cause == "Tuberculosis")
  f <- joinpoint(tb, year, rate, kmax = 3,
                 control = jp_control(eq_support = "kim2017"))
  expect_equal(apc(f)$lower, c(-3.9155496, -22.649226, -9.4666544, -5.3747585),
               tolerance = 1e-6)
  expect_equal(apc(f)$upper, c(-3.504438, -11.77432, -8.4095757, -3.3624933),
               tolerance = 1e-6)
  expect_equal(c(aapc(f)$lower, aapc(f)$upper), c(-6.2414974, -6.031732),
               tolerance = 1e-6)
})

test_that("the support rule is validated, recorded and assumed for old fits", {
  expect_equal(jp_control()$eq_support, "kim2017")
  expect_error(jp_control(eq_support = "iqr"), "should be one of")
  d <- data.frame(x = 1:15, y = 50 - 1:15 + sin(5 * (1:15)))
  fit <- function(ctl) joinpoint(d, x, y, kmax = 1, control = ctl)
  f <- fit(jp_control(n_resample = 99, eq_support = "kim2022"))
  expect_output(print(f), "empirical (kim2022 support)", fixed = TRUE)
  dir <- tempfile()
  on.exit(unlink(dir, recursive = TRUE))
  value <- function(f) {
    s <- utils::read.csv(grep("Run.Summary", jp_export(f, dir), value = TRUE))
    s$value[s$setting == "eq_support"]
  }
  expect_equal(value(f), "kim2022")
  # Settings and fits saved by version 0.1.0 have no support rule; that
  # version used the one of Kim et al. (2017).
  ctl <- jp_control(n_resample = 99)
  ctl$eq_support <- NULL
  g <- fit(ctl)
  h <- fit(jp_control(n_resample = 99, eq_support = "kim2017"))
  expect_equal(apc(g), apc(h))
  g$settings$control$eq_support <- NULL
  expect_output(print(g), "kim2017 support", fixed = TRUE)
  expect_equal(value(g), "kim2017")
  expect_equal(aapc(g, ranges = list(c(3, 12))), aapc(h, ranges = list(c(3, 12))))
})

test_that("each support rule keeps weighted and correlated trends unbiased", {
  x <- 1:12
  s <- rep(c(1, 8), each = 6)
  z <- qr.resid(qr(cbind(1, x) / s), c(9, rep(1, 11)))
  d <- data.frame(x, s, y = s * z)
  for (rule in c("kim2017", "kim2022")) {
    ctl <- jp_control(eq_support = rule)
    sl <- function(...) {
      f <- joinpoint(d, x, y, type = "other", log = FALSE, kmax = 0,
                     control = ctl, ...)
      drop(one(f)$models[[1]]$eq$slopes) - apc(f)$estimate
    }
    for (b in list(sl(se = s), sl(autocorrelation = .5))) {
      expect_lt(abs(mean(b)), 4 * stats::sd(b) / sqrt(length(b)))
    }
  }
})
