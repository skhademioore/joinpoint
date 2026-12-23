test_that("Poisson and binomial joinpoints are maximum likelihood fits", {
  set.seed(11)
  x <- 1:30
  pop <- rep(1e5, 30)
  eta <- log(50 / 1e5) + 0.03 * x - 0.08 * pmax(x - 15, 0) -
    0.03 * pmax(x - 23, 0)
  d <- data.frame(x, cnt = rpois(30, exp(eta) * pop), pop)
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmax = 2, method = "bic")
  best <- Inf
  for (a in 3:28) for (b in 3:28) if (b - a >= 3) {
    X <- cbind(1, x, pmax(x - a, 0), pmax(x - b, 0))
    dv <- glm.fit(X, d$cnt, offset = log(pop), family = poisson())$deviance
    if (dv < best) {
      best <- dv
      bt <- c(a, b)
    }
  }
  m2 <- f$fits[[1]]$models[["2"]]
  expect_equal(m2$tau, bt)
  expect_equal(m2$sse, best, tolerance = 1e-8)
  a <- apc(f)
  expect_true(all(a$lower < a$estimate & a$estimate < a$upper))

  p <- plogis(-2 + 0.05 * x - 0.1 * pmax(x - 18, 0))
  db <- data.frame(x, ev = rbinom(30, 500, p), n = 500)
  fb <- joinpoint(db, x, count = ev, population = n, family = "binomial",
                  kmax = 1, kmin = 1, method = "bic")
  # Brute force: the deviance of every admissible one-joinpoint logistic fit.
  devs <- vapply(3:28, function(a) {
    glm.fit(cbind(1, x, pmax(x - a, 0)), db$ev / db$n, weights = db$n,
            family = binomial())$deviance
  }, numeric(1))
  m1 <- fb$fits[[1]]$models[["1"]]
  expect_equal(m1$tau, (3:28)[which.min(devs)])
  expect_equal(m1$tau, 19)
  expect_equal(m1$sse, min(devs), tolerance = 1e-8)
  expect_match(names(jp_table(fb))[3], "odds")
  expect_s3_class(autoplot(fb), "ggplot")
  expect_error(joinpoint(db, x, count = ev, population = n,
                         family = "binomial", ci_method = "empirical"))
})

test_that("Monte Carlo likelihood ratio test selects the number of joinpoints", {
  set.seed(3)
  x <- 1:25
  d <- data.frame(x, cnt = rpois(25, exp(4 + 0.06 * x - 0.15 * pmax(x - 12, 0))),
                  pop = 1e5)
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmax = 2, method = "lrt", control = jp_control(n_perm = 99))
  tests <- model_selection(f)$tests
  expect_true(nrow(tests) >= 1)
  expect_equal(f$fits[[1]]$k_selected, 1)
})

test_that("continuous joinpoints improve on the grid", {
  set.seed(2)
  x <- 1:25
  y <- exp(2 + 0.04 * x - 0.09 * pmax(x - 12.4, 0) + rnorm(25, sd = 0.01))
  d <- data.frame(x, y)
  fc <- joinpoint(d, x, y, kmin = 1, kmax = 1, continuous = TRUE,
                  ci_method = "parametric")
  fg <- joinpoint(d, x, y, kmin = 1, kmax = 1, ci_method = "parametric",
                  control = jp_control(n_grid = 9))
  mc <- fc$fits[[1]]$models[["1"]]
  expect_lte(mc$sse, fg$fits[[1]]$models[["1"]]$sse)
  expect_equal(mc$tau, 12.4, tolerance = 0.2)
  expect_false(mc$tau %in% x)
})

test_that("covariates adjust the trend", {
  set.seed(5)
  t <- 1:72
  mo <- rep(1:12, 6)
  y <- exp(1 + 0.01 * t - 0.03 * pmax(t - 40, 0) +
             0.3 * sin(2 * pi * mo / 12) + rnorm(72, sd = 0.01))
  d <- data.frame(t, mo, y)
  f <- joinpoint(d, t, y, kmin = 1, kmax = 1, covariates = ~ factor(mo),
                 ci_method = "parametric")
  expect_equal(joinpoints(f)$estimate, 40)
  expect_equal(apc(f)$estimate, 100 * expm1(c(0.01, -0.02)), tolerance = 0.05)
  expect_gt(model_selection(f)$criteria$r_squared, 0.99)
})

test_that("the likelihood search finds the maximum where reweighting failed", {
  d <- data.frame(x = 1:15, pop = 100,
                  cnt = c(93, 4, 6, 49, 6, 23, 22, 9, 2, 11, 90, 4, 197, 3, 0))
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmin = 1, kmax = 1, method = "bic",
                 control = jp_control(tau_limits = "nci"))
  m <- f$fits[[1]]$models[["1"]]
  dev <- sapply(3:13, function(a) {
    glm.fit(cbind(1, d$x, pmax(d$x - a, 0)), d$cnt, offset = log(d$pop),
            family = poisson())$deviance
  })
  expect_equal(m$tau, 13)
  expect_equal(m$sse, min(dev), tolerance = 1e-8)
  # The joinpoint interval on the grid holds the candidates within the
  # chi-square cutoff of the profile deviance.
  j <- joinpoints(f)
  ok <- (3:13)[dev - min(dev) <= qchisq(0.95, 1)]
  expect_equal(c(j$lower, j$upper), range(ok))
})

test_that("likelihood fits without estimates withhold inference", {
  d <- data.frame(x = 1:20, ev = rep(c(0, 100), each = 10), n = 100)
  expect_warning(f <- joinpoint(d, x, count = ev, population = n,
                                family = "binomial", kmax = 0, method = "bic"),
                 "No maximum likelihood estimate")
  expect_true(all(is.na(model_estimates(f)$se)))
  expect_error(joinpoint(d, x, count = ev, population = n,
                         family = "binomial", method = "lrt",
                         overdispersion = TRUE), "overdispersion")
  expect_error(joinpoint(transform(d, y = 0.5), x, y, count = ev,
                         population = n, family = "binomial"), "no `y`")
  expect_error(joinpoint(transform(d, ev = ev + 0.5), x, count = ev,
                         population = n, family = "binomial"), "whole-number")
})

test_that("continuous joinpoints are the global least squares solution", {
  for (s in 1:5) {
    set.seed(s)
    x <- 1:20
    y <- 20 + 0.3 * x + 1.5 * pmax(x - 6.4, 0) - 2.2 * pmax(x - 13.7, 0) +
      rnorm(20)
    d <- data.frame(x, y)
    fc <- joinpoint(d, x, y, log = FALSE, kmin = 2, kmax = 2,
                    continuous = TRUE, method = "bic")
    fg <- joinpoint(d, x, y, log = FALSE, kmin = 2, kmax = 2, method = "bic",
                    ci_method = "parametric", control = jp_control(n_grid = 9))
    expect_lte(fc$fits[[1]]$models[["2"]]$sse,
               fg$fits[[1]]$models[["2"]]$sse + 1e-8)
  }
  y <- 1 + 0.5 * x + 2 * pmax(x - 10.4, 0)
  f <- joinpoint(data.frame(x, y), x, y, log = FALSE, kmin = 1, kmax = 1,
                 continuous = TRUE, method = "bic")
  expect_equal(unlist(joinpoints(f)[c("estimate", "lower", "upper")]),
               c(estimate = 10.4, lower = 10.4, upper = 10.4))
  expect_error(joinpoint(data.frame(x, y), x, y, log = FALSE,
                         continuous = TRUE, ci_method = "empirical"),
               "parametric intervals")
})

test_that("covariates enter predictions, residuals and degrees of freedom", {
  set.seed(5)
  d <- data.frame(x = 1:20, z = rnorm(20))
  d$y <- 1 + 0.2 * d$x + 1.5 * d$z + rnorm(20, sd = 0.1)
  f <- joinpoint(d, x, y, type = "other", log = FALSE, kmax = 0,
                 covariates = ~ z, ci_method = "parametric")
  l <- lm(y ~ x + z, d)
  expect_equal(fitted(f), unname(fitted(l)))
  expect_equal(residuals(f), unname(resid(l)))
  expect_equal(model_selection(f)$criteria$df, 17)
  est <- model_estimates(f)
  expect_equal(est$se[est$parameter == "z"],
               summary(l)$coefficients["z", 2])
  p <- predict(f, newdata = data.frame(x = 5, z = c(0, 1)))
  expect_equal(diff(p$fit), unname(coef(l)["z"]))
  expect_error(predict(f, newdata = data.frame(x = 5)), "z")
})

test_that("covariates named like the model's coefficients are refused", {
  set.seed(5)
  d <- data.frame(x = 1:20, slope = rnorm(20))
  d$y <- 1 + 0.2 * d$x + 1.5 * d$slope + rnorm(20, sd = 0.1)
  expect_error(joinpoint(d, x, y, type = "other", log = FALSE, kmax = 0,
                         covariates = ~ slope, ci_method = "parametric"),
               "rename slope")
  names(d)[2L] <- "delta1"
  expect_error(joinpoint(d, x, y, type = "other", log = FALSE, kmax = 1,
                         covariates = ~ delta1, ci_method = "parametric"),
               "rename delta1")
})

test_that("continuous joinpoints beat every admissible fine grid placement", {
  # Weighted two-joinpoint series on which a local refinement failed; `fine`
  # holds an admissible placement found on a grid of ten points per gap.
  cases <- readRDS(test_path("fixtures", "continuous_cases.rds"))
  for (d in cases) {
    cand <- joinpoint:::jp_candidates(d$x, 1)
    cons <- joinpoint:::jp_constraints(d$x, cand, closed = TRUE)
    cs <- joinpoint:::jp_continuous_search(d$x, d$y, d$S, cand, cons, 2)
    sse <- function(tau) joinpoint:::jp_fit_fixed(d$x, d$y, d$S, tau)$sse
    expect_lte(sse(cs$tau), sse(d$fine) + 1e-8)
  }
})

test_that("continuous joinpoint intervals end where the profile crosses the cutoff", {
  set.seed(4)
  x <- 1:20
  y <- 1 + 0.5 * x + 2 * pmax(x - 10.4, 0) + rnorm(20, sd = 0.3)
  f <- joinpoint(data.frame(x, y), x, y, log = FALSE, kmin = 1, kmax = 1,
                 continuous = TRUE, method = "bic")
  m <- f$fits[[1]]$models[["1"]]
  crit <- joinpoint:::jp_tau_crit(m, 0.05)
  ts <- seq(9, 12, by = 0.001)
  q <- sapply(ts, function(t) sum(resid(lm(y ~ x + pmax(x - t, 0)))^2))
  expect_equal(unlist(joinpoints(f)[c("lower", "upper")]),
               c(lower = min(ts[q <= crit]), upper = max(ts[q <= crit])),
               tolerance = 1e-3)
})

# Count series with a slope change at x = 12.
jp_counts <- function(x, b = -0.12, at = 12, level = 5, noise = 1) {
  data.frame(x, z = cos(x), pop = 1e5,
             cnt = round(exp(level + 0.05 * x + b * pmax(x - at, 0) +
                               noise * (0.1 * cos(x) + 0.05 * sin(3 * x)))))
}

test_that("likelihood standard errors allow for the estimated joinpoints", {
  # Joinpoints between observations: the block of the inverse information of
  # all parameters, d eta / d tau = -delta I(x > tau), by direct inversion.
  d <- jp_counts(1:24, at = 12.5)
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmin = 1, kmax = 1, method = "bic", covariates = ~ z,
                 jump = 5, control = jp_control(n_grid = 1, aapc_last = 5))
  m <- f$fits[[1]]$models[["1"]]
  expect_false(m$tau %in% d$x)
  de <- m$coef[["delta1"]]
  Z <- cbind(1, d$x, pmax(d$x - m$tau, 0), f$fits[[1]]$extra,
             -de * (d$x > m$tau))
  info <- solve(crossprod(Z * sqrt(m$W)))
  # Intercept 1, slope 1, intercept 2, slope 2, jump and covariate.
  A <- rbind(c(1, 0, 0, 0, 0, 0), c(0, 1, 0, 0, 0, 0),
             c(1, 0, -m$tau, 0, 0, -de), c(0, 1, 1, 0, 0, 0),
             c(0, 0, 0, 1, 0, 0), c(0, 0, 0, 0, 1, 0))
  V <- unname(vcov(f))
  ref <- A %*% info %*% t(A)
  # Every entry on its own scale, so that the intercepts do not hide the
  # covariances of the slopes.
  s <- sqrt(diag(ref))
  expect_lt(max(abs(V - ref) / outer(s, s)), 1e-6)
  expect_gt(abs(ref[2, 4]) / (s[2] * s[4]), 0.01)
  me <- model_estimates(f)
  expect_equal(me$se[me$parameter == "Slope 2 - Slope 1"], sqrt(info[3, 3]),
               tolerance = 1e-6)
  # The weights of the AAPC move with the joinpoint as well.
  g <- c(0, 1, (24 - m$tau) / 23, 0, 0, -de / 23)
  a <- aapc(f)
  z <- qnorm(0.975)
  se <- (log1p(a$upper / 100) - log1p(a$lower / 100)) / (2 * z)
  expect_equal(se[1], sqrt(drop(g %*% info %*% g)), tolerance = 1e-6)
  # A range inside one segment has the interval of its slope.
  expect_true(a$within_segment[2])
  expect_equal(se[2], me$se[me$parameter == "Slope 2"], tolerance = 1e-6)
})

test_that("likelihood and least squares standard errors agree for large counts", {
  # Both leave out the observation on the joinpoint and differ by their
  # dispersion only.
  for (k in 1:2) {
    d <- jp_counts(1:24, at = if (k == 1) 12 else 9, level = 16,
                   noise = 0.05)
    if (k == 2) d$cnt <- round(d$cnt * exp(0.2 * pmax(d$x - 16, 0)))
    fit <- function(...) {
      joinpoint(d, x, count = cnt, population = pop, kmin = k, kmax = k,
                method = "bic", ci_method = "parametric", ...)
    }
    fp <- fit(family = "poisson", overdispersion = TRUE)
    fl <- fit()
    expect_equal(joinpoints(fp)$estimate, joinpoints(fl)$estimate)
    expect_true(all(joinpoints(fp)$estimate %in% d$x))
    ratio <- diag(vcov(fp)) / diag(vcov(fl))
    expect_equal(unname(ratio / ratio[1]), rep(1, 2 * (k + 1)),
                 tolerance = 0.02)
    expect_equal(cov2cor(vcov(fp)), cov2cor(vcov(fl)), tolerance = 0.02)
  }
})

test_that("likelihood models without joinpoints keep the usual standard errors", {
  d <- jp_counts(1:15, b = 0)
  for (o in c(FALSE, TRUE)) {
    f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                   kmax = 0, method = "bic", overdispersion = o)
    phi <- model_selection(f)$criteria$dispersion
    # Normal with the dispersion fixed at 1, t when it is estimated.
    df <- if (o) 13 else Inf
    ref <- vcov(glm(cnt ~ x + offset(log(pop)), family = poisson(), data = d,
                    control = glm.control(epsilon = 1e-14)))
    expect_equal(unname(vcov(f)), unname(phi * ref), tolerance = 1e-6,
                 ignore_attr = TRUE)
    expect_equal(model_estimates(f)$df, c(df, df))
    a <- aapc(f)
    expect_equal(log1p(c(a$lower, a$upper) / 100),
                 coef(f)[["Slope 1"]] +
                   c(-1, 1) * qt(0.975, df) * sqrt(phi * ref[2, 2]),
                 tolerance = 1e-6)
  }
})

test_that("likelihood standard errors do not depend on a small slope change", {
  # The step -delta I(x > tau) vanishes with delta; the lines of the segments
  # keep their standard errors.
  d <- data.frame(x = 1:20, pop = 1e5, cnt = 1000)
  d$cnt[14] <- 1001
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmin = 1, kmax = 1, method = "bic")
  m <- f$fits[[1]]$models[["1"]]
  expect_lt(abs(m$coef[["delta1"]]), 1e-3)
  se <- vapply(split(d$x[d$x != m$tau], d$x[d$x != m$tau] > m$tau), function(u) {
    1 / sqrt(1000 * sum((u - mean(u))^2))
  }, numeric(1))
  expect_equal(m$se_slopes, unname(se), tolerance = 1e-3)
  expect_true(is.finite(aapc(f)$lower))
})

test_that("likelihood parameters without information have no standard error", {
  # One observation beyond the joinpoint does not determine a line.
  d <- jp_counts(1:12, b = 3, at = 11)
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmin = 1, kmax = 1, method = "bic",
                 control = jp_control(min_obs_end = 1,
                                      aapc_ranges = list(c(1, 9))))
  expect_equal(joinpoints(f)$estimate, 11)
  a <- apc(f)
  expect_true(is.finite(a$lower[1]) && is.na(a$lower[2]))
  expect_equal(is.na(aapc(f)$lower), c(TRUE, FALSE))
  expect_s3_class(jp_table(f), "data.frame")
  # A covariate that equals the line of the second segment away from the
  # joinpoint: the fit exists, the separate line of that segment does not.
  d <- jp_counts(1:15, at = 7)
  d$z <- pmax(d$x - 7, 0) + (d$x == 7)
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmin = 1, kmax = 1, method = "bic", covariates = ~ z)
  expect_equal(joinpoints(f)$estimate, 7)
  me <- model_estimates(f)
  expect_true(is.na(me$se[me$parameter == "Slope 2"]))
  expect_true(is.finite(me$se[me$parameter == "Slope 1"]))
  # No maximum likelihood estimate: nothing is reported, for any quantity.
  d <- data.frame(x = 1:12, n = 100, ev = rep(c(0, 100), each = 6))
  f <- suppressWarnings(joinpoint(d, x, count = ev, population = n,
                                  family = "binomial", kmin = 1, kmax = 1,
                                  method = "bic"))
  expect_true(all(is.na(vcov(f))))
  expect_true(is.na(aapc(f)$lower))
})

test_that("AAPC limits on a joinpoint belong to the segment inside the range", {
  d <- jp_counts(1:24)
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmin = 1, kmax = 1, method = "bic")
  tau <- joinpoints(f)$estimate
  a <- aapc(f, ranges = list(c(1, tau), c(tau, 24)))
  s <- apc(f)
  # Without common coefficients the segment lines are uncorrelated.
  expect_equal(cov2cor(vcov(f))["Slope 1", "Slope 2"], 0, tolerance = 1e-8)
  expect_equal(a$lower, s$lower)
  expect_equal(a$upper, s$upper)
  # Shifting x far from zero does not change the interval.
  far <- joinpoint(transform(d, x = x + 1e6), x, count = cnt, population = pop,
                   family = "poisson", kmin = 1, kmax = 1, method = "bic")
  expect_equal(aapc(far)[c("lower", "upper")], aapc(f)[c("lower", "upper")],
               tolerance = 1e-6)
})

test_that("an estimated dispersion gives the inference of quasi-likelihood", {
  # Noise well above Poisson variation, so that the dispersion exceeds 1.
  d <- data.frame(x = 1:14, pop = 1e5, cnt = round(
    exp(6 + 0.05 * (1:14) + 0.15 * sin(5 * (1:14)))))
  f <- joinpoint(d, x, count = cnt, population = pop, family = "poisson",
                 kmax = 0, method = "bic", overdispersion = TRUE)
  ref <- summary(glm(cnt ~ x + offset(log(pop / 1e5)), data = d,
                     family = quasipoisson(),
                     control = glm.control(epsilon = 1e-14)))
  expect_gt(ref$dispersion, 1)
  me <- model_estimates(f)
  expect_equal(unname(as.matrix(me[c("estimate", "se", "statistic", "p_value")])),
               unname(ref$coefficients), tolerance = 1e-6)
  expect_equal(me$df, rep(ref$df.residual, 2))
  expect_output(print(f), "conditional on the selected number of joinpoints\\.")
  # Not a Gaussian fit: no R squared.
  expect_true(is.na(model_selection(f)$criteria$r_squared))
})

test_that("all intervals use the degrees of freedom of the dispersion", {
  d <- jp_counts(1:24, noise = 3)
  fit <- function(...) {
    joinpoint(d, x, count = cnt, population = pop, family = "poisson",
              kmax = 2, method = "bic", covariates = ~ z, jump = 5,
              control = jp_control(aapc_last = 5, tau_limits = "nci"), ...)
  }
  fq <- fit(overdispersion = TRUE)
  f1 <- fit()
  # The dispersion is that of the largest model: 24 observations less
  # intercept, three slopes, two joinpoints, jump and covariate. Its degrees
  # of freedom serve every model.
  df <- 24 - 6 - 2
  ms <- fq$fits[[1]]$models
  big <- ms[["2"]]
  phi <- sum(big$wresid^2) / df
  expect_gt(phi, 1)
  for (k in 0:2) {
    m <- ms[[k + 1]]
    m1 <- f1$fits[[1]]$models[[k + 1]]
    expect_equal(m$mse, phi, tolerance = 1e-6)
    expect_equal(m$tau, m1$tau)
    me <- model_estimates(fq, model = k)
    expect_equal(me$df, rep(df, nrow(me)))
    expect_equal(me$se, sqrt(phi) * model_estimates(f1, model = k)$se,
                 tolerance = 1e-6)
    expect_equal(me$p_value, 2 * pt(-abs(me$statistic), df))
    # Slopes and average slopes, within a segment and across joinpoints.
    q <- qt(0.975, df)
    se <- me$se[startsWith(me$parameter, "Slope") & !grepl(" - ", me$parameter)]
    a <- apc(fq, model = k)
    expect_equal(log1p(a$upper / 100) - log1p(a$lower / 100), 2 * q * se,
                 tolerance = 1e-6)
    expect_equal(a$p_value, me$p_value[match(paste("Slope", a$segment),
                                             me$parameter)])
    a <- m$aapc
    expect_equal(log1p(a$upper / 100) - log1p(a$lower / 100), 2 * q * a$se_log,
                 tolerance = 1e-6)
    expect_equal(a$p_value, 2 * pt(-abs(a$statistic), df))
    j <- m$jump_table[1, ]
    expect_equal(j$p_value, 2 * pt(-abs(j$test_statistic), df))
    # The deviances of the jump are divided by the dispersion.
    expect_equal(j$test_statistic * sqrt(phi),
                 m1$jump_table$test_statistic[1], tolerance = 1e-6)
    # The joinpoint interval: F for an estimated, chi-square for a fixed
    # dispersion.
    if (k > 0) {
      x <- fq$fits[[1]]$candidates
      for (i in seq_len(k)) {
        dev <- m$profile[, i] - min(m$profile)
        expect_equal(unlist(m$joinpoints[i, c("lower", "upper")]),
                     range(x[dev <= phi * k * qf(0.95, k, df)]),
                     ignore_attr = TRUE)
        expect_equal(unlist(m1$joinpoints[i, c("lower", "upper")]),
                     range(x[dev <= qchisq(0.95, k)]), ignore_attr = TRUE)
      }
    }
  }
  expect_equal(model_estimates(f1)$df, rep(Inf, nrow(model_estimates(f1))))
})
