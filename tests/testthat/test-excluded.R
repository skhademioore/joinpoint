test_that("excluded observations are compared with the fit of the others", {
  set.seed(21)
  d <- data.frame(year = 2001:2024)
  d$rate <- exp(4 - 0.02 * (d$year - 2000) + rnorm(24, sd = 0.03))
  d$rate[20] <- 0.85 * d$rate[20]
  f <- joinpoint(d, year, rate, kmax = 0, exclude = c(2020, 2024))
  e <- jp_excluded(f)
  ref <- exp(predict(lm(log(rate) ~ year, d[-c(20, 24), ]), d[c(20, 24), ],
                     interval = "prediction"))
  expect_equal(unname(as.matrix(e[c("expected", "lower", "upper")])),
               unname(ref), tolerance = 1e-8)
  expect_equal(e$observed, d$rate[c(20, 24)])
  expect_equal(e$percent_difference,
               unname(100 * (d$rate[c(20, 24)] / ref[, 1] - 1)),
               tolerance = 1e-8)
  expect_identical(e$outside, c(TRUE, FALSE))
  expect_null(jp_excluded(joinpoint(d, year, rate, kmax = 0)))
  expect_error(jp_excluded(f, level = 2), "between 0 and 1")
  # Every other level and the largest model use the same trend.
  f <- joinpoint(d, year, rate, kmin = 1, kmax = 1, exclude = 2020,
                 ci_method = "parametric",
                 control = jp_control(n_resample = 500))
  e <- jp_excluded(f)
  expect_equal(e$expected, predict(f, data.frame(year = 2020))$fit)
  wide <- jp_excluded(f, level = 0.99)
  expect_true(wide$lower < e$lower && wide$upper > e$upper)
})

test_that("autocorrelated neighbors inform the expected value", {
  set.seed(22)
  d <- data.frame(x = 1:20)
  d$y <- 10 + 0.5 * d$x + as.numeric(arima.sim(list(ar = 0.6), 20))
  f <- joinpoint(d, x, y, type = "other", log = FALSE, kmax = 0,
                 exclude = 11, autocorrelation = 0.6)
  # Universal kriging, written with the joint covariance of all 20 values.
  C <- 0.6^abs(outer(1:20, 1:20, "-"))
  X <- cbind(1, 1:20)
  o <- -11
  Wi <- solve(C[o, o])
  M <- solve(t(X[o, ]) %*% Wi %*% X[o, ])
  b <- M %*% t(X[o, ]) %*% Wi %*% d$y[o]
  r <- d$y[o] - X[o, ] %*% b
  A <- C[11, o] %*% Wi
  g <- X[11, ] - A %*% X[o, ]
  s2 <- drop(t(r) %*% Wi %*% r) / 17
  se <- sqrt(s2 * drop(1 - A %*% C[o, 11] + g %*% M %*% t(g)))
  e <- jp_excluded(f)
  expect_equal(e$expected, drop(X[11, ] %*% b + A %*% r), tolerance = 1e-8)
  expect_equal(e$upper - e$expected, qt(0.975, 17) * se, tolerance = 1e-8)
})

test_that("counts, cohorts and unusable excluded values are handled", {
  set.seed(23)
  d <- expand.grid(year = 2005:2022, sex = c("Women", "Men"))
  d$pop <- 1e5
  d$n <- rpois(36, 300 * 0.98^(d$year - 2005))
  d$n[d$year == 2020] <- round(0.6 * d$n[d$year == 2020])
  f <- joinpoint(d, year, count = n, population = pop, by = "sex",
                 family = "poisson", kmax = 1, exclude = 2020)
  e <- jp_excluded(f)
  expect_equal(as.character(e$sex), c("Women", "Men"))
  expect_equal(e$count, d$n[d$year == 2020])
  expect_equal(e$expected_count, e$expected, tolerance = 1e-10)
  expect_equal(e$percent_difference, 100 * (e$count / e$expected_count - 1))
  expect_true(all(e$outside))
  # Limits: Poisson counts around a log normal mean.
  g <- glm(n ~ year, poisson, subset(d, sex == "Men" & year != 2020))
  p <- predict(g, data.frame(year = 2020), se.fit = TRUE)
  mu <- exp(p$fit + p$se.fit * qnorm(ppoints(4000, 0.5)))
  cdf <- vapply(0:600, function(k) mean(ppois(k, mu)), numeric(1))
  expect_equal(c(e$lower[2], e$upper[2]),
               c(sum(cdf < 0.025), sum(cdf < 0.975)), tolerance = 0.006)
  # A missing value has an expected value but no difference.
  d$n[d$year == 2020] <- NA
  f <- joinpoint(d, year, count = n, population = pop, by = "sex", kmax = 0,
                 exclude = 2020)
  e <- jp_excluded(f)
  expect_true(all(is.na(e$percent_difference)) && all(is.na(e$outside)))
  expect_true(all(is.finite(e$expected) & is.finite(e$lower)))
  # Missing covariates leave the expected value missing.
  d <- d[d$sex == "Men", ]
  d$n[16] <- 200
  d$z <- rep(0:1, 9)
  d$z[16] <- NA
  f <- joinpoint(d, year, count = n, population = pop, covariates = ~z,
                 kmax = 0, exclude = c(2010, 2020))
  e <- jp_excluded(f)
  expect_identical(is.na(e$expected), c(FALSE, TRUE))
  expect_identical(is.na(e$lower), c(FALSE, TRUE))
})

test_that("excluded years before a coding change are in the old coding", {
  set.seed(24)
  d <- data.frame(x = 1:20)
  d$y <- exp(3 + 0.02 * d$x + rnorm(20, sd = 0.02))
  old <- d
  old$y[1:10] <- old$y[1:10] / 0.8
  f <- joinpoint(old, x, y, kmax = 0, exclude = 5, jump = 10,
                 comparability_ratio = 0.8, cr_variance = 1e-12)
  g <- joinpoint(d, x, y, kmax = 0, exclude = 5)
  e <- jp_excluded(f)
  h <- jp_excluded(g)
  expect_equal(0.8 * e$expected, h$expected, tolerance = 1e-5)
  expect_equal(0.8 * e$lower, h$lower, tolerance = 1e-4)
  expect_equal(e$percent_difference, h$percent_difference, tolerance = 1e-3)
  # The uncertainty of the ratio is common to all old coding values, so it
  # does not widen the comparison of an old coding year with its neighbors.
  f <- joinpoint(old, x, y, kmax = 0, exclude = 5, jump = 10,
                 comparability_ratio = 0.8, cr_variance = 0.001)
  e2 <- jp_excluded(f)
  expect_lt(log(e2$upper / e2$lower), 1.3 * log(e$upper / e$lower))
})

# Best linear unbiased prediction of value e from the others, by generalized
# least squares with the joint covariance C of all values of y.
blup <- function(y, x, C, e, known) {
  o <- setdiff(seq_along(x), e)
  X <- cbind(1, x)
  Wi <- solve(C[o, o])
  M <- solve(t(X[o, ]) %*% Wi %*% X[o, ])
  b <- M %*% t(X[o, ]) %*% Wi %*% y[o]
  r <- y[o] - X[o, ] %*% b
  A <- C[e, o, drop = FALSE] %*% Wi
  G <- X[e, , drop = FALSE] - A %*% X[o, ]
  V <- C[e, e] - A %*% C[o, e] + G %*% M %*% t(G)
  df <- length(o) - 2
  s2 <- if (known) 1 else drop(t(r) %*% Wi %*% r) / df
  q <- if (known) qnorm(0.975) else qt(0.975, df)
  est <- drop(X[e, , drop = FALSE] %*% b + A %*% r)
  half <- q * sqrt(s2 * diag(V))
  cbind(est, est - half, est + half)
}
limits <- function(e) unname(as.matrix(e[c("expected", "lower", "upper")]))

test_that("a supplied covariance holds for the excluded observations", {
  set.seed(25)
  d <- data.frame(x = 1:14)
  C <- 0.7^abs(outer(1:14, 1:14, "-")) * outer(1:14, 1:14, function(i, j) {
    sqrt((1 + i %% 3) * (1 + j %% 3))
  })
  C[6, ] <- 2 * C[6, ]
  C[, 6] <- 2 * C[, 6]
  d$y <- 50 + d$x + drop(t(chol(C)) %*% rnorm(14))
  # The rows of the matrix follow the data, not the time.
  o <- sample(14)
  for (known in c(TRUE, FALSE)) {
    f <- joinpoint(d[o, ], x, y, vcov = C[o, o], log = FALSE, type = "other",
                   exclude = c(6, 14), kmax = 0, ci_method = "parametric",
                   known_variance = known)
    expect_equal(limits(jp_excluded(f)),
                 unname(blup(d$y, d$x, C, c(6, 14), known)), tolerance = 1e-8)
    # On the log scale the covariance is divided by the values, that of the
    # excluded observation by its trend value, also when it is missing.
    u <- d
    u$y[6] <- NA
    f <- joinpoint(u[o, ], x, y, vcov = C[o, o], exclude = 6, kmax = 0,
                   ci_method = "parametric", known_variance = known)
    v <- u$y
    v[6] <- predict(f)$fit[6]
    ref <- blup(log(v), d$x, C / outer(v, v), 6, known)
    expect_equal(limits(jp_excluded(f)), unname(exp(ref)), tolerance = 1e-8)
  }
  # A matrix without covariances is the same as standard errors.
  s <- c(rep(1, 6), 10)
  d <- data.frame(x = 1:7, y = c(2, 3, 2, 5, 4, 2, 10), s = s)
  fit <- function(...) {
    joinpoint(d, x, y, log = FALSE, type = "other", exclude = 7, kmax = 0,
              ci_method = "parametric", known_variance = TRUE, ...)
  }
  a <- jp_excluded(fit(vcov = diag(s^2)))
  expect_equal(a, jp_excluded(fit(se = s)), tolerance = 1e-8)
  expect_equal(c(a$lower, a$upper),
               3.6 + qnorm(c(0.025, 0.975)) * sqrt(100 + 1 / 6 + 3.5^2 / 17.5))
  # Without a variance in the matrix the neighbors give it.
  V <- diag(s^2)
  V[7, ] <- V[, 7] <- NA
  a <- jp_excluded(fit(vcov = V))
  expect_equal(a$upper - a$expected,
               qnorm(0.975) * sqrt(1 + 1 / 6 + 3.5^2 / 17.5))
})

test_that("standard errors of excluded observations are used without a value", {
  d <- data.frame(x = 1:7, y = c(10, 12, 10, 11, 10, 12, NA),
                  s = c(rep(1, 6), 10))
  f <- joinpoint(d, x, y, se = s, exclude = 7, kmax = 0,
                 ci_method = "parametric", known_variance = TRUE)
  p <- as.data.frame(jp_project(f, newdata = d[7, ]))
  e <- jp_excluded(f)
  expect_equal(limits(e), unname(as.matrix(p[c("estimate", "lower",
                                               "upper")])))
  u <- d[1:6, ]
  g <- lm(log(y) ~ x, u, weights = (u$y / u$s)^2)
  X <- cbind(1, u$x)
  M <- solve(t(X) %*% (X * (u$y / u$s)^2))
  mu <- unname(predict(g, d[7, ]))
  se <- sqrt((10 / exp(mu))^2 + drop(c(1, 7) %*% M %*% c(1, 7)))
  expect_equal(c(e$lower, e$upper), exp(mu + qnorm(c(0.025, 0.975)) * se))
  # A rate without cases has the standard error zero: the neighbors count.
  d$y[7] <- d$s[7] <- 0
  f <- joinpoint(d, x, y, se = s, exclude = 7, kmax = 0,
                 ci_method = "parametric", known_variance = TRUE)
  v <- mean((1 / d$y[4:6])^2) + drop(c(1, 7) %*% M %*% c(1, 7))
  expect_equal(limits(jp_excluded(f))[2:3],
               exp(mu + qnorm(c(0.025, 0.975)) * sqrt(v)))
  # In the old coding the standard error belongs to the old values.
  set.seed(26)
  d <- data.frame(x = 1:20, s = 0.5)
  d$y <- exp(3 + 0.02 * d$x + rnorm(20, sd = 0.02))
  old <- d
  old[1:10, c("y", "s")] <- old[1:10, c("y", "s")] / 0.8
  a <- jp_excluded(joinpoint(d, x, y, se = s, kmax = 0, exclude = 5,
                             ci_method = "parametric"))
  b <- jp_excluded(joinpoint(old, x, y, se = s, kmax = 0, exclude = 5,
                             ci_method = "parametric", jump = 10,
                             comparability_ratio = 0.8, cr_variance = 0))
  expect_equal(0.8 * limits(b), limits(a), tolerance = 1e-6)
})

test_that("a zero count of an excluded observation stays zero", {
  d <- data.frame(x = 1:9, y = c(1, 2, 4, 3, 4, 2, 1, 3, 0), n = 100)
  fits <- list(
    joinpoint(d, x, count = y, population = n, rate_per = 100,
              variance = "poisson", exclude = 9, kmax = 0,
              ci_method = "parametric"),
    joinpoint(transform(d, r = y), x, r, count = y, type = "crude_rate",
              rate_per = 100, variance = "poisson", exclude = 9, kmax = 0,
              ci_method = "parametric"),
    joinpoint(d, x, y, type = "count", variance = "poisson", exclude = 9,
              kmax = 0, ci_method = "parametric"),
    joinpoint(d, x, y, type = "count", exclude = 9, kmax = 0,
              ci_method = "parametric")
  )
  for (f in fits) {
    e <- jp_excluded(f)
    expect_identical(e$observed, 0)
    expect_equal(e$percent_difference, -100)
    expect_true(is.finite(e$lower) && is.finite(e$upper))
    a <- as.data.frame(f)
    expect_identical(a$observed[9], 0)
    expect_false(any(a$zero_count))
    expect_silent(ggplot2::ggplot_build(autoplot(f)))
  }
})

test_that("each series has its part of a supplied covariance", {
  set.seed(27)
  d <- data.frame(g = rep(c("b", "a"), each = 12), x = rep(1:12, 2))
  d$y <- 60 + d$x + rnorm(24)
  R <- function(rho) rho^abs(outer(1:12, 1:12, "-"))
  C <- rbind(cbind(4 * R(0.6), 0 * R(0)), cbind(0 * R(0), R(0.3)))
  C[5, ] <- 3 * C[5, ]
  C[, 5] <- 3 * C[, 5]
  fit <- function(i, ...) {
    joinpoint(d[i, ], x, y, vcov = C[i, i], exclude = 5, kmax = 0,
              ci_method = "parametric", known_variance = TRUE, ...)
  }
  e <- jp_excluded(fit(sample(24), by = "g"))
  for (h in c("a", "b")) {
    one <- jp_excluded(fit(which(d$g == h)))
    expect_equal(limits(e[e$g == h, ]), limits(one), tolerance = 1e-8)
  }
})

test_that("a shared comparability ratio adds to the supplied errors", {
  set.seed(28)
  n <- 20
  x <- seq_len(n)
  se <- 0.4 + 0.1 * x %% 4
  V <- outer(se, se) * 0.5^abs(outer(x, x, "-"))
  ratio <- 0.8
  old <- as.numeric(x <= 10)
  v <- 0.001 / ratio^2
  y <- (30 + 0.6 * x + drop(t(chol(V)) %*% rnorm(n))) / ratio^old
  d <- data.frame(x, y, se)
  # One old and one new coding year inside the series, and the last year.
  e <- c(5, 15, 20)
  o <- x[-e]
  z <- log(y * ratio^old)
  X <- cbind(1, x)
  gls <- function(C) {
    W <- solve(C[o, o])
    b <- solve(t(X[o, ]) %*% W %*% X[o, ], t(X[o, ]) %*% W %*% z[o])
    r <- z[o] - X[o, ] %*% b
    list(b = b, rss = drop(t(r) %*% W %*% r))
  }
  direct <- function(V) {
    # s makes the residual sum of squares equal to its degrees of freedom.
    # The excluded values enter the covariance by their expected values.
    w <- y
    C <- function(s) s * V / outer(w, w) + v * tcrossprod(old)
    s <- exp(uniroot(function(l) gls(C(exp(l)))$rss - (length(o) - 2),
                     c(-6, 6), tol = 1e-12)$root)
    w[e] <- exp(drop(X[e, ] %*% gls(C(s))$b)) / ratio^old[e]
    ref <- blup(z, x, C(s), e, known = TRUE)
    half <- (ref[, 3] - ref[, 1]) * qt(0.975, length(o) - 2) / qnorm(0.975)
    unname(exp(cbind(ref[, 1], ref[, 1] - half, ref[, 1] + half)) /
             ratio^old[e])
  }
  fit <- function(...) {
    jp_excluded(joinpoint(d, x, y, exclude = e, kmax = 0, jump = 10,
                          comparability_ratio = ratio, cr_variance = 0.001,
                          cr_covariance = "shared", ci_method = "parametric",
                          ...))
  }
  expect_equal(limits(fit(se = se)), direct(diag(se^2)), tolerance = 1e-6)
  expect_equal(limits(fit(vcov = V)), direct(V), tolerance = 1e-6)
  expect_equal(limits(fit(vcov = diag(se^2))), direct(diag(se^2)),
               tolerance = 1e-6)
  # With both, the matrix is used, as in the fit.
  expect_equal(limits(fit(se = se, vcov = V)), direct(V), tolerance = 1e-6)
})

test_that("projections keep the scale of a shared ratio covariance", {
  set.seed(29)
  d <- data.frame(x = 1:20, s = 0.5)
  d$y <- exp(3 + 0.02 * d$x + rnorm(20, sd = 0.02))
  d[1:10, c("y", "s")] <- d[1:10, c("y", "s")] / 0.8
  fit <- function(...) {
    joinpoint(d, x, y, kmax = 0, jump = 10, comparability_ratio = 0.8,
              cr_variance = 0.001, ci_method = "parametric", ...)
  }
  a <- jp_project(fit(se = s))
  b <- jp_project(fit(vcov = diag(d$s^2)))
  expect_equal(b[c("estimate", "lower", "upper")],
               a[c("estimate", "lower", "upper")], tolerance = 1e-8)
})
