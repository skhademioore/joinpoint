limits <- function(p) unname(as.matrix(as.data.frame(p)[c("estimate", "lower", "upper")]))

line_data <- function(n = 15) {
  set.seed(11)
  d <- data.frame(x = seq_len(n), z = rep_len(c(0, 1, 1), n))
  d$se <- seq(0.02, 0.08, length.out = n)
  d$y <- exp(1 + 0.03 * d$x + 0.1 * d$z + rnorm(n) * d$se)
  d
}

bend_data <- function(n = 24, change = -0.1) {
  set.seed(12)
  x <- 2000 + seq_len(n)
  data.frame(x = x, y = exp(3 + 0.04 * (x - 2000) +
                              change * pmax(x - 2000 - n / 2, 0) +
                              rnorm(n, sd = 0.03)))
}

test_that("without joinpoints the interval is that of a regression line", {
  d <- line_data()
  nd <- data.frame(x = 16:19, z = c(1, 0, 1, 1), se = c(0.1, 0.1, 0.2, 0.3))
  f <- joinpoint(d, x, y, kmax = 0)
  ref <- exp(predict(lm(log(y) ~ x, d), nd, interval = "prediction"))
  expect_equal(limits(jp_project(f, 4)), unname(ref), tolerance = 1e-10)
  ref <- exp(predict(lm(log(y) ~ x, d), nd, interval = "prediction",
                     level = 0.8))
  expect_equal(limits(jp_project(f, 4, level = 0.8)), unname(ref),
               tolerance = 1e-10)

  # Covariates and the linear scale.
  f <- joinpoint(d, x, y, kmax = 0, covariates = ~z, log = FALSE)
  ref <- predict(lm(y ~ x + z, d), nd, interval = "prediction")
  expect_equal(limits(jp_project(f, newdata = nd)), unname(ref),
               tolerance = 1e-10)
  expect_error(jp_project(f), "future values")

  # Standard errors: weights relative to the squared response.
  f <- joinpoint(d, x, y, se = se, kmax = 0)
  l <- lm(log(y) ~ x, d, weights = (y / se)^2)
  mu <- exp(predict(l, nd))
  ref <- exp(predict(l, nd, interval = "prediction",
                     weights = (mu / nd$se)^2))
  expect_equal(limits(jp_project(f, newdata = nd)), unname(ref),
               tolerance = 1e-10)
})

test_that("autocorrelated errors carry over to the projection", {
  d <- line_data()
  rho <- 0.6
  f <- joinpoint(d, x, y, kmax = 0, autocorrelation = rho)
  # Joint normal distribution of the observations and the new values, with a
  # flat prior for the line (Goldberger 1962).
  X <- cbind(1, 1:18)
  C <- rho^abs(outer(1:18, 1:18, "-"))
  o <- 1:15
  Wi <- solve(C[o, o])
  M <- solve(t(X[o, ]) %*% Wi %*% X[o, ])
  b <- M %*% t(X[o, ]) %*% Wi %*% log(d$y)
  e <- log(d$y) - X[o, ] %*% b
  s2 <- drop(t(e) %*% Wi %*% e) / 13
  A <- C[-o, o] %*% Wi
  G <- X[-o, ] - A %*% X[o, ]
  se <- sqrt(s2 * (diag(C[-o, -o] - A %*% C[o, -o]) + diag(G %*% M %*% t(G))))
  est <- drop(X[-o, ] %*% b + A %*% e)
  ref <- exp(cbind(est, est - qt(0.975, 13) * se, est + qt(0.975, 13) * se))
  p <- jp_project(f)
  expect_equal(limits(p), unname(ref), tolerance = 1e-8)
  trend <- predict(f, data.frame(x = 16:18))$fit
  expect_equal(log(p$estimate / trend), rho^(1:3) * e[15], tolerance = 1e-8)
})

test_that("joinpoints found by the grid search give simulated intervals", {
  d <- bend_data()
  f <- joinpoint(d, x, y, kmin = 1, kmax = 1, ci_method = "parametric",
                 control = jp_control(n_resample = 2000))
  p <- jp_project(f)
  expect_identical(p, jp_project(f))
  expect_identical(attr(p, "how"), "simulation")
  expect_equal(p$x, 2025:2027)
  expect_equal(p$horizon, 1:3)
  expect_equal(p$estimate, predict(f, data.frame(x = 2025:2027))$fit,
               tolerance = 1e-10)
  expect_true(all(p$lower < p$estimate & p$estimate < p$upper))
  expect_true(all(diff(log(p$upper / p$lower)) > 0))
  # A joinpoint that is always found again: close to a line fitted to the
  # last segment with the residual variance of the whole series.
  d <- bend_data(change = -1)
  f <- joinpoint(d, x, y, kmin = 1, kmax = 1, ci_method = "parametric",
                 control = jp_control(n_resample = 20000))
  m <- f$fits[[1]]$models[["1"]]
  expect_equal(m$tau, 2012)
  X <- cbind(1, d$x - 2012, pmax(d$x - 2012, 0))
  x0 <- cbind(1, 1:3 + 12, 1:3 + 12)
  se <- sqrt(m$mse * (1 + rowSums((x0 %*% solve(crossprod(X))) * x0)))
  p <- jp_project(f)
  expect_equal(log(p$upper / p$lower), 2 * qt(0.975, 20) * se,
               tolerance = 0.06)
  # Both engines search the same models.
  g <- joinpoint(d, x, y, kmin = 1, kmax = 1, ci_method = "parametric",
                 control = jp_control(n_resample = 100, engine = "R"))
  f <- joinpoint(d, x, y, kmin = 1, kmax = 1, ci_method = "parametric",
                 control = jp_control(n_resample = 100))
  expect_equal(limits(jp_project(g)), limits(jp_project(f)), tolerance = 1e-8)
  local_mocked_bindings(jp_grid_cpp = function(...) stop("compiled search"),
                        .package = "joinpoint")
  expect_equal(nrow(jp_project(g)), 3)
})

test_that("the average trend continues from the last fitted value", {
  f <- joinpoint(bend_data(), x, y, kmin = 1, kmax = 1,
                 ci_method = "parametric",
                 control = jp_control(aapc_last = 15, n_resample = 200))
  p <- jp_project(f, trend = "average", last = 15)
  a <- aapc(f)$estimate[2]
  end <- predict(f, data.frame(x = 2024))$fit
  expect_equal(p$estimate, end * (1 + a / 100)^(1:3), tolerance = 1e-10)
  expect_warning(jp_project(f, trend = "average", last = 40), "full range")
  # Without joinpoints both trends are the same line.
  f <- joinpoint(bend_data(), x, y, kmax = 0)
  expect_equal(limits(jp_project(f, trend = "average")),
               limits(jp_project(f)), tolerance = 1e-8)
})

test_that("counts are projected for a future population", {
  set.seed(5)
  d <- data.frame(year = 2001:2020, pop = 50000)
  d$n <- rpois(20, 25 * 0.97^(1:20))
  nd <- data.frame(year = 2021:2023, pop = 80000)
  f <- joinpoint(d, year, count = n, population = pop, family = "poisson",
                 kmax = 0)
  p <- jp_project(f, newdata = nd)
  g <- glm(n ~ I(year - 2010) + offset(log(pop)), poisson, d)
  pr <- predict(g, nd, se.fit = TRUE)
  expect_equal(p$count, unname(exp(pr$fit)), tolerance = 1e-6)
  expect_equal(p$estimate, p$count / 0.8, tolerance = 1e-10)
  sim <- rpois(2e5, exp(rnorm(2e5, pr$fit[3], pr$se.fit[3])))
  expect_lte(abs(p$count_lower[3] - quantile(sim, 0.025)), 1)
  expect_lte(abs(p$count_upper[3] - quantile(sim, 0.975)), 1)
  # Without a future population there is a rate but no count.
  q <- jp_project(f)
  expect_true(all(is.na(q$count)) && all(is.na(q$population)))
  expect_equal(q$estimate, p$estimate, tolerance = 1e-10)
  expect_gt(q$upper[1] - q$lower[1], p$upper[1] - p$lower[1])

  # Least squares: the variance of a new rate follows its expected count.
  f <- joinpoint(d, year, count = n, population = pop, kmax = 0)
  p <- jp_project(f, newdata = nd)
  l <- lm(log(n / pop) ~ year, d, weights = n)
  ref <- predict(l, nd, interval = "prediction",
                 weights = 80000 * exp(predict(l, nd)))
  expect_equal(limits(p), unname(1e5 * exp(ref)), tolerance = 1e-8)
  expect_equal(p$count_upper, 0.8 * p$upper)
})

test_that("limits of new counts match their distributions", {
  lim <- joinpoint:::jp_count_limits
  expect_equal(lim("poisson", log(20), 0, Inf, 1, 1, 0.95),
               qpois(c(0.025, 0.975), 20))
  expect_equal(lim("poisson", log(20), 0, Inf, 1, 3, 0.95),
               qnbinom(c(0.025, 0.975), size = 10, mu = 20))
  expect_equal(lim("binomial", qlogis(0.3), 0, Inf, 50, 1, 0.9),
               qbinom(c(0.05, 0.95), 50, 0.3))
  # Overdispersed binomial: the normal approximation of a large count.
  b <- lim("binomial", qlogis(0.3), 0, Inf, 1e5, 4, 0.95)
  expect_equal(b, 3e4 + c(-1, 1) * 1.96 * sqrt(4 * 1e5 * 0.21),
               tolerance = 0.001)
  expect_true(all(is.na(lim("poisson", 1, NA, Inf, 1, 1, 0.95))))
})

test_that("cohorts, exclusions and coding changes are respected", {
  d <- rbind(cbind(g = "a", bend_data()), cbind(g = "b", bend_data(20)))
  f <- joinpoint(d, x, y, by = "g", kmax = 1, ci_method = "parametric",
                 control = jp_control(n_resample = 100))
  p <- jp_project(f, h = 2)
  expect_equal(p$g, c("a", "a", "b", "b"))
  expect_equal(p$x, c(2025, 2026, 2021, 2022))
  expect_warning(
    q <- jp_project(f, newdata = data.frame(g = c("b", "z"), x = 2022)),
    "match no fitted cohort"
  )
  expect_equal(limits(q), limits(p)[4, , drop = FALSE], tolerance = 0.05)
  expect_equal(q$horizon, 2)

  # An excluded last year is projected, not used.
  d <- bend_data()
  d$y[24] <- 1
  f <- joinpoint(d, x, y, kmax = 0, exclude = 2024)
  expect_equal(limits(jp_project(f)),
               limits(jp_project(joinpoint(d[-24, ], x, y, kmax = 0))))
  expect_equal(jp_project(f)$x, 2024:2026)

  # Projections are in the new coding.
  d <- bend_data(change = 0)
  d$y[1:10] <- 2 * d$y[1:10]
  f <- joinpoint(d, x, y, kmax = 0, jump = 2010)
  l <- lm(log(y) ~ x + I(x > 2010), d)
  ref <- exp(predict(l, data.frame(x = 2025:2027), interval = "prediction"))
  expect_equal(limits(jp_project(f)), unname(ref), tolerance = 1e-8)
  # A known ratio with a negligible variance is the fit to adjusted values.
  f <- joinpoint(d, x, y, kmax = 0, jump = 2010, comparability_ratio = 0.5,
                 cr_variance = 1e-12)
  d$y[1:10] <- d$y[1:10] / 2
  expect_equal(limits(jp_project(f)),
               limits(jp_project(joinpoint(d, x, y, kmax = 0))),
               tolerance = 1e-4)
})

test_that("autocorrelation follows the elapsed time to a new observation", {
  set.seed(12)
  d <- data.frame(x = c(1:8, 10, 11, 13:18))
  d$y <- 5 + 0.2 * d$x + rnorm(16)
  x0 <- c(19, 21)
  ref <- function(lag, l0) {
    R <- 0.5^lag
    X <- cbind(1, d$x)
    M <- solve(t(X) %*% solve(R, X))
    b <- M %*% t(X) %*% solve(R, d$y)
    r <- d$y - X %*% b
    A <- 0.5^l0 %*% solve(R)
    g <- cbind(1, x0) - A %*% X
    s2 <- drop(t(r) %*% solve(R, r)) / 14
    se <- sqrt(s2 * (1 - rowSums(A * 0.5^l0) + rowSums((g %*% M) * g)))
    est <- drop(cbind(1, x0) %*% b + A %*% r)
    unname(cbind(est, est - qt(0.975, 14) * se, est + qt(0.975, 14) * se))
  }
  f <- joinpoint(d, x, y, type = "other", log = FALSE, kmax = 0,
                 autocorrelation = 0.5)
  p <- jp_project(f, newdata = data.frame(x = x0))
  expect_equal(limits(p), ref(abs(outer(d$x, d$x, "-")),
                              abs(outer(x0, d$x, "-"))), tolerance = 1e-7)
  # The "nci" estimate counts observations instead.
  f$settings$autocorrelation <- "nci"
  lag <- joinpoint:::jp_new_lag(f$fits[[1]], f$settings, x0)
  expect_equal(lag[, 16:14], rbind(1:3, 3:5))
  # A negative correlation has no value at a fraction of the spacing.
  f <- joinpoint(data.frame(x = 1:16, y = d$y), x, y, type = "other",
                 log = FALSE, kmax = 0, autocorrelation = -0.3)
  expect_error(jp_project(f, newdata = data.frame(x = 17.5)), "whole multiples")
})

test_that("an estimated dispersion brings t quantiles", {
  set.seed(13)
  d <- data.frame(x = 1:10, pop = 1e6)
  d$n <- rnbinom(10, mu = 2000, size = 200)
  f <- joinpoint(d, x, count = n, population = pop, family = "poisson",
                 overdispersion = TRUE, kmax = 0)
  m <- f$fits[[1]]$models[[1]]
  expect_equal(m$df, 8)
  p <- jp_project(f, newdata = data.frame(x = 11, pop = 1e6))
  g <- glm(n ~ x, quasipoisson, d)
  q <- predict(g, data.frame(x = 11), se.fit = TRUE)
  phi <- summary(g)$dispersion
  # Negative binomial counts around a mean with t distributed log.
  mu <- exp(q$fit + q$se.fit * qt(ppoints(4000, 0.5), 8))
  cdf <- function(k) mean(pnbinom(k, size = mu / (phi - 1), mu = mu))
  expect_equal(cdf(p$count_upper), 0.975, tolerance = 0.002)
  expect_equal(cdf(p$count_lower), 0.025, tolerance = 0.05)
})

test_that("known sampling variances are not estimated again", {
  d <- line_data()
  d$se <- 0.08 * d$y
  nd <- data.frame(x = 16:18, se = 0.1)
  ref <- function(q) {
    X <- cbind(1, d$x)
    w <- (d$y / d$se)^2
    M <- solve(crossprod(X, w * X))
    x0 <- cbind(1, nd$x)
    est <- drop(x0 %*% M %*% crossprod(X, w * log(d$y)))
    half <- q * sqrt((nd$se / exp(est))^2 + rowSums((x0 %*% M) * x0))
    unname(exp(cbind(est, est - half, est + half)))
  }
  f <- joinpoint(d, x, y, se = se, kmax = 0, known_variance = TRUE)
  expect_equal(limits(jp_project(f, newdata = nd)), ref(qnorm(0.975)),
               tolerance = 1e-8)
  f <- joinpoint(d, x, y, se = se, kmax = 0, known_variance = TRUE,
                 variance_df = 10)
  expect_equal(limits(jp_project(f, newdata = nd)), ref(qt(0.975, 10)),
               tolerance = 1e-8)
  # With a joinpoint, simulated as well.
  f <- joinpoint(d, x, y, se = se, kmin = 1, kmax = 1, known_variance = TRUE,
                 control = jp_control(n_resample = 200))
  expect_true(all(is.finite(limits(jp_project(f, newdata = nd)))))
})

test_that("invalid and distant projections are reported", {
  f <- joinpoint(bend_data(), x, y, kmax = 0)
  expect_silent(jp_project(f, 5))
  expect_warning(jp_project(f, 6), "more than 5")
  expect_error(jp_project(f, 0), "positive whole")
  expect_error(jp_project(f, level = 95), "between 0 and 1")
  expect_error(jp_project(f, newdata = data.frame(x = 2020)), "after the last")
  expect_error(jp_project(f, newdata = data.frame(year = 2030)),
               "needs the columns x")
  # A linear trend of a rate stops at zero.
  d <- data.frame(x = 1:10, y = 10 - 0.95 * (1:10) + c(0.1, -0.1))
  p <- jp_project(joinpoint(d, x, y, log = FALSE, kmax = 0))
  expect_equal(p$estimate[3], 0)
  expect_true(all(p$lower >= 0) && p$upper[3] >= 0)
})

test_that("projections are printed, tabulated, exported and drawn", {
  d <- rbind(cbind(g = "a", bend_data()), cbind(g = "b", bend_data(20)))
  f <- joinpoint(d, x, y, by = "g", kmax = 1, ci_method = "parametric",
                 control = jp_control(n_resample = 100))
  p <- jp_project(f)
  expect_output(print(p), "last segment with 95% prediction")
  expect_output(print(jp_project(f, trend = "average")), "AAPC of the last 10")
  tab <- jp_table(p)
  expect_equal(names(tab), c("g", "Period", "Projected (95% PI)"))
  expect_equal(nrow(tab), 6)
  dir <- tempfile("projection")
  jp_export(f, dir, projection = p)
  expect_message(jp_export(f, dir, layout = "nci", projection = p),
                 "projections")
  back <- utils::read.csv(file.path(dir, "joinpoint.Projection.txt"))
  expect_equal(back$estimate, p$estimate)
  unlink(dir, recursive = TRUE)
  for (g in list(autoplot(p), autoplot(p, layout = "overlay", log_y = TRUE),
                 autoplot(p, cohorts = 2))) {
    b <- expect_silent(ggplot2::ggplot_build(g))
    expect_match(g$labels$caption, "Dashed: projection")
    ribbon <- which(vapply(g$layers, function(l) {
      inherits(l$geom, "GeomRibbon")
    }, logical(1)))
    expect_true(2021 %in% b$data[[utils::tail(ribbon, 1)]]$x)
  }
  expect_s3_class(autoplot(p[1:2, ]), "ggplot")
  bare <- p[, c("x", "estimate")]
  expect_output(print(bare), "estimate")
  expect_error(autoplot(bare), "no longer holds")
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("gdtools")
  expect_s3_class(jp_interactive(p), "girafe")
})

test_that("projections share the labels and colors of the fitted part", {
  d <- rbind(cbind(g = "a", bend_data()), cbind(g = "b", bend_data(20)))
  f <- joinpoint(d, x, y, by = "g", kmax = 0, ci_method = "parametric")
  p <- jp_project(f)
  cohorts <- function(g) {
    unique(unlist(lapply(g$layers, function(l) {
      if (is.data.frame(l$data)) as.character(l$data$cohort)
    })))
  }
  g <- autoplot(p, layout = "overlay", aapc = TRUE)
  expect_length(cohorts(g), 2)
  b <- ggplot2::ggplot_build(g)
  expect_length(b$plot$scales$get_scales("colour")$get_limits(), 2)
  line <- vapply(g$layers, function(l) inherits(l$geom, "GeomLine"), NA)
  expect_equal(sum(line), 2)
  expect_length(unique(unlist(lapply(b$data[line], `[[`, "colour"))), 2)
  # One panel per cohort, titled with the AAPC.
  g <- autoplot(p, aapc = TRUE)
  expect_equal(nrow(ggplot2::ggplot_build(g)$layout$layout), 2)
  expect_match(cohorts(g), "AAPC")
  g <- autoplot(p, aapc = TRUE, cohorts = 1)
  expect_match(g$labels$title, "AAPC")
  expect_equal(cohorts(g), "a")
})

test_that("cohorts without a projection show their fit", {
  d <- rbind(cbind(g = "a", bend_data()), cbind(g = "b", bend_data(20)))
  f <- joinpoint(d, x, y, by = "g", kmax = 0, ci_method = "parametric")
  p <- jp_project(f, newdata = data.frame(g = "a", x = max(d$x) + 1))
  g <- autoplot(p, cohorts = 2)
  expect_equal(length(g$layers), length(autoplot(f, cohorts = 2)$layers))
  expect_no_match(g$labels$caption %||% "", "Dashed")
  g <- autoplot(p)
  expect_equal(nrow(ggplot2::ggplot_build(g)$layout$layout), 2)
})
