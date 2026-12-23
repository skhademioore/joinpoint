skip_if_not_installed("generics")

two <- subset(us_mortality, cause %in% c("Cancer", "Stroke"))
fit <- joinpoint(two, year, rate, by = "cause", kmax = 2,
                 ci_method = "parametric")

test_that("tidy() returns the package's estimates under broom's names", {
  std <- c("estimate", "std.error", "statistic", "p.value", "conf.low",
           "conf.high")
  a <- generics::tidy(fit)
  ref <- apc(fit)
  expect_named(a, c("cause", "term", "segment", "start", "end", std))
  expect_equal(a$estimate, ref$estimate)
  expect_equal(a$conf.low, ref$lower)
  expect_equal(a$conf.high, ref$upper)
  expect_equal(a$p.value, ref$p_value)
  b <- generics::tidy(fit, what = "aapc")
  ref <- aapc(fit)
  expect_named(b, c("cause", "term", "start", "end", std))
  expect_equal(b$estimate, ref$estimate)
  expect_equal(b$term, ref$range)
  j <- generics::tidy(fit, what = "joinpoints")
  ref <- joinpoints(fit)
  expect_named(j, c("cause", "term", std))
  expect_equal(j$estimate, ref$estimate)
  expect_equal(j$conf.high, ref$upper)
  expect_true(all(is.na(j$std.error)))
  co <- generics::tidy(fit, what = "coefficients")
  expect_equal(co$std.error, model_estimates(fit)$se)
  expect_equal(unique(co$cause), a$cause[c(1, 4)])
})

test_that("standard errors of percent changes follow the delta method", {
  a <- generics::tidy(fit)
  co <- generics::tidy(fit, what = "coefficients")
  s <- co[grepl("^Slope [0-9]+$", co$term), ]
  expect_equal(a$estimate, 100 * expm1(s$estimate))
  expect_equal(a$std.error, 100 * exp(s$estimate) * s$std.error)
  # The limits of the coefficients are those of the APC on the log scale
  expect_equal(a$conf.low, 100 * expm1(s$conf.low))
  lin <- joinpoint(two[two$cause == "Cancer", ], year, rate, log = FALSE,
                   kmax = 1, ci_method = "parametric")
  a <- generics::tidy(lin)
  expect_equal(a$estimate / a$std.error, a$statistic)
})

test_that("empirical fits have resampling standard errors", {
  suppressMessages(e <- joinpoint(
    two[two$cause == "Cancer", ], year, rate, kmax = 1,
    control = jp_control(n_resample = 200)
  ))
  a <- generics::tidy(e)
  expect_true(all(is.na(a$statistic)))
  expect_true(all(a$std.error > 0))
  expect_equal(a$conf.low, apc(e)$lower)
  expect_true(all(generics::tidy(e, what = "joinpoints")$std.error > 0))
})

test_that("models, levels and missing joinpoints are handled", {
  all <- generics::tidy(fit, model = "all")
  expect_equal(nrow(all), 2 * (1 + 2 + 3))
  expect_true(all(c("model", "final") %in% names(all)))
  expect_false("conf.low" %in% names(generics::tidy(fit, conf.int = FALSE)))
  expect_error(generics::tidy(fit, conf.level = 0.9), "level of the fit")
  expect_equal(generics::tidy(fit, conf.level = 0.95), generics::tidy(fit))
  none <- generics::tidy(fit, what = "joinpoints", model = 0)
  expect_equal(nrow(none), 0)
  expect_named(none, names(generics::tidy(fit, what = "joinpoints")))
  names(two)[names(two) == "cause"] <- "term"
  clash <- joinpoint(two, year, rate, by = "term", kmax = 0,
                     ci_method = "parametric")
  expect_error(generics::tidy(clash), "Rename the by-variable")
})

test_that("the level of the fit is accepted for every kind of estimate", {
  lev <- c(apc = 0.9, aapc = 0.8, joinpoints = 0.99)
  f <- joinpoint(two, year, rate, by = "cause", kmax = 2,
                 ci_method = "parametric",
                 control = jp_control(alpha_apc = 0.1, alpha_aapc = 0.2,
                                      alpha_joinpoint = 0.01))
  for (w in names(lev)) {
    expect_equal(generics::tidy(f, what = w, conf.level = lev[[w]]),
                 generics::tidy(f, what = w))
    expect_error(generics::tidy(f, what = w, conf.level = 0.95),
                 paste("level of the fit,", lev[[w]]))
  }
  # Limits of the coefficients are computed for the level asked for
  expect_equal(generics::tidy(f, what = "coefficients", conf.level = 0.9),
               generics::tidy(f, what = "coefficients"))
  co <- generics::tidy(f, what = "coefficients", conf.level = 0.95)
  expect_equal(co$conf.high,
               co$estimate + stats::qt(0.975, co$df) * co$std.error)
})

test_that("glance() has one row per series", {
  g <- generics::glance(fit)
  crit <- model_selection(fit)$criteria
  crit <- crit[crit$selected, ]
  expect_equal(nrow(g), 2)
  expect_equal(g$joinpoints, crit$joinpoints)
  expect_equal(g$r.squared, crit$r_squared)
  expect_equal(g$sigma^2 * g$df.residual, g$deviance)
  expect_equal(g$nobs, c(99, 99))
  expect_equal(g$bic, crit$bic)
  expect_equal(nrow(generics::glance(fit, model = "all")), 6)
  expect_equal(generics::glance(fit, model = 1)$joinpoints, c(1, 1))
  expect_error(generics::glance(fit, model = 9), "No fitted model")
})

test_that("augment() returns fitted values and residuals", {
  a <- generics::augment(fit)
  expect_named(a, c("cause", "year", "rate", ".fitted", ".resid", ".segment",
                    ".included"))
  expect_equal(a$.fitted, fitted(fit))
  expect_equal(a$.resid, residuals(fit))
  expect_equal(a$rate, a$.fitted + a$.resid)
  # The data of the fit in another order
  o <- two[rev(seq_len(nrow(two))), ]
  b <- generics::augment(fit, o)
  expect_equal(b$population, o$population)
  expect_equal(b$rate - b$.fitted, b$.resid)
  n <- generics::augment(fit, newdata = data.frame(
    cause = c("Stroke", "Other"), year = c(1950, 1950)
  ))
  expect_named(n, c("cause", "year", ".fitted", ".segment"))
  expect_equal(n$.fitted[1], a$.fitted[a$cause == "Stroke" & a$year == 1950])
  expect_true(is.na(n$.fitted[2]))
})

test_that("augment() handles counts, shifted x and excluded points", {
  d <- data.frame(y = 2000:2015, n = 100 + (1:16)^2, p = 1e4)
  f <- joinpoint(d, y, count = n, population = p, family = "poisson",
                 kmax = 1, shift = 0.5, exclude = 2003,
                 ci_method = "parametric")
  a <- generics::augment(f)
  expect_equal(a$y, d$y)
  expect_equal(which(!a$.included), 4)
  expect_equal(which(is.na(a$.resid)), 4)
  expect_equal(a$.resid[-4], residuals(f))
  b <- generics::augment(f, data = d)
  expect_equal(b[c(".fitted", ".resid", ".segment", ".included")],
               a[c(".fitted", ".resid", ".segment", ".included")])
  g <- generics::glance(f)
  expect_true("dispersion" %in% names(g))
  expect_false("sigma" %in% names(g))
  expect_equal(g$nobs, 15)
})

test_that("comparisons and clusters have tidy() methods", {
  cmp <- jp_compare(fit, n_perm = 99, p_adjust = "holm")
  t <- generics::tidy(cmp)
  expect_equal(t$adj.p.value, cmp$p_value)
  expect_equal(t$p.value, cmp$p_unadjusted)
  expect_equal(t$num.df, cmp$df1)
  a <- generics::tidy(cmp, what = "aapc")
  ref <- attr(cmp, "aapc")
  expect_equal(a$estimate, ref$difference)
  expect_equal(a$estimate, a$estimate1 - a$estimate2)
  # Never derived from the statistic, which may be on another scale
  expect_equal(a$std.error, if (is.null(ref$se)) NA_real_ else ref$se)
  attr(cmp, "aapc")$se <- 0.25
  expect_equal(generics::tidy(cmp, what = "aapc")$std.error, 0.25)
  expect_equal(generics::tidy(cmp, what = "aapc", conf.level = 0.95)$conf.low,
               ref$lower)
  expect_error(generics::tidy(cmp, what = "aapc", conf.level = 0.9),
               "level of the fit")
  d <- expand.grid(year = 2000:2011, age = c("1", "2"))
  d$p <- 1e5
  d$n <- 200 + (seq_len(nrow(d)) * 7) %% 13
  cl <- jp_cluster(d, year, n, p, age, c("1" = 1, "2" = 1), kmax = 0,
                   ci_method = "parametric")
  expect_equal(generics::tidy(cl)$estimate, apc(cl$fit)$estimate)
  expect_equal(names(generics::tidy(cl))[1], "cluster")
})

test_that("augment() shows zero counts as observed", {
  skip_if_not_installed("generics")
  d <- data.frame(x = 1:9, y = c(1, 2, 4, 0, 4, 2, 1, 3, 0), n = 100)
  f <- joinpoint(d, x, count = y, population = n, rate_per = 100,
                 variance = "poisson", exclude = 9, kmax = 0,
                 ci_method = "parametric")
  # The fit uses half a count.
  expect_equal(f$fits[[1]]$y[4], log(0.5))
  for (a in list(generics::augment(f), generics::augment(f, data = d))) {
    expect_equal(a[[if ("observed" %in% names(a)) "observed" else "y"]], d$y)
    expect_equal(a$.resid, c(d$y[-9] - a$.fitted[-9], NA))
  }
  f <- joinpoint(d, x, y, type = "count", kmax = 0, ci_method = "parametric")
  expect_equal(generics::augment(f)$y, d$y)
})
