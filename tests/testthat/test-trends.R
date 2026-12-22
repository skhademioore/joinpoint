test_that("AAPC weights slopes by segment length (Clegg et al. 2009)", {
  bounds <- c(1975, 1988, 1992, 1995, 2003)
  b <- c(0.026, 0.151, -0.113, 0.007)
  aapc <- function(a, e) {
    100 * expm1(sum(joinpoint:::jp_range_weights(bounds, a, e) * b))
  }
  expect_equal(round(aapc(1994, 2003), 1), -0.6)
  expect_equal(round(aapc(1999, 2003), 1), 0.7)
  expect_equal(round(aapc(1975, 2003), 1), 2.4)
})

test_that("empirical quantile p value is twice the smaller tail share", {
  expect_equal(joinpoint:::jp_eq_pvalue(c(-1, 1, 2, 3)), 0.5)
  # No resample on the other side of zero: the p value is reported at the
  # resolution of the resamples, not as zero.
  expect_equal(joinpoint:::jp_eq_pvalue(1:10), 0.1)
})

test_that("AAPC of a range inside one segment equals the segment APC", {
  tb <- subset(us_mortality, cause == "Tuberculosis")
  fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric",
                   control = jp_control(aapc_ranges = list(c(1960, 1970))))
  a <- apc(fit)
  r <- aapc(fit)
  inside <- r[r$start == 1960, ]
  seg <- a[a$start <= 1960 & a$end >= 1970, ]
  expect_true(inside$within_segment)
  expect_equal(inside$estimate, seg$estimate)
  expect_equal(c(inside$lower, inside$upper), c(seg$lower, seg$upper))
})

test_that("published joinpoint analysis of prepregnancy BMI is reproduced", {
  mb <- unique(ontario_bmi[c("year", "births", "mean_bmi", "sd_bmi")])
  mb$se <- mb$sd_bmi / sqrt(mb$births)
  fit <- joinpoint(mb, year, mean_bmi, se = se, log = FALSE, kmax = 2,
                   method = "bic", ci_method = "parametric")
  # Khademioore et al. (2026), Table 4: BIC 3.73, 2.93 and 3.33; one
  # joinpoint at 2016; slope change 0.109 (p = 0.010).
  crit <- model_selection(fit)$criteria
  expect_equal(round(crit$bic, 2), c(3.73, 2.93, 3.33))
  expect_equal(joinpoints(fit)$estimate, 2016)
  est <- model_estimates(fit)
  change <- est[est$parameter == "Slope 2 - Slope 1", ]
  expect_equal(round(change$estimate, 3), 0.109)
  expect_equal(round(change$p_value, 2), 0.01)
  expect_equal(round(apc(fit)$estimate, 3), c(0.016, 0.125))
})

test_that("excluded points shift last-N AAPC ranges", {
  x <- 2000:2022
  r <- jp_aapc_ranges <- joinpoint:::jp_aapc_ranges
  inc <- x != 2020
  expect_equal(unname(r(x, inc, FALSE, 5)[[1]]), c(2018, 2022))
  inc <- x != 2022
  expect_equal(unname(r(x, inc, FALSE, 5)[[1]]), c(2017, 2021))
})

test_that("an AAPC inside an estimable segment keeps its interval", {
  x <- 1:12
  set.seed(2)
  y <- exp(1 + 0.05 * x - 0.1 * pmax(x - 4, 0) + 0.2 * pmax(x - 5, 0) +
             rnorm(12, sd = 0.01))
  f <- joinpoint(data.frame(x, y), x, y, kmin = 2, kmax = 2,
                 ci_method = "parametric",
                 control = jp_control(min_obs_between = 0))
  a <- aapc(f, ranges = list(c(6, 12)))
  expect_false(anyNA(a[c("lower", "upper", "p_value")]))
  expect_equal(a$ci_method, "parametric")
  expect_error(aapc(f, ranges = list(c(10, 3))), "aapc_ranges")
  expect_equal(aapc(f, ranges = list(c(-100, 100)))$estimate,
               aapc(f)$estimate)
})

test_that("published segment tests and joinpoint interval are reproduced", {
  mb <- unique(ontario_bmi[c("year", "births", "mean_bmi", "sd_bmi")])
  mb$se <- mb$sd_bmi / sqrt(mb$births)
  args <- list(mb, quote(year), quote(mean_bmi), se = quote(se), log = FALSE,
               kmax = 2, method = "bic", ci_method = "parametric")
  fit <- do.call(joinpoint, args)
  # Khademioore et al. (2026), Table 4: segment p values 0.49 and < 0.001;
  # joinpoint interval 2014-2019, reproduced by the literal formula on the
  # grid of years.
  a <- apc(fit)
  expect_equal(round(a$p_value[1], 2), 0.49)
  expect_lt(a$p_value[2], 0.001)
  grid <- do.call(joinpoint, c(args, list(
    control = jp_control(tau_limits = "nci"))))
  expect_equal(unlist(joinpoints(grid)[c("lower", "upper")]),
               c(lower = 2014, upper = 2017))
  # The limits between the years lie within one year outside of these.
  ci <- joinpoints(fit)
  expect_true(ci$lower > 2013 && ci$lower <= 2014)
  expect_true(ci$upper >= 2017 && ci$upper < 2018)
  lit <- do.call(joinpoint, c(args, list(
    control = jp_control(tau_interval = "literal", tau_limits = "nci"))))
  expect_equal(unlist(joinpoints(lit)[c("lower", "upper")]),
               c(lower = 2014, upper = 2019))
})

# Two changes of slope with little noise, joinpoints fitted at 11 and 21.
trend_fit <- function(..., variance = "first-last", log = TRUE) {
  set.seed(11)
  x <- 1:30
  y <- 1 + 0.02 * x - 0.06 * pmax(x - 11, 0) + 0.09 * pmax(x - 21, 0) +
    rnorm(30, sd = 0.01)
  joinpoint(data.frame(x, y = if (log) exp(y) else y), x, y, log = log,
            type = "other", kmin = 2, kmax = 2, ci_method = "parametric",
            control = jp_control(aapc_variance = variance), ...)
}

test_that("the AAPC variance is that of the fitted difference over the range", {
  for (log in c(TRUE, FALSE)) {
    f <- trend_fit(log = log)
    m <- f$fits[[1]]$models[["2"]]
    expect_equal(m$tau, c(11, 21))
    # Separate regressions of the first and the last segment with the pooled
    # residual variance, without the observations on the joinpoints.
    seg <- list(1:10, 12:20, 22:30)
    y <- f$fits[[1]]$y
    fits <- lapply(seg, function(i) lm(y[i] ~ i))
    s2 <- sum(sapply(fits, deviance)) / (28 - 6)
    pv <- function(i, at) {
      s2 * (1 / length(i) + (at - mean(i))^2 / sum((i - mean(i))^2))
    }
    for (r in list(c(1, 30), c(4, 26), c(1.5, 21.5))) {
      a <- aapc(f, ranges = list(r))
      se <- sqrt(pv(seg[[1]], r[1]) + pv(seg[[3]], r[2])) / diff(r)
      expect_equal(a$se_log, se)
      q <- a$log_estimate + c(-1, 1) * qt(0.975, 22) * se
      expect_equal(c(a$lower, a$upper), if (log) 100 * expm1(q) else q)
      expect_equal(a$p_value, 2 * pt(-abs(a$log_estimate / se), 22))
      expect_equal(a$log_estimate,
                   diff(predict(f, data.frame(x = r), scale = "link")$fit) /
                     diff(r))
    }
  }
})

test_that("a range limit on a joinpoint belongs to the segment inside", {
  f <- trend_fit()
  b <- apc(f)
  a <- aapc(f, ranges = list(c(1, 11), c(11, 21), c(21, 30), c(11, 30)))
  expect_equal(a$within_segment, c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(a$lower[1:3], b$lower)
  expect_equal(a$upper[1:3], b$upper)
  # From 11 on the first segment has no part in the variance.
  V <- vcov(f)[3:6, 3:6]
  l <- c(-1, -11, 1, 30) / 19
  expect_equal(a$se_log[4], sqrt(drop(l %*% V %*% l)), tolerance = 1e-6)
  # The standard error jumps when the end crosses the joinpoint; on it, the
  # value is the limit from inside the range.
  m <- f$fits[[1]]$models[["2"]]
  se <- function(at) joinpoint:::jp_ends_se(m$vcov_ends, m$tau, at, 30)
  expect_equal(se(11), se(11 + 1e-7), tolerance = 1e-5)
  expect_gt(abs(se(11) / se(11 - 1e-7) - 1), 0.01)
})

test_that("the NCI form is too large for the series, too small around a joinpoint", {
  # Equal segments with a sharp joinpoint: exact variances for sigma = 1.
  x <- -12:12
  m <- joinpoint:::jp_build_model(x, abs(x) + 1e-3 * cos(7 * x), rep(1, 25), 0,
                                  FALSE)
  se <- sapply(c("nci", "first-last"), function(v) {
    joinpoint:::jp_aapc_table(m, list(all = c(-12, 12), mid = c(-4, 4)), 0.05,
                              "parametric", variance = v)$se_log
  })
  s2 <- sum((1:12 - 6.5)^2)
  at <- function(e) 2 * (1 / 12 + (e - 6.5)^2 / s2) / (2 * e)^2
  sigma <- se[1, "nci"] / sqrt(0.5 / s2)
  expect_equal(unname(se[, "nci"]), sigma * sqrt(rep(0.5 / s2, 2)))
  expect_equal(unname(se[, "first-last"]), sigma * sqrt(c(at(12), at(4))))
  expect_gt(se[1, "nci"], 1.5 * se[1, "first-last"])
  expect_lt(se[2, "nci"], se[2, "first-last"])
})

test_that("the NCI form of the AAPC interval has fixed weights and no covariances", {
  for (rho in c(0, 0.4)) {
    f <- trend_fit(variance = "nci", autocorrelation = rho)
    b <- apc(f)
    se <- model_estimates(f)$se[4:6]
    w <- (b$end - b$start) / 29
    a <- aapc(f)
    expect_equal(a$se_log, sqrt(sum(w^2 * se^2)))
    expect_equal(a$upper, 100 * expm1(sum(w * log1p(b$estimate / 100)) +
                                        qnorm(0.975) * a$se_log))
    inside <- aapc(f, ranges = list(c(12, 20)))
    expect_equal(c(inside$lower, inside$upper), c(b$lower[2], b$upper[2]))
  }
  expect_error(jp_control(aapc_variance = "fixed"), "arg")
})

test_that("empirical AAPC intervals do not depend on the variance option", {
  d <- subset(us_mortality, cause == "Stroke")
  one <- function(v) {
    aapc(joinpoint(d, year, rate, kmax = 2,
                   control = jp_control(n_resample = 50, aapc_variance = v)))
  }
  expect_identical(one("nci"), one("first-last"))
})

test_that("AAPC standard errors use the full covariance and do not depend on the origin of x", {
  se <- function(...) aapc(trend_fit(...))$se_log
  expect_equal(se(shift = 1e8), se(), tolerance = 1e-5)
  # Known scale covariance and a jump inside the range: the trend without
  # the jump, with the covariance of the two ends.
  for (arg in list(list(jump = 15), list(jump = 15, comparability_ratio = 1.02,
                                         cr_variance = 1e-4))) {
    f <- do.call(trend_fit, arg)
    m <- f$fits[[1]]$models[["2"]]
    V <- m$vcov_gp[c(1, 2, 5, 6), c(1, 2, 5, 6)]
    l <- c(-1, -1, 1, 30) / 29
    expect_equal(aapc(f)$se_log, sqrt(drop(l %*% V %*% l)), tolerance = 1e-6)
    expect_equal(aapc(f)$log_estimate,
                 sum(diff(m$bounds) * m$slopes) / 29)
  }
})

test_that("only segments that hold the ends of the range must be estimable", {
  # A middle segment with one observation has no slope of its own.
  x <- 1:14
  y <- x + 3 * pmax(x - 6, 0) - 5 * pmax(x - 8, 0) + 0.05 * sin(5 * x)
  tab <- function(v, r) {
    m <- joinpoint:::jp_build_model(x, y, rep(1, 14), c(6, 8), FALSE)
    joinpoint:::jp_aapc_table(m, list(r = r), 0.05, "parametric",
                              variance = v)
  }
  expect_true(is.finite(tab("first-last", c(1, 14))$se_log))
  expect_true(is.na(tab("nci", c(1, 14))$se_log))
  expect_true(is.na(tab("first-last", c(7, 14))$se_log))
})
