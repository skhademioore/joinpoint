# Life tables, joinpoint models for survival and their results.

# Life tables with known trends: slopes b (changes at tau), interval effects a.
surv_data <- function(n = 3000, years = 0:19, J = 4, b = -0.03, tau = NULL,
                      a = log(c(0.3, 0.2, 0.12, 0.08)), e = 1, last = 20,
                      sd = 0) {
  do.call(rbind, lapply(years, function(x) {
    h <- sum(b * c(x, pmax(x - tau, 0))) + rnorm(1, 0, sd)
    r <- n
    do.call(rbind, lapply(seq_len(min(J, last - x)), function(j) {
      l <- rbinom(1, r, 0.02)
      d <- rbinom(1, r - l, 1 - e * exp(-exp(a[j] + h)))
      out <- data.frame(year = x, interval = j, n = r, d = d, l = l, e = e)
      r <<- r - l - d
      out
    }))
  }))
}

fit_surv <- function(d, ..., expected = NULL) {
  do.call(jp_survival, list(d, "year", "interval", "n", "d", "l",
                            expected = expected, ...))
}

cell_loglik <- function(d, mu) {
  r <- d$n - d$l / 2
  sum(d$d * log(mu) + (r - d$d) * log1p(-mu))
}

test_that("life tables count deaths, losses and patients at risk", {
  d <- data.frame(
    year = 2000,
    time = c(0.5, 0.5, 1, 1, 1.5, 2, 2, 3.2, 0),
    status = c(1, 0, 1, 0, 0, 0, 1, 0, 0)
  )
  expect_message(lt <- jp_life_table(d, time, status, year),
                 "1 patients without follow-up")
  # A death at 1 belongs to interval 2, a follow-up that ends at 1 completes
  # interval 1 and is neither a loss nor at risk later.
  expect_equal(lt$interval, 1:4)
  expect_equal(lt$at_risk, c(8, 5, 2, 1))
  expect_equal(lt$deaths, c(1, 1, 1, 0))
  expect_equal(lt$losses, c(1, 1, 0, 1))
  # Months give the same table as years.
  d$months <- d$time * 12
  expect_equal(suppressMessages(jp_life_table(d, months, status, year, width = 12)), lt)
  expect_equal(nrow(suppressMessages(
    jp_life_table(d, time, status, year, intervals = 2))), 2)
  # Only intervals that every patient of the year could complete.
  expect_equal(nrow(suppressMessages(
    jp_life_table(d, time, status, year, end = 2003))), 3)
  expect_error(suppressMessages(jp_life_table(d, time, status, year, end = 2000)),
               "No interval was completed")
  # Multiples of the width are recognized in spite of rounding.
  r <- data.frame(year = 1, time = 0.1 * 3, status = 0)
  expect_equal(jp_life_table(r, time, status, year, width = 0.1)$losses,
               c(0, 0, 0))
})

test_that("life tables check their input", {
  d <- data.frame(year = 2000, time = c(1.5, NA), status = c(1, 0),
                  sex = c("F", "M"))
  expect_warning(lt <- jp_life_table(d, time, status, year, by = "sex"),
                 "1 rows with missing")
  expect_named(lt, c("sex", "year", "interval", "at_risk", "deaths", "losses"))
  expect_error(jp_life_table(transform(d, status = 2)[1, ], time, status, year),
               "0 or 1")
  expect_error(jp_life_table(transform(d, time = -1), time, status, year),
               "nonnegative")
  expect_error(jp_life_table(transform(d, deaths = year), time, status, deaths),
               "rename")
  expect_error(jp_life_table(d, time, status, year, width = 0), "width")
})

test_that("without joinpoints the fit is a complementary log-log regression", {
  set.seed(1)
  d <- surv_data()
  f <- fit_surv(d, kmax = 0, overdispersion = FALSE)
  g <- suppressWarnings(glm(d / (n - l / 2) ~ year + factor(interval),
                            binomial("cloglog"), d, weights = n - l / 2,
                            control = list(epsilon = 1e-13)))
  m <- f$fits[[1]]$models[["0"]]
  expect_equal(m$slopes, coef(g)[["year"]], tolerance = 1e-7)
  expect_equal(m$se_slopes, sqrt(vcov(g)["year", "year"]), tolerance = 1e-6)
  expect_equal(m$sse, deviance(g), tolerance = 1e-7)
  p <- predict(f, times = 1:4, type = "death")
  p <- p[!p$projected, ]
  k <- match(paste(d$year, d$interval), paste(p$year, p$time))
  expect_equal(p$fit[k], unname(fitted(g)), tolerance = 1e-6)
  expect_equal(p$observed[k], d$d / (d$n - d$l / 2))
  # Limits of the slope with normal quantiles.
  expect_equal(apc(f)$upper, 100 * expm1(m$slopes + qnorm(0.975) * m$se_slopes))
})

test_that("the search finds the maximum of the likelihood", {
  set.seed(2)
  d <- surv_data(n = 2000, b = c(-0.01, -0.07), tau = 9, e = 0.96)
  f <- fit_surv(d, kmax = 1, expected = "e", overdispersion = FALSE)
  m <- f$fits[[1]]$models[["1"]]
  # Direct maximization with the joinpoint of the fit.
  X <- cbind(d$year, pmax(d$year - m$tau, 0),
             model.matrix(~ factor(interval) - 1, d))
  nll <- function(b) -cell_loglik(d, 1 - d$e * exp(-exp(drop(X %*% b))))
  o <- optim(c(0, 0, rep(-2, 4)), nll, method = "BFGS",
             control = list(reltol = 1e-14, maxit = 5000))
  crit <- model_selection(f)$criteria
  expect_equal(crit$loglik[2], -o$value, tolerance = 1e-7)
  expect_equal(m$slopes, c(o$par[1], sum(o$par[1:2])), tolerance = 1e-3)
  # No other year gives a larger likelihood.
  dev <- m$profile[, 1]
  expect_equal(min(dev), m$sse, tolerance = 1e-8)
  at <- which(is.finite(dev))
  expect_equal(range(sort(unique(d$year))[at]), c(2, 17))
  other <- vapply(c(5, 13), function(tau) {
    X[, 2] <- pmax(d$year - tau, 0)
    r <- d$n - d$l / 2
    u <- function(b) -cell_loglik(d, 1 - d$e * exp(-exp(drop(X %*% b))))
    o2 <- optim(o$par, u, method = "BFGS",
                control = list(reltol = 1e-14, maxit = 5000))
    2 * (o2$value - o$value)
  }, numeric(1))
  expect_equal(dev[c(6, 14)] - m$sse, other, tolerance = 1e-3)
})

test_that("the criteria are those of the paper", {
  set.seed(3)
  d <- surv_data(b = c(0, -0.08), tau = 10)
  f <- fit_surv(d, kmax = 2, overdispersion = FALSE)
  s <- model_selection(f)
  cr <- s$criteria
  # J + 1 + 2k parameters and one observation per cell.
  expect_equal(cr$parameters, 4 + 1 + 2 * (0:2))
  expect_equal(diff(cr$bic), diff(-2 * cr$loglik) + 2 * log(nrow(d)))
  expect_equal(diff(cr$aic), diff(-2 * cr$loglik) + 4)
  expect_equal(s$selected$n, nrow(d))
  expect_equal(s$selected$joinpoints, 1)
  expect_equal(joinpoints(f)$estimate, 10, tolerance = 0.15)
  a <- fit_surv(d, kmax = 2, method = "aic", overdispersion = FALSE)
  expect_equal(model_selection(a)$selected$joinpoints,
               cr$joinpoints[which.min(cr$aic)])
  # With an estimated dispersion the deviance is divided by it.
  o <- model_selection(fit_surv(d, kmax = 2))$criteria
  expect_equal(o$bic, o$deviance / o$dispersion + o$parameters * log(nrow(d)))
  expect_equal(o$deviance, cr$deviance)
})

test_that("standard errors allow for the estimated joinpoint", {
  set.seed(4)
  d <- surv_data(n = 50000, b = c(-0.01, -0.06), tau = 9.5, e = 0.97)
  f <- fit_surv(d, kmin = 1, kmax = 1, expected = "e", overdispersion = FALSE,
                control = jp_control(n_grid = 1))
  m <- f$fits[[1]]$models[["1"]]
  # Not on a year: no observation is left out, so the covariance is the inverse
  # of the numerical information of all parameters, joinpoint included.
  skip_if(m$tau %in% d$year)
  Z <- model.matrix(~ factor(interval) - 1, d)
  eta <- function(b) {
    drop(b[1] * (d$year - 10) + b[2] * pmax(d$year - b[3], 0) + Z %*% b[-(1:3)])
  }
  nll <- function(b) -cell_loglik(d, 1 - d$e * exp(-exp(eta(b))))
  g <- m$cells$each %*% m$coef[-(1:3)] + m$intercepts[1] + 10 * m$slopes[1]
  b <- optim(c(m$slopes[1], diff(m$slopes), m$tau, g), nll, method = "BFGS",
             control = list(reltol = 1e-15, maxit = 5000,
                            parscale = c(0.01, 0.01, 1, rep(0.1, 4))))$par
  H <- optimHess(b, nll, control = list(ndeps = rep(1e-4, 7)))
  V <- solve(H)
  expect_equal(m$se_slopes, sqrt(c(V[1, 1], sum(V[1:2, 1:2]))), tolerance = 0.03)
  # Taking the joinpoint as known gives smaller standard errors.
  Vk <- solve(H[-3, -3])
  expect_true(all(m$se_slopes > 1.1 * sqrt(c(Vk[1, 1], sum(Vk[1:2, 1:2])))))
})

test_that("the change of survival and its standard error are right", {
  set.seed(5)
  d <- surv_data(n = 4000, b = c(-0.01, -0.07), tau = 9)
  f <- fit_surv(d, kmin = 1, kmax = 1, times = c(1, 4))
  m <- f$fits[[1]]$models[["1"]]
  ch <- survival_change(f)
  p <- predict(f, times = 4)
  S <- setNames(p$fit, p$year)
  tau <- m$tau
  all <- ch[is.na(ch$segment) & ch$time == 4, ]
  expect_equal(all$estimate, 100 * (S[["19"]] - S[["0"]]) / 19)
  # The mean of the yearly differences.
  expect_equal(all$estimate, 100 * mean(diff(p$fit)))
  seg2 <- ch[which(ch$segment == 2 & ch$time == 4), ]
  expect_equal(seg2$estimate,
               100 * (S[["19"]] - S[[as.character(tau)]]) / (19 - tau))
  # Gradient of the change against numerical derivatives of the parameters.
  V <- m$vcov_ends$V
  ctr <- m$vcov_ends$ctr
  g <- m$coef[-(1:3)]
  th <- c(m$intercepts[1] + ctr * m$slopes[1], m$slopes[1],
          m$intercepts[2] + ctr * m$slopes[2], m$slopes[2], g)
  surv <- function(th, x, s) {
    exp(-sum(exp(th[2 * s - 1] + th[2 * s] * (x - ctr) +
                   drop(m$cells$each %*% th[-(1:4)]))))
  }
  change <- function(th) 100 * (surv(th, 19, 2) - surv(th, 0, 1)) / 19
  gr <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(length(th)), i, 1e-5)
    (change(th + e) - change(th - e)) / 2e-5
  }, numeric(1))
  expect_equal(all$se, sqrt(drop(gr %*% V %*% gr)), tolerance = 1e-5)
  expect_equal(all$upper, all$estimate + qt(0.975, m$df) * all$se)
  # Given ranges replace those of the fit and are clipped to the data.
  r <- survival_change(f, times = 4, ranges = c(12, 30))
  r <- r[is.na(r$segment), ]
  expect_equal(c(r$start, r$end), c(12, 19))
  expect_equal(r$estimate, 100 * (S[["19"]] - S[["12"]]) / 7)
  expect_error(survival_change(f, times = 5), "4 intervals")
  expect_error(survival_change(1), "jp_survival")
})

test_that("later survival of recent years is marked as projected", {
  set.seed(6)
  d <- surv_data()
  f <- fit_surv(d, kmax = 0, times = c(1, 4))
  p <- predict(f, years = 14:21)
  # Year x has min(4, 20 - x) intervals; 20 and 21 are not in the data.
  expect_equal(p$year[p$time == 4 & !p$projected], 14:16)
  expect_equal(p$year[p$time == 1 & !p$projected], 14:19)
  expect_true(all(is.na(p$observed[p$projected])))
  expect_false(anyNA(p$observed[!p$projected]))
  expect_true(all(p$lower < p$fit & p$fit < p$upper & p$upper < 1))
  o <- d[d$year == 14, ]
  expect_equal(p$observed[p$year == 14 & p$time == 4],
               prod(1 - o$d / (o$n - o$l / 2)))
  ch <- survival_change(f, ranges = list(c(0, 16), c(0, 17)))
  ch <- ch[is.na(ch$segment), ]
  expect_equal(ch$projected[ch$time == 4], c(FALSE, TRUE))
  expect_false(any(ch$projected[ch$time == 1]))
  expect_error(predict(f, years = -1), "first year")
  # The fit uses the early intervals of recent years.
  late <- fit_surv(d[d$year <= 16, ], kmax = 0)
  expect_lt(f$fits[[1]]$models[[1]]$se_slopes,
            late$fits[[1]]$models[[1]]$se_slopes)
  g <- autoplot(f)
  expect_match(g$labels$caption, "projected")
  expect_no_error(ggplot2::ggplotGrob(g))
  expect_no_match(paste(autoplot(late)$labels$caption, ""), "projected")
})

test_that("intervals without deaths leave the trend alone", {
  set.seed(7)
  d <- surv_data()
  z <- d
  z$d[z$interval == 3] <- 0
  f <- fit_surv(z, kmax = 1)
  g <- fit_surv(transform(z[z$interval != 3, ],
                          interval = match(interval, c(1, 2, 4))), kmax = 1)
  expect_equal(apc(f)$estimate, apc(g)$estimate, tolerance = 1e-5)
  expect_equal(apc(f)$lower, apc(g)$lower, tolerance = 1e-3)
  expect_output(print(f), "no deaths in interval 3")
  p <- predict(f, times = 3, type = "death")
  expect_equal(p$fit, rep(0, nrow(p)))
  expect_equal(predict(f, times = 3)$fit, predict(f, times = 2)$fit)
  # Single cells without deaths stay in.
  z <- d
  z$d[z$interval == 4 & z$year < 8] <- 0
  expect_no_error(h <- fit_surv(z, kmax = 1))
  expect_length(h$fits[[1]]$models[[1]]$cells$none, 0)
  expect_error(fit_surv(transform(d, d = 0)), "no deaths")
})

test_that("relative survival may be above 1 in the data, not in the model", {
  set.seed(8)
  d <- surv_data(n = 400, a = log(c(0.2, 0.05, 0.004, 0.002)), e = 0.95)
  f <- fit_surv(d, expected = "e", kmax = 1, times = 1:4)
  p <- predict(f, times = 1:4, type = "interval")
  expect_true(any(p$observed > 1, na.rm = TRUE))
  expect_true(all(p$fit <= 1 & p$fit > 0))
  # Fewer deaths than expected in all years: no excess hazard.
  i <- d$interval == 4
  d$d[i] <- floor(0.02 * d$n[i])
  f <- fit_surv(d, expected = "e", kmax = 0)
  expect_equal(f$fits[[1]]$models[[1]]$cells$none, 4L)
  expect_output(print(f), "no excess deaths in interval 4")
  expect_true(all(is.finite(unlist(apc(f)[c("estimate", "lower", "upper")]))))
})

test_that("years without information follow the trend of the others", {
  # The last two years have the first interval only, which has no deaths.
  d <- data.frame(year = c(1:8, 1:6), interval = rep(1:2, c(8, 6)), n = 100,
                  d = c(rep(0, 8), 20, 18, 15, 11, 10, 8), l = 0)
  f <- fit_surv(d, kmax = 0)
  g <- glm(cbind(d, n - d) ~ year, binomial("cloglog"), d[d$interval == 2, ])
  b <- 100 * expm1(coef(g)[["year"]])
  a <- apc(f)
  expect_equal(a$estimate, b, tolerance = 1e-6)
  expect_equal(c(a$start, a$end), c(1, 8))
  # Without joinpoints every range has the slope of the segment.
  r <- rbind(aapc(f), aapc(f, ranges = list(c(6, 8), c(7, 8), c(2, 5))))
  same <- c("estimate", "lower", "upper", "p_value")
  expect_equal(r[same], a[rep(1, 4), same], ignore_attr = TRUE)
  expect_true(all(r$within_segment))
  expect_output(print(f), "from 6 of 8 years of diagnosis \\(1-6\\)")
  s <- survival_change(f, times = 2)
  expect_equal(c(s$start, s$end), c(1, 1, 8, 8))
  expect_true(all(s$projected))
  # With a joinpoint: average over the years, the last slope continued.
  set.seed(13)
  d <- surv_data(n = 5000, b = c(0.02, -0.1), tau = 9)
  d$d[d$interval == 1] <- 0
  f <- fit_surv(d, kmin = 1, kmax = 1)
  g <- fit_surv(transform(d[d$interval > 1, ], interval = interval - 1),
                kmin = 1, kmax = 1)
  expect_equal(joinpoints(f), joinpoints(g))
  a <- apc(f)
  expect_equal(a$estimate, apc(g)$estimate, tolerance = 1e-6)
  expect_equal(a$end[2], 19)
  w <- a$end - a$start
  expect_equal(aapc(f)$estimate,
               100 * expm1(sum(w * log1p(a$estimate / 100)) / 19))
  m <- f$fits[[1]]$models[["1"]]
  line <- function(x, s) m$intercepts[s] + m$slopes[s] * x
  expect_equal(aapc(f)$log_estimate, unname(line(19, 2) - line(0, 1)) / 19)
})

test_that("intervals without excess deaths are left out everywhere", {
  # Exactly the expected deaths, or fewer: nothing to estimate.
  d <- data.frame(year = 1:8, interval = 1, n = 100, d = 10, l = 0, e = 0.9)
  expect_error(fit_surv(d, expected = "e", kmax = 0), "no excess deaths")
  expect_error(fit_surv(transform(d, d = 9), expected = "e", kmax = 0),
               "no excess deaths")
  d <- data.frame(year = rep(1:5, 2), interval = rep(1:2, each = 5),
                  n = rep(c(200, 100), each = 5),
                  d = c(60, 57, 52, 50, 45, rep(10, 5)), l = 0, e = 0.9)
  f <- fit_surv(d, expected = "e", kmax = 0)
  g <- fit_surv(d[1:5, ], expected = "e", kmax = 0)
  expect_equal(model_selection(f), model_selection(g))
  expect_equal(model_selection(f)$dispersion$df_cells, 3)
  expect_equal(apc(f), apc(g))
  expect_equal(nobs(f), 5)
  expect_output(print(f), "no excess deaths in interval 2")
  p <- predict(f, times = 2, type = "interval")
  expect_equal(p$fit, rep(1, 5))
  expect_true(all(is.na(p[c("lower", "upper")])))
  expect_true(all(is.na(jp_proportionality(f)$apc$estimate[2])))
  # Excess deaths in single years, but not over the years together.
  d$d[6:10] <- c(11, 7, 8, 11, 6)
  h <- fit_surv(d, expected = "e", kmax = 0)
  expect_equal(apc(h), apc(g), tolerance = 1e-6)
  expect_equal(model_selection(h)$dispersion, model_selection(g)$dispersion,
               tolerance = 1e-6)
  # The same in the only interval, with or without a joinpoint.
  d <- data.frame(year = 1:10, interval = 1, n = 100, l = 0, e = 0.9,
                  d = c(5, 5, 12, 14, 13, 6, 5, 5, 4, 6))
  expect_error(fit_surv(d, expected = "e", kmax = 1),
               "no excess deaths .* with 0")
  # Placement rules count the years with information.
  set.seed(14)
  d <- surv_data(n = 5000, J = 2, last = 13, years = 0:12)
  d$d[d$interval == 1] <- 0
  f <- fit_surv(d[d$interval == 1 | d$year < 9, ], kmax = 1)
  at <- is.finite(f$fits[[1]]$models[["1"]]$profile[, 1])
  expect_equal((0:8)[at], 2:6)
})

test_that("too few years with information are reported", {
  d <- data.frame(year = c(1:8, 1:2), interval = rep(1:2, c(8, 2)), n = 100,
                  d = c(rep(0, 8), 20, 18), l = 0)
  expect_error(fit_surv(d, kmax = 0), "three years .* not 2 .*interval 1")
  d <- data.frame(year = c(1:8, 1:4), interval = rep(1:2, c(8, 4)), n = 100,
                  d = c(rep(0, 8), 20, 18, 15, 16), l = 0)
  expect_error(fit_surv(d, kmax = 1), "4 years of diagnosis with information")
  expect_no_error(fit_surv(d))
})

test_that("a missing earlier interval projects cumulative survival only", {
  d <- data.frame(year = rep(1:6, 2), interval = rep(1:2, each = 6),
                  n = rep(c(100, 80), each = 6),
                  d = c(12, 11, 9, 10, 9, 8, 8, 7, 6, 5, 4, 3), l = 0)[-3, ]
  f <- fit_surv(d, kmax = 0)
  p <- function(type) predict(f, years = 3, times = 1:2, type = type)
  expect_equal(p("interval")$projected, c(TRUE, FALSE))
  expect_equal(p("interval")$observed, c(NA, 1 - 6 / 80))
  expect_equal(p("death")$projected, c(TRUE, FALSE))
  expect_equal(p("cumulative")$projected, c(TRUE, TRUE))
})

test_that("the dispersion of yearly totals is used when it is larger", {
  set.seed(9)
  d <- surv_data(n = 20000, sd = 0.06)
  f <- fit_surv(d, kmax = 1)
  s <- model_selection(f)$dispersion
  expect_equal(s$used, "years")
  expect_gt(s$years, 2 * s$cells)
  expect_equal(s$df_years, 20 - 4)
  m <- f$fits[[1]]$models[["1"]]
  expect_equal(m$mse, s$years)
  expect_equal(m$df, 16)
  # Yearly totals of observed less expected deaths, by hand.
  cl <- m$cells
  y <- cl$cell[, 2]
  expect_equal(s$years, sum(tapply(cl$resid, y, sum)^2 /
                              tapply(cl$var, y, sum)) / 16)
  e <- fit_surv(d, kmax = 1, overdispersion = FALSE)
  me <- e$fits[[1]]$models[["1"]]
  expect_equal(m$se_slopes, me$se_slopes * sqrt(s$years), tolerance = 1e-6)
  expect_equal(me$df, Inf)
  expect_equal(model_selection(e)$dispersion$used, "none")
  # Too few years for the number of joinpoints.
  few <- d[d$year < 8, ]
  expect_error(fit_surv(few, kmax = 3), "Lower `kmax`")
  expect_equal(fit_surv(few)$fits[[1]]$kmax, 1)
  expect_equal(fit_surv(d)$fits[[1]]$kmax, 3)
})

test_that("joinpoint limits come from the profile likelihood", {
  set.seed(10)
  d <- surv_data(n = 3000, b = c(0, -0.08), tau = 10)
  f <- fit_surv(d, kmin = 1, kmax = 1, overdispersion = FALSE,
                control = jp_control(tau_limits = "nci"))
  m <- f$fits[[1]]$models[["1"]]
  ok <- (0:19)[m$profile[, 1] <= m$sse + qchisq(0.95, 1)]
  expect_equal(unlist(joinpoints(f)[c("lower", "upper")], use.names = FALSE),
               range(ok))
  b <- joinpoints(fit_surv(d, kmin = 1, kmax = 1, overdispersion = FALSE))
  expect_true(b$lower <= min(ok) && b$lower > min(ok) - 1)
  expect_true(b$upper >= max(ok) && b$upper < max(ok) + 1)
})

test_that("series are analyzed separately and failures are reported", {
  S <- simulated_survival
  f <- jp_survival(S, year, interval, at_risk, deaths, losses,
                   expected = expected, by = "stage", kmax = 2)
  one <- jp_survival(subset(S, stage == "Distant"), year, interval, at_risk,
                     deaths, losses, expected = expected, kmax = 2)
  a <- apc(f)
  expect_equal(a$estimate[a$stage == "Distant"], apc(one)$estimate)
  expect_equal(nobs(f), nrow(S))
  expect_equal(aapc(f, ranges = c(2000, 2010))$start, c(2000, 2000))
  bad <- transform(S, deaths = ifelse(stage == "Local", 0, deaths))
  expect_warning(g <- jp_survival(bad, year, interval, at_risk, deaths, losses,
                                  by = "stage", kmax = 1), "skipped")
  expect_output(print(g), "not fitted")
  expect_equal(as.character(unique(apc(g)$stage)), "Distant")
  # Years and intervals can be limited.
  h <- jp_survival(S, year, interval, at_risk, deaths, losses,
                   expected = expected, by = "stage", intervals = 2,
                   years = c(1995, 2012), kmax = 1)
  expect_equal(h$fits[[1]]$table$J, 2)
  expect_equal(range(h$fits[[1]]$table$x), c(1995, 2012))
  expect_equal(unique(survival_change(h)$time), 1)
  # The number of processes does not change the results.
  skip_on_cran()
  two <- jp_survival(S, year, interval, at_risk, deaths, losses,
                     expected = expected, by = "stage", kmax = 2,
                     control = jp_control(cores = 2))
  expect_equal(apc(two), apc(f))
  expect_equal(survival_change(two), survival_change(f))
})

test_that("the input is checked", {
  set.seed(11)
  d <- surv_data()
  expect_error(fit_surv(rbind(d, d[1, ])), "by-variables missing")
  expect_error(fit_surv(d[d$interval != 2, ]), "without gaps")
  expect_error(fit_surv(transform(d, d = n)), "exceed the number at risk")
  expect_error(fit_surv(transform(d, e = 97), expected = "e"), "percents")
  expect_error(fit_surv(transform(d, interval = interval - 0.5)), "from 1")
  expect_error(fit_surv(transform(d, d = as.character(d))), "must be numeric")
  expect_error(fit_surv(d, times = 0), "times")
  expect_error(fit_surv(d, kmin = 2, kmax = 1), "kmin")
  expect_error(fit_surv(d, by = "missing"), "not found")
  expect_error(fit_surv(transform(d, time = 1), by = "time"), "rename")
  expect_warning(fit_surv(transform(d, n = ifelse(interval == 2, 5000, n)),
                          kmax = 0), "increases")
})

test_that("the test of proportional hazards finds trends that differ", {
  set.seed(12)
  d <- surv_data(n = 10000, sd = 0.05)
  f <- fit_surv(d, kmax = 1)
  p <- jp_proportionality(f)
  expect_equal(p$test$df1[1], 3)
  # The linear test against models fitted by glm(): effects of the years.
  g0 <- suppressWarnings(glm(d / (n - l / 2) ~ factor(year) + factor(interval),
                             binomial("cloglog"), d, weights = n - l / 2))
  g1 <- suppressWarnings(update(g0, . ~ . + year:factor(interval)))
  # The year with one interval holds no information.
  expect_equal(p$test$statistic[1] * p$test$dispersion[1],
               (deviance(g0) - deviance(g1)) / 3, tolerance = 1e-5)
  expect_equal(p$test$df2[1], df.residual(g1))
  one <- suppressWarnings(glm(d / (n - l / 2) ~ year, binomial("cloglog"),
                              d[d$interval == 2, ], weights = n - l / 2))
  f0 <- fit_surv(d, kmax = 0)
  expect_equal(jp_proportionality(f0)$apc$estimate[2],
               100 * expm1(coef(one)[["year"]]), tolerance = 1e-5)

  # The hazard of the first interval does not change.
  w <- do.call(rbind, lapply(0:19, function(x) {
    q <- 1 - exp(-exp(log(c(0.3, 0.2, 0.12)) - c(0, 0.05, 0.05) * x))
    data.frame(year = x, interval = 1:3, n = 5000 * cumprod(c(1, 1 - q[-3])),
               d = 5000 * cumprod(c(1, 1 - q[-3])) * q, l = 0)
  }))
  p <- jp_proportionality(fit_surv(w, kmax = 0))
  expect_lt(p$test$p_value[1], 1e-6)
  expect_equal(p$apc$estimate, 100 * expm1(c(0, -0.05, -0.05)),
               tolerance = 1e-5)
  expect_error(jp_proportionality(fit_surv(d[d$interval == 1, ], kmax = 0)),
               "single interval")
})

test_that("known trends are recovered", {
  # Expected numbers of deaths in place of random ones.
  w <- do.call(rbind, lapply(0:19, function(x) {
    h <- -0.01 * x - 0.06 * pmax(x - 11, 0)
    q <- 1 - 0.97 * exp(-exp(log(c(0.3, 0.2, 0.12)) + h))
    n <- 5000 * cumprod(c(1, 1 - q[-3]))
    data.frame(year = x, interval = 1:3, n = n, d = n * q, l = 0, e = 0.97)
  }))
  f <- fit_surv(w, expected = "e", kmax = 1)
  expect_equal(joinpoints(f)$estimate, 11)
  expect_equal(apc(f)$estimate, 100 * expm1(c(-0.01, -0.07)), tolerance = 1e-6)
  S <- function(x, h) exp(-0.5 * exp(h))
  expect_equal(survival_change(f, times = 2, ranges = c(0, 19))$estimate[3],
               100 * (S(19, -0.19 - 0.48) - S(0, 0)) / 19, tolerance = 1e-6)
  # The origin of the years does not matter.
  g <- fit_surv(transform(w, year = year + 1990), expected = "e", kmax = 1)
  expect_equal(survival_change(g)$se, survival_change(f)$se, tolerance = 1e-6)
})

test_that("results are printed, plotted and tidied", {
  S <- simulated_survival
  f <- jp_survival(S, year, interval, at_risk, deaths, losses,
                   expected = expected, by = "stage", kmax = 1)
  expect_output(print(f), "relative survival by year of diagnosis")
  expect_output(print(f), "projected")
  # Changes that were observed are printed as well, and none twice.
  out <- capture.output(print(f))
  expect_length(grep("^    to 1, ", out), 1 + 3)
  expect_length(grep("^    to 5, .* p$", out), 1 + 2)
  expect_output(print(summary(f)), "Dispersion of the largest model")
  for (type in c("survival", "deaths")) {
    expect_no_error(ggplot2::ggplotGrob(autoplot(f, type = type)))
  }
  expect_no_error(ggplot2::ggplotGrob(autoplot(f, band = FALSE, times = 2)))
  skip_if_not_installed("generics")
  t <- generics::tidy(f)
  expect_equal(t$estimate, apc(f)$estimate)
  expect_equal(generics::tidy(f, what = "aapc")$conf.low, aapc(f)$lower)
  ch <- generics::tidy(f, what = "change")
  expect_equal(ch$std.error, survival_change(f)$se)
  expect_true(all(c("time", "projected") %in% names(ch)))
  expect_equal(nrow(generics::tidy(f, what = "joinpoints")), NROW(joinpoints(f)))
  z <- fit_surv(transform(subset(S, stage == "Local"), n = at_risk, d = deaths,
                          l = losses), kmax = 0)
  expect_equal(nrow(generics::tidy(z, what = "joinpoints")), 0)
  gl <- generics::glance(f, model = "all")
  expect_equal(gl$BIC, model_selection(f)$criteria$bic)
  expect_equal(nrow(generics::glance(f)), 2)
})
