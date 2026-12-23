# 24 sampling units in 6 strata, visited every year.
survey_data <- function() {
  set.seed(1)
  d <- expand.grid(unit = 1:24, person = 1:12, year = 2001:2008)
  d$stratum <- (d$unit - 1) %/% 4 + 1
  d$w <- 1 + (seq_len(nrow(d)) %% 3)
  d$sex <- ifelse(d$person %% 2 == 0, "F", "M")
  level <- rnorm(24, 0, .4)
  d$y <- rbinom(nrow(d), 1, plogis(-.5 + level[d$unit]))
  d$z <- 5 + seq_len(nrow(d)) %% 7
  d$f <- factor(ifelse(d$y == 1, "b", c("a", "c")[1 + d$unit %% 2]))
  # Levels out of time order.
  d$wave <- factor(d$year, levels = c(2005:2008, 2001:2004))
  d
}
survey_design <- function(d, strata = ~stratum) {
  survey::svydesign(~unit, strata = strata, weights = ~w, data = d,
                    nest = TRUE)
}
fit1 <- function(d, ...) joinpoint(d, ..., kmax = 1, ci_method = "parametric")

test_that("the covariance of survey estimates follows the years and series", {
  skip_if_not_installed("survey")
  d <- survey_data()
  tab <- survey::svyby(~f, ~wave + sex, survey_design(d), survey::svymean,
                       covmat = TRUE)
  e <- jp_survey(tab, wave, "fb")
  expect_equal(e$wave[1:3], 2005:2007)
  # Taylor linearization of the covariance between any two cells.
  score <- function(k) {
    i <- d$year == e$wave[k] & d$sex == e$sex[k]
    z <- ifelse(i, d$w * ((d$f == "b") - e$estimate[k]), 0) / sum(d$w[i])
    tapply(z, d$unit, sum)
  }
  Z <- vapply(seq_len(nrow(e)), score, numeric(24))
  V <- Reduce(`+`, lapply(split(1:24, rep(1:6, each = 4)), function(i) {
    4 * stats::cov(Z[i, ])
  }))
  expect_equal(attr(e, "vcov"), V, ignore_attr = TRUE)

  fit <- fit1(e)
  expect_equal(fit$by, "sex")
  # Each series uses its own block, on the log scale and in time order.
  i <- which(e$sex == "M")[order(e$wave[e$sex == "M"])]
  p <- e$estimate[i]
  m <- fit$fits[[which(fit$cohorts$sex == "M")]]
  expect_equal(m$x, 2001:2008)
  expect_equal(m$S, V[i, i] / outer(p, p), ignore_attr = TRUE)
  # The same as naming everything, and as fitting the reordered rows alone.
  plain <- data.frame(year = e$wave, p = e$estimate, s = e$se)[i, ]
  ref <- fit1(plain, year, p, se = s, vcov = V[i, i])
  expect_equal(apc(ref)$estimate,
               subset(apc(fit), sex == "M")$estimate)
  expect_equal(e[TRUE, ], e)
  men <- subset(e, sex == "M")
  men <- men[order(men$wave), ]
  expect_equal(attr(men, "vcov"), V[i, i], ignore_attr = TRUE)
  expect_equal(apc(fit1(men))$lower, apc(ref)$lower)
})

test_that("ratios and single estimates are read", {
  skip_if_not_installed("survey")
  des <- survey_design(survey_data())
  tab <- survey::svyby(~y, ~year, des, survey::svyratio, denominator = ~z,
                       covmat = TRUE)
  e <- jp_survey(tab, year)
  expect_equal(e$estimate, tab[["y/z"]])
  expect_equal(sqrt(diag(attr(e, "vcov"))), e$se)
  two <- survey::svyby(~y + z, ~year, des, survey::svymean, covmat = TRUE,
                       vartype = "var")
  expect_error(jp_survey(two, year), "choose one with `y`: y, z")
  one <- survey::svyby(~z, ~year, des, survey::svymean, covmat = TRUE)
  expect_equal(jp_survey(two, "year", "z"), jp_survey(one, "year"))
})

test_that("log odds have the delta method covariance", {
  skip_if_not_installed("survey")
  tab <- survey::svyby(~y, ~year, survey_design(survey_data()),
                       survey::svymean, covmat = TRUE)
  p <- tab$y
  e <- jp_survey(tab, year, scale = "logit")
  g <- p * (1 - p)
  expect_equal(e$estimate, log(p / (1 - p)))
  expect_equal(attr(e, "vcov"), attr(tab, "var") / outer(g, g),
               ignore_attr = TRUE)
  fit <- fit1(e)
  expect_false(fit$settings$log)
  expect_equal(fit$fits[[1]]$S, attr(e, "vcov"))
  expect_error(fit1(e, log = TRUE), "log = FALSE")
  tab$y[1] <- 1
  expect_error(jp_survey(tab, year, scale = "logit"), "strictly between")
})

test_that("a missing covariance of repeated sampling units is reported once", {
  skip_if_not_installed("survey")
  d <- survey_data()
  des <- survey_design(d)
  tab <- survey::svyby(~y, ~year + sex, des, survey::svymean)
  w <- capture_warnings(jp_survey(tab, year, design = des))
  expect_length(w, 1)
  expect_match(w, "covmat = TRUE")
  expect_message(jp_survey(tab, year), "same sampling units")
  # Units drawn anew every year: nothing is missing and nothing is said.
  new <- survey_design(d, ~year + stratum)
  tab <- survey::svyby(~y, ~year, new, survey::svymean, covmat = TRUE)
  expect_silent(e <- jp_survey(tab, year))
  expect_null(attr(e, "vcov"))
  tab <- survey::svyby(~y, ~year, new, survey::svymean)
  expect_silent(e2 <- jp_survey(tab, year, design = new))
  expect_equal(as.data.frame(unclass(e2)), as.data.frame(unclass(e)))
})

test_that("tables that cannot be trusted are refused", {
  skip_if_not_installed("survey")
  tab <- survey::svyby(~y, ~year, survey_design(survey_data()),
                       survey::svymean, covmat = TRUE)
  expect_error(jp_survey(as.data.frame(unclass(tab)), year), "svyby")
  expect_error(jp_survey(tab[8:1, ], year), "svyby|changed")
  expect_error(jp_survey(tab, y), "not found")
  bare <- survey::svyby(~y, ~year, survey_design(survey_data()),
                        survey::svymean, keep.var = FALSE)
  expect_error(jp_survey(bare, year), "no standard errors")
  e <- jp_survey(tab, year)
  e$se <- 2 * e$se
  expect_error(fit1(e), "changed")
})

test_that("a supplied covariance is split over several cohorts", {
  d <- data.frame(x = rep(1:8, 2), y = 5 + sin(1:16), g = rep(1:2, each = 8))
  V <- .5^abs(outer(1:16, 1:16, "-")) * outer(1:16, 1:16)
  f <- fit1(d, x, y, by = "g", vcov = V)
  s <- 9:16
  g <- fit1(d[s, ], x, y, vcov = V[s, s])
  expect_equal(f$fits[[2]]$S, g$fits[[1]]$S)
  expect_equal(apc(f)$lower[apc(f)$g == 2], apc(g)$lower)
})

test_that("known variances fix the scale of the model", {
  d <- data.frame(x = 1:12, s = rep(c(.1, .2), 6))
  d$y <- 3 + .1 * d$x + .3 * pmax(d$x - 6, 0) + d$s * sin(5 * (1:12))
  fit <- function(...) {
    joinpoint(d, x, y, se = s, log = FALSE, kmax = 1, kmin = 0, ...)
  }
  f <- fit(known_variance = TRUE)
  expect_equal(f$settings$ci_method, "parametric")
  expect_output(print(f), "(known)", fixed = TRUE)
  expect_match(jp_report_settings(f, f$fits), "taken as known")
  m <- f$fits[[1]]$models[["1"]]
  keep <- d$x != m$tau
  i <- keep & d$x > m$tau
  # A segment is a weighted line with weights 1 / se^2 and no scale factor.
  X <- cbind(1, d$x[i])
  se <- sqrt(solve(crossprod(X / d$s[i]))[2, 2])
  a <- apc(f, 1)
  expect_equal(m$se_slopes[2], se)
  expect_equal(a$upper[2] - a$estimate[2], qnorm(.975) * se)
  # Twice the log likelihood ratio replaces n log(sse).
  cr <- f$fits[[1]]$criteria
  expect_equal(12 * diff(cr$bic), diff(cr$sse) + 2 * log(12))
  expect_equal(12 * diff(cr$bic3), diff(cr$sse) + 3 * log(12))
  # Degrees of freedom of the sampling variances.
  g <- apc(fit(known_variance = TRUE, variance_df = 15), 1)
  expect_equal(g$upper[2] - g$estimate[2], qt(.975, 15) * se)
  # The scale matters now, and does not by default.
  expect_equal(apc(fit(ci_method = "parametric"), 1)$estimate, a$estimate)
  d$s <- d$s * 10
  expect_equal(fit(known_variance = TRUE)$fits[[1]]$k_selected, 0)
  d$s <- d$s / 1000
  expect_warning(h <- fit(known_variance = TRUE), "vary more")
  expect_output(print(h), "known_variance = FALSE")
  # The same with a covariance matrix.
  d$s <- d$s * 100
  v <- joinpoint(d, x, y, vcov = diag(d$s^2), log = FALSE, kmax = 1,
                 known_variance = TRUE)
  expect_equal(apc(v, 1)$lower, a$lower)
  expect_equal(joinpoints(v, 1)$upper, joinpoints(f, 1)$upper)
  expect_error(joinpoint(d, x, y, known_variance = TRUE), "standard errors")
  expect_error(fit(known_variance = TRUE, ci_method = "empirical"),
               "parametric")
  expect_error(fit(known_variance = TRUE, variance_df = 0), "at least 1")
})

test_that("a known variance is used for jumps and by all output functions", {
  set.seed(3)
  x <- 1:20
  J <- as.numeric(x > 14)
  z <- rnorm(20)
  s <- seq(.04, .08, length.out = 20)
  y <- 2 + .03 * x - .1 * pmax(x - 6, 0) + .15 * J + .1 * z + rnorm(20, sd = s)
  d <- data.frame(x, z, y = exp(y), s = s * exp(y))
  fit <- function(...) {
    joinpoint(d, x, y, se = s, jump = 14, covariates = ~z, kmax = 1,
              known_variance = TRUE, ...)
  }
  # Smallest weighted SSE over the placements, with the jump fixed.
  sse <- function(g) {
    min(vapply(3:18, function(t) {
      deviance(lm(y - g * J ~ x + pmax(x - t, 0) + z, weights = 1 / s^2))
    }, numeric(1)))
  }
  for (df in c(Inf, 12)) {
    f <- fit(variance_df = df)
    m <- f$fits[[1]]$models[["1"]]
    j <- jump_estimates(f, 1)
    expect_equal(sse(j$lower[1]), m$sse + qf(.95, 1, df), tolerance = 1e-5)
    expect_equal(sse(j$upper[1]), m$sse + qf(.95, 1, df), tolerance = 1e-5)
    expect_equal(j$test_statistic[1]^2, sse(0) - m$sse, tolerance = 1e-5)
    expect_equal(j$p_value[1], 2 * pt(-j$test_statistic[1], df))
    # Without joinpoints: the weighted regression with residual variance 1.
    ref <- lm(y ~ x + J + z, weights = 1 / s^2)
    se <- sqrt(diag(summary(ref)$cov.unscaled))
    j <- jump_estimates(f, 0)
    expect_equal(j$se[1], se[["J"]])
    expect_equal(j$upper[1], coef(ref)[["J"]] + qt(.975, df) * se[["J"]])
    e <- model_estimates(f, 0)
    expect_equal(e$se[e$parameter == "z"], se[["z"]])
    expect_equal(e$p_value[e$parameter == "z"],
                 2 * pt(-abs(coef(ref)[["z"]] / se[["z"]]), df))
    # R squared does not depend on the scale.
    sst <- deviance(lm(y ~ 1, weights = 1 / s^2))
    expect_equal(model_selection(f)$criteria$r_squared[1],
                 1 - deviance(ref) / sst)
  }
})

test_that("comparisons select the common model with the known variance", {
  set.seed(8)
  d <- data.frame(x = rep(1:12, 2), g = rep(c("a", "b"), each = 12), s = .05)
  # The scatter is far below the standard errors, which do not support the
  # small change of slope.
  d$y <- 1 + .05 * d$x + .01 * pmax(d$x - 6, 0) + rnorm(24, sd = .001)
  used <- function(...) {
    f <- joinpoint(d, x, y, se = s, by = "g", kmax = 1, log = FALSE,
                   ci_method = "parametric", ...)
    jp_compare(f, n_perm = 19)
  }
  expect_equal(used()$joinpoints, 1)
  expect_equal(used(known_variance = TRUE)$joinpoints, 0)
})

test_that("an unreliable covariance is reported and can be smoothed", {
  skip_if_not_installed("survey")
  d <- survey_data()
  des <- survey_design(d)
  tab <- survey::svyby(~y, ~year + sex, des, survey::svymean, covmat = TRUE)
  expect_warning(e <- jp_survey(tab, year, design = des), "18 degrees")
  expect_silent(s <- jp_survey(tab, year, design = des, smooth = TRUE))
  i <- which(e$sex == "F")
  C <- cov2cor(attr(e, "vcov")[i, i])
  w <- 8 / 18
  D <- (1 - w) * C + w * mean(C[upper.tri(C)])
  diag(D) <- 1
  expect_equal(cov2cor(attr(s, "vcov")[i, i]), D)
  expect_equal(sqrt(diag(attr(s, "vcov"))), e$se)
  expect_error(jp_survey(tab, year, smooth = TRUE), "needs `design`")
  # The degrees of freedom reach the intervals of a known variance.
  f <- suppressWarnings(fit1(s, known_variance = TRUE))
  expect_equal(f$settings$variance_df, 18)
  expect_equal(f$fits[[1]]$models[["0"]]$df, 18)

  # Fewer degrees of freedom than years: no inverse.
  few <- survey_design(d[d$unit <= 8, ])
  tab <- survey::svyby(~y, ~year, few, survey::svymean, covmat = TRUE)
  expect_message(e <- jp_survey(tab, year), NA)
  expect_error(fit1(e), "not positive definite")
  expect_s3_class(fit1(jp_survey(tab, year, design = few, smooth = TRUE)),
                  "joinpoint")
})

test_that("a missing time does not count as another year of a unit", {
  skip_if_not_installed("survey")
  d <- data.frame(x = rep(1:3, each = 8), id = rep(1:12, each = 2),
                  y = c(0, 1, 1, 1, 0, 0, 1, 0))
  d$x[1] <- NA
  des <- survey::svydesign(ids = ~id, weights = ~1, data = d)
  tab <- survey::svyby(~y, ~x, des, survey::svymean)
  expect_silent(jp_survey(tab, x, design = des))
})

test_that("a negative average correlation is smoothed towards zero", {
  s <- c(1, 2, 3)
  C <- matrix(-0.3, 3, 3)
  C[1, 2] <- C[2, 1] <- 0.1
  diag(C) <- 1
  D <- cov2cor(jp_shrink_cor(C * outer(s, s), 0.5))
  expect_equal(D[upper.tri(D)], c(0.05, -0.15, -0.15))
  expect_equal(jp_shrink_cor(C * outer(s, s), 2), diag(s^2))
})
