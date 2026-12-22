d <- subset(us_mortality, cause == "Stroke")

test_that("selection methods run and pick a model within bounds", {
  for (m in c("wbic", "wbic_alt", "bic", "bic3", "mbic", "dds")) {
    fit <- joinpoint(d, year, rate, kmax = 3, method = m,
                     ci_method = "parametric")
    k <- fit$fits[[1]]$k_selected
    expect_true(k >= 0 && k <= 3)
  }
})

test_that("empirical quantile intervals contain the estimates", {
  fit <- joinpoint(d, year, rate, kmax = 2,
                   control = jp_control(n_resample = 200))
  a <- apc(fit)
  expect_true(all(a$lower <= a$estimate & a$estimate <= a$upper))
  expect_true(all(is.na(a$statistic)))
  j <- joinpoints(fit)
  expect_true(all(j$lower <= j$estimate & j$estimate <= j$upper))
})

test_that("MADWD lowers the number of joinpoints", {
  fit0 <- joinpoint(d, year, rate, kmax = 3, method = "bic",
                    ci_method = "parametric")
  fit1 <- joinpoint(d, year, rate, kmax = 3, method = "bic",
                    ci_method = "parametric",
                    control = jp_control(madwd = 3))
  expect_lt(fit1$fits[[1]]$k_selected, fit0$fits[[1]]$k_selected)
  res <- model_selection(fit1)$madwd$result
  expect_equal(res, c(rep("Fail", length(res) - 1L), "Pass"))
})

test_that("error structures are applied", {
  pi <- subset(us_mortality, cause == "Influenza and Pneumonia")
  pi$deaths <- round(pi$rate * pi$population / 1e5)
  fit <- joinpoint(pi, year, count = deaths, population = population,
                   variance = "poisson", kmax = 2, ci_method = "parametric")
  expect_equal(fit$settings$variance, "poisson")
  # This long series has slow swings that two joinpoints cannot follow.
  expect_warning(
    fit_ar <- joinpoint(d, year, rate, kmax = 2, autocorrelation = "estimate",
                        ci_method = "parametric"), "persistent")
  expect_true(abs(fit_ar$fits[[1]]$rho) < 1)
  expect_error(joinpoint(d, year, rate, autocorrelation = "ar1"), "nci")
  fit_rho <- joinpoint(d, year, rate, kmax = 2, autocorrelation = 0.3,
                       ci_method = "parametric")
  expect_true(is.matrix(fit_rho$fits[[1]]$S))
  expect_error(joinpoint(d, year, rate, variance = "se"), "standard errors")
})

test_that("zero counts get 0.5 under the documented conditions", {
  dd <- data.frame(t = 1:12, n = c(0, 3, 5, 2, 0, 6, 7, 4, 9, 8, 11, 10))
  fit <- joinpoint(dd, t, n, type = "count", variance = "poisson", kmax = 1,
                   ci_method = "parametric")
  expect_equal(sum(fit$fits[[1]]$data$corrected), 2)
  expect_equal(min(fit$fits[[1]]$data$r), 0.5)
})

test_that("exclusions keep observed points but drop them from fitting", {
  fit <- joinpoint(d, year, rate, kmax = 2, exclude = c(1997, 1998),
                   ci_method = "parametric")
  dat <- as.data.frame(fit)
  expect_equal(sum(!dat$included), 2)
  expect_equal(nobs(fit), nrow(d) - 2)
  expect_equal(max(apc(fit)$end), 1996)
})

test_that("jump and comparability ratio models recover a coding change", {
  set.seed(2)
  x <- 1980:2010
  y <- exp(3 + 0.02 * (x - 1980) + log(0.85) * (x >= 1999) +
             rnorm(length(x), sd = 0.01))
  dd <- data.frame(x = x, y = y)
  fj <- joinpoint(dd, x, y, kmax = 1, jump = 1998, method = "bic",
                  ci_method = "parametric")
  jt <- jump_estimates(fj, model = 0)
  expect_equal(jt$estimate[2], 0.85, tolerance = 0.02)
  fc <- joinpoint(dd, x, y, kmax = 1, jump = 1998, comparability_ratio = 0.85,
                  method = "bic", ci_method = "parametric")
  expect_equal(apc(fc)$estimate[1], 2.02, tolerance = 0.05)
  p <- predict(fc)
  expect_lt(abs(log(p$fit[1] / y[1])), 0.05)
})

test_that("linear models report slopes and average annual changes", {
  fit <- joinpoint(d, year, rate, log = FALSE, kmax = 1, method = "bic",
                   ci_method = "parametric")
  a <- apc(fit)
  m <- fit$fits[[1]]$models[[as.character(fit$fits[[1]]$k_selected)]]
  expect_equal(a$estimate, m$slopes)
  expect_false(is.null(aapc(fit)))
  expect_true(any(grepl("Slope", names(jp_table(fit)))))
})

test_that("cohorts with unusable data are skipped with a warning", {
  dd <- us_mortality
  dd$rate[dd$cause == "Cancer"][3] <- NA
  expect_warning(
    fit <- joinpoint(dd, year, rate, by = "cause", kmax = 1,
                     ci_method = "parametric"),
    "Cancer skipped"
  )
  expect_null(fit$fits[[2]])
  expect_error(joinpoint(dd[dd$cause == "Cancer", ], year, rate),
               "Missing values")
})

test_that("control settings and model limits are validated", {
  expect_error(jp_control(perm_seed = NA), "perm_seed")
  expect_error(jp_control(aapc_full = "yes"), "aapc_full")
  expect_error(jp_control(dds_cutoffs = c(200, 10)), "dds_cutoffs")
  tb <- subset(us_mortality, cause == "Tuberculosis")
  expect_error(joinpoint(tb, year, rate, kmin = -1), "whole numbers")
  expect_error(joinpoint(tb, year, rate, kmax = 1.5), "whole numbers")
})

test_that("wbic_alt weights BIC3 by the smallest local partial R squared", {
  pick <- function(m, ...) {
    f <- joinpoint(..., kmax = 3, method = m)
    list(crit = model_selection(f)$criteria, fit = f$fits[[1]], obj = f)
  }
  counts <- transform(d, deaths = round(rate * 200), pop = 2e7)
  runs <- list(
    function(m) pick(m, d, year, rate, ci_method = "parametric"),
    function(m) pick(m, counts, year, count = deaths, population = pop,
                     family = "poisson", overdispersion = TRUE)
  )
  for (run in runs) {
    lo <- run("wbic_alt")
    hi <- run("wbic")$crit
    cr <- lo$crit
    expect_true(is.na(cr$weight[1]))
    expect_equal(cr$weight[2], hi$weight[2])
    expect_true(all(cr$weight[3:4] < hi$weight[3:4]))
    w <- ifelse(is.na(cr$weight), 0, cr$weight)
    expect_equal(cr$wbic_alt, (1 - w) * cr$bic + w * cr$bic3)
    expect_equal(lo$fit$k_selected, cr$joinpoints[which.min(cr$wbic_alt)])
    expect_s3_class(plot_selection(lo$obj), "ggplot")
    expect_s3_class(plot_models(lo$obj), "ggplot")
  }
  # The weight is the partial R squared of the slope change over the two
  # segments next to the joinpoint.
  m <- pick("wbic_alt", d, year, rate, ci_method = "parametric")
  tau <- m$fit$models[["2"]]$tau
  e <- c(min(d$year) - 1, tau, max(d$year))
  r2 <- sapply(1:2, function(i) {
    s <- d[d$year > e[i] & d$year <= e[i + 2], ]
    h <- pmax(s$year - tau[i], 0)
    1 - deviance(lm(log(rate) ~ year + h, s)) / deviance(lm(log(rate) ~ year, s))
  })
  expect_equal(m$crit$weight[3], min(r2), tolerance = 1e-6)
})
