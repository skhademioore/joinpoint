trend_data <- function(seed = 1, n = 16) {
  set.seed(seed)
  x <- 2001:(2000 + n)
  mu <- 3 + 0.02 * (x - 2001) - 0.06 * pmax(x - 2010, 0)
  data.frame(year = x, rate = exp(mu + rnorm(n, sd = 0.04)))
}

# The resampled series, drawn as documented, analyzed by joinpoint().
by_hand <- function(fit, B, seed, ...) {
  f <- fit$fits[[1]]
  m <- f$models[[as.character(f$kmax)]]
  set.seed(seed)
  Y <- m$fitted +
    joinpoint:::jp_eq_residuals(m$resid, B, "kim2017")
  lapply(seq_len(B), function(i) {
    joinpoint(data.frame(year = f$x, rate = exp(Y[, i])), year, rate,
              kmax = f$kmax, ci_method = "parametric", ...)
  })
}

test_that("every resample is analyzed as joinpoint() would", {
  for (method in c("wbic", "bic3", "dds")) {
    fit <- joinpoint(trend_data(), year, rate, kmax = 2, method = method,
                     ci_method = "parametric",
                     control = jp_control(aapc_last = 5))
    u <- jp_selection_uncertainty(fit, n_resample = 25, seed = 11)
    r <- by_hand(fit, 25, 11, method = method,
                 control = jp_control(aapc_last = 5))
    k <- vapply(r, function(z) z$fits[[1]]$k_selected, numeric(1))
    expect_equal(u$selection$percent, 4 * as.vector(table(factor(k, 0:2))))
    at <- unlist(lapply(r, function(z) joinpoints(z)$estimate))
    shown <- u$joinpoints[u$joinpoints$percent > 0, ]
    expect_equal(shown$x, sort(unique(at)))
    expect_equal(shown$percent, 4 * as.vector(table(at)))
    a <- log1p(sapply(r, function(z) aapc(z)$estimate) / 100)
    s <- log1p(sapply(r, function(z) utils::tail(apc(z)$estimate, 1)) / 100)
    th <- rbind(a, s)
    # The mean is that of the percent changes, not of the log slopes.
    expect_equal(u$trends$mean, unname(rowMeans(100 * expm1(th))))
    q <- apply(th, 1, stats::quantile, c(0.025, 0.975), names = FALSE)
    expect_equal(u$trends$lower, 100 * expm1(unname(q[1, ])))
    expect_equal(u$trends$upper, 100 * expm1(unname(q[2, ])))
    expect_equal(u$trends$estimate,
                 c(aapc(fit)$estimate, utils::tail(apc(fit)$estimate, 1)))
  }
})

test_that("the minimum difference worth detecting is applied in resamples", {
  ctrl <- jp_control(madwd = 5)
  fit <- joinpoint(trend_data(), year, rate, kmax = 2, control = ctrl,
                   ci_method = "parametric")
  u <- jp_selection_uncertainty(fit, n_resample = 25, seed = 11)
  r <- by_hand(fit, 25, 11, control = ctrl)
  k <- vapply(r, function(z) z$fits[[1]]$k_selected, numeric(1))
  expect_equal(u$selection$percent, 4 * as.vector(table(factor(k, 0:2))))
})

test_that("the frequencies follow the clarity of the change", {
  x <- 1:20
  set.seed(3)
  e <- rnorm(20)
  clear <- data.frame(x = x, y = 10 + 2 * pmax(x - 10, 0) + e)
  fit <- joinpoint(clear, x, y, log = FALSE, kmax = 1,
                   ci_method = "parametric")
  u <- jp_selection_uncertainty(fit, n_resample = 100)
  expect_equal(u$selection$percent, c(0, 100))
  expect_equal(sum(u$joinpoints$percent), 100)
  expect_true(all(abs(u$joinpoints$x[u$joinpoints$percent > 20] - 10) <= 1))
  expect_true(all(u$trends$lower < u$trends$mean &
                    u$trends$mean < u$trends$upper))
  # The requested ranges replace those of the fit.
  u <- jp_selection_uncertainty(fit, n_resample = 50,
                                ranges = list(c(1, 10), c(10, 20)))
  expect_equal(u$trends$range, c("1-10", "10-20", "Last segment"))
  expect_equal(u$trends$start, c(1, 10, joinpoints(fit)$estimate))
})

test_that("results are reproducible and leave the random numbers alone", {
  d <- rbind(cbind(g = "a", trend_data(1)), cbind(g = "b", trend_data(2)))
  fit <- joinpoint(d, year, rate, by = "g", kmax = 1,
                   ci_method = "parametric")
  set.seed(5)
  before <- .Random.seed
  u <- jp_selection_uncertainty(fit, n_resample = 40)
  expect_identical(.Random.seed, before)
  expect_identical(jp_selection_uncertainty(fit, n_resample = 40), u)
  expect_equal(unique(u$selection$g), c("a", "b"))
  # A series gives the same results alone.
  one <- joinpoint(d[d$g == "b", ], year, rate, kmax = 1,
                   ci_method = "parametric")
  u1 <- jp_selection_uncertainty(one, n_resample = 40)
  expect_equal(u1$trends, u$trends[u$trends$g == "b", -1],
               ignore_attr = TRUE)
  skip_on_cran()
  expect_identical(jp_selection_uncertainty(fit, n_resample = 40, cores = 2),
                   u)
})

test_that("permutation tests, correlated errors and covariates are covered", {
  d <- trend_data()
  fit <- suppressMessages(joinpoint(
    d, year, rate, kmax = 1, method = "permutation",
    ci_method = "parametric", control = jp_control(n_perm = 99)
  ))
  u <- jp_selection_uncertainty(fit, n_resample = 10, n_perm = 49)
  expect_equal(sum(u$selection$percent), 100)
  expect_identical(jp_selection_uncertainty(fit, n_resample = 10,
                                            n_perm = 49), u)
  d$z <- rep(0:1, 8)
  fit <- joinpoint(d, year, rate, kmax = 1, autocorrelation = 0.3,
                   covariates = ~z, ci_method = "parametric")
  u <- jp_selection_uncertainty(fit, n_resample = 20)
  expect_equal(sum(u$selection$percent), 100)
  expect_false(anyNA(u$trends))
})

test_that("both engines give the same resamples", {
  d <- trend_data()
  a <- joinpoint(d, year, rate, kmax = 1, ci_method = "parametric")
  b <- joinpoint(d, year, rate, kmax = 1, ci_method = "parametric",
                 control = jp_control(engine = "R"))
  expect_equal(jp_selection_uncertainty(a, n_resample = 10),
               jp_selection_uncertainty(b, n_resample = 10))
})

test_that("the print method names the frequencies and the caveat", {
  d <- rbind(cbind(g = "a", trend_data(1)), cbind(g = "b", trend_data(2)))
  fit <- joinpoint(d, year, rate, by = "g", kmax = 1,
                   ci_method = "parametric")
  out <- capture.output(print(jp_selection_uncertainty(fit, n_resample = 20)))
  expect_length(grep("Joinpoints selected: 0", out), 2)
  expect_length(grep("APC Last segment", out), 2)
  expect_match(paste(out, collapse = " "), "experimental")
  # Without any joinpoint there are no locations.
  flat <- joinpoint(trend_data(), year, rate, kmax = 0,
                    ci_method = "parametric")
  u <- jp_selection_uncertainty(flat, n_resample = 10)
  expect_null(u$joinpoints)
  expect_equal(u$selection$percent, 100)
  expect_output(print(u), "0* (100%)", fixed = TRUE)
})

test_that("unsuitable fits and arguments are refused", {
  d <- trend_data()
  fit <- joinpoint(d, year, rate, kmax = 1, ci_method = "parametric")
  expect_error(jp_selection_uncertainty(fit, n_resample = 1), "n_resample")
  expect_error(jp_selection_uncertainty(fit, alpha = 2), "alpha")
  expect_error(jp_selection_uncertainty(fit, seed = "a"), "seed")
  expect_error(jp_selection_uncertainty(fit, cores = 0), "cores")
  cont <- joinpoint(d, year, rate, kmax = 1, continuous = TRUE)
  expect_error(jp_selection_uncertainty(cont), "grid joinpoints")
  d$n <- 1e5
  d$c <- round(100 * d$rate)
  pois <- joinpoint(d, year, count = c, population = n, family = "poisson",
                    kmax = 1)
  expect_error(jp_selection_uncertainty(pois), "least squares")
})
