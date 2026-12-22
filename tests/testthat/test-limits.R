fit_limits <- function(d, limits, k = 1, ...) {
  joinpoint(d, x, y, log = FALSE, type = "other", kmin = k, kmax = k,
            ci_method = "parametric",
            control = jp_control(tau_limits = limits), ...)
}
lims <- function(f) as.matrix(joinpoints(f)[c("lower", "upper")])

test_that("limits lie where the profile crosses the cutoff", {
  set.seed(11)
  x <- 1:18
  y <- 0.8 * pmax(x - 9.5, 0) + rnorm(18)
  d <- data.frame(x, y)
  f <- fit_limits(d, "between")
  ci <- lims(f)
  rss <- function(t) sum(resid(lm(y ~ x + pmax(x - t, 0)))^2)
  q <- rss(joinpoints(f)$estimate)
  cut <- q * (1 + qf(.95, 1, 14) / 14)
  expect_equal(c(rss(ci[1]), rss(ci[2])), c(cut, cut), tolerance = 1e-3)
  expect_false(any(ci %in% x))
  # The accepted grid points are those between the limits.
  nci <- lims(fit_limits(d, "nci"))
  expect_equal(as.vector(nci), c(ceiling(ci[1]), floor(ci[2])))
})

test_that("limits agree with a fine grid for several joinpoints", {
  set.seed(4)
  x <- 1:24
  y <- 2 * pmax(x - 8.4, 0) - 3 * pmax(x - 16.6, 0) + rnorm(24, sd = .7)
  d <- data.frame(x, y)
  ci <- lims(fit_limits(d, "between", 2))
  # Reference: joinpoint j anywhere, the other one on the observations.
  rss <- function(a, b) {
    sum(lm.fit(cbind(1, x, pmax(x - a, 0), pmax(x - b, 0)), y)$residuals^2)
  }
  on <- 3:22
  q <- min(outer(on, on, Vectorize(function(a, b) {
    if (b - a >= 3) rss(a, b) else Inf
  })))
  cut <- q * (1 + 2 * qf(.95, 2, 18) / 18)
  prof <- function(j, t) {
    o <- if (j == 1) on[on - t > 3] else on[t - on > 3]
    min(vapply(o, function(u) if (j == 1) rss(t, u) else rss(u, t), 0))
  }
  for (j in 1:2) for (s in 1:2) {
    expect_equal(prof(j, ci[j, s]), cut, tolerance = 1e-3)
  }
})

test_that("the rule for the limits changes nothing but the limits", {
  tb <- subset(us_mortality, cause == "Tuberculosis" & year >= 1950)
  fits <- lapply(c("between", "nci"), function(r) {
    joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric",
              control = jp_control(tau_limits = r))
  })
  ci <- lapply(fits, lims)
  expect_identical(joinpoints(fits[[2]])$estimate,
                   joinpoints(fits[[1]])$estimate)
  expect_identical(apc(fits[[2]]), apc(fits[[1]]))
  expect_identical(aapc(fits[[2]]), aapc(fits[[1]]))
  expect_true(all(ci[[1]][, 1] <= ci[[2]][, 1] & ci[[1]][, 2] >= ci[[2]][, 2]))
  expect_error(jp_control(tau_limits = "wide"), "should be one of")
  r <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric",
                 control = jp_control(engine = "R"))
  expect_equal(lims(r), ci[[1]], tolerance = 1e-6)
})

test_that("limits stop at the last location a joinpoint may have", {
  set.seed(3)
  d <- data.frame(x = 1:10, y = rnorm(10))
  # With two observations before and after a joinpoint the first and last
  # admissible years are 3 and 8, and a joinpoint may lie in the gaps next to
  # them.
  expect_equal(as.vector(lims(fit_limits(d, "nci"))), c(3, 8))
  expect_equal(as.vector(lims(fit_limits(d, "between"))), c(2, 9),
               tolerance = 1e-3)
})

test_that("an exact fit has limits at its joinpoint", {
  x <- 1:20
  f <- fit_limits(data.frame(x, y = 1 + x - 2 * pmax(x - 10, 0)), "between")
  expect_equal(as.vector(lims(f)), c(10, 10), tolerance = 1e-4)
})

test_that("likelihood fits have limits on the profile deviance", {
  set.seed(1)
  x <- 1:30
  pop <- 1e5
  n <- rpois(30, pop * exp(-6 + .03 * x - .08 * pmax(x - 15.5, 0)))
  f <- joinpoint(data.frame(x, n, pop), x, count = n, population = pop,
                 family = "poisson", kmin = 1, kmax = 1,
                 ci_method = "parametric")
  dv <- function(t) {
    deviance(glm(n ~ x + pmax(x - t, 0) + offset(log(rep(pop, 30))),
                 family = poisson(), control = list(epsilon = 1e-12)))
  }
  cut <- dv(joinpoints(f)$estimate) + qchisq(.95, 1)
  ci <- lims(f)
  expect_equal(c(dv(ci[1]), dv(ci[2])), c(cut, cut), tolerance = 1e-3)
})
