for (backend in c("rstan", "cmdstanr")) {
  test_that(paste("normal models match the exact probabilities with", backend), {
    skip_if_no_stan(backend)
    d <- bayes_series()
    fit <- suppressMessages(jp_bayes(d, x, r, kmax = 2, seed = 1,
                                     backend = backend))
    p <- model_selection(fit)$criteria$probability
    expect_equal(p, exact_number(d$x, log(d$r), 2), tolerance = 0.03)
    expect_lt(max(fit$fits[[1]]$diagnostics$table$rhat), 1.02)
    known <- suppressMessages(jp_bayes(d, x, r, se = se, known_variance = TRUE,
                                       kmax = 2, seed = 1, backend = backend))
    p <- model_selection(known)$criteria$probability
    expect_equal(p, exact_number(d$x, log(d$r), 2, (d$se / d$r)^2, TRUE),
                 tolerance = 1e-6)
  })

  test_that(paste("counts and autocorrelated errors run with", backend), {
    skip_if_no_stan(backend)
    d <- bayes_series()
    set.seed(9)
    d$pop <- 20000
    d$n <- rpois(16, d$pop * d$r / 1000)
    run <- function(..., iter = 500) {
      suppressMessages(jp_bayes(d, x, ..., kmax = 1, seed = 2,
                                iter_sampling = iter, backend = backend))
    }
    for (fam in c("poisson", "negbin", "binomial")) {
      fit <- run(count = n, population = pop, family = fam)
      expect_equal(model_selection(fit)$criteria$joinpoints, 0:1)
      expect_equal(joinpoints(fit, 1)$estimate, 2008, tolerance = 2 / 2008)
    }
    ar <- run(y = r, autocorrelation = "estimate", iter = 2000)
    expect_true(all(ar$fits[[1]]$draws$rho > 0 & ar$fits[[1]]$draws$rho < 1))
  })
}
