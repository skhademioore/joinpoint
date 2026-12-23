stored <- function() {
  readRDS(system.file("extdata", "bayes_cancer.rds", package = "joinpoint"))
}

test_that("priors are checked and converted to the model scale", {
  expect_error(jp_prior(change = -1), "positive")
  expect_error(jp_prior(joinpoints = c(0, 0)), "nonnegative")
  s <- jp_prior_scale(jp_prior(), TRUE)
  expect_equal(c(s$change, s$trend, s$sigma), c(log(1.1), log(1.2), 0.1))
  expect_equal(jp_prior_scale(jp_prior(per = 12), TRUE)$change, log(1.1) / 12)
  l <- jp_prior_scale(jp_prior(), FALSE, x = 0:10, y = c(0:9, 20))
  expect_equal(l$change, 4 * 20 / 10)
  # The default for linear models follows the units of the response
  l2 <- jp_prior_scale(jp_prior(), FALSE, x = 0:10, y = 1000 * c(0:9, 20))
  expect_equal(l2$change, 1000 * l$change)
  expect_equal(l2$sigma, 1000 * l$sigma)
  expect_output(print(jp_prior()), "number of joinpoints:  poisson")
})

test_that("the prior of the number is normalized over the possible numbers", {
  expect_equal(jp_prior_number("poisson", 0, 3), dpois(0:3, 1) / sum(dpois(0:3, 1)))
  expect_equal(jp_prior_number("uniform", 1, 2), c(0, 0.5, 0.5))
  expect_equal(jp_prior_number(c(2, 1, 1, 9), 0, 2), c(0.5, 0.25, 0.25))
  expect_error(jp_prior_number(c(1, 1), 0, 2), "weight for each")
  expect_error(jp_prior_number(c(1, 0, 0), 1, 2), "positive prior")
})

test_that("all admissible placements are listed with their prior", {
  x <- 1:12
  cand <- jp_candidates(x, 0)
  cons <- jp_constraints(x, cand, 2, 2)
  p <- jp_prior_number("poisson", 0, 2)
  pl <- jp_placements(cand, cons, 2, p)
  expect_equal(tabulate(pl$k + 1), c(1, jp_node_counts(cons, 2)$models))
  expect_equal(as.numeric(tapply(exp(pl$log_prior), pl$k, sum)), p)
})

test_that("the basis spans the hinges and keeps level and slope apart", {
  x <- c(1, 2, 4, 5, 7, 8, 9)
  b <- jp_bayes_basis(x, c(4, 7))
  expect_lt(max(abs(crossprod(b$B[, 1:2], b$B[, 3:4]))), 1e-10)
  h <- pmax(x - 4, 0)
  expect_equal(unname(lm.fit(b$B[, 1:3], h)$residuals), rep(0, 7),
               tolerance = 1e-10)
})

test_that("draws give the trend, its slopes and the response", {
  f <- list(kmax = 2, basis = list(xm = 5, hm = c(1, 0.5), hs = c(0.4, 0.2),
                                   cand = c(4, 7)),
            draws = list(k = c(2L, 1L, 0L), at = rbind(1:2, c(2L, NA), NA),
                         coef = cbind(1, c(0.1, 0.2, 0.3), c(0.5, -0.4, NA),
                                      c(-0.3, NA, NA))))
  v <- jp_bayes_link(f, c(2, 3, 5, 6, 8, 9))
  sl <- jp_bayes_slopes(f)
  expect_equal(v[, 2] - v[, 1], sl[, 1])
  expect_equal(v[1, 4] - v[1, 3], sl[1, 2])
  expect_equal(v[1, 6] - v[1, 5], sl[1, 3])
  expect_equal(v[2, 6] - v[2, 5], sl[2, 2])
  expect_equal(jp_bayes_response(0, list(family = "binomial", type = "percent")),
               50)
  expect_equal(jp_bayes_response(0, list(family = "poisson", rate_per = 1e5)),
               1e5)
})

test_that("the mode for counts is that of the posterior", {
  x <- 1:12
  X <- cbind(1, scale(x)[, 1])
  y <- c(12, 15, 11, 18, 20, 17, 25, 22, 28, 30, 27, 35)
  for (fam in c("poisson", "negbin", "binomial")) {
    cv <- if (fam == "negbin") 0.2 else 0
    off <- if (fam == "binomial") -1 else 3
    f <- jp_count_mode(X, off, y, rep(100, 12), fam, cv)
    lp <- function(b) {
      e <- off + drop(X %*% b)
      sum(dnorm(b, log = TRUE)) + sum(switch(fam,
        poisson = dpois(y, exp(e), log = TRUE),
        negbin = dnbinom(y, size = 1 / cv^2, mu = exp(e), log = TRUE),
        binomial = dbinom(y, 100, plogis(e), log = TRUE)
      ))
    }
    o <- optim(c(0, 0), function(b) -lp(b), method = "BFGS",
               control = list(reltol = 1e-14))
    expect_equal(f$b, o$par, tolerance = 1e-4)
  }
})

test_that("settings that are not available are refused before sampling", {
  d <- data.frame(x = 1:12, r = exp(1:12 / 20), n = 1:12, p = 100)
  expect_error(jp_bayes(d, x, r, jump = 5), "Not available.*jump")
  expect_error(jp_bayes(d, x, r, vcov = diag(12)), "Not available.*vcov")
  expect_error(jp_bayes(d, x, r, n_chains = 2), "Unused")
  expect_error(jp_bayes(d, x, r, family = "poisson"), "count")
  expect_error(jp_bayes(d, x, count = n, population = p, family = "poisson",
                        autocorrelation = 0.3), "independent errors")
  expect_error(jp_bayes(d, x, r, known_variance = TRUE), "standard errors")
  expect_error(jp_bayes(d, x, r, kmin = 2, kmax = 1), "kmin")
  expect_error(jp_bayes(d, x, r, iter_sampling = 0), "iter_sampling")
  expect_error(jp_bayes(d, x, r, prior = list()), "jp_prior")
})

test_that("the number of placements is limited", {
  x <- 1:30
  cons <- jp_constraints(x, jp_candidates(x, 0), 2, 2)
  s <- list(kmin = 0, kmax = 4, max_placements = 500, control = jp_control(),
            label = "A")
  expect_error(jp_bayes_kmax(30, cons, s), "placements of up to 4 joinpoints")
  s["kmax"] <- list(NULL)
  expect_message(k <- jp_bayes_kmax(30, cons, s), "instead of the recommended")
  total <- 1 + cumsum(jp_node_counts(cons, 5)$models)
  expect_identical(k, max(which(total <= 500)))
})

test_that("a backend that cannot be used is explained", {
  if (!nzchar(system.file(package = "rstan"))) {
    expect_error(jp_stan_backend("rstan"), "not installed.*install.packages")
  }
  if (!jp_has_cmdstan()) {
    expect_error(jp_stan_backend("cmdstanr"), "install_cmdstan")
  }
  expect_error(jp_stan_backend("jags"), "should be one of")
})

test_that("chains that disagree and few effective draws are reported", {
  skip_if_not_installed("posterior")
  set.seed(1)
  n <- 4000
  fit <- list(x = 1:10, kmax = 0, probability = 1,
              basis = list(xm = 5.5, hm = numeric(0), hs = numeric(0),
                           cand = numeric(0)),
              draws = list(chains = 4, k = rep(0L, n), at = matrix(0L, n, 0),
                           coef = cbind(rnorm(n), rnorm(n)),
                           p_number = matrix(1, n), sigma = rnorm(n)))
  s <- list(sampler = list(adapt_delta = 0.9))
  ok <- jp_bayes_diagnose(fit, s, list(), list(divergent = 0, max_treedepth = 0))
  expect_length(ok$notes, 0)
  # One chain at another place, with no divergent transition
  fit$draws$sigma <- fit$draws$sigma + rep(c(0, 0, 0, 3), each = n / 4)
  bad <- jp_bayes_diagnose(fit, s, list(), list(divergent = 0, max_treedepth = 0))
  expect_match(bad$notes, "R-hat is above 1.01", all = FALSE)
  expect_match(bad$notes, "effective sample size", all = FALSE)
  div <- jp_bayes_diagnose(fit, s, list(), list(divergent = 7, max_treedepth = 0))
  expect_match(div$notes, "7 of 4000 transitions diverged", all = FALSE)
  # Exact probabilities do not vary, which is no fault of the chains
  fit[c("probability", "kmax")] <- list(c(0.4, 0.6), 1)
  fit$basis[c("hm", "hs", "cand")] <- list(1, 0.1, 5)
  fit$draws$sigma <- NULL
  fit$draws$at <- matrix(NA_integer_, n, 1)
  fit$draws$coef <- cbind(rnorm(n), rnorm(n), NA)
  fit$draws$p_number <- matrix(c(0.4, 0.6), n, 2, byrow = TRUE)
  none <- list(divergent = 0, max_treedepth = 0)
  s$known_variance <- TRUE
  expect_length(jp_bayes_diagnose(fit, s, list(), none)$notes, 0)
  s$known_variance <- FALSE
  expect_match(jp_bayes_diagnose(fit, s, list(), none)$notes, "R-hat",
               all = FALSE)
})

test_that("results of a stored fit agree with each other", {
  fit <- stored()
  p <- model_selection(fit)$criteria
  expect_equal(sum(p$probability), 1)
  expect_equal(sum(p$prior), 1)
  expect_equal(p$bayes_factor[p$selected], 1)
  at <- joinpoints(fit, type = "probability")
  expect_equal(sum(at$probability), sum(p$joinpoints * p$probability),
               tolerance = 1e-6)
  a <- apc(fit)
  k <- p$joinpoints[p$selected]
  expect_equal(nrow(a), k + 1)
  expect_equal(nrow(joinpoints(fit)), k)
  expect_true(all(a$lower < a$estimate & a$estimate < a$upper))
  expect_equal(nrow(apc(fit, type = "yearly")), nobs(fit) - 1)
  # A number without enough draws has no estimates
  all <- apc(fit, "all")
  expect_true(all(is.na(all$estimate[all$draws < 100])))
  expect_error(apc(fit, 9), "model")
  expect_error(aapc(fit, modle = 1), "Unused")
  one <- aapc(fit, ranges = c(1990, 1998))
  expect_equal(c(one$start, one$end), c(1990, 1998))
})

test_that("stored fits predict, print, plot and tidy", {
  fit <- stored()
  t <- predict(fit, data.frame(year = c(1980, 1999)))
  o <- predict(fit, data.frame(year = c(1980, 1999)), interval = "prediction")
  expect_true(all(o$upper - o$lower > t$upper - t$lower))
  expect_equal(as.data.frame(fit)$fit, fitted(fit))
  expect_error(predict(fit, data.frame(x = 1)), "year")
  expect_output(print(fit), "Probability of the number of joinpoints")
  expect_output(print(fit), "Averaged over the number")
  expect_output(print(summary(fit)), "ess_tail")
  for (ty in c("trend", "joinpoints", "number", "yearly")) {
    expect_s3_class(ggplot2::autoplot(fit, type = ty), "ggplot")
  }
  skip_if_not_installed("generics")
  td <- generics::tidy(fit, "apc")
  expect_true(all(c("conf.low", "conf.high") %in% names(td)))
  expect_lt(generics::glance(fit)$rhat, 1.01)
  skip_if_not_installed("posterior")
  d <- posterior::as_draws_array(fit)
  expect_equal(posterior::nchains(d), 4)
  expect_true("trend[1]" %in% posterior::variables(d))
})
