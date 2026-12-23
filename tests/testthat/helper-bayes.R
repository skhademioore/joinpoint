# Stan runs only where it is asked for: not on CRAN, not in the jobs that set
# JOINPOINT_SKIP_STAN, and not without the backend.
skip_if_no_stan <- function(backend) {
  skip_on_cran()
  skip_if(identical(Sys.getenv("JOINPOINT_SKIP_STAN"), "true"),
          "Stan has its own job")
  skip_if_not_installed("posterior")
  if (backend == "cmdstanr") {
    skip_if_not(joinpoint:::jp_has_cmdstan(), "CmdStan is not installed")
  } else {
    skip_if_not_installed("rstan")
  }
}

bayes_series <- function() {
  x <- 2001:2016
  set.seed(5)
  r <- exp(3 + 0.03 * (x - 2001) - 0.12 * pmax(x - 2008, 0) +
             rnorm(16, 0, 0.03))
  data.frame(x, r, se = 0.03 * r)
}

# Exact probabilities of 0..kmax joinpoints for independent normal errors, by
# dense normal densities on a grid of the residual SD. Written without the
# functions of the package; two observations at the ends and in between.
exact_number <- function(x, y, kmax, v = rep(1, length(x)), known = FALSE,
                         change = log(1.1), trend = log(1.2)) {
  n <- length(x)
  inner <- x[2:(n - 1)]
  inner <- inner[vapply(inner, function(t) sum(x < t) >= 2 && sum(x > t) >= 2,
                        NA)]
  sets <- unlist(lapply(0:kmax, function(k) {
    if (k == 0) return(list(numeric(0)))
    s <- utils::combn(length(inner), k, simplify = FALSE)
    s <- lapply(s, function(i) inner[i])
    Filter(function(t) k == 1 || all(vapply(seq_len(k - 1), function(j) {
      sum(x > t[j] & x < t[j + 1]) >= 2
    }, NA)), s)
  }), recursive = FALSE)
  k <- lengths(sets)
  pk <- dpois(0:kmax, 1) / sum(dpois(0:kmax, 1))
  sg <- if (known) 1 else exp(seq(log(0.004), log(0.5), length.out = 80))
  prior <- if (known) 0 else dt(sg / 0.1, 3, log = TRUE) + log(sg)
  l <- vapply(sets, function(t) {
    X <- cbind(5, trend * (x - mean(x)), vapply(t, function(s) {
      change * stats::resid(stats::lm(pmax(x - s, 0) ~ x))
    }, numeric(n)))
    vapply(seq_along(sg), function(i) {
      R <- chol(tcrossprod(X) + diag(sg[i]^2 * v))
      prior[i] - sum(log(diag(R))) -
        sum(backsolve(R, y - mean(y), transpose = TRUE)^2) / 2
    }, numeric(1))
  }, numeric(length(sg)))
  l <- matrix(l, length(sg))
  w <- colSums(exp(l - max(l))) * (pk / tabulate(k + 1))[k + 1]
  as.numeric(tapply(w, k, sum) / sum(w))
}

# Replaces the sampler for a single placement with known standard errors, whose
# posterior needs no sampling.
fake_stan <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(
    jp_stan_backend = function(...) "none",
    jp_stan_sample = function(program, data, pars, opt, fixed = FALSE) {
      if (!fixed || data$M != 1) stop("The sampler is called.")
      v <- c("placement", "p_number[1]", paste0("p_at[", seq_len(data$C), "]"))
      a <- array(0, c(opt$iter_sampling, opt$chains, length(v)),
                 list(NULL, NULL, v))
      a[, , 1:2] <- 1
      list(draws = a)
    },
    jp_bayes_diagnose = function(...) list(notes = NULL),
    .package = "joinpoint", .env = env
  )
}
