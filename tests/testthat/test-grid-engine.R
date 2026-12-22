# The grid search written in R against the compiled search.

# Both engines through jp_grid_search(): equal SSEs (relative to the
# variation left by the base model), equal profiles, and equal joinpoints
# unless two placements fit equally well.
expect_same_search <- function(x, Y, W, cand, cons, kmax, extra = NULL,
                               profile = FALSE) {
  a <- joinpoint:::jp_grid_search(x, Y, W, cand, cons, kmax, extra, profile,
                                  engine = "compiled")
  b <- joinpoint:::jp_grid_search(x, Y, W, cand, cons, kmax, extra, profile,
                                  engine = "R")
  expect_identical(dim(a$sse), dim(b$sse))
  expect_identical(is.finite(a$sse), is.finite(b$sse))
  base <- a$sse[, 1L]
  fin <- is.finite(a$sse)
  expect_lt(max(c(0, abs(a$sse - b$sse)[fin] / base[row(a$sse)[fin]])),
            1e-9)
  for (k in seq_len(ncol(a$sse) - 1L)) {
    ia <- a$idx[[k + 1L]]
    ib <- b$idx[[k + 1L]]
    expect_identical(is.na(ia), is.na(ib))
    differ <- which(rowSums(ia != ib, na.rm = TRUE) > 0)
    # A different choice must be a tie: its SSE is the minimum as well.
    for (d in differ) {
      sw <- if (is.matrix(W)) chol(W) else diag(sqrt(W), length(x))
      fit <- function(idx) {
        H <- outer(x, cand[idx], function(u, v) pmax(u - v, 0))
        X <- cbind(1, x, extra, H)
        sum(qr.resid(qr(sw %*% X), sw %*% as.matrix(Y)[, d])^2)
      }
      expect_lt(abs(fit(ia[d, ]) - fit(ib[d, ])), 1e-10 * base[d])
    }
    if (profile) {
      pa <- a$profile[[k + 1L]]
      pb <- b$profile[[k + 1L]]
      expect_identical(is.finite(pa), is.finite(pb))
      expect_lt(max(c(0, abs(pa - pb)[is.finite(pa)])), 1e-9 * base[1L])
    }
  }
  invisible(b)
}

test_that("R search matches the compiled search on random problems", {
  set.seed(20)
  for (i in 1:30) {
    n <- sample(6:30, 1)
    x <- switch(sample(3, 1), seq_len(n), sort(round(runif(n, 0, 30), 1)),
                sort(sample(seq_len(max(3, n %/% 2)), n, replace = TRUE)))
    cand <- joinpoint:::jp_candidates(x, sample(0:2, 1))
    cons <- joinpoint:::jp_constraints(x, cand, sample(1:3, 1),
                                       sample(0:3, 1))
    W <- switch(sample(3, 1), rep(1, n), runif(n, 0.3, 3),
                solve(0.5^abs(outer(seq_len(n), seq_len(n), "-"))))
    extra <- if (runif(1) < 0.3) as.numeric(x > stats::median(x))
    nd <- sample(c(1, 3, 40), 1)
    mu <- 1 + 0.1 * x - 0.3 * pmax(x - stats::median(x), 0)
    Y <- mu + matrix(stats::rnorm(n * nd, sd = 0.3), n, nd)
    expect_same_search(x, Y, W, cand, cons, sample(0:4, 1), extra,
                       profile = runif(1) < 0.5)
  }
})

test_that("R search keeps the compiled joinpoints without ties", {
  set.seed(3)
  x <- 1:25
  y <- 2 + 0.1 * x - 0.4 * pmax(x - 9, 0) + 0.5 * pmax(x - 17, 0) +
    stats::rnorm(25, sd = 0.2)
  cand <- joinpoint:::jp_candidates(x, 0)
  cons <- joinpoint:::jp_constraints(x, cand, 2, 2)
  Y <- cbind(y, y + matrix(stats::rnorm(25 * 20, sd = 0.2), 25))
  a <- joinpoint:::jp_grid_search(x, Y, rep(1, 25), cand, cons, 4,
                                  profile = TRUE, engine = "compiled")
  b <- joinpoint:::jp_grid_search(x, Y, rep(1, 25), cand, cons, 4,
                                  profile = TRUE, engine = "R")
  expect_identical(b$idx, a$idx)
  expect_equal(b$sse, a$sse, tolerance = 1e-12)
  expect_equal(b$profile, a$profile, tolerance = 1e-12)
})

test_that("R search splits large problems without changing the result", {
  set.seed(5)
  x <- c(1:12, 14, 15, 18:24)
  cand <- joinpoint:::jp_candidates(x, 1)
  cons <- joinpoint:::jp_constraints(x, cand, 2, 1)
  Y <- 3 + 0.2 * x - 0.5 * pmax(x - 10, 0) +
    matrix(stats::rnorm(length(x) * 7, sd = 0.3), length(x))
  w <- runif(length(x), 0.5, 2)
  # Fixed columns kept inside the cross products (p0 = 2).
  cp <- joinpoint:::jp_crossprod(cbind(1, x - mean(x)), x, cand, Y, w)
  args <- list(cp$G, t(cp$B), cp$yy, 2L, 4L, cons$first_ok, cons$last_ok,
               cons$next_min, TRUE)
  a <- do.call(joinpoint:::jp_grid_cpp, args)
  for (budget in c(1, 50, 2^18)) {
    b <- do.call(joinpoint:::jp_grid_r, c(args, budget = budget))
    expect_equal(b$sse, a$sse, tolerance = 1e-9)
    expect_equal(b$profile, a$profile, tolerance = 1e-9)
    expect_identical(b$idx, a$idx)
  }
})

test_that("R search applies the rank rule of the compiled search", {
  set.seed(8)
  x <- 1:20
  y <- 1 + 0.2 * x - 0.5 * pmax(x - 8, 0) + stats::rnorm(20, sd = 0.2)
  cand <- joinpoint:::jp_candidates(x, 0)
  cons <- joinpoint:::jp_constraints(x, cand, 2, 2)
  # A covariate equal to one hinge removes that candidate; one equal to the
  # sum of two hinges removes the pair, but not either one alone.
  one <- pmax(x - cand[8], 0)
  b <- expect_same_search(x, y, rep(1, 20), cand, cons, 3, one, TRUE)
  for (k in 1:3) expect_false(8L %in% b$idx[[k + 1L]])
  two <- pmax(x - cand[6], 0) + pmax(x - cand[12], 0)
  expect_same_search(x, y, rep(1, 20), cand, cons, 3, two, TRUE)
  g <- joinpoint:::jp_crossprod(cbind(1, x, two), x, cand, y, rep(1, 20))
  r <- joinpoint:::jp_grid_r(g$G, t(g$B), g$yy, 3L, 2L, cons$first_ok,
                             cons$last_ok, cons$next_min)
  cfg <- joinpoint:::jp_configs(cons, 2)
  ok <- apply(cfg, 2, function(j) !identical(j, c(6L, 12L)))
  sse <- apply(cfg[, ok], 2, function(j) {
    sum(lm.fit(cbind(1, x, two, outer(x, cand[j], function(u, v) {
      pmax(u - v, 0)
    })), y)$residuals^2)
  })
  expect_equal(r$sse[1, 3], min(sse), tolerance = 1e-8)
})

test_that("both engines handle exact fits and kmax above the candidates", {
  x <- 1:12
  y <- 1 + 0.5 * x - pmax(x - 6, 0)
  cand <- joinpoint:::jp_candidates(x, 0)
  cons <- joinpoint:::jp_constraints(x, cand, 4, 2)
  Y <- cbind(y, y + 1e-9 * sin(x))
  for (engine in c("compiled", "R")) {
    g <- joinpoint:::jp_grid_search(x, Y, rep(1, 12), cand, cons, 15,
                                    profile = TRUE, engine = engine)
    expect_identical(ncol(g$sse), length(cand) + 1L)
    expect_identical(cand[g$idx[[2L]][1L, ]], 6L)
    expect_lt(g$sse[1L, 2L], 1e-20)
  }
})

test_that("the R engine gives the compiled fits and tests", {
  tb <- subset(us_mortality, cause == "Tuberculosis")
  fit <- function(engine, ...) {
    joinpoint(tb, year, rate, kmax = 3, ...,
              control = jp_control(engine = engine, n_perm = 19))
  }
  a <- fit("compiled", ci_method = "parametric")
  b <- fit("R", ci_method = "parametric")
  for (k in names(a$fits[[1]]$models)) {
    expect_identical(b$fits[[1]]$models[[k]]$tau, a$fits[[1]]$models[[k]]$tau)
    expect_equal(b$fits[[1]]$models[[k]]$sse, a$fits[[1]]$models[[k]]$sse,
                 tolerance = 1e-10)
  }
  expect_equal(apc(b), apc(a), tolerance = 1e-10)
  skip_on_cran()
  perm <- function(engine) {
    suppressMessages(fit(engine, method = "permutation",
                         ci_method = "parametric"))
  }
  a <- perm("compiled")
  b <- perm("R")
  expect_equal(model_selection(b), model_selection(a), tolerance = 1e-10)
})

test_that("the engine option is checked", {
  expect_identical(jp_control()$engine, "compiled")
  expect_identical(jp_control(engine = "R")$engine, "R")
  expect_error(jp_control(engine = "fortran"), "should be one of")
})

test_that("every analysis uses the chosen engine", {
  # The other engine fails if it is called at all.
  only <- function(engine, code) {
    refuse <- function(...) stop("the other engine was called")
    if (engine == "R") {
      local_mocked_bindings(jp_grid_cpp = refuse, .package = "joinpoint")
    } else {
      local_mocked_bindings(jp_grid_r = refuse, .package = "joinpoint")
    }
    force(code)
  }
  d <- subset(us_mortality, year >= 1990 &
                cause %in% c("Stroke", "Heart Disease"))
  set.seed(4)
  ages <- expand.grid(year = 2001:2012, age = c("50-59", "60-69", "70-79"))
  ages$pop <- 1e5
  ages$std <- 1
  ages$count <- stats::rpois(nrow(ages), 200 + 20 * as.integer(ages$age))
  run <- function(engine) {
    ctrl <- jp_control(engine = engine, n_perm = 19, n_resample = 50)
    only(engine, suppressMessages({
      # One of the estimates is close to 1, with a warning.
      ar <- suppressWarnings(joinpoint(
        d, year, rate, by = "cause", kmax = 1, autocorrelation = "estimate",
        ci_method = "empirical", control = ctrl
      ))
      # At least one joinpoint, so that the comparison below searches too.
      pm <- joinpoint(d, year, rate, by = "cause", kmin = 1, kmax = 2,
                      method = "permutation", ci_method = "parametric",
                      control = ctrl)
      cl <- jp_cluster(ages, year, count, pop, age, std, kmax = 1,
                       method = "permutation", ci_method = "parametric",
                       control = ctrl)
      # Coding changes: the scan of the jump and the scale of the ratio.
      hd <- subset(us_mortality, cause == "Heart Disease" & year >= 1965)
      cc <- function(...) {
        joinpoint(hd, year, rate, jump = 1978, kmin = 1, kmax = 1,
                  ci_method = "parametric", control = ctrl, ...)
      }
      jm <- suppressWarnings(cc())
      cr <- cc(comparability_ratio = 1.03, cr_variance = 0.01^2)
      list(apc(ar), jump_estimates(jm), apc(cr), model_selection(pm),
           as.data.frame(jp_compare(pm, n_perm = 19))$p_value, cl$selection)
    }))
  }
  expect_equal(run("R"), run("compiled"), tolerance = 1e-8)
  # Settings saved before the option existed use the compiled search.
  old <- joinpoint(d, year, rate, by = "cause", kmax = 1,
                   ci_method = "parametric", control = jp_control())
  old$settings$control$engine <- NULL
  expect_s3_class(only("compiled", jp_compare(old, n_perm = 19)),
                  "jp_comparison")
})

test_that("the time budget picks the same kmax for both engines", {
  tb <- subset(us_mortality, cause == "Tuberculosis")
  kmax <- function(engine) {
    fit <- suppressMessages(joinpoint(
      tb, year, rate, ci_method = "parametric",
      control = jp_control(engine = engine, time_budget = 0.5)
    ))
    max(as.numeric(names(fit$fits[[1]]$models)))
  }
  expect_identical(kmax("R"), kmax("compiled"))
})
