# Time budget of the exhaustive search and the default number of joinpoints.

budget_spec <- function(...) {
  utils::modifyList(list(kmin = 0, method = "wbic", ci_method = "empirical",
                         family = "gaussian", continuous = FALSE), list(...))
}
budget_counts <- function(n, k) {
  x <- seq_len(n)
  cand <- joinpoint:::jp_candidates(x)
  joinpoint:::jp_node_counts(joinpoint:::jp_constraints(x, cand), k)
}

test_that("the estimate counts every search of an analysis", {
  cnt <- budget_counts(20, 3)
  ctrl <- jp_control(n_perm = 1000, n_resample = 500, tau_limits = "nci")
  secs <- function(..., control = ctrl) {
    joinpoint:::jp_budget_seconds(cnt, 20, budget_spec(...), control)
  }
  nodes <- c(1, 1 + cumsum(cnt$nodes))
  models <- c(1, cnt$models)
  expect_equal(secs(ci_method = "parametric"), nodes * 4e-8)
  expect_equal(secs(), nodes * (4e-8 + 500 * 2e-9))
  # One test for each joinpoint above the minimum.
  expect_equal(secs(ci_method = "parametric", method = "permutation",
                    kmin = 1)[4], nodes[4] * (4e-8 + 2 * 1000 * 2e-9))
  # Intervals for every model: each is resampled at its own size.
  all <- jp_control(n_resample = 500, eq_final_only = FALSE)
  expect_equal(secs(control = all)[4],
               nodes[4] * 4e-8 + sum(nodes) * 500 * 2e-9)
  # A likelihood ratio test fits the models of both hypotheses.
  one <- secs(family = "poisson", ci_method = "parametric")
  lrt <- secs(family = "poisson", ci_method = "parametric", method = "lrt")
  fits <- sum(models[1:3]) + 1000 * (sum(models[1:2]) + 2 * models[3])
  expect_equal(lrt[3] / one[3], fits / sum(models[1:3]))
  expect_true(all(diff(secs(continuous = TRUE)) > 0))
  # Interval limits between the observations: searches with one joinpoint less.
  between <- jp_control(n_perm = 1000, n_resample = 500)
  expect_equal(secs(ci_method = "parametric", control = between)[4],
               (nodes[4] + 20 * sum(nodes[1:3])) * 4e-8)
  expect_equal(secs(family = "poisson", ci_method = "parametric",
                    control = between)[3] / one[3],
               1 + 20 * sum(models[1:2]) / sum(models[1:3]))
})

test_that("the default search of a long series keeps up to 4 joinpoints", {
  cons <- joinpoint:::jp_constraints(1:99, joinpoint:::jp_candidates(1:99))
  spec <- c(budget_spec(), label = "a")
  kmax <- function(...) {
    suppressMessages(joinpoint:::jp_kmax(spec, jp_control(...), cons, 99))$kmax
  }
  expect_equal(kmax(), 4)
  expect_equal(kmax(time_budget = Inf), 7)
  expect_equal(kmax(time_budget = 1e-9), 0)
})

test_that("the message says what was lowered and how to override it", {
  d <- data.frame(x = 1:40, y = sin(1:40 / 6))
  fit <- function(...) {
    joinpoint(d, x, y, log = FALSE, type = "other", ...)
  }
  low <- jp_control(time_budget = 1e-3)
  expect_message(
    fit(ci_method = "parametric", control = low),
    "maximum of 7 joinpoints lowered to 3.*up to 4.*`kmax`.*`time_budget`"
  )
  expect_no_message(fit(ci_method = "parametric", kmax = 3, control = low))
  expect_warning(
    fit(ci_method = "parametric", method = "permutation",
        control = jp_control(time_budget = 1e-6)),
    "No test is performed"
  )
  expect_identical(vapply(c(45, 600, 9000, 5e5), joinpoint:::jp_duration, ""),
                   c("45 seconds", "10 minutes", "2.5 hours", "5.8 days"))
})
