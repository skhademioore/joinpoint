bound <- function(...) joinpoint:::jp_mc_bound(...)

test_that("the B-value boundary is the published one", {
  # Kim (2010), Figure 1: 3620 simulations, level 0.05, boundary 2.58281.
  m <- 3620
  n <- seq_len(m)
  b <- bound("bvalue", m, .05, 2.58281)
  expect_equal(b$r1, 181)
  expect_equal(which(b$upper <= n)[1], 36)
  expect_equal(which(b$lower >= 0)[1], 678)
  expect_equal(which(b$upper == b$r1)[1], 2923)
  expect_equal(which(b$lower == n - (m - b$r1 + 1) & n > 3000)[1], 3585)
  # Table 2: expected number of simulations for a uniform p value.
  size <- function(z) {
    b <- bound("bvalue", m, .05, z)
    expect_equal(sum(b$mass_upper + b$mass_lower), 1)
    sum(n * (b$mass_upper + b$mass_lower))
  }
  expect_equal(size(qnorm(.9975)), 292.708, tolerance = 1e-5)
  expect_equal(size(qnorm(.95)), 191.519, tolerance = 1e-5)
})

test_that("p values at the boundary are valid and agree with the decision", {
  for (rule in c("curtailed", "bvalue")) for (lev in c(.05, .05 / 3)) {
    m <- 999
    b <- bound(rule, m, lev)
    p <- c(b$p_upper, b$p_lower)
    mass <- c(b$mass_upper, b$mass_lower)
    o <- order(p)
    # P(p value <= u) <= u for a uniform true p value.
    expect_true(all(cumsum(mass[o]) <= p[o] + 1e-12))
    expect_true(all(b$p_upper[b$mass_upper > 0] >= lev))
    expect_true(all(b$p_lower[b$mass_lower > 0] < lev))
  }
})

# The p value for a given sequence of simulated statistics that do (1) or do
# not (0) reach the observed one.
mc <- function(hits, rule, level, batch) {
  at <- 0
  joinpoint:::jp_mc_pvalue(1, function(nb) {
    at <<- at + nb
    hits[at - nb + seq_len(nb)]
  }, length(hits), batch = batch,
  bound = joinpoint:::jp_mc_rule(rule, length(hits), level))
}

test_that("early stopping decides as all simulations do", {
  m <- 499
  differ <- c(curtailed = 0, bvalue = 0)
  fewer <- differ
  set.seed(1)
  # True p values near the level, where the decisions are hardest.
  P <- rep(c(.01, .03, .05, .07, .2), each = 100)
  for (p in P) {
    hits <- rbinom(m, 1, p)
    full <- mc(hits, "none", .05, 512)
    expect_equal(full[["p"]], (sum(hits) + 1) / (m + 1))
    for (rule in names(differ)) {
      r <- mc(hits, rule, .05, 32)
      differ[rule] <- differ[rule] + ((r[["p"]] < .05) != (full[["p"]] < .05))
      fewer[rule] <- fewer[rule] + r[["n"]]
    }
  }
  expect_equal(differ[["curtailed"]], 0)
  # The B-value rule differs with a probability of about 0.001 at most.
  expect_lte(differ[["bvalue"]], 4)
  expect_lt(fewer[["bvalue"]], fewer[["curtailed"]])
  expect_lt(fewer[["curtailed"]], m * length(P))
})

test_that("the batch size does not change an early stop", {
  set.seed(2)
  for (p in c(.001, .05, .3)) {
    hits <- rbinom(999, 1, p)
    expect_equal(mc(hits, "bvalue", .05, 32), mc(hits, "bvalue", .05, 1))
  }
})

test_that("failed simulations are left out of an early stop", {
  hits <- rep(c(NA, 1), 250)
  r <- mc(hits, "bvalue", .05, 32)
  expect_equal(r[["n"]], which(bound("bvalue", 500, .05)$upper <= 1:500)[1])
  expect_gt(r[["failed"]], 0)
  # Without enough simulations left to reach the boundary, the p value is
  # that of the usable ones.
  few <- mc(c(rep(NA, 480), rep(0, 19)), "bvalue", .05, 32)
  expect_equal(few[["p"]], 1 / 20)
  expect_equal(few[["n"]], 19)
})

test_that("tests that cannot reject use every simulation", {
  expect_null(joinpoint:::jp_mc_rule("bvalue", 19, .05))
  expect_equal(mc(rep(0, 19), "bvalue", .05, 32)[["n"]], 19)
})

test_that("early stopping selects the same number of joinpoints", {
  set.seed(3)
  x <- 1:20
  d <- data.frame(x, y = 5 + .5 * x - .9 * pmax(x - 10, 0) + rnorm(20, sd = .4))
  fit <- function(rule, ...) {
    suppressMessages(joinpoint(
      d, x, y, log = FALSE, type = "other", kmax = 2, method = "permutation",
      ci_method = "parametric",
      control = jp_control(n_perm = 999, early_stop = rule, ...)))
  }
  full <- fit("none")
  for (rule in c("curtailed", "bvalue")) {
    f <- fit(rule)
    expect_equal(f$fits[[1]]$k_selected, full$fits[[1]]$k_selected)
    t <- model_selection(f)$tests
    expect_equal(t$reject, model_selection(full)$tests$reject)
    expect_equal(t$p_value < t$alpha, t$reject)
    expect_true(all(t$simulations < 999))
  }
  # The likelihood ratio test uses the same rules.
  p <- data.frame(x = 1:10, pop = 1000, n = c(110, 98, 105, 120, 101, 97, 108,
                                              115, 99, 104))
  g <- suppressMessages(joinpoint(
    p, x, count = n, population = pop, family = "poisson", kmax = 1,
    method = "lrt", control = jp_control(n_perm = 99, early_stop = "bvalue")))
  expect_lt(model_selection(g)$tests$simulations, 99)
})

test_that("every test of a curtailed sequence uses the same random numbers", {
  # Borderline p values: a change in the random numbers would show.
  set.seed(6)
  x <- 1:14
  d <- data.frame(x, y = .3 * pmax(x - 7, 0) + rnorm(14, sd = .55))
  tests <- function(rule) {
    f <- suppressMessages(joinpoint(
      d, x, y, log = FALSE, type = "other", kmax = 3, method = "permutation",
      ci_method = "parametric", control = jp_control(n_perm = 199,
                                                     early_stop = rule)))
    model_selection(f)$tests[c("null", "alternative", "reject")]
  }
  expect_equal(tests("curtailed"), tests("none"))
  # The state of the generator after the test is that of the full test.
  after <- function(rule) {
    y <- d$y
    cons <- joinpoint:::jp_candidates(x, 0)
    cc <- joinpoint:::jp_constraints(x, cons, 2, 2)
    m <- joinpoint:::jp_light_models(x, y, rep(1, 14), cons, cc, 0, 1)
    set.seed(9)
    joinpoint:::jp_permutation_select(x, rep(1, 14), m, cons, cc, 0, 1, .05,
                                      199, early_stop = rule)
    runif(1)
  }
  expect_equal(after("bvalue"), after("none"))
})

test_that("the early stopping option is checked", {
  expect_equal(jp_control()$early_stop, "none")
  expect_error(jp_control(early_stop = "sometimes"), "should be one of")
  expect_error(jp_control(n_exceed = 10, early_stop = "bvalue"), "not both")
})
