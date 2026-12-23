# Two processes at most, as CRAN asks. "fork" and "cluster" are the two ways
# to start them; the cluster is what Windows uses and works everywhere.
ways <- c(if (.Platform$OS.type == "unix") "fork", "cluster")

two <- function(way, code) {
  testthat::with_mocked_bindings(
    code, jp_can_fork = function() way == "fork", .package = "joinpoint"
  )
}

# Value, conditions in order and random number state after an expression.
observe <- function(expr) {
  seen <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, paste("warning:", conditionMessage(w)))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    seen <<- c(seen, paste("message:", conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
  list(value = value, seen = seen,
       rng = get0(".Random.seed", globalenv(), inherits = FALSE))
}

# The parts of a fit that hold results (the call and the setting differ).
results <- function(fit) {
  fit$call <- fit$settings$control$cores <- NULL
  fit
}

causes <- c("Stroke", "Heart Disease", "Tuberculosis", "Suicide")
d <- droplevels(subset(us_mortality, cause %in% unique(cause)[1:4]))

test_that("the number of processes does not change fits of any seed mode", {
  skip_on_cran()
  run <- function(cores, mode) {
    set.seed(3)
    observe(joinpoint(d, year, rate, by = "cause", kmax = 2,
                      method = "permutation",
                      control = jp_control(n_perm = 49, n_resample = 50,
                                           seed_mode = mode, cores = cores)))
  }
  for (mode in c("constant", "vary")) {
    one <- run(1, mode)
    expect_length(one$value$fits, 4L)
    for (way in ways) {
      more <- two(way, run(2, mode))
      expect_identical(results(more$value), results(one$value))
      expect_identical(more$seen, one$seen)
      expect_identical(more$rng, one$rng)
    }
  }
})

test_that("other random number generators reach every process", {
  skip_on_cran()
  old <- RNGkind()
  on.exit(suppressWarnings(RNGkind(old[1L], old[2L], old[3L])))
  RNGkind("L'Ecuyer-CMRG")
  run <- function(cores) {
    joinpoint(d, year, rate, by = "cause", kmax = 1,
              control = jp_control(n_resample = 50, cores = cores))
  }
  one <- run(1)
  for (way in ways) {
    expect_identical(results(two(way, run(2))), results(one))
  }
})

test_that("messages, warnings and skipped series keep their order", {
  skip_on_cran()
  e <- d
  e$cause <- as.character(e$cause)
  u <- unique(e$cause)
  # Series 1: too short for kmax (warning); series 3: a zero (error).
  e <- e[!(e$cause == u[1L] & e$year > min(e$year) + 7), ]
  e$rate[e$cause == u[3L]][2L] <- 0
  run <- function(cores, ...) {
    observe(joinpoint(e, year, rate, by = "cause", ci_method = "parametric",
                      control = jp_control(cores = cores, ...), kmax = 4))
  }
  one <- run(1)
  expect_gte(length(one$seen), 2L)
  expect_equal(nrow(one$value$skipped), 1L)
  for (way in ways) {
    more <- two(way, run(2))
    expect_identical(more$seen, one$seen)
    expect_identical(results(more$value), results(one$value))
  }
  # Every series fails: the call fails with the same message.
  bad <- function(cores) {
    tryCatch(joinpoint(transform(e, rate = -1), year, rate, by = "cause",
                       control = jp_control(cores = cores)),
             error = conditionMessage)
  }
  expect_identical(two(ways[1L], bad(2)), bad(1))
  # A warning turned into an error leaves the series out, as in one process.
  op <- options(warn = 2)
  on.exit(options(op))
  strict <- function(cores) {
    tryCatch(joinpoint(e[e$cause %in% u[1:2], ], year, rate, by = "cause",
                       ci_method = "parametric", kmax = 4,
                       control = jp_control(cores = cores)),
             error = conditionMessage)
  }
  expect_identical(two(ways[1L], strict(2)), strict(1))
})

test_that("the time budget lowers kmax as in one process", {
  skip_on_cran()
  run <- function(cores) {
    observe(joinpoint(d, year, rate, by = "cause", ci_method = "parametric",
                      control = jp_control(cores = cores, time_budget = 1e-6)))
  }
  one <- run(1)
  expect_match(one$seen, "lowered", all = TRUE)
  more <- two(ways[1L], run(2))
  expect_identical(more$seen, one$seen)
  expect_identical(results(more$value), results(one$value))
})

test_that("covariate formulas keep their environment", {
  skip_on_cran()
  # `half` exists only here, not in a new R process.
  half <- function(y) as.numeric(y %% 2 == 0)
  run <- function(cores) {
    joinpoint(d, year, rate, by = "cause", kmax = 1, covariates = ~ half(year),
              ci_method = "parametric", control = jp_control(cores = cores))
  }
  one <- run(1)
  for (way in ways) {
    more <- two(way, run(2))
    expect_equal(apc(more), apc(one))
    expect_identical(environment(more$fits[[2L]]$covariate_info$terms),
                     environment(more$settings$covariates))
    expect_equal(predict(more), predict(one))
  }
})

test_that("limits, known variances and correlations do not depend on cores", {
  skip_on_cran()
  e <- d[order(d$cause, d$year), ]
  e$se <- e$rate * 0.02
  lag <- abs(outer(e$year, e$year, "-"))
  within <- outer(as.character(e$cause), as.character(e$cause), "==")
  V <- outer(e$se, e$se) * 0.3^lag * within
  fits <- list(
    function(cores) {
      joinpoint(e, year, rate, by = "cause", kmax = 2, vcov = V,
                known_variance = TRUE, ci_method = "parametric",
                control = jp_control(cores = cores))
    },
    function(cores) {
      joinpoint(e, year, rate, by = "cause", se = se, kmax = 2,
                autocorrelation = "estimate", ci_method = "parametric",
                control = jp_control(cores = cores, tau_limits = "nci",
                                     aapc_variance = "nci"))
    }
  )
  for (run in fits) {
    one <- observe(run(1))
    for (way in ways) {
      more <- two(way, observe(run(2)))
      expect_identical(results(more$value), results(one$value))
      expect_identical(more$seen, one$seen)
    }
  }
  # The comparison of two series with known variances.
  fit <- suppressWarnings(
    joinpoint(e, year, rate, by = "cause", se = se, kmax = 1,
              known_variance = TRUE, ci_method = "parametric")
  )
  expect_identical(two(ways[1L], jp_compare(fit, n_perm = 49, cores = 2)),
                   jp_compare(fit, n_perm = 49))
})

test_that("a NULL seed is honored in one process", {
  run <- function(cores, ...) {
    set.seed(5)
    observe(joinpoint(d, year, rate, by = "cause", kmax = 1,
                      control = jp_control(n_resample = 20, cores = cores,
                                           ...)))
  }
  one <- run(1, eq_seed = NULL)
  more <- run(2, eq_seed = NULL)
  expect_match(more$seen, "One process is used")
  expect_identical(results(more$value), results(one$value))
  expect_identical(more$rng, one$rng)
})

test_that("pairs are compared by several processes", {
  skip_on_cran()
  fit <- joinpoint(d, year, rate, by = "cause", kmax = 1,
                   ci_method = "parametric")
  one <- observe(jp_compare(fit, n_perm = 49))
  for (way in ways) {
    more <- two(way, observe(jp_compare(fit, n_perm = 49, cores = 2)))
    expect_identical(more, one)
  }
  # The setting of the fit is the default; fits without it use one process.
  fit$settings$control$cores <- 2
  expect_identical(as.data.frame(jp_compare(fit, n_perm = 49))$p_value,
                   one$value$p_value)
  fit$settings$control$cores <- NULL
  expect_identical(jp_compare(fit, n_perm = 49)$p_value, one$value$p_value)
  expect_error(jp_compare(fit, cores = 0), "cores")
})

test_that("cohorts are clustered by several processes", {
  skip_on_cran()
  set.seed(1)
  ages <- c("40-49", "50-59", "60-69")
  a <- expand.grid(year = 2000:2014, age = ages, sex = c("F", "M"),
                   stringsAsFactors = FALSE)
  a$pop <- 1e5
  a$n <- stats::rpois(nrow(a), 200 * exp(0.02 * (a$year - 2000)))
  run <- function(cores, ...) {
    cl <- jp_cluster(a, year, n, pop, age, by = "sex", kmax = 1,
                     standard = stats::setNames(rep(1, 3), ages),
                     ci_method = "parametric",
                     control = jp_control(cores = cores), ...)
    cl$fit <- results(cl$fit)
    cl
  }
  one <- run(1)
  for (way in ways) expect_identical(two(way, run(2)), one)
  # Groups without an order, and given groupings.
  expect_identical(two(ways[1L], run(2, order = "none")),
                   run(1, order = "none"))
  given <- list(list(ages[1:2], ages[3]), list(ages[1], ages[2:3]))
  expect_identical(two(ways[1L], run(2, partitions = given)),
                   run(1, partitions = given))
})

test_that("calls inside a user's own parallel code work", {
  skip_on_cran()
  skip_on_os("windows")
  run <- function(i) {
    apc(joinpoint(d, year, rate, by = "cause", kmax = 1,
                  ci_method = "parametric", control = jp_control(cores = 2)))
  }
  out <- parallel::mclapply(1:2, run, mc.cores = 2)
  expect_identical(out[[1L]], run(1))
  expect_identical(out[[2L]], run(1))
})

test_that("a process that ends early is an error, and none is left", {
  skip_on_cran()
  skip_on_os("windows")
  before <- length(parallel:::children())
  die <- function(x) if (x == 3) tools::pskill(Sys.getpid(), 9L) else x
  expect_error(jp_parallel(as.list(1:4), identity, die, 2),
               "ended without returning")
  expect_length(parallel:::children(), before)
})

test_that("cores is checked", {
  expect_identical(jp_control()$cores, 1)
  for (bad in list(0, 1.5, NA, NULL, "2", c(1, 2))) {
    expect_error(jp_control(cores = bad), "cores")
  }
})
