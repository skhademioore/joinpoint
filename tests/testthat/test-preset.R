nci <- list(aapc_variance = "nci", tau_limits = "nci", eq_support = "kim2022")
tb <- subset(us_mortality, cause == "Tuberculosis" & year >= 1960)

test_that("the preset changes defaults but not arguments of the call", {
  p <- jp_control(preset = "nci")
  expect_identical(p[names(nci)], nci, ignore_attr = TRUE)
  # Everything else equals the defaults of the package.
  rest <- setdiff(names(p), c(names(nci), "preset"))
  expect_equal(p[rest], jp_control()[rest], ignore_attr = TRUE)
  # The published values, whatever the defaults of the package.
  expect_equal(unlist(p[c("min_obs_end", "min_obs_between", "n_grid", "n_perm",
                          "perm_seed", "n_resample", "eq_seed")],
                      use.names = FALSE),
               c(2, 2, 0, 4499, 7160, 5001, 10000))
  # An argument of the call wins, also when it is the package default, given
  # by position, abbreviated, by do.call() or before the preset.
  expect_equal(jp_control(preset = "nci", eq_support = "kim2017")$eq_support,
               "kim2017")
  expect_equal(jp_control(3, preset = "nci")$min_obs_end, 3)
  expect_equal(jp_control(tau_lim = "between", preset = "nci")$tau_limits,
               "between")
  expect_equal(do.call(jp_control, list(aapc_variance = "first-last",
                                        preset = "nci"))$aapc_variance,
               "first-last")
  expect_equal(jp_control()$preset, "none")
  expect_error(jp_control(preset = "NCI"))
})

test_that("the preset gives the fit with the single settings", {
  run <- function(...) {
    joinpoint(tb, year, rate, kmax = 2, control = jp_control(n_resample = 100,
                                                             ...))
  }
  one <- run(preset = "nci")
  all <- do.call(run, nci)
  expect_equal(apc(one, "all"), apc(all, "all"))
  expect_equal(aapc(one, "all"), aapc(all, "all"))
  expect_equal(joinpoints(one, "all"), joinpoints(all, "all"))
  # The recommended maximum of the help of the NCI software.
  expect_equal(jp_recommended_kmax(c(6, 7, 11, 12, 16, 17, 21, 22, 26, 27, 31,
                                     32, 36, 37)),
               c(0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7))
})

test_that("joinpoint() follows the preset only for missing arguments", {
  s <- transform(tb, se = rate * 0.03)
  run <- function(control, ...) {
    joinpoint(s, year, rate, se = se, kmax = 1, ci_method = "parametric",
              jump = 1990, comparability_ratio = 0.9, cr_variance = 0.001,
              control = control, ...)
  }
  p <- jp_control(preset = "nci")
  f <- run(p)
  expect_equal(f$settings$cr_covariance, "nci")
  expect_equal(apc(f), apc(run(p, cr_covariance = "nci")))
  expect_equal(run(p, cr_covariance = "shared")$settings$cr_covariance,
               "shared")
  expect_equal(run(jp_control())$settings$cr_covariance, "shared")
  expect_output(print(f), "cr_covariance = \"nci\"", fixed = TRUE)
  expect_no_match(utils::capture.output(print(f)), "Changed")
  expect_output(print(run(p, cr_covariance = "shared")),
                "Changed in the call: cr_covariance = \"shared\"", fixed = TRUE)
})

test_that("the settings of the preset are printed, exported and reported", {
  f <- joinpoint(tb, year, rate, kmax = 1, ci_method = "parametric",
                 control = jp_control(preset = "nci", n_perm = 999,
                                      tau_limits = "between"))
  out <- paste(utils::capture.output(print(f)), collapse = " ")
  out <- gsub(" +", " ", out)
  expect_match(out, paste("Published conventions of the NCI Joinpoint",
                          "software: eq_support = \"kim2022\",",
                          "aapc_variance = \"nci\" Changed"), fixed = TRUE)
  expect_match(out, "Changed in the call: n_perm = 999, tau_limits = \"between\"",
               fixed = TRUE)
  dir <- temp_dir()
  p <- jp_export(f, dir)
  run <- utils::read.csv(p[basename(p) == "joinpoint.Run.Summary.txt"])
  value <- stats::setNames(run$value, run$setting)
  expect_equal(value[c("preset", "aapc_variance", "tau_limits", "eq_support")],
               c(preset = "nci", aapc_variance = "nci",
                 tau_limits = "between", eq_support = "kim2022"))
  jp_report(f, file.path(dir, "r.Rmd"))
  txt <- paste(readLines(file.path(dir, "r.Rmd")), collapse = " ")
  expect_match(txt, "published conventions of the NCI Joinpoint software",
               fixed = TRUE)
  # Without the preset, and for settings saved before it existed, nothing.
  g <- joinpoint(tb, year, rate, kmax = 1, ci_method = "parametric")
  expect_no_match(utils::capture.output(print(g)), "NCI")
  g$settings$control$preset <- NULL
  expect_no_match(utils::capture.output(print(g)), "NCI")
})

test_that("comparisons and clusters follow the preset", {
  d <- droplevels(subset(us_mortality, cause %in% c("Stroke", "Heart Disease") &
                           year >= 1980))
  f <- joinpoint(d, year, rate, by = "cause", kmax = 1,
                 ci_method = "parametric", control = jp_control(preset = "nci"))
  a <- attr(suppressMessages(jp_compare(f, n_perm = 49, aapc_pairs = "all")),
            "aapc")
  expect_equal(a$df, rep(Inf, nrow(a)))
  ages <- c("40-49", "50-59", "60-69")
  e <- expand.grid(year = 2000:2014, age = ages, stringsAsFactors = FALSE)
  e$pop <- 1e5
  e$n <- round(200 * exp(0.02 * (e$year - 2000)) + 10 * sin(seq_len(nrow(e))))
  run <- function(...) {
    jp_cluster(e, year, n, pop, age, kmax = 1, ci_method = "parametric",
               standard = stats::setNames(rep(1, 3), ages), ...)
  }
  p <- jp_control(preset = "nci")
  expect_equal(run(control = p)$settings$standardize, "compressed")
  expect_equal(run(control = p, standardize = "original")$settings$standardize,
               "original")
  expect_equal(run()$settings$standardize, "original")
  expect_output(print(run(control = p)), "standardized with the compressed")
})
