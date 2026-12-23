test_that("age adjustment matches the direct standardization formula", {
  d <- data.frame(t = rep(1:2, each = 3), age = rep(c("a", "b", "c"), 2),
                  n = c(5, 10, 20, 6, 12, 25), p = rep(c(1e4, 2e4, 5e3), 2))
  std <- c(a = 1, b = 2, c = 1)
  out <- age_adjust(d, t, n, p, age, std)
  w <- std / sum(std)
  r1 <- 1e5 * sum(w * d$n[1:3] / d$p[1:3])
  se1 <- 1e5 * sqrt(sum(w^2 * d$n[1:3] / d$p[1:3]^2))
  expect_equal(out$rate[1], r1)
  expect_equal(out$se[1], se1)
})

test_that("the standard population may be a bare column of the data", {
  d <- data.frame(t = rep(1:2, each = 3), age = rep(c("a", "b", "c"), 2),
                  n = c(5, 10, 20, 6, 12, 25), p = rep(c(1e4, 2e4, 5e3), 2))
  d$s <- c(a = 1, b = 2, c = 1)[d$age]
  out <- age_adjust(d, t, n, p, age, c(a = 1, b = 2, c = 1))
  expect_equal(age_adjust(d, t, n, p, age, s), out)
  expect_equal(age_adjust(d, t, n, p, age, "s"), out)
})

test_that("pairwise comparison accepts parallel trends", {
  set.seed(4)
  x <- 1:25
  mu <- 2 + 0.05 * x - 0.08 * pmax(x - 12, 0)
  dd <- rbind(
    data.frame(g = "a", x = x, y = exp(mu + rnorm(25, sd = 0.03))),
    data.frame(g = "b", x = x, y = exp(mu + 0.5 + rnorm(25, sd = 0.03)))
  )
  fit <- joinpoint(dd, x, y, by = "g", kmax = 2, method = "bic",
                   ci_method = "parametric")
  cmp <- jp_compare(fit, n_perm = 199)
  expect_equal(cmp$result, "Parallelism not rejected")
  cmp2 <- jp_compare(fit, type = "coincidence", n_perm = 199)
  expect_equal(cmp2$result, "Not coincident")
  expect_s3_class(autoplot(cmp2), "ggplot")
})

test_that("clustering recovers contiguous age groups with common trends", {
  set.seed(3)
  ages <- sprintf("%02d-%02d", seq(0, 70, 10), seq(9, 79, 10))
  sim <- expand.grid(year = 1990:2019, age = ages, stringsAsFactors = FALSE)
  ai <- match(sim$age, ages)
  lr <- log(5) + 0.35 * ai +
    ifelse(ai <= 4, 0.02 * (sim$year - 1990),
           0.01 * (sim$year - 1990) - 0.04 * pmax(sim$year - 2005, 0))
  sim$pop <- 1e6
  sim$count <- rpois(nrow(sim), exp(lr) * 10)
  std <- stats::setNames(rep(1, 8), ages)
  cl <- jp_cluster(sim, year, count, pop, age, std, kmax = 2,
                   ci_method = "parametric")
  expect_equal(sum(cl$selection$selected), 1)
  expect_equal(cl$selection$clusters[cl$selection$selected], 2)
  expect_equal(unique(cl$clusters$cluster[cl$clusters$age_group == "40-49"]),
               "40-49 to 70-79")
})

test_that("plots build without errors", {
  fit <- joinpoint(us_mortality, year, rate, by = "cause", kmax = 2,
                   control = jp_control(n_resample = 100, aapc_last = 10))
  plots <- list(
    autoplot(fit), autoplot(fit, color_by = "trend", log_y = TRUE,
                            joinpoint_ci = TRUE, aapc = TRUE, labels = "ci"),
    autoplot(fit, layout = "overlay", labels = "none"),
    plot_models(fit, 2), plot_apc(fit), plot_aapc(fit), plot_selection(fit),
    plot_residuals(fit), plot_residuals(fit, "qq"),
    plot_residuals(fit, "acf")
  )
  for (p in plots) expect_silent(ggplot2::ggplot_build(p))
})

test_that("residual autocorrelation follows the elapsed time", {
  r <- c(.3, -.1, .2, .4, -.3, .1, -.2, .3, .5, -.4, -.2, .1, -.1, .2)
  d <- data.frame(x = c(1:5, 8:16), y = 5 + r)
  acf_of <- function(d, ...) {
    f <- joinpoint(d, x, y, log = FALSE, kmax = 0, ci_method = "parametric",
                   ...)
    plot_residuals(f, "acf")$data$acf
  }
  a <- acf_of(d)
  # Years without a value as rows of the data, or not.
  expect_equal(acf_of(rbind(d, data.frame(x = 6:7, y = NA)), exclude = 6:7), a)
  e <- rep(NA_real_, 16)
  e[d$x] <- resid(lm(y ~ x, d))
  expect_equal(a, acf(e, plot = FALSE, na.action = na.pass,
                      lag.max = 10)$acf[-1])
})

test_that("flat series can be plotted", {
  flat <- joinpoint(data.frame(x = 1:10, y = 0), x, y, log = FALSE,
                    kmax = 0, ci_method = "parametric")
  expect_silent(ggplot2::ggplot_build(autoplot(flat)))
  flat <- joinpoint(data.frame(x = 1:10, y = 5), x, y, kmax = 0,
                    ci_method = "parametric")
  expect_silent(ggplot2::ggplot_build(autoplot(flat, log_y = TRUE)))
})

test_that("segment labels clear the error bars under them", {
  mb <- unique(ontario_bmi[c("year", "births", "mean_bmi", "sd_bmi")])
  mb$se <- mb$sd_bmi / sqrt(mb$births)
  fit <- joinpoint(mb, year, mean_bmi, se = se, log = FALSE, kmax = 2,
                   method = "bic", ci_method = "parametric")
  p <- autoplot(fit, error_bars = TRUE, labels = "ci")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1L], "")
  lab <- ggplot2::layer_data(p, which(geoms == "GeomLabel"))
  # Labels are anchored at the edge facing the curve.
  expect_true(all(lab$vjust %in% c(0, 1)))
  for (i in seq_len(nrow(lab))) {
    span <- lab$x[i] + c(-lab$hjust[i], 1 - lab$hjust[i]) * 1.5
    under <- mb$year >= span[1L] & mb$year <= span[2L]
    expect_true(any(under))
    if (lab$vjust[i] == 0) {
      expect_gt(lab$y[i], max(mb$mean_bmi[under] + 1.96 * mb$se[under]))
    } else {
      expect_lt(lab$y[i], min(mb$mean_bmi[under] - 1.96 * mb$se[under]))
    }
  }
})

test_that("results export to text files", {
  fit <- joinpoint(subset(us_mortality, cause == "Cancer"), year, rate,
                   kmax = 1, ci_method = "parametric")
  dir <- tempfile()
  on.exit(unlink(dir, recursive = TRUE))
  paths <- jp_export(fit, dir)
  expect_true(all(file.exists(paths)))
  expect_true(any(grepl("APCs", paths)))
})

test_that("age adjustment rejects incomplete or inconsistent age data", {
  d <- expand.grid(year = 1:2, age = c("a", "b"))
  d$count <- c(10, 20, 30, 40)
  d$pop <- 1000
  std <- c(a = 1, b = 3)
  expect_equal(nrow(age_adjust(d, year, count, pop, age, std)), 2)
  expect_error(age_adjust(d[-1, ], year, count, pop, age, std), "every time")
  expect_error(age_adjust(rbind(d, d[1, ]), year, count, pop, age, std),
               "Duplicated")
  expect_error(age_adjust(d, year, count, pop, age, c(a = -1, b = 3)),
               "invalid")
  d$std <- c(1, 2, 3, 3)
  expect_error(age_adjust(d, year, count, pop, age, std), "varies")
})

test_that("identical cohorts are not declared different", {
  d <- data.frame(x = rep(1:12, 2), g = rep(c("a", "b"), each = 12), y = 1)
  f <- joinpoint(d, x, y, by = "g", kmax = 0, log = FALSE,
                 ci_method = "parametric")
  cmp <- jp_compare(f, n_perm = 99)
  expect_equal(cmp$p_value, 1)
  expect_equal(cmp$result, "Parallelism not rejected")
  expect_true(all(is.na(model_selection(f)$criteria$r_squared)))
})

test_that("ambiguous age labels are refused in clustering", {
  d <- expand.grid(year = 2000:2003, age = c("<5", "5-9", "10-14"),
                   stringsAsFactors = FALSE)
  d$count <- 10
  d$pop <- 1000
  expect_error(jp_cluster(d, year, count, pop, age,
                          standard = c("<5" = 1, "5-9" = 1, "10-14" = 1),
                          kmax = 0), "ambiguous")
})

test_that("labels on a log axis skip segments fitted at or below zero", {
  d <- data.frame(x = 1:7, y = c(1, 1, 1, 1, 1, 1, 100))
  f <- joinpoint(d, x, y, log = FALSE, type = "other", kmin = 1, kmax = 1,
                 ci_method = "parametric")
  expect_no_error(suppressWarnings(
    ggplot2::ggplot_build(autoplot(f, log_y = TRUE))))
})

test_that("a label keeps clear of the error bar under it", {
  d <- data.frame(x = 1:9, y = 1, se = .2)
  f <- joinpoint(d, x, y, se = se, log = FALSE, type = "other", kmax = 0,
                 ci_method = "parametric")
  p <- autoplot(f, error_bars = TRUE)
  geoms <- vapply(p$layers, function(l) class(l$geom)[1L], "")
  lab <- ggplot2::layer_data(p, which(geoms == "GeomLabel"))
  expect_true(lab$y > 1 + 1.96 * .2 || lab$y < 1 - 1.96 * .2)
})

test_that("a flat trend is not colored as a direction", {
  f <- joinpoint(data.frame(x = 1:12, y = 1), x, y, kmax = 0,
                 control = jp_control(n_resample = 100))
  p <- autoplot(f, color_by = "trend", labels = "none", band = FALSE)
  keys <- unlist(lapply(p$layers, function(l) {
    if (is.data.frame(l$data) && "key" %in% names(l$data)) {
      as.character(l$data$key)
    }
  }))
  expect_false(any(keys %in% c("Increasing", "Decreasing")))
})

test_that("the standard populations have their published totals", {
  tot <- tapply(std_populations$population, std_populations$standard, sum)
  expect_equal(tot[["us2000"]], 274633642)
  expect_equal(tot[["canada2011"]], 34342780)
  expect_equal(tot[["esp2013_19"]], 100000)
  expect_equal(as.vector(tot[c("us2000_million", "who2000_2025")]), c(1e6, 1e6))
  pop <- function(s) {
    with(std_populations[std_populations$standard == s, ],
         stats::setNames(population, age_group))
  }
  pairs <- c("us2000", "us2000_million", "canada2011", "who2000_2025",
             "esp2013_19")
  for (s in pairs) {
    a <- pop(s)
    b <- pop(paste0(sub("_19$", "", s), "_18"))
    expect_length(a, 19)
    expect_length(b, 18)
    expect_equal(unname(b), c(sum(a[1:2]), unname(a[-(1:2)])))
    expect_equal(names(b), names(pop("segi1960")))
  }
  expect_equal(unname(pop("esp2013_18")[-18]), unname(pop("esp2013")[1:17]))
  # Statistics Canada publishes ages 0 to 4 together
  expect_equal(pop("canada2011_18")[["00-04"]], 1899064)
  # The data sets of the first release come first and are unchanged
  expect_equal(unique(std_populations$standard)[1:3],
               c("us2000", "segi1960", "esp2013"))
  expect_equal(sum(pop("us2000")[c("00", "01-04")]), 18986520)
})

test_that("a standard population is selected by name", {
  s <- std_populations[std_populations$standard == "canada2011_18", ]
  d <- expand.grid(year = 2000:2009, age = s$age_group,
                   stringsAsFactors = FALSE)
  d$pop <- 1e5
  d$count <- 20 + seq_len(nrow(d)) %% 11
  std <- stats::setNames(s$population, s$age_group)
  ref <- age_adjust(d, year, count, pop, age, std)
  expect_equal(age_adjust(d, year, count, pop, age, "canada2011_18"), ref)
  # Other spellings of the same age groups
  d2 <- d
  d2$age <- sub("^0([0-9])", "\\1", sub("-0", "-", d2$age))
  expect_equal(age_adjust(d2, year, count, pop, age, "canada2011_18"), ref)
  d2$age <- sub("-", " to ", sub("85+", "85 and over", d$age, fixed = TRUE))
  d2$age <- paste(d2$age, "years")
  expect_equal(age_adjust(d2, year, count, pop, age, "canada2011_18"), ref)
  # Part of the age range
  expect_message(
    p <- age_adjust(d[d$age %in% s$age_group[5:8], ], year, count, pop, age,
                    "canada2011_18"),
    "4 age groups"
  )
  expect_equal(nrow(p), 10)
  # A column of the data takes precedence
  d$canada2011_18 <- 1
  expect_equal(age_adjust(d, year, count, pop, age, "canada2011_18")$rate,
               age_adjust(d, year, count, pop, age, canada2011_18)$rate)
  d$canada2011_18 <- NULL
  # Groups that do not match, with the standards that do
  expect_error(age_adjust(d, year, count, pop, age, "canada2011"),
               "00-04.*canada2011_18")
  expect_error(age_adjust(d, year, count, pop, age, "canada"),
               "neither a column")
  d$age[d$age == "05-09"][1:5] <- "5-9"
  expect_error(age_adjust(d, year, count, pop, age, "canada2011_18"),
               "Several labels")
})

test_that("clustering accepts the name of a standard population", {
  ages <- c("60-64", "65-69", "70-74")
  d <- expand.grid(year = 2000:2011, age = ages, stringsAsFactors = FALSE)
  d$pop <- 1e5
  d$count <- 200 + (seq_len(nrow(d)) * 7) %% 13
  s <- std_populations[std_populations$standard == "who2000_2025", ]
  std <- stats::setNames(s$population, s$age_group)
  a <- jp_cluster(d, year, count, pop, age, "who2000_2025", kmax = 0,
                  ci_method = "parametric")
  b <- jp_cluster(d, year, count, pop, age, std, kmax = 0,
                  ci_method = "parametric")
  expect_equal(a$rates, b$rates)
})
