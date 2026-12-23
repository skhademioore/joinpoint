# Two stages: 24 areas in 6 strata, 3 households in each, visited every year.
records <- function() {
  set.seed(2)
  d <- expand.grid(person = 1:4, house = 1:3, area = 1:24, year = 2001:2006)
  d$stratum <- (d$area - 1) %/% 4 + 1
  d$w <- 1 + (seq_len(nrow(d)) %% 3)
  d$areas <- 40
  d$houses <- 50
  d$sex <- ifelse(d$person %% 2 == 0, "F", "M")
  d$age <- c("0-39", "40+")[1 + (d$person > 2)]
  d$y <- rbinom(nrow(d), 1, plogis(-.3 + rnorm(24, 0, .4)[d$area]))
  d$z <- 5 + seq_len(nrow(d)) %% 7
  d
}
est <- function(d, ...) {
  suppressWarnings(jp_survey_records(d, year, ..., weights = ~w,
                                     cluster = ~area, strata = ~stratum))
}
# The same from svyby().
ref <- function(design, f = ~y, by = ~year, FUN = survey::svymean, ...) {
  suppressWarnings(jp_survey(survey::svyby(f, by, design, FUN, covmat = TRUE,
                                           ...), year, design = design))
}
same <- function(a, b) {
  expect_equal(a$estimate, b$estimate)
  expect_equal(a$se, b$se)
  expect_equal(attr(a, "vcov"), attr(b, "vcov"))
}

test_that("estimates and covariance are those of the survey package", {
  skip_if_not_installed("survey")
  d <- records()
  des <- survey::svydesign(~area, strata = ~stratum, weights = ~w, data = d,
                           nest = TRUE)
  same(est(d, y, repeated = TRUE), ref(des))
  same(est(d, y, denominator = z, repeated = TRUE),
       ref(des, FUN = survey::svyratio, denominator = ~z))
  same(est(d, z, statistic = "total", repeated = TRUE),
       ref(des, ~z, FUN = survey::svytotal))
  a <- est(d, y, by = "sex", repeated = TRUE)
  b <- ref(des, by = ~year + sex)
  same(a, b)
  expect_equal(as.character(a$sex), as.character(b$sex))
  expect_equal(attr(a, "jp")$df, 18)
  # Shuffled records, a design object and the log odds.
  same(est(d[sample(nrow(d)), ], y, repeated = TRUE), ref(des))
  same(suppressWarnings(jp_survey_records(des, year, y, scale = "logit")),
       suppressWarnings(jp_survey(survey::svyby(
         ~y, ~year, des, survey::svymean, covmat = TRUE), year,
         scale = "logit")))
  # Two stages with finite population corrections.
  two <- survey::svydesign(~area + house, strata = ~stratum, weights = ~w,
                           fpc = ~areas + houses, data = d, nest = TRUE)
  same(suppressWarnings(jp_survey_records(
    d, year, y, weights = ~w, cluster = ~area + house, strata = ~stratum,
    fpc = ~areas + houses, repeated = TRUE)), ref(two))
  # Replicate and calibrated weights.
  rep <- survey::as.svrepdesign(des, type = "JKn")
  same(suppressWarnings(jp_survey_records(rep, year, y)), ref(rep))
  cal <- survey::postStratify(des, ~sex, data.frame(sex = c("F", "M"),
                                                    Freq = c(900, 1100)))
  # svyby() has no covariance for calibrated weights.
  a <- suppressWarnings(jp_survey_records(cal, year, y))
  b <- survey::svyby(~y, ~year, cal, survey::svymean)
  expect_equal(a$estimate, b$y)
  expect_equal(a$se, b$se)
})

test_that("missing outcomes and small groups are domains of the design", {
  skip_if_not_installed("survey")
  d <- records()
  # A group that lives in eight areas of two strata.
  d$group <- ifelse(d$area <= 8 & d$person == 1, "small", "other")
  d$y[d$area == 3 & d$year == 2002] <- NA
  des <- survey::svydesign(~area, strata = ~stratum, weights = ~w, data = d,
                           nest = TRUE)
  expect_message(a <- est(d, y, by = "group", repeated = TRUE),
                 "12 records with missing y")
  b <- ref(subset(des, !is.na(y)), by = ~year + group)
  same(a, b)
  expect_equal(attr(a, "jp")$df, 6)
})

test_that("the user says whether clusters are kept or drawn anew", {
  skip_if_not_installed("survey")
  d <- records()
  expect_error(est(d, y), "same clusters")
  new <- est(d, y, repeated = FALSE)
  des <- survey::svydesign(~area, strata = ~interaction(year, stratum),
                           weights = ~w, data = d, nest = TRUE)
  same(new, ref(des))
  expect_null(attr(new, "vcov"))
  # Unlike numbers in every year need no answer.
  d$area <- d$area + 100 * d$year
  same(est(d, y), new)
  # Without clusters the records are the units.
  one <- jp_survey_records(d, year, y, weights = ~w)
  same(one, ref(survey::svydesign(~1, strata = ~year, weights = ~w, data = d)))
  expect_error(jp_survey_records(d, year, y, weights = ~w, repeated = TRUE),
               "needs `cluster`")
})

test_that("age standardized estimates have the covariance of the age groups", {
  skip_if_not_installed("survey")
  d <- records()
  std <- c("40+" = 1, "0-39" = 3)
  a <- est(d, y, by = "sex", age = age, standard = std, repeated = TRUE)
  des <- survey::svydesign(~area, strata = ~stratum, weights = ~w, data = d,
                           nest = TRUE)
  tab <- survey::svyby(~y, ~year + sex + age, des, survey::svymean,
                       covmat = TRUE)
  L <- rbind(diag(12), diag(12))
  L <- t(L * rep(c(.75, .25), each = 12))
  expect_equal(a$estimate, drop(L %*% tab$y))
  expect_equal(attr(a, "vcov"), L %*% vcov(tab) %*% t(L), ignore_attr = TRUE)
  # The survey package standardizes the weights instead.
  sd <- survey::svystandardize(des, ~age, ~year + sex, c(3, 1))
  expect_equal(a$estimate,
               survey::svyby(~y, ~year + sex, sd, survey::svymean)$y)
  gone <- d[!(d$year == 2003 & d$sex == "M" & d$age == "40+"), ]
  expect_error(est(gone, y, by = "sex", age = age, standard = std,
                   repeated = TRUE), "sex = M, year = 2003")
  expect_error(est(d, y, age = age, repeated = TRUE), "both `age`")
})

test_that("strata with one cluster and incomplete designs are explained", {
  skip_if_not_installed("survey")
  d <- records()
  one <- d[d$area %in% c(1, 5:24), ]
  expect_error(est(one, y, repeated = TRUE), "1 strata have only one cluster")
  a <- est(one, y, repeated = TRUE, lonely_psu = "adjust")
  old <- options(survey.lonely.psu = "adjust")
  same(a, ref(survey::svydesign(~area, strata = ~stratum, weights = ~w,
                                data = one, nest = TRUE)))
  options(old)
  expect_equal(getOption("survey.lonely.psu"), old[[1]])
  expect_error(jp_survey_records(d, year, y, cluster = ~area), "`weights`")
  expect_error(jp_survey_records(d, year, y, weights = "w"), "one sided")
  expect_error(jp_survey_records(d, year, y, weights = ~v), "`v`")
  expect_error(jp_survey_records(d, year, sex, weights = ~w), "use 0")
  d$w[1] <- NA
  expect_error(est(d, y, repeated = TRUE), "Missing values in `weights`")
})

test_that("adjusted values are those of a regression with a year effect", {
  skip_if_not_installed("survey")
  d <- records()
  d$age <- 20 + seq_len(nrow(d)) %% 50
  d$group <- ifelse(d$person < 3, "a", "b")
  des <- survey::svydesign(~area, strata = ~stratum, weights = ~w, data = d,
                           nest = TRUE)
  at <- data.frame(sex = "M", age = 40)
  # Both stop the iterations early, at slightly different points.
  same_glm <- function(e, design, i = TRUE) {
    m <- suppressWarnings(survey::svyglm(
      y ~ 0 + factor(year) + I(sex == "F") + I(age - 40), design = design,
      family = quasipoisson()))
    b <- unname(coef(m)[1:6])
    p <- exp(b)
    e <- e[i, ]
    expect_equal(e$estimate, p, tolerance = 1e-6)
    expect_equal(attr(e, "vcov"), vcov(m)[1:6, 1:6] * outer(p, p),
                 tolerance = 1e-4, ignore_attr = TRUE)
  }
  a <- est(d, y, repeated = TRUE, adjust = ~ sex + age, reference = at)
  same_glm(a, des)
  # One series among several is a domain of the design.
  b <- est(d, y, by = "group", repeated = TRUE, adjust = ~ sex + age,
           reference = at)
  same_glm(b, subset(des, group == "b"), b$group == "b")
  rep <- survey::as.svrepdesign(des, type = "JKn")
  same_glm(suppressWarnings(jp_survey_records(
    rep, year, y, adjust = ~ sex + age, reference = at)), rep)
  # Log odds.
  l <- est(d, y, repeated = TRUE, adjust = ~ sex + age, reference = at,
           scale = "logit")
  m <- suppressWarnings(survey::svyglm(
    y ~ 0 + factor(year) + I(sex == "F") + I(age - 40), design = des,
    family = quasibinomial()))
  expect_equal(l$estimate, unname(coef(m)[1:6]), tolerance = 1e-6)
  expect_equal(attr(l, "vcov"), vcov(m)[1:6, 1:6], tolerance = 1e-4,
               ignore_attr = TRUE)
})

test_that("a balanced covariate hardly changes the estimates", {
  skip_if_not_installed("survey")
  d <- records()
  a <- est(d, y, repeated = TRUE)
  b <- est(d, y, repeated = TRUE, adjust = ~sex)
  expect_equal(b$estimate, a$estimate, tolerance = 0.02)
  expect_equal(b$se, a$se, tolerance = 0.05)
  # Few new clusters every year.
  few <- d[d$area %in% c(1, 2, 5, 6), ]
  new <- function(...) {
    jp_survey_records(few, year, y, weights = ~w, cluster = ~area,
                      strata = ~stratum, repeated = FALSE, ...)
  }
  expect_warning(new(), "too few for reliable")
  expect_silent(new(smooth = TRUE))
})

test_that("the reference moves the level of adjusted values, not the trend", {
  skip_if_not_installed("survey")
  d <- records()
  f <- function(...) {
    e <- est(d, y, repeated = TRUE, adjust = ~sex, ...)
    list(e = e, fit = suppressWarnings(
      joinpoint(e, kmax = 1, ci_method = "parametric")))
  }
  a <- f()
  b <- f(reference = data.frame(sex = "M"))
  expect_gt(max(abs(a$e$estimate / b$e$estimate - 1)), 1e-4)
  expect_equal(diff(log(a$e$estimate)), diff(log(b$e$estimate)),
               tolerance = 1e-6)
  # The covariance changes by terms that the intercept absorbs.
  for (k in 0:1) {
    expect_equal(apc(a$fit, k)[c("estimate", "lower", "upper")],
                 apc(b$fit, k)[c("estimate", "lower", "upper")],
                 tolerance = 1e-5)
  }
})

test_that("adjusted values that cannot be trusted are refused or reported", {
  skip_if_not_installed("survey")
  d <- records()
  adj <- function(d, f = ~sex, ...) {
    jp_survey_records(d, year, y, weights = ~w, cluster = ~area,
                      strata = ~stratum, repeated = TRUE, smooth = TRUE,
                      adjust = f, ...)
  }
  expect_silent(adj(d))
  z <- d
  z$y[z$year == 2004] <- 0
  expect_error(adj(z), "No events in 2004")
  z <- d
  z$y[z$sex == "M"] <- 0
  expect_error(adj(z), "no finite estimates")
  z <- d
  z$copy <- z$sex
  expect_error(adj(z, ~ sex + copy), "linearly dependent")
  # A sex difference that turns around.
  set.seed(4)
  up <- (d$year - 2003.5) * ifelse(d$sex == "M", .4, -.4)
  z$y <- rbinom(nrow(d), 1, plogis(up))
  expect_warning(adj(z), "change over the years")
  expect_error(adj(d, ~year), "time or a by-variable")
  expect_error(adj(d, reference = 1), "one row with sex")
  expect_error(adj(d, age = age, standard = c("0-39" = 1, "40+" = 1)),
               "without `denominator`")
})

test_that("smoothing draws the variances towards one design effect", {
  skip_if_not_installed("survey")
  d <- records()
  r <- function(e, e0) 2 * log(e$se / e0$se)
  for (f in list(NULL, ~sex)) {
    raw <- est(d, y, repeated = TRUE, adjust = f)
    smooth <- est(d, y, repeated = TRUE, adjust = f, smooth = TRUE)
    plain <- suppressWarnings(jp_survey_records(d, year, y, weights = ~w,
                                                adjust = f))
    a <- r(raw, plain)
    b <- r(smooth, plain)
    expect_equal(smooth$estimate, raw$estimate)
    # 24 clusters in 6 strata every year.
    w <- min(1, trigamma(18 / 2) / var(a))
    expect_equal(b, a + w * (mean(a) - a), tolerance = 1e-4)
  }
  # One design effect when the differences are within chance, and nearly
  # the estimated variances when they are not.
  one <- factor(c(1, 1, 1))
  V <- jp_smooth_variances(diag(c(1, 1.2, 0)), c(1, 1, 1), one, rep(5, 3))
  expect_equal(diag(V), c(sqrt(1.2), sqrt(1.2), 0))
  V <- jp_smooth_variances(diag(c(1, 5, 30)), c(1, 1, 1), one, rep(500, 3))
  expect_equal(diag(V), c(1, 5, 30), tolerance = 0.01)
  # New clusters every year count within the year.
  des <- survey::svydesign(~cl, weights = ~1,
                           data = data.frame(cl = 1:6, t = c(1, 1, 1, 1, 2, 2)))
  expect_equal(jp_cell_df(des, factor(des$variables$t), 0),
               c(3, 1))
})

test_that("unused levels of a covariate do not matter", {
  skip_if_not_installed("survey")
  d <- data.frame(x = rep(1:3, each = 4), y = c(0, 1, 1, 0),
                  g = factor(c("a", "b"), levels = c("a", "b", "unused")))
  est <- function(d) {
    suppressWarnings(suppressMessages(
      jp_survey_records(d, x, y, weights = ~1, adjust = ~g)
    ))
  }
  e <- est(d)
  expect_equal(e, est(droplevels(d)))
  expect_equal(e$estimate, rep(0.5, 3))
  expect_equal(e$se, rep(sqrt(1 / 12), 3))
  # A level that only unused records have.
  d$g[1] <- "unused"
  d$y[1] <- NA
  expect_equal(est(d), est(droplevels(d)))
})

test_that("records without a time are left out", {
  skip_if_not_installed("survey")
  d <- data.frame(x = rep(1:3, each = 4), y = c(0, 1, 1, 0), id = 1:4)
  d$x[1] <- NA
  # Few records: smooth = TRUE is advised, which does not matter here.
  est <- function(d) {
    suppressWarnings(jp_survey_records(d, x, y, weights = ~1))
  }
  expect_message(e <- est(d), "1 records with missing x are left out")
  expect_equal(e, est(d[-1, ]))
  expect_equal(e$estimate, c(2 / 3, 0.5, 0.5))
  # New clusters every year: without its year a record is in no stratum.
  new <- function(d, ...) {
    suppressWarnings(suppressMessages(
      jp_survey_records(d, x, y, weights = ~1, cluster = ~id, ...)
    ))
  }
  expect_equal(new(d, repeated = FALSE), new(d[-1, ], repeated = FALSE))
  # The same clusters every year: the record stays in the design.
  des <- survey::svydesign(ids = ~id, weights = ~1, data = d)
  tab <- survey::svyby(~y, ~x, des, survey::svymean, covmat = TRUE)
  e <- new(d, repeated = TRUE)
  expect_equal(e$se, unname(survey::SE(tab)))
  d$x <- NA_real_
  expect_error(jp_survey_records(d, x, y, weights = ~1), "No record has")
})
