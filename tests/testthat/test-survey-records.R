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
