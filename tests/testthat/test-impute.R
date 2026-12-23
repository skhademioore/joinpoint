# Yearly estimates of `m` imputations.
yearly_sets <- function(m = 6, n = 10) {
  set.seed(4)
  lapply(seq_len(m), function(i) {
    # The first error is common to all years of an imputation.
    e <- rnorm(1, 0, .04) + rnorm(n, 0, .04)
    data.frame(year = 2000 + seq_len(n), p = .3 * exp(-.03 * seq_len(n) + e),
               s = .01 + .001 * seq_len(n))
  })
}
fit0 <- function(d, ...) joinpoint(d, ..., kmax = 1, ci_method = "parametric")

test_that("pooling follows Rubin's rules on the scale of the model", {
  sets <- yearly_sets()
  r <- jp_pool(sets, year, p, s)
  P <- vapply(sets, `[[`, numeric(10), "p")
  S <- vapply(sets, `[[`, numeric(10), "s")
  L <- log(P)
  W <- rowMeans((S / P)^2)
  B <- apply(L, 1, var)
  total <- W + (1 + 1 / 6) * B
  expect_equal(r$estimate, exp(rowMeans(L)))
  expect_equal(r$se / r$estimate, sqrt(total))
  expect_equal(r$imputation_share, (1 + 1 / 6) * B / total)
  # joinpoint() works with exactly these values.
  f <- fit0(r)$fits[[1]]
  expect_equal(f$y, rowMeans(L))
  # Imputation errors of different years: with 6 imputations of 10 years the
  # correlations are replaced by their mean.
  b <- cor(t(L))
  C <- (1 + 1 / 6) * max(mean(b[upper.tri(b)]), 0) * sqrt(outer(B, B))
  diag(C) <- total
  V <- attr(r, "vcov") / outer(r$estimate, r$estimate)
  expect_equal(V, C)
  expect_equal(f$S, C)
  # Years imputed separately.
  i <- jp_pool(sets, year, p, s, independent = TRUE)
  expect_null(attr(i, "vcov"))
  expect_equal(i$se, r$se)
  # The linear model pools the estimates themselves.
  l <- jp_pool(sets, "year", "p", "s", log = FALSE)
  expect_equal(l$estimate, rowMeans(P))
  expect_equal(l$se^2, rowMeans(S^2) + (1 + 1 / 6) * apply(P, 1, var))
  expect_false(fit0(l)$settings$log)
  # Degrees of freedom of the average year.
  rr <- mean((1 + 1 / 6) * B / W)
  g <- fit0(r, known_variance = TRUE)
  expect_equal(g$settings$variance_df, 5 * (1 + 1 / rr)^2)
})

test_that("rows are matched by year and series", {
  sets <- lapply(yearly_sets(), function(d) {
    rbind(cbind(d, sex = "F"), cbind(transform(d, p = p / 2), sex = "M"))
  })
  a <- jp_pool(sets, year, p, s, by = "sex")
  sets[[2]] <- sets[[2]][20:1, ]
  expect_equal(jp_pool(sets, year, p, s, by = "sex"), a)
  expect_equal(fit0(a)$by, "sex")
  expect_error(jp_pool(sets, year, p, s), "once in every series")
  sets[[3]] <- sets[[3]][-1, ]
  expect_error(jp_pool(sets, year, p, s, by = "sex"), "same years")
})

test_that("covariances between years are pooled", {
  sets <- yearly_sets()
  cors <- .4^abs(outer(1:10, 1:10, "-"))
  covs <- lapply(sets, function(d) cors * outer(d$s, d$s))
  r <- jp_pool(sets, year, p, s, vcov = covs, independent = TRUE)
  V <- attr(r, "vcov")
  expect_equal(diag(V), r$se^2)
  W <- Reduce(`+`, lapply(sets, function(d) {
    cors * outer(d$s / d$p, d$s / d$p)
  })) / 6
  off <- row(W) != col(W)
  expect_equal((V / outer(r$estimate, r$estimate))[off], W[off])
  covs[[1]] <- covs[[1]] * 2
  expect_error(jp_pool(sets, year, p, s, vcov = covs), "changed")
})

test_that("survey results of every imputation are pooled", {
  skip_if_not_installed("survey")
  d <- expand.grid(unit = 1:40, person = 1:8, year = 2001:2006)
  sets <- lapply(1:3, function(i) {
    set.seed(i)
    d$y <- rbinom(nrow(d), 1, .3 + .005 * d$unit)
    des <- survey::svydesign(~unit, weights = ~1, data = d)
    jp_survey(survey::svyby(~y, ~year, des, survey::svymean, covmat = TRUE),
              year, design = des)
  })
  r <- jp_pool(sets)
  expect_equal(names(r)[1:3], c("year", "estimate", "se"))
  expect_equal(dim(attr(r, "vcov")), c(6L, 6L))
  expect_lt(attr(r, "jp")$df, 39)
  expect_s3_class(fit0(r), "joinpoint")
  # Log odds stay log odds.
  odds <- lapply(sets, jp_estimates_logit)
  o <- jp_pool(odds)
  expect_equal(o$estimate,
               rowMeans(vapply(odds, `[[`, numeric(6), "estimate")))
  expect_false(fit0(o)$settings$log)
  expect_error(jp_pool(c(sets, yearly_sets(1))), "same kind")
})

test_that("mice and mitools objects are completed and pooled", {
  yearly <- function(d) {
    p <- tapply(d$z, d$year, mean)
    data.frame(year = as.numeric(names(p)), p = as.vector(p),
               s = as.vector(tapply(d$z, d$year, sd)) / sqrt(30))
  }
  set.seed(2)
  d <- data.frame(year = rep(2001:2008, each = 30))
  d$z <- 10 + rnorm(240)
  d$z[seq(1, 240, 7)] <- NA
  fill <- lapply(1:3, function(i) {
    d$z[is.na(d$z)] <- 10 + rnorm(sum(is.na(d$z)))
    d
  })
  ref <- jp_pool(lapply(fill, yearly), year, p, s)
  il <- structure(list(imputations = fill), class = "imputationList")
  expect_equal(jp_pool(il, year, p, s, fun = yearly), ref)
  expect_error(jp_pool(il, year, p, s), "`fun` is needed")
  # One warning of `fun` is enough.
  w <- capture_warnings(jp_pool(il, year, p, s, fun = function(d) {
    warning("small sample")
    yearly(d)
  }))
  expect_equal(w, "small sample")

  skip_if_not_installed("mitools")
  expect_equal(jp_pool(mitools::imputationList(fill), year, p, s,
                       fun = yearly), ref)
  skip_if_not_installed("mice")
  imp <- mice::mice(d, m = 3, maxit = 1, method = "norm", seed = 1,
                    printFlag = FALSE)
  sets <- lapply(1:3, function(i) yearly(mice::complete(imp, i)))
  r <- jp_pool(imp, year, p, s, fun = yearly)
  expect_equal(r, jp_pool(sets, year, p, s))
  # The pooled variance of one year agrees with mice.
  one <- vapply(sets, function(d) c(d$p[4], d$s[4]^2), numeric(2))
  ref <- mice::pool.scalar(one[1, ], one[2, ])
  l <- jp_pool(sets, year, p, s, log = FALSE)
  expect_equal(l$estimate[4], ref$qbar)
  expect_equal(l$se[4]^2, ref$t)
})

test_that("imputations of the yearly series itself are refused", {
  il <- structure(list(imputations = yearly_sets(3)),
                  class = "imputationList")
  expect_error(jp_pool(il, year, p, s, fun = identity), "leave them out")
  expect_error(jp_pool(il), "leave them out")
  expect_error(jp_pool(yearly_sets(), year, p), "standard error")
  expect_error(jp_pool(yearly_sets()[1], year, p, s), "at least two")
  same <- rep(yearly_sets(1), 3)
  expect_message(jp_pool(same, year, p, s), "same in all imputations")
})

test_that("estimates without a year or group are refused", {
  d <- data.frame(x = 1:2, y = c(1, 3), s = 1, g = c("a", NA))
  pool <- function(d) {
    jp_pool(list(d, transform(d, y = y + 2)), x, y, s, by = "g", log = FALSE)
  }
  expect_error(pool(d), "Missing values in g")
  d$g <- "a"
  p <- pool(d)
  expect_equal(p$se, c(2, 2))
  expect_equal(p$imputation_share, c(0.75, 0.75))
  d$x[2] <- NA
  expect_error(pool(d), "Missing values in x")
})

test_that("only estimates of the same quantity are pooled", {
  skip_if_not_installed("survey")
  d <- data.frame(x = rep(1:2, each = 4), y = c(1, 1, 1, 0),
                  g = rep(c("a", "b"), 4))
  est <- function(...) {
    suppressWarnings(jp_survey_records(d, x, y, weights = ~1, ...))
  }
  a <- est()
  b <- est(scale = "logit")
  expect_error(jp_pool(list(a, b)), "different scales")
  expect_error(jp_pool(list(b, a)), "different scales")
  expect_equal(suppressMessages(jp_pool(list(b, b)))$estimate,
               rep(qlogis(0.75), 2))
  g <- est(by = "g")
  expect_error(jp_pool(list(a, g)), "time or by-variables")
})
