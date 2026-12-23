test_that("a joinpoint near a long gap is reported", {
  d <- subset(us_mortality, cause == "Heart Disease" & year >= 1950)
  g <- subset(d, year <= 1962 | year >= 1970)
  fit <- function(d, ...) {
    joinpoint(d, year, rate, kmax = 1, kmin = 1, ci_method = "parametric",
              ...)
  }
  expect_no_message(full <- fit(d))
  expect_length(full$fits[[1]]$notes, 0)
  expect_message(a <- fit(g), "near the gap 1962 to 1970")
  expect_match(a$fits[[1]]$notes, "n_grid = 9")
  expect_output(print(a), "Note: a joinpoint lies near the gap")
  # A search inside the gap finds the change of the full series.
  expect_no_message(b <- fit(g, control = jp_control(n_grid = 9)))
  expect_equal(joinpoints(b)$estimate, joinpoints(full)$estimate,
               tolerance = 1 / 1966)
  expect_no_message(fit(g, continuous = TRUE))
  # Several joinpoints that imitate the one inside the gap.
  expect_message(joinpoint(g, year, rate, kmax = 3, ci_method = "parametric"),
                 "near the gap 1962 to 1970")
})

test_that("only gaps longer than the usual spacing count", {
  expect_identical(jp_gap_near(c(1:5, 8:12), 5), "5 to 8")
  expect_identical(jp_gap_near(c(1:5, 8:12), 8), "5 to 8")
  expect_length(jp_gap_near(c(1:5, 7:12), 5), 0)
  expect_identical(jp_gap_near(c(1:5, 8:12), 4), "5 to 8")
  expect_length(jp_gap_near(c(1:5, 8:12), 3), 0)
  expect_length(jp_gap_near(c(1:5, 8:12), numeric(0)), 0)
  # Five years are the usual spacing here.
  expect_length(jp_gap_near(seq(1980, 2020, 5), 2000), 0)
})
