d <- droplevels(subset(us_mortality, cause %in% c("Stroke", "Tuberculosis") &
                         year >= 1950))
fit <- joinpoint(d, year, rate, by = "cause", kmax = 2,
                 ci_method = "parametric")

read_nci <- function(path, sep = ",", ...) {
  utils::read.table(path, header = TRUE, sep = sep, check.names = FALSE,
                    comment.char = "", ...)
}

test_that("the NCI layout has the column names of the exported files", {
  dir <- temp_dir()
  paths <- jp_export(fit, dir, prefix = "run", layout = "nci")
  tables <- c("Data", "APC", "AAPC", "Model.Estimates", "Model.Selection",
              "Final.Selected.Model")
  expect_equal(basename(paths), paste0("run.Export.", tables, ".txt"))
  header <- lapply(stats::setNames(paths, tables), function(p) {
    names(read_nci(p))
  })
  expect_equal(header$Data, c("cause", "year", "rate", "Model", "Flag", "APC",
                              "Joinpoints", "Final Selected Model"))
  expect_equal(header$APC, c(
    "cause", "Model", "Segment", "Segment Start", "Segment End", "APC",
    "APC 95% LCL", "APC 95% UCL", "APC Significant", "Test Statistic",
    "P-Value"
  ))
  expect_equal(header$AAPC, c(
    "cause", "Joinpoint Model", "AAPC Index", "Start Obs", "End Obs", "AAPC",
    "AAPC C.I. Low", "AAPC C.I. High",
    "Statistically Significant (0=No  1=Yes)", "Test Statistic", "P-Value"
  ))
  expect_equal(header$Model.Estimates, c(
    "cause", "Model", "#Obs", "#Param", "DF", "SSE", "MSE", "Auto Corr",
    "Segment", "Joinpoint", "Joinpoint 95% LCL", "Joinpoint 95% UCL",
    "Intercept Estimate", "Intercept Std Error", "Intercept Test Statistic",
    "Intercept P-Value", "Slope Estimate", "Slope Std Error",
    "Slope Test Statistic", "Slope P-Value", "SlopeChg Estimate",
    "SlopeChg Std Error", "SlopeChg Test Statistic", "SlopeChg P-Value",
    "Covar-Int vs Int", "Covar-Int vs Slope", "Covar-Slope vs Slope",
    "Corr-Int vs Int", "Corr-Int vs Slope", "Corr-Slope vs Slope"
  ))
  expect_equal(header$Model.Selection, c(
    "cause", "Model", "# Joinpoints", "# Observations", "# Parameters",
    "D.F.", "SSE", "BIC", "BIC3", "Weight", "WBIC"
  ))
  expect_equal(header$Final.Selected.Model, c("cause", "Model"))
})

test_that("the NCI layout holds the estimates of the fit", {
  dir <- temp_dir()
  p <- jp_export(fit, dir, layout = "nci")
  a <- apc(fit, "all")
  b <- read_nci(p[2L])
  expect_equal(b$Segment, a$segment - 1L)
  expect_equal(b$APC, a$estimate)
  expect_equal(b[["P-Value"]], a$p_value)
  e <- model_estimates(fit, "all")
  b <- read_nci(p[4L])
  expect_equal(b[["Slope Estimate"]],
               e$estimate[grepl("^Slope [0-9]+$", e$parameter)])
  expect_equal(stats::na.omit(b[["SlopeChg Std Error"]]),
               e$se[grepl(" - ", e$parameter)], ignore_attr = TRUE)
  expect_equal(b[["Covar-Slope vs Slope"]], b[["Slope Std Error"]]^2)
  expect_true(all(abs(b[["Corr-Int vs Slope"]]) <= 1))
  expect_equal(b[["#Obs"]], b[["#Param"]] + b$DF)
  s <- read_nci(p[5L])
  expect_equal(s$WBIC, model_selection(fit)$criteria$wbic)
  # An observation on a joinpoint is flagged and has no APC.
  x <- read_nci(p[1L], colClasses = c(APC = "character"))
  j <- joinpoints(fit, "all")
  expect_equal(sum(!is.na(x$Flag)), nrow(j))
  expect_equal(is.na(x$APC), !is.na(x$Flag))
  expect_true(any(grepl("*", x$APC, fixed = TRUE)))
})

test_that("text options are applied", {
  dir <- temp_dir()
  p <- jp_export(fit, dir, model = "final", layout = "nci", sep = "\t",
                 missing = ".", eol = "windows", dec = ",", digits = 2,
                 quote_labels = FALSE, flags = NULL, repeat_header = TRUE)
  raw <- readBin(p[1L], "raw", file.size(p[1L]))
  expect_equal(sum(raw == 13L), sum(raw == 10L))
  l <- readLines(p[1L])
  expect_equal(l[1L], "\"cause\"\t\"year\"\t\"rate\"\t\"Model\"\t\"APC\"\t\"Joinpoints\"")
  expect_equal(sum(l == l[1L]), 2L)
  expect_match(l[2L], "^Stroke\t1950\t[0-9]+,[0-9]{2}\t")
  expect_true(any(grepl("\t\\.\t", l)))
  # The default layout takes the same choices.
  p <- jp_export(fit, dir, sep = ";", missing = ".", eol = "unix", dec = ",",
                 digits = 1)
  l <- readLines(p[2L])
  expect_match(l[2L], ";1950;", fixed = TRUE)
  expect_equal(utils::read.table(p[2L], header = TRUE, sep = ";", dec = ",",
                                 na.strings = ".")$estimate,
               round(apc(fit, "all")$estimate, 1))
  expect_error(jp_export(fit, dir, dec = ","), "must differ")
  expect_error(jp_export(fit, dir, digits = -1), "digits")
  expect_error(jp_export(fit, dir, flags = "both"), "flags")
  # A label with the separator needs quotes.
  e <- d
  e$cause <- ifelse(e$cause == "Stroke", "Stroke, all", "TB")
  f <- joinpoint(e, year, rate, by = "cause", kmax = 0,
                 ci_method = "parametric")
  expect_error(jp_export(f, dir, layout = "nci", quote_labels = FALSE),
               "separator")
  p <- jp_export(f, dir, layout = "nci")
  expect_equal(read_nci(p[6L])$cause, c("Stroke, all", "TB"))
})

test_that("permutation tests, jump models and ranges are written", {
  dir <- temp_dir()
  s <- subset(d, cause == "Stroke")
  f <- suppressMessages(joinpoint(
    s, year, rate, kmax = 2, method = "permutation", ci_method = "parametric",
    control = jp_control(n_perm = 49, aapc_last = 10)
  ))
  p <- jp_export(f, dir, model = "final", layout = "nci")
  b <- read_nci(p[5L])
  expect_equal(names(b), c(
    "Test #", "Null Hypothesis", "Alt Hypothesis", "Selected Hypothesis",
    "Numerator DF", "Denominator DF", "# of Permutations", "P-Value",
    "Significance level"
  ))
  expect_equal(b[["# of Permutations"]][1L], 50)
  expect_equal(b[["Numerator DF"]][1L], 4)
  expect_equal(b[["Denominator DF"]][1L], nrow(s) - 6)
  a <- read_nci(p[3L])
  expect_equal(a[["AAPC Index"]][1L], "Full Range")
  expect_equal(nrow(a), 2L)

  f <- joinpoint(s, year, rate, kmax = 1, jump = 1978,
                 ci_method = "parametric")
  p <- jp_export(f, dir, model = "final", layout = "nci")
  j <- read_nci(p[grepl("Jump", p)])
  expect_equal(j[["Jump Location"]], 1978.5)
  expect_equal(j[["Comparability Ratio (CR)"]], exp(j[["Jump Value"]]))
  # A supplied ratio is not a jump, and the file of the earlier fit goes.
  f <- joinpoint(s, year, rate, kmax = 1, jump = 1978,
                 comparability_ratio = 1.1, cr_variance = 0.001,
                 ci_method = "parametric")
  expect_message(jp_export(f, dir, layout = "nci"), "supplied comparability")
  expect_false(any(grepl("Jump", dir(dir))))
})

test_that("results without a known NCI layout are named or refused", {
  dir <- temp_dir()
  f <- joinpoint(d, year, rate, by = "cause", kmax = 1, method = "dds",
                 ci_method = "parametric", control = jp_control(madwd = 1))
  expect_message(jp_export(f, dir, layout = "nci"),
                 "data dependent selection, minimum difference")
  tb <- subset(us_mortality, cause == "Tuberculosis" & year > 1960)
  tb$deaths <- round(tb$rate * tb$population / 1e5)
  g <- joinpoint(tb, year, count = deaths, population = population, kmax = 1,
                 family = "poisson")
  expect_error(jp_export(g, dir, layout = "nci"), "least squares")
})

test_that("limits are never named 95% limits at another level", {
  dir <- temp_dir()
  s <- subset(d, cause == "Stroke")
  at <- function(...) {
    joinpoint(s, year, rate, kmax = 1, ci_method = "parametric",
              control = jp_control(...))
  }
  for (format in c("txt", "xlsx")) {
    if (format == "xlsx") skip_if_not_installed("writexl")
    expect_error(jp_export(at(alpha_apc = 0.1), dir, layout = "nci",
                           format = format), "alpha_apc = 0.1", fixed = TRUE)
    expect_error(jp_export(at(alpha_joinpoint = 0.01), dir, layout = "nci",
                           format = format), "alpha_joinpoint = 0.01",
                 fixed = TRUE)
  }
  expect_length(list.files(dir), 0L)
  # Columns of the other intervals do not name a level, and the default
  # layout takes every level.
  f <- at(alpha_aapc = 0.1, alpha_jump = 0.1)
  p <- jp_export(f, dir, layout = "nci")
  expect_equal(read_nci(p[3L])[["AAPC C.I. Low"]], aapc(f, "all")$lower)
  expect_gt(length(jp_export(at(alpha_apc = 0.1), dir)), 0L)
})

test_that("the NCI layout carries the intervals and variances of the fit", {
  dir <- temp_dir()
  s <- subset(d, cause == "Stroke")
  s$se <- s$rate * 0.02
  run <- function(...) {
    suppressWarnings(joinpoint(s, year, rate, se = se, kmax = 2,
                               ci_method = "parametric", ...))
  }
  for (f in list(run(), run(known_variance = TRUE, variance_df = 20),
                 run(control = jp_control(tau_limits = "nci",
                                          aapc_variance = "nci")))) {
    p <- jp_export(f, dir, layout = "nci")
    names(p) <- sub("^joinpoint[.]Export[.](.*)[.]txt$", "\\1", basename(p))
    a <- read_nci(p[["AAPC"]])
    expect_equal(a[["AAPC C.I. Low"]], aapc(f, "all")$lower)
    expect_equal(a[["P-Value"]], aapc(f, "all")$p_value)
    e <- read_nci(p[["Model.Estimates"]])
    jp <- joinpoints(f, "all")
    at <- !is.na(e$Joinpoint)
    expect_equal(e[["Joinpoint 95% LCL"]][at], jp$lower)
    expect_equal(e[["Joinpoint 95% UCL"]][at], jp$upper)
    m <- model_estimates(f, "all")
    slope <- grepl("^Slope [0-9]+$", m$parameter)
    expect_equal(e[["Slope P-Value"]], m$p_value[slope])
    expect_equal(e[["Slope Std Error"]], m$se[slope])
  }
  # Only a test with all permutations counts the observed data as one.
  for (rule in c("none", "bvalue")) {
    f <- suppressMessages(run(method = "permutation",
                              control = jp_control(n_perm = 999,
                                                   early_stop = rule)))
    n <- model_selection(f)$tests$simulations
    p <- jp_export(f, dir, layout = "nci")
    expect_equal(read_nci(p[5L])[["# of Permutations"]], n + (n == 999))
  }
  expect_true(any(n < 999))
  # Limits between two years are rounded, the joinpoints are not.
  f <- run()
  jp <- joinpoints(f, "all")
  expect_true(any(jp$lower != round(jp$lower)))
  e <- read_nci(jp_export(f, dir, layout = "nci", digits = 1)[4L])
  expect_equal(e[["Joinpoint 95% LCL"]][!is.na(e$Joinpoint)],
               round(jp$lower, 1))
  own <- read_nci(jp_export(f, dir, digits = 1)[4L])
  expect_equal(own$lower, round(jp$lower, 1))
  expect_equal(own$estimate, jp$estimate)
  # The weight of another criterion is not written as that of WBIC.
  p <- jp_export(run(method = "wbic_alt"), dir, layout = "nci")
  expect_true(all(is.na(read_nci(p[5L])$Weight)))
})

test_that("a response calculated from counts is named observed", {
  dir <- temp_dir()
  s <- subset(d, cause == "Stroke")
  s$deaths <- round(s$rate * s$population / 1e5)
  f <- joinpoint(s, year, count = deaths, population = population, kmax = 0,
                 ci_method = "parametric")
  p <- jp_export(f, dir, layout = "nci")
  expect_equal(names(read_nci(p[1L]))[1:4],
               c("year", "observed", "Model", "Standard Error"))
})

test_that("an Excel workbook has one sheet per table", {
  skip_if_not_installed("writexl")
  dir <- temp_dir()
  for (layout in c("joinpoint", "nci")) {
    p <- jp_export(fit, dir, prefix = "book", layout = layout, format = "xlsx")
    expect_equal(basename(p), if (layout == "nci") "book.nci.xlsx" else {
      "book.xlsx"
    })
    out <- file.path(dir, layout)
    utils::unzip(p, "xl/workbook.xml", exdir = out)
    book <- paste(readLines(file.path(out, "xl/workbook.xml"), warn = FALSE),
                  collapse = "")
    sheets <- regmatches(book, gregexpr("<sheet name=\"[^\"]*\"", book))[[1L]]
    # Both layouts name their sheets like the tables of the package.
    for (s in c("Data", "APCs", "AAPCs", "Model.Estimates",
                "Model.Selection", "Final.Selected.Model")) {
      expect_true(paste0("<sheet name=\"", s, "\"") %in% sheets)
    }
  }
})
