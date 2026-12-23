# Small synthetic exports. `write_export()` writes a dictionary and its data
# file and returns the path of the dictionary.
ini <- function(..., head) c(paste0("[", head, "]"), ..., "")

write_export <- function(folder, rows, export = NULL, session = NULL,
                         variables = NULL, formats = NULL,
                         data_name = "rates.txt", eol = "\r\n") {
  if (is.null(variables)) {
    variables <- c("Var1Name=Sex", "Var1Base=Sex", "Var1Dimension=Row",
                   "Var2Name=Year of diagnosis - 2000-2011",
                   "Var2Base=Year of diagnosis", "Var2Dimension=Row",
                   "Var3Name=Age-Adjusted Rate", "Var4Name=Standard Error")
  }
  if (is.null(formats)) {
    formats <- c(
      ini("0=Male and female", "1=\"  Male\"", "2=\"  Female\"",
          head = "Format=Sex"),
      ini("0=2000-2011", paste0(1:12, "=", 2000:2011),
          head = "Format=Year of diagnosis - 2000-2011")
    )
  }
  dic <- c(
    ini("Output filename=C:\\Users\\Someone\\Data\\Rates.TXT",
        "Database name=Made-up data", "Title1=First", "Title2=Second",
        head = "System"),
    ini("Type=Rate", "RatesAsCasesPer=100000", session,
        head = "Session Options"),
    ini(export %||% c("GZipped=false", "Variable format=numeric",
                      "File format=DOS/Windows", "Field delimiter=tab",
                      "Missing character=space",
                      "Remove thousands separators=true",
                      "Flags included=false", "Variable names included=false",
                      "Column Variables as Stats=false"),
        head = "Export Options"),
    ini(variables, head = "Variables"), formats
  )
  put <- function(lines, name) {
    con <- file(file.path(folder, name), "wb")
    writeLines(enc2utf8(lines), con, sep = eol, useBytes = TRUE)
    close(con)
  }
  put(rows, data_name)
  put(dic, "rates.dic")
  file.path(folder, "rates.dic")
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# Rates by sex (codes 1, 2) and year (codes 1 to 12).
rate_table <- function() {
  d <- expand.grid(year = 1:12, sex = 1:2)
  d$rate <- round(50 * exp(-0.03 * d$year + 0.01 * cos(3 * d$year)), 3)
  d$se <- 0.5
  d
}
as_rows <- function(d, sep = "\t") do.call(paste, c(unname(d), sep = sep))
swap <- function(d) d[c("sex", "year", "rate", "se")]

test_that("an export becomes labelled data with roles", {
  d <- swap(rate_table())
  dic <- write_export(temp_dir(), as_rows(d))
  expect_silent(x <- read_seerstat(dic))
  expect_s3_class(x, "data.frame")
  expect_named(x, c("Sex", "Year of diagnosis - 2000-2011",
                    "Age-Adjusted Rate", "Standard Error"))
  expect_equal(levels(x$Sex), c("Male and female", "Male", "Female"))
  expect_equal(as.character(x$Sex), rep(c("Male", "Female"), each = 12))
  expect_equal(x[[2]], rep(2000:2011, 2))
  expect_equal(x[[3]], d$rate)
  s <- jp_settings(x)
  expect_equal(s$arguments, list(
    x = "Year of diagnosis - 2000-2011", by = "Sex",
    y = "Age-Adjusted Rate", type = "rate", se = "Standard Error",
    rate_per = 1e5
  ), ignore_attr = TRUE)
  expect_equal(nrow(s$unused), 0)
  expect_equal(s$session$Title, "First; Second")

  codes <- read_seerstat(dic, labels = FALSE)
  expect_equal(codes$Sex, d$sex)
  expect_equal(codes[[2]], x[[2]])
})

test_that("the settings run the same fit as a direct call", {
  dic <- write_export(temp_dir(), as_rows(swap(rate_table())),
                      session = c("Maximum joinpoints=1", "Model=linear",
                                  "CI method=parametric",
                                  "APC alpha level=0.1"))
  x <- read_seerstat(dic)
  fit <- jp_run(x)
  names(x) <- c("sex", "year", "rate", "se")
  direct <- joinpoint(x, year, rate, by = "sex", se = se, kmax = 1,
                      log = FALSE, ci_method = "parametric",
                      control = jp_control(alpha_apc = 0.1))
  expect_equal(apc(fit)$estimate, apc(direct)$estimate)
  expect_equal(apc(fit)$lower, apc(direct)$lower)

  # Replaced arguments, and a selection of the rows.
  x <- read_seerstat(dic)
  male <- jp_run(x, data = subset(x, Sex == "Male"), kmax = 0, log = TRUE,
                 alpha_apc = 0.05)
  expect_equal(nrow(male$cohorts), 1)
  expect_equal(male$settings$kmax, 0)
  expect_equal(male$settings$control$alpha_apc, 0.05)
  expect_error(jp_run(subset(x, Sex == "Male")), "original object")
  expect_error(jp_run(x, kmx = 1), "kmx")
  expect_error(jp_run(x, 1), "named")
  expect_error(jp_run(x, control = jp_control(), n_perm = 10), "either")
})

test_that("a new response drops the standard errors of the old one", {
  d <- swap(rate_table())
  d$count <- 100 + d$year
  d$pop <- 1e5
  dic <- write_export(temp_dir(), as_rows(d), variables = c(
    "Var1Name=Sex", "Var1Dimension=Row", "Var2Name=Year of diagnosis",
    "Var2Dimension=Column", "Var3Name=Crude Rate", "Var4Name=Standard Error",
    "Var5Name=Count", "Var6Name=Population"
  ))
  x <- read_seerstat(dic)
  expect_message(fit <- jp_run(x, y = "Count", type = "count", kmax = 0,
                               ci_method = "parametric"), "standard errors")
  expect_equal(fit$settings$variance, "constant")
  pois <- jp_run(x, family = "poisson", kmax = 0)
  expect_equal(pois$settings$count, "Count")
  expect_null(pois$settings$y)
  wls <- jp_run(x, variance = "poisson", kmax = 0, ci_method = "parametric")
  expect_null(wls$settings$se)
  expect_equal(wls$settings$count, "Count")
})

test_that("years that are not single numbers are left out with a message", {
  d <- swap(rate_table())
  total <- data.frame(sex = 1:2, year = 0, rate = 40, se = 0.2)
  dic <- write_export(temp_dir(), as_rows(rbind(total, d)))
  expect_message(x <- read_seerstat(dic), "2 rows.*2000-2011")
  expect_equal(nrow(x), 24)
  expect_equal(range(x[[2]]), c(2000, 2011))

  # Two year groups only: no value can be used, and the labels stay.
  f <- ini("1=2000-2001", "2=2002-2003", head = "Format=Year of death")
  dic <- write_export(temp_dir(), c("1\t5.1", "2\t5.0"), variables = c(
    "Var1Name=Year of death", "Var1Dimension=Row", "Var2Name=Crude Rate"
  ), formats = f)
  expect_message(x <- read_seerstat(dic), "No independent variable")
  expect_equal(levels(x[[1]]), c("2000-2001", "2002-2003"))
  expect_error(jp_run(x), "independent variable")
})

test_that("delimiters, quotes, names, missing codes and separators are read", {
  v <- c("Var1Name=Site, all \"types\"", "Var1Dimension=Row",
         "Var2Name=Year of diagnosis", "Var2Dimension=Row",
         "Var3Name=Count", "Var4Name=Population")
  f <- ini("0=Lung, NOS", "1=Other", head = "Format=Site, all \"types\"")
  opts <- function(...) c("Fields with delimiter in quotes=true", ...)
  folder <- temp_dir()
  dic <- write_export(folder, c(
    "\"Site, all \"\"types\"\"\",\"Year of diagnosis\",Count,Population",
    "\"Lung, NOS\",2000,\"1,234\",\"12,345,678\"", "Other,2000,NA,999.5",
    "\"Lung, NOS\",2001,12,1000", "Other,2001,7,1000"
  ), opts("Variable format=quotedlabels", "Field delimiter=comma",
          "Missing character=\"NA\"", "Variable names included=true"),
  variables = v, formats = f)
  x <- read_seerstat(dic)
  expect_named(x, c("Site, all \"types\"", "Year of diagnosis", "Count",
                    "Population"))
  expect_equal(as.character(x[[1]]), rep(c("Lung, NOS", "Other"), 2))
  expect_equal(x$Count, c(1234, NA, 12, 7))
  expect_equal(x$Population, c(12345678, 999.5, 1000, 1000))
  # Counts and populations without a rate: the rate is calculated.
  expect_equal(jp_settings(x)$arguments$type, "crude_rate")
  expect_equal(jp_settings(x)$arguments$rate_per, 1e5)
  expect_null(jp_settings(x)$arguments$y)

  for (s in c("semi-colon" = ";", space = " ", tab = "\t")) {
    nm <- c(";" = "semi-colon", " " = "space", "\t" = "tab")[[s]]
    dic <- write_export(folder, c(paste("0", 2000, ".", 10, sep = s),
                                  paste("1", 2000, 5, 10, sep = s)),
                        c(paste0("Field delimiter=", nm),
                          "Missing character=period"),
                        variables = v, formats = f)
    x <- read_seerstat(dic)
    expect_equal(x$Count, c(NA, 5))
    # Without the entry the delimiter is found from the data.
    dic <- write_export(folder, c(paste("0", 2000, ".", 10, sep = s),
                                  paste("1", 2000, 5, 10, sep = s)),
                        "Missing character=period", variables = v,
                        formats = f)
    expect_equal(read_seerstat(dic), x)
  }
})

test_that("a line of names is recognized when it is not announced", {
  d <- swap(rate_table())
  names <- c("Sex", "Year of diagnosis - 2000-2011", "Age-Adjusted Rate",
             "Standard Error")
  dic <- write_export(temp_dir(), c(paste(names, collapse = "\t"),
                                    as_rows(d)))
  expect_equal(nrow(read_seerstat(dic)), 24)
})

test_that("footnote symbols are removed and kept apart", {
  d <- swap(rate_table())
  rows <- as_rows(d)
  rows[1] <- "1\t1\t48.1#\t0.5"
  rows[2] <- "1\t2\t~\t^"
  rows[3] <- "1\t3\t1,2\t0.5"
  dic <- write_export(temp_dir(), rows)
  expect_warning(expect_message(x <- read_seerstat(dic), "3 values"),
                 "Age-Adjusted Rate \\(1,2\\)")
  expect_equal(x[[3]][1:4], c(48.1, NA, NA, d$rate[4]))
  fl <- jp_settings(x)$flags
  expect_equal(fl$row, c(1, 2, 2))
  expect_equal(fl$flag, c("#", "~", "^"))
})

test_that("numbers are parsed without guessing at commas", {
  s <- jp_statistic(c("1,234.5", "12,34", "1e3", "45%", "-2", ".5", NA,
                      "<5", "1,234,567", "7 *"))
  expect_equal(s$value, c(1234.5, NA, 1000, 45, -2, 0.5, NA, NA, 1234567, 7))
  expect_equal(which(s$flagged), 10L)
})

test_that("gzip, encodings and line ends do not matter", {
  d <- swap(rate_table())
  f <- c(ini("1=M\u00e4nner", "2=Frauen", head = "Format=Sex"),
         ini(paste0(1:12, "=", 2000:2011),
             head = "Format=Year of diagnosis - 2000-2011"))
  folder <- temp_dir()
  dic <- write_export(folder, as_rows(d), formats = f)
  utf8 <- read_seerstat(dic)
  expect_equal(levels(utf8$Sex)[1], "M\u00e4nner")

  bytes <- readBin(dic, "raw", file.size(dic))
  text <- rawToChar(bytes)
  Encoding(text) <- "UTF-8"
  as_file <- function(raw) writeBin(raw, dic)
  as_file(charToRaw(iconv(text, "UTF-8", "latin1")))
  expect_equal(read_seerstat(dic), utf8)
  expect_error(read_seerstat(dic, encoding = "UTF-8"), "encoding")
  as_file(c(as.raw(c(0xef, 0xbb, 0xbf)), bytes))
  expect_equal(read_seerstat(dic), utf8)
  as_file(c(as.raw(c(0xff, 0xfe)),
            iconv(text, "UTF-8", "UTF-16LE", toRaw = TRUE)[[1]]))
  expect_equal(read_seerstat(dic), utf8)

  for (eol in c("\n", "\r")) {
    dic <- write_export(folder, as_rows(d), formats = f, eol = eol)
    expect_equal(read_seerstat(dic), utf8)
  }

  # Compressed, found by the name of the dictionary.
  unlink(file.path(folder, "rates.txt"))
  con <- gzfile(file.path(folder, "rates.gz"), "wb")
  writeLines(as_rows(d), con)
  close(con)
  expect_equal(read_seerstat(dic), utf8)
})

test_that("the data file is looked for only beside the dictionary", {
  d <- swap(rate_table())
  folder <- temp_dir()
  inner <- file.path(folder, "inner")
  dir.create(inner)
  # The dictionary names a file that exists somewhere else.
  outside <- file.path(folder, "elsewhere.txt")
  writeLines(as_rows(d), outside)
  dic <- write_export(inner, as_rows(d), data_name = "other.txt")
  lines <- readLines(dic)
  for (stored in c(outside, "../elsewhere.txt", "..\\elsewhere.txt", "..",
                   "")) {
    lines[2] <- paste0("Output filename=", stored)
    writeLines(lines, dic)
    expect_error(read_seerstat(dic), "No data file found")
  }
  expect_equal(nrow(read_seerstat(dic, data_file = outside)), 24)
  expect_error(read_seerstat(dic, data_file = file.path(folder, "none")),
               "File not found")
})

test_that("text in the files is never evaluated", {
  evil <- "`; stop('evaluated'); `"
  dic <- write_export(
    temp_dir(), as_rows(swap(rate_table())),
    variables = c(paste0("Var1Name=", evil), "Var1Dimension=Row",
                  "Var2Name=Year of diagnosis", "Var2Dimension=Row",
                  "Var3Name=Crude Rate", "Var4Name=Standard Error"),
    session = "Maximum joinpoints=stop('evaluated')",
    formats = ini("1=$(stop())", "2=\"`stop()`\"",
                  head = paste0("Format=", evil))
  )
  expect_warning(x <- read_seerstat(dic), "value not understood")
  expect_equal(names(x)[1], evil)
  fit <- jp_run(x, kmax = 0, ci_method = "parametric")
  expect_equal(as.character(fit$cohorts[[1]]), c("$(stop())", "`stop()`"))
})

test_that("joinpoint settings become arguments", {
  dic <- write_export(temp_dir(), as_rows(swap(rate_table())), session = c(
    "Model=ln", "Data shift=0.5", "Minimum joinpoints=0",
    "Maximum joinpoints=2", "Method=Hudsons", "Min obs end=3",
    "Min obs between=4", "Num obs between=1", "Autocorr errors=0.3",
    "Model selection method=permutation test",
    "Permutations significance level=0.01", "Num permutations=999",
    "Early stopping=fixed", "CI method=parametric",
    "Number of resamples=500", "Het error=constant variance",
    "Joinpoint alpha level=0.02", "APC alpha level=0.03",
    "AAPC alpha level=0.04", "Jump CR alpha level=0.06",
    "Random number generator seed=11", "Empirical quantile seed=12",
    "Empirical quantile seed type=varying", "MADWD=true",
    "MADWD psi value=1.5", "Pairwise=none", "Jump model=true",
    "Jump location=2005"
  ))
  expect_silent(x <- read_seerstat(dic))
  s <- jp_settings(x)
  a <- s$arguments
  expect_equal(a[c("log", "shift", "kmin", "kmax", "continuous", "method",
                   "ci_method", "autocorrelation", "variance", "jump")],
               list(log = TRUE, shift = 0.5, kmin = 0, kmax = 2,
                    continuous = TRUE, method = "permutation",
                    ci_method = "parametric", autocorrelation = 0.3,
                    variance = "constant", jump = 2005))
  expect_null(a$se)
  expect_equal(s$control, list(
    min_obs_end = 3, min_obs_between = 4, n_grid = 1, alpha = 0.01,
    n_perm = 999, perm_seed = 11, n_resample = 500, eq_seed = 12,
    seed_mode = "vary", alpha_joinpoint = 0.02,
    alpha_apc = 0.03, alpha_aapc = 0.04, alpha_jump = 0.06, madwd = 1.5
  ))
  out <- paste(capture.output(print(s)), collapse = "\n")
  expect_match(out, "kmax = 2", fixed = TRUE)
  expect_match(out, "Made-up data", fixed = TRUE)
})

test_that("settings that cannot be applied are reported", {
  dic <- write_export(temp_dir(), as_rows(swap(rate_table())), session = c(
    "Maximum joinpoints=two", "Num permutations=-5", "Pairwise=true",
    "CI method=unlisted", "Num cores=4", "Brand new option=7",
    "Jump location=2005", "Comparability ratio=true"
  ), export = c("Field delimiter=tab", "Zip level=9"))
  lines <- readLines(dic)
  writeLines(c(lines, "[Extra section]", "a=1", "[Session Options]",
               "stray text"), dic)
  expect_warning(expect_message(x <- read_seerstat(dic), "Brand new option"),
                 "Maximum joinpoints = two")
  u <- jp_settings(x)$unused
  expect_setequal(u$setting, c(
    "Maximum joinpoints", "n_perm", "Pairwise", "CI method", "Num cores",
    "Brand new option", "Comparability ratio", "Zip level",
    "[Extra section]", "[Session Options]"
  ))
  expect_true(all(u$alters[u$setting %in% c(
    "Maximum joinpoints", "n_perm", "Pairwise", "CI method",
    "Comparability ratio")]))
  expect_false(any(u$alters[u$setting %in% c("Num cores", "Zip level")]))
  expect_null(jp_settings(x)$arguments$kmax)
  expect_null(jp_settings(x)$arguments$ci_method)
  expect_null(jp_settings(x)$arguments$jump)
})

test_that("a comparability ratio is applied only when switched on", {
  rows <- as_rows(swap(rate_table()))
  cr <- c("Jump location=2005", "Comparability ratio value=0.97",
          "CR variance=0.0001")
  dic <- write_export(temp_dir(), rows,
                      session = c(cr, "Comparability ratio=true"))
  a <- jp_settings(read_seerstat(dic))$arguments
  expect_equal(a[c("jump", "comparability_ratio", "cr_variance")],
               list(jump = 2005, comparability_ratio = 0.97,
                    cr_variance = 1e-4))
  dic <- write_export(temp_dir(), rows,
                      session = c(cr, "Comparability ratio=false"))
  expect_message(x <- read_seerstat(dic), "no jump")
  expect_null(jp_settings(x)$arguments$jump)
})

test_that("columns without a recognized role are given in the call", {
  d <- rate_table()
  dic <- write_export(
    temp_dir(), as_rows(d[c("sex", "year", "rate", "se")]), formats = "",
    variables = c("Var1Name=Group", "Var1Dimension=Row", "Var2Name=Period",
                  "Var2Dimension=Row", "Var3Name=Index", "Var4Name=Spread",
                  "Var3Kind=dependent")
  )
  expect_message(x <- read_seerstat(dic), "Var3Kind = dependent: unknown")
  expect_equal(jp_settings(x)$arguments$x, "Period")
  expect_error(jp_run(x), "dependent variable")
  fit <- jp_run(x, y = "Index", se = "Spread", type = "other", kmax = 0,
                ci_method = "parametric")
  expect_equal(nrow(fit$cohorts), 2)
  expect_equal(fit$settings$variance, "se")
})

test_that("age specific counts are age adjusted before the fit", {
  d <- expand.grid(age = 0:2, year = 2000:2011, sex = 1:2)
  d$count <- 20 + 10 * d$age + (d$year * 7) %% 5
  d$pop <- 1e5 - 1e4 * d$age
  d$std <- c(5, 3, 2)[d$age + 1]
  dic <- write_export(
    temp_dir(), as_rows(d[c("sex", "year", "age", "count", "pop", "std")]),
    variables = c("Var1Name=Sex", "Var1Dimension=Row",
                  "Var2Name=Year of diagnosis", "Var2Dimension=Row",
                  "Var3Name=Age recode", "Var3Dimension=Row",
                  "Var4Name=Count", "Var5Name=Population",
                  "Var6Name=Standard Population"),
    formats = ini("0=00-04 years", "1=05-09 years", "2=10+ years",
                  head = "Format=Age recode")
  )
  x <- read_seerstat(dic)
  expect_equal(jp_settings(x)$adjust,
               list(count = "Count", population = "Population",
                    age = "Age recode", standard = "Standard Population"))
  fit <- jp_run(x, kmax = 0, ci_method = "parametric")
  names(d)[names(d) == "sex"] <- "Sex"
  adj <- age_adjust(d, year, count, pop, age, std, by = "Sex")
  direct <- joinpoint(adj, year, rate, by = "Sex", se = se, kmax = 0,
                      ci_method = "parametric")
  expect_equal(apc(fit)$estimate, apc(direct)$estimate)
})

test_that("labels that differ only in indentation stay apart", {
  f <- c(ini("1=Lung", "2=\"  Other\"", "3=Breast", "4=\"    Other\"",
             head = "Format=Site"))
  dic <- write_export(temp_dir(), paste(1:4, 2000, 5, sep = "\t"),
                      variables = c("Var1Name=Site", "Var1Dimension=Row",
                                    "Var2Name=Year", "Var2Dimension=Row",
                                    "Var3Name=Crude Rate"), formats = f)
  x <- read_seerstat(dic)
  expect_equal(levels(x$Site), c("Lung", "Other (2)", "Breast", "Other (4)"))
})

test_that("codes without a label are kept with a warning", {
  d <- swap(rate_table())
  d$sex[d$sex == 2] <- 9
  dic <- write_export(temp_dir(), as_rows(d))
  expect_warning(x <- read_seerstat(dic), "without a label")
  expect_setequal(unique(as.character(x$Sex)), c("Male", "9"))
})

test_that("malformed files give clear errors", {
  folder <- temp_dir()
  d <- as_rows(swap(rate_table()))
  bad <- d
  bad[3] <- "1\t3\t5"
  expect_error(read_seerstat(write_export(folder, bad)),
               "Line 3 .* has 3 fields.* 4 variables")
  bad[3] <- "1\t3\t\"5\t1"
  expect_error(read_seerstat(write_export(folder, bad)), "Line 3 .*quoted")
  comma <- c("Field delimiter=comma", "Column Variables as Stats=false")
  expect_error(read_seerstat(write_export(folder, "1,1,1,234,0.5", comma)),
               "Thousand Separators")
  expect_error(
    read_seerstat(write_export(folder, "1,1,1,234,0.5", c(
      comma[1], "Column Variables as Stats=true"))), "as Stats"
  )
  expect_error(read_seerstat(write_export(folder, "")), "is empty")
  expect_error(read_seerstat(write_export(folder, d, "Field delimiter=ab")),
               "Unknown field delimiter")
  expect_error(read_seerstat(write_export(folder, d, variables = c(
    "Var1Name=a", "Var3Name=b"))), "without gaps")
  expect_error(read_seerstat(file.path(folder, "rates.txt")),
               "not a SEER\\*Stat dictionary")

  f <- file.path(folder, "x.dic")
  writeLines(c("[Life Page Variables]", "Var1Name=Page type"), f)
  expect_error(read_seerstat(f), "survival session")
  writeBin(as.raw(c(65, 0, 1, 2)), f)
  expect_error(read_seerstat(f), "not a text file")
  file.create(f)
  expect_error(read_seerstat(f), "empty")
  expect_error(read_seerstat(folder), "File not found")
  expect_error(read_seerstat(1), "character")
  expect_error(jp_settings(mtcars), "No joinpoint settings")
})

test_that("case listings are read but not set up for a fit", {
  dic <- write_export(temp_dir(), c("1\t2001\t34", "2\t2002\t51"),
                      variables = c("Var1Name=Sex", "Var1DisplayType=Formatted",
                                    "Var2Name=Year of diagnosis",
                                    "Var2DisplayType=Formatted",
                                    "Var3Name=Survival months",
                                    "Var3DisplayType=Formatted"))
  dic_lines <- sub("Type=Rate", "Type=Case Listing", readLines(dic))
  writeLines(dic_lines, dic)
  expect_message(x <- read_seerstat(dic), "case listing")
  expect_equal(x[[3]], c(34, 51))
  expect_error(suppressMessages(jp_run(x)), "independent variable")
})

test_that("delay adjusted rates are used on request", {
  d <- swap(rate_table())
  d$delay <- d$rate * 1.02
  d$delay_se <- 0.6
  run <- function(session = NULL) {
    read_seerstat(write_export(
      temp_dir(), as_rows(d), session = session,
      variables = c("Var1Name=Sex", "Var1Dimension=Row",
                    "Var2Name=Year of diagnosis - 2000-2011",
                    "Var2Dimension=Row", "Var3Name=Age-Adjusted Rate",
                    "Var4Name=Standard Error",
                    "Var5Name=Delay-Adjusted Rate",
                    "Var6Name=Delay-Adjusted Standard Error")
    ))
  }
  expect_message(x <- run(), "delay adjusted")
  expect_equal(jp_settings(x)$arguments$y, "Age-Adjusted Rate")
  a <- jp_settings(run("Delay type=delay"))$arguments
  expect_equal(a[c("y", "se")], list(
    y = "Delay-Adjusted Rate", se = "Delay-Adjusted Standard Error"))
  expect_equal(jp_settings(run("Delay type=non-delay"))$arguments$se,
               "Standard Error")
  expect_warning(run("Delay type=both"), "fit again")
})

test_that("the sample analysis of the NCI Joinpoint software is reproduced", {
  # Data: https://surveillance.cancer.gov/joinpoint/example.html, downloaded
  # because SEER data are not redistributed with the package. Published
  # results (version 5.3.0.0, weighted BIC, empirical quantile intervals):
  # https://surveillance.cancer.gov/joinpoint/Sample.Analysis.Graph.png
  skip_on_cran()
  folder <- temp_dir()
  files <- c("Sample.Dictionary.dic", "Sample.Data.txt")
  old <- options(timeout = 30)
  on.exit(options(old), add = TRUE)
  for (f in files) {
    ok <- tryCatch(
      utils::download.file(
        paste0("https://surveillance.cancer.gov/joinpoint/", f),
        file.path(folder, f), mode = "wb", quiet = TRUE
      ) == 0, error = function(e) FALSE, warning = function(w) FALSE
    )
    skip_if_not(ok, "The NCI sample files cannot be downloaded")
  }
  expect_silent(x <- read_seerstat(file.path(folder, files[1L])))
  # The published analysis uses 5001 resamples; 500 give the same
  # significance.
  fit <- jp_run(x, kmax = 4, n_resample = 500, eq_seed = 10000)
  a <- apc(fit)
  a <- a[a$final, ]
  sex <- trimws(as.character(a$Sex))
  expect_equal(c(table(sex)) - 1,
               c(Female = 1, Male = 1, "Male and female" = 1))
  a <- a[sex == "Male and female", ]
  expect_equal(a$start, c(2000, 2012))
  expect_equal(a$end, c(2012, 2021))
  expect_equal(round(a$estimate, 2), c(-2.79, -1.44))
  expect_equal(a$lower > 0 | a$upper < 0, c(TRUE, FALSE))
  # The same with the preset; the seed is that of the preset.
  p <- jp_run(x, kmax = 4, n_resample = 500, preset = "nci")
  expect_equal(p$settings$control$eq_support, "kim2022")
  b <- apc(p)
  b <- b[b$final & trimws(as.character(b$Sex)) == "Male and female", ]
  expect_equal(b[c("start", "end")], a[c("start", "end")])
  expect_equal(round(b$estimate, 2), c(-2.79, -1.44))
  expect_equal(b$lower > 0 | b$upper < 0, c(TRUE, FALSE))
})

# One series of 8 years with the given statistics as columns.
write_statistics <- function(d, ..., env = parent.frame()) {
  write_export(temp_dir(env), as_rows(cbind(1:8, d)), variables = c(
    "Var1Name=Year of diagnosis", "Var1Dimension=Row",
    paste0("Var", seq_along(d) + 1L, "Name=", names(d))
  ), formats = ini(paste0(1:8, "=", 2001:2008),
                   head = "Format=Year of diagnosis"), session = c(...))
}
statistics <- function() {
  data.frame(Count = c(0, 11:17), Population = 1000,
             `Crude Rate` = c(0, 11:17), `Crude Rate Standard Error` = 1:8,
             `Age-Adjusted Rate` = 21:28,
             `Age-Adjusted Rate Standard Error` = 8:1,
             Percent = 31:38, `Percent Standard Error` = 0.1 * 1:8,
             check.names = FALSE)
}
args_of <- function(d, ...) {
  jp_settings(suppressMessages(read_seerstat(write_statistics(d, ...))))$arguments
}

test_that("given and calculated rates have the unit of the file", {
  # write_export() announces rates per 100000; the first value counts.
  per <- function(d, ...) {
    dic <- write_statistics(d, ...)
    lines <- sub("PER=100000", "Per=1000", readLines(dic), ignore.case = TRUE)
    writeLines(lines, dic)
    suppressMessages(read_seerstat(dic))
  }
  run <- function(x, ...) jp_run(x, kmax = 0, ci_method = "parametric", ...)
  d <- statistics()[1:3]
  # A zero count becomes half an event: 0.5 per 1000.
  given <- run(per(d, "Het error=Poisson rate"))
  calculated <- run(per(d[1:2], "Het error=Poisson rate"))
  expect_equal(as.data.frame(given)$observed, c(0.5, 11:17))
  expect_equal(apc(given)$estimate, apc(calculated)$estimate)
  direct <- joinpoint(cbind(x = 2001:2008, d), x, count = Count,
                      population = Population, rate_per = 1000, kmax = 0,
                      type = "crude_rate", variance = "poisson",
                      ci_method = "parametric")
  expect_equal(apc(given)$estimate, apc(direct)$estimate)
  # The unit also holds for a likelihood fit to the counts and for the exact
  # limits of the observed values.
  d$Count[1L] <- d[1L, 3L] <- 10
  x <- per(d)
  expect_equal(run(x, family = "poisson")$settings$rate_per, 1000)
  expect_equal(run(x, rate_per = 10)$settings$rate_per, 10)
  expect_warning(x <- read_seerstat(write_statistics(d, "Rates per N=0")),
                 "must be positive")
  expect_equal(jp_settings(x)$arguments$rate_per, NULL)
})

test_that("a rate gets its own standard error or none", {
  d <- statistics()
  type <- function(v) paste0("Dependent variable type=", v)
  expect_equal(args_of(d)[c("y", "se")],
               list(y = "Age-Adjusted Rate",
                    se = "Age-Adjusted Rate Standard Error"))
  expect_equal(args_of(d, type("crude rate"))[c("y", "type", "se")],
               list(y = "Crude Rate", type = "crude_rate",
                    se = "Crude Rate Standard Error"))
  expect_equal(args_of(d, type("percent"))[c("y", "type", "se")],
               list(y = "Percent", type = "percent",
                    se = "Percent Standard Error"))
  a <- args_of(d, type("count"))
  expect_equal(a[c("y", "type")], list(y = "Count", type = "count"))
  expect_null(a$se)
  # Constant and Poisson variance use no standard errors.
  expect_null(args_of(d, "Het error=constant variance")$se)
  a <- args_of(d, type("crude rate"), "Het error=Poisson rate")
  expect_equal(a[c("variance", "count")],
               list(variance = "poisson", count = "Count"))
  expect_null(a$se)
  # Rates calculated from the counts have calculated standard errors.
  a <- args_of(d, type("crude rate"), "Run type=calculated")
  expect_null(a$y)
  expect_null(a$se)

  # The order of the columns and the words of their names do not matter.
  e <- d[c(6, 5, 3, 4)]
  names(e)[1] <- "Standard Error of Age-Adjusted Rate"
  expect_equal(args_of(e)$se, "Standard Error of Age-Adjusted Rate")

  # Only the standard error of another statistic: none, with a message.
  e <- d[c("Crude Rate", "Crude Rate Standard Error", "Age-Adjusted Rate")]
  expect_message(x <- read_seerstat(write_statistics(e)),
                 "No standard error is used.*Crude Rate Standard Error")
  expect_null(jp_settings(x)$arguments$se)
  expect_warning(x <- read_seerstat(write_statistics(
    e, "Het error=standard error")), "no column holds the standard errors")
  expect_null(jp_settings(x)$arguments$se)
  # A column named by its position is used as given.
  a <- args_of(e, "Het error=standard error", "Het error variable location=3")
  expect_equal(a$se, "Crude Rate Standard Error")
})

test_that("a plain standard error belongs to the only rate it can mean", {
  d <- statistics()
  plain <- function(keep) {
    e <- d[keep]
    e[["Standard Error"]] <- 2
    e
  }
  for (y in c("Crude Rate", "Age-Adjusted Rate", "Percent")) {
    expect_equal(args_of(plain(c("Count", y)))$se, "Standard Error")
  }
  # The crude rate has its own, so the other column is that of the rest.
  e <- plain(c("Crude Rate", "Crude Rate Standard Error", "Age-Adjusted Rate"))
  expect_equal(args_of(e)$se, "Standard Error")
  expect_equal(args_of(e, "Dependent variable type=crude rate")$se,
               "Crude Rate Standard Error")
  e <- plain(c("Crude Rate", "Age-Adjusted Rate"))
  expect_message(x <- read_seerstat(write_statistics(e)), "No standard error")
  expect_null(jp_settings(x)$arguments$se)
})

test_that("delay adjusted rates have standard errors of their own", {
  d <- data.frame(`Age-Adjusted Rate` = 21:28, `Standard Error` = 1:8,
                  `Delay-Adjusted Rate` = 31:38,
                  `Delay-Adjusted Rate Standard Error` = 8:1,
                  check.names = FALSE)
  se <- function(d, ...) args_of(d, ...)[c("y", "se")]
  expect_equal(se(d), list(y = "Age-Adjusted Rate", se = "Standard Error"))
  expect_equal(se(d, "Delay type=delay"),
               list(y = "Delay-Adjusted Rate",
                    se = "Delay-Adjusted Rate Standard Error"))
  names(d)[4] <- "Standard Error (Delay)"
  expect_equal(se(d)$se, "Standard Error")
  expect_equal(se(d, "Delay type=delay")$se, "Standard Error (Delay)")
  # The delay adjusted rate comes first and has the type asked for.
  expect_equal(se(d[c(3, 4, 1, 2)], "Dependent variable type=ageadjustedrate"),
               list(y = "Age-Adjusted Rate", se = "Standard Error"))
  expect_equal(se(d[3:4])$se, "Standard Error (Delay)")
  expect_null(args_of(d[1:3])$se)
})

test_that("a requested type that the file does not have is reported", {
  d <- statistics()["Percent"]
  expect_warning(x <- read_seerstat(write_statistics(
    d, "Dependent variable type=proportion")), "no such column")
  expect_equal(jp_settings(x)$arguments$type, "percent")
  names(d) <- "Rate"
  expect_equal(args_of(d, "Dependent variable type=crude rate")$type,
               "crude_rate")
})

test_that("a new response has its own type and no variance of the old one", {
  x <- suppressMessages(read_seerstat(write_statistics(
    statistics(), "Dependent variable type=crude rate",
    "Het error=Poisson rate")))
  expect_message(f <- jp_run(x, y = "Age-Adjusted Rate", kmax = 0,
                             ci_method = "parametric"), "Poisson variance")
  expect_equal(f$settings$type, "rate")
  expect_equal(f$settings$variance, "constant")
})

test_that("UTF-16 can be named as the encoding", {
  dic <- write_export(temp_dir(), as_rows(swap(rate_table())))
  plain <- read_seerstat(dic)
  files <- c(dic, file.path(dirname(dic), "rates.txt"))
  text <- lapply(files, function(p) rawToChar(readBin(p, "raw", file.size(p))))
  for (enc in c("UTF-16LE", "UTF-16BE")) {
    mark <- as.raw(if (enc == "UTF-16LE") c(0xff, 0xfe) else c(0xfe, 0xff))
    for (bom in list(mark, raw(0))) {
      for (i in 1:2) {
        writeBin(c(bom, iconv(text[[i]], "UTF-8", enc, toRaw = TRUE)[[1L]]),
                 files[i])
      }
      expect_equal(read_seerstat(dic, encoding = enc), plain)
      if (length(bom)) expect_equal(read_seerstat(dic), plain)
    }
  }
})
