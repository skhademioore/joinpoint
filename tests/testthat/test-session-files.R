# Synthetic session files, written with the layout read_jps() expects.
int <- function(x, size = 4L) {
  writeBin(as.integer(x), raw(), size = size, endian = "little")
}
text <- function(x) {
  b <- charToRaw(x)
  c(int(length(b) + 1L), b, as.raw(0))
}

# Usual values of the numeric settings, by position from 0.
usual <- function(...) {
  v <- numeric(75)
  at <- function(i, x) v[i + 1L] <<- x
  at(c(4:6, 9), c(2, 2, 2, 1))
  at(c(2, 15, 17, 26, 33, 44), c(2, 2, 6, 4, 3, 2))
  at(12:14, c(0.05, 4499, 7160))
  at(c(22:24, 47, 48), 0.05)
  at(c(28:30, 38, 60, 71, 72), -1)
  at(c(34, 37, 40, 49, 51), c(1e5, 5001, 10, 4499, 10000))
  at(c(41, 50, 65), 1)
  at(73, 11)
  new <- c(...)
  at(as.integer(names(new)), unname(new))
  v
}

variable <- function(name, column, format = NULL) {
  c(text(name), int(column, 2L),
    if (is.null(format)) as.raw(0) else c(as.raw(1), charToRaw("I"),
                                          text(format)))
}

session_bytes <- function(numbers = usual(), path = "C:\\Data\\Rates.txt",
                          version = "5.300", note = "", vcov = "",
                          names = c("Rate", "Standard Error", "", "", "", ""),
                          vars = NULL, by = 1L,
                          columns = c(2, 3, 4, 0, 0, 0, 0, 3, 0, 0, 0, 0),
                          last = integer(), full = 1L, cohorts = c(1, 1)) {
  if (is.null(vars)) {
    vars <- list(
      variable("Sex", 1, "1=Male\n2=Female\n"),
      variable("Year", 2, paste0(1:12, "=", 2000:2011, "\n", collapse = "")),
      variable("Rate", 3), variable("Standard Error", 4)
    )
  }
  strings <- c(path, "V5.3.0.0", version, note, "", vcov, "", "Annual", names,
               "", "")
  c(text("JoinPointSession"), int(length(numbers), 2L),
    writeBin(as.double(numbers), raw(), endian = "little"),
    int(length(strings), 2L), unlist(lapply(strings, text)),
    int(length(vars), 2L), unlist(vars),
    int(length(by), 2L), int(by), int(length(columns), 2L), int(columns),
    int(full, 2L), int(length(last)), int(last), raw(14),
    int(length(cohorts)), as.raw(cohorts), raw(25))
}

write_session <- function(folder, ..., data = TRUE) {
  f <- file.path(folder, "session.jps")
  writeBin(session_bytes(...), f)
  if (data) {
    d <- session_data()
    writeLines(paste(d$sex, d$year, d$rate, d$se, sep = "\t"),
               file.path(folder, "rates.txt"))
  }
  f
}
session_data <- function() {
  d <- expand.grid(year = 1:12, sex = 1:2)
  d$rate <- round(50 * exp(-0.03 * d$year + 0.01 * cos(3 * d$year)), 3)
  d$se <- 0.5
  d
}

test_that("a session is read with its data and can be run", {
  f <- write_session(temp_dir(), usual("4" = 1, "24" = 0.1))
  expect_message(expect_no_warning(s <- read_jps(f)), "likely but not certain")
  expect_s3_class(s, "jp_settings")
  expect_equal(s$data$Year, rep(2000:2011, 2))
  expect_equal(levels(s$data$Sex), c("Male", "Female"))
  expect_equal(s$arguments[c("x", "by", "y", "se", "type", "variance", "log",
                             "kmin", "kmax", "method", "interval")],
               list(x = "Year", by = "Sex", y = "Rate", se = "Standard Error",
                    type = "rate", variance = "se", log = TRUE, kmin = 0,
                    kmax = 1, method = "wbic", interval = "Annual"))
  expect_equal(s$control$alpha_aapc, 0.1)
  expect_equal(nrow(s$unused), 0)
  expect_setequal(unique(s$settings$status), c("confirmed", "inferred"))

  fit <- jp_run(s, ci_method = "parametric")
  d <- s$data
  direct <- joinpoint(d, Year, Rate, by = "Sex", se = "Standard Error",
                      kmax = 1, ci_method = "parametric",
                      control = jp_control(alpha_aapc = 0.1))
  expect_equal(aapc(fit)$estimate, aapc(direct)$estimate)
  expect_equal(aapc(fit)$lower, aapc(direct)$lower)
  expect_output(print(s), "V5.3.0.0")
})

test_that("inferred settings are named in the message", {
  f <- write_session(temp_dir(), usual("17" = 0, "45" = 0.2), last = c(5, 10))
  msg <- paste(capture_messages(s <- read_jps(f)), collapse = "")
  for (p in c("method = permutation", "autocorrelation = 0.2",
              "aapc_last = 5, 10", "variance = se")) {
    expect_match(msg, p, fixed = TRUE)
  }
  expect_equal(s$control$aapc_last, c(5, 10))
  expect_equal(s$arguments$autocorrelation, 0.2)
})

test_that("unknown settings are listed in a warning and not used", {
  f <- write_session(temp_dir(), c(usual("18" = 1, "17" = 5, "2" = 9), 3))
  expect_warning(s <- suppressMessages(read_jps(f)), "position 18 = 1")
  expect_setequal(s$settings$setting[s$settings$status == "unknown"],
                  c("position 18", "position 75", "method", "variance"))
  expect_true(all(s$unused$alters))
  expect_null(s$arguments$method)
  expect_null(s$arguments$variance)
})

test_that("settings of other functions and files are reported", {
  f <- write_session(temp_dir(), usual("41" = 3, "70" = 2),
                     vcov = "D:\\x\\cov.txt", cohorts = c(1, 0),
                     version = "7.100")
  expect_warning(expect_message(s <- read_jps(f), "jp_cluster"), "`exclude`")
  expect_setequal(s$unused$setting, c(
    "maximum number of clusters", "number of excluded values",
    "covariance matrix", "version",
    "custom AAPC ranges, excluded points or cohorts"
  ))
  expect_equal(s$unused$value[s$unused$setting == "covariance matrix"],
               "cov.txt")
})

test_that("invalid values of a session are not passed on", {
  f <- write_session(temp_dir(), usual("4" = -2, "13" = 0.5, "34" = 0,
                                       "9" = 7))
  expect_warning(s <- suppressMessages(read_jps(f)), "not a valid value")
  expect_setequal(s$unused$setting, c("kmax", "n_perm", "rate_per", "log"))
  expect_null(s$control$n_perm)
})

test_that("a jump between two years is placed after the year before it", {
  jump <- c("27" = 1, "28" = 2005.5)
  f <- write_session(temp_dir(), usual(jump, "4" = 0))
  s <- suppressMessages(read_jps(f))
  expect_equal(s$arguments$jump, 2005.5)
  fit <- jp_run(s, ci_method = "parametric")
  expect_equal(fit$settings$jump, 2005)

  f <- write_session(temp_dir(), usual("27" = 2, "28" = 2005.5, "29" = 0.97,
                                       "30" = 1e-5))
  s <- suppressMessages(read_jps(f))
  expect_equal(s$arguments[c("comparability_ratio", "cr_variance")],
               list(comparability_ratio = 0.97, cr_variance = 1e-5))
  f <- write_session(temp_dir(), usual("27" = 6, "28" = 2005.5, "29" = 0.97,
                                       "30" = 1e-5))
  expect_warning(s <- suppressMessages(read_jps(f)), "second fit")
  expect_null(s$arguments$comparability_ratio)
  f <- write_session(temp_dir(), usual("27" = 1))
  expect_warning(suppressMessages(read_jps(f)), "jump or comparability")
})

test_that("points outside the included range are excluded", {
  f <- write_session(temp_dir(), usual("74" = 1, "73" = 9))
  expect_message(s <- read_jps(f), "2001 to 2009")
  expect_equal(s$arguments$exclude, c(2000, 2010, 2011))
})

test_that("rates are calculated from counts by age", {
  d <- expand.grid(age = 0:1, year = 1:12, sex = 1:2)
  d$count <- 20 + 10 * d$age + (d$year * 7) %% 5
  d$pop <- 1e5
  d$std <- c(6, 4)[d$age + 1]
  folder <- temp_dir()
  writeLines(paste(d$sex, d$year, d$age, d$count, d$pop, d$std, sep = ";"),
             file.path(folder, "RATES.TXT"))
  vars <- list(variable("Sex", 1, "1=Male\n2=Female\n"),
               variable("Year", 2, paste0(1:12, "=", 2000:2011, "\n",
                                          collapse = "")),
               variable("Age", 3, "0=0-49\n1=50+\n"), variable("Count", 4),
               variable("Population", 5), variable("Standard", 6))
  names <- c("", "", "Count", "Population", "Age", "Standard")
  f <- write_session(folder, usual("0" = 3, "25" = 1), data = FALSE,
                     vars = vars, names = names,
                     columns = c(2, 5, 0, 5, 6, 4, 3, 0, 0, 0, 0, 0))
  s <- suppressMessages(read_jps(f))
  expect_equal(s$adjust, list(count = "Count", population = "Population",
                              age = "Age", standard = "Standard"))
  fit <- jp_run(s, kmax = 0, ci_method = "parametric")
  adj <- age_adjust(d, year, count, pop, age, std, by = "sex")
  direct <- joinpoint(adj, year, rate, by = "sex", se = se, kmax = 0,
                      ci_method = "parametric")
  expect_equal(aapc(fit)$estimate, aapc(direct)$estimate)

  # Without age groups the crude rate is calculated.
  names[5:6] <- ""
  f <- write_session(folder, usual("0" = 3, "25" = 1, "26" = 1), data = FALSE,
                     vars = vars, names = names,
                     columns = c(2, 5, 0, 5, 0, 4, 0, 0, 0, 0, 0, 0))
  s <- suppressMessages(read_jps(f))
  expect_equal(s$arguments$type, "crude_rate")
  expect_equal(s$arguments$count, "Count")
})

test_that("the settings are returned without the data file", {
  folder <- temp_dir()
  # The stored path exists, but only its file name is used.
  outside <- file.path(folder, "other.txt")
  d <- session_data()
  writeLines(paste(d$sex, d$year, d$rate, d$se, sep = "\t"), outside)
  inner <- file.path(folder, "inner")
  dir.create(inner)
  f <- write_session(inner, path = outside, data = FALSE)
  expect_message(s <- read_jps(f), "only the settings")
  expect_null(s$data)
  expect_error(jp_run(s), "`data` must be a data frame")
  s2 <- suppressMessages(read_jps(f, data_file = outside))
  a <- jp_run(s, data = s2$data, kmax = 0, ci_method = "parametric")
  b <- jp_run(s2, kmax = 0, ci_method = "parametric")
  expect_equal(aapc(a)$estimate, aapc(b)$estimate)
  expect_error(suppressMessages(read_jps(f, data_file = "missing.txt")),
               "File not found")

  f <- write_session(folder, usual("64" = 1))
  expect_warning(s <- suppressMessages(read_jps(f)), "decimal separator")
  expect_null(s$data)
})

test_that("column positions that do not fit the names are reported", {
  f <- write_session(temp_dir(), columns = c(2, 4, 4, 0, 0, 0, 0))
  expect_warning(s <- suppressMessages(read_jps(f)), "the name is used")
  expect_equal(s$arguments$y, "Rate")
  f <- write_session(temp_dir(), names = c("Gone", "", "", "", "", ""))
  expect_warning(s <- suppressMessages(read_jps(f)), "not among")
  expect_error(suppressMessages(jp_run(s)), "dependent variable")
})

test_that("damaged, foreign and older files are refused", {
  folder <- temp_dir()
  f <- file.path(folder, "x.jps")
  put <- function(b) writeBin(b, f)
  ok <- session_bytes()
  put(charToRaw("[System]\nOutput filename=x"))
  expect_error(read_jps(f), "not a session file")
  put(raw())
  expect_error(read_jps(f), "not a session file")
  put(session_bytes(numbers = numeric(60)))
  expect_error(read_jps(f), "newer version")
  put(session_bytes(numbers = usual("12" = NaN)))
  expect_error(read_jps(f), "invalid numbers")
  put(session_bytes(by = 9L))
  expect_error(read_jps(f), "invalid columns")
  expect_error(read_jps(folder), "File not found")
  expect_error(read_jps(NA), "character")

  # A length that is negative or beyond the end of the file.
  start <- 21L + 2L + 75L * 8L + 2L
  for (n in c(-1L, .Machine$integer.max, 1e6L)) {
    b <- ok
    b[start + 1:4] <- int(n)
    put(b)
    expect_error(read_jps(f), "cannot be read as a Joinpoint session")
  }
})

test_that("no truncated or altered file causes an internal error", {
  skip_on_cran()
  f <- file.path(temp_dir(), "x.jps")
  ok <- session_bytes()
  outcome <- function(b) {
    writeBin(b, f)
    tryCatch({
      suppressWarnings(suppressMessages(read_jps(f)))
      "read"
    }, error = function(e) {
      # Errors of the reader carry no call.
      if (is.null(conditionCall(e))) "refused" else conditionMessage(e)
    })
  }
  body <- length(ok) - 29L - 20L
  cut <- vapply(seq(1, body, by = 7), function(n) outcome(ok[seq_len(n)]), "")
  expect_setequal(cut, "refused")
  tail <- vapply(body:length(ok), function(n) outcome(ok[seq_len(n)]), "")
  expect_true(all(tail %in% c("read", "refused")))
  set.seed(1)
  altered <- vapply(1:300, function(i) {
    b <- ok
    at <- sample(length(b), 4)
    b[at] <- as.raw(sample(0:255, 4, replace = TRUE))
    outcome(b)
  }, "")
  expect_equal(setdiff(altered, c("read", "refused")), character())
})
