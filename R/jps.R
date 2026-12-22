# Reader of session files of the NCI Joinpoint software (.jps, import only).
# The format is binary, positional and not publicly documented. Everything
# read is checked against the size of the file, and each setting carries a
# status, so that nothing uncertain is used silently.

#' Read a session file of the NCI Joinpoint software
#'
#' Reads the settings of a saved session (`.jps`) and, when it can be found,
#' its data file, so that an analysis set up in the NCI Joinpoint software
#' can be repeated with [jp_run()]. Sessions can only be read, not written.
#'
#' The format of session files is not publicly documented, and it may change
#' between versions of the software. Check the settings against the session
#' before relying on the results. Each setting has a status:
#' \describe{
#'   \item{confirmed}{Used without comment.}
#'   \item{inferred}{Its meaning is likely but not certain. It is used, and
#'     a message names it.}
#'   \item{unknown}{Not used. A warning lists those that differ from their
#'     usual value, because the session may then ask for an analysis that is
#'     not reproduced.}
#' }
#' Excluded data points, a selection of cohorts, custom AAPC ranges and the
#' clustering of groups are not read; a warning says when the session seems
#' to have any. Settings of the pairwise comparison and of clustering
#' belong to [jp_compare()] and [jp_cluster()] and are only reported.
#'
#' @inheritSection read_seerstat Labels
#' @section Data file:
#' A session holds the full path of its data file. Only the file name is
#' used, and the file is looked for in the folder of the session (ignoring
#' case). Without it the settings are returned alone, with a message; give
#' `data_file`, or the data themselves to [jp_run()].
#'
#' @param file The session file (`.jps`).
#' @param data_file The data file, or `NULL` to look for it beside the
#'   session.
#' @param encoding Encoding of the data file, as in [read_seerstat()].
#' @return A list of class `jp_settings`, described in [jp_settings()], with
#'   two more elements: `data`, the data frame or `NULL`, and `settings`, a
#'   data frame of all settings with their value and status.
#' @references
#' National Cancer Institute. Joinpoint Help System.
#' <https://surveillance.cancer.gov/help/joinpoint/>
#' @seealso [jp_run()] to fit the model, [read_seerstat()] for dictionaries
#'   of SEER*Stat.
#' @export
#' @examples
#' # A small synthetic session with its data file
#' f <- system.file("extdata", "example.jps", package = "joinpoint")
#' session <- read_jps(f)
#' session
#' head(session$data)
#' subset(session$settings, status != "confirmed")
#'
#' # Repeat the analysis, here with parametric intervals
#' fit <- jp_run(session, ci_method = "parametric")
#' aapc(fit)
read_jps <- function(file, data_file = NULL, encoding = "auto") {
  path <- function(p) is.character(p) && length(p) == 1L && !is.na(p)
  if (!path(file) || !(is.null(data_file) || path(data_file)) ||
      !path(encoding)) {
    stop("`file`, `data_file` and `encoding` must be single character ",
         "strings.", call. = FALSE)
  }
  s <- jp_parse_session(file)
  log <- jp_setting_log()
  read <- jp_session_data(s, file, data_file, encoding)
  set <- jp_session_settings(s, read, log)
  out <- structure(list(
    source = basename(file), roles = set$roles, arguments = set$arguments,
    control = set$control, adjust = set$adjust, unused = log$get(),
    session = Filter(nzchar, list(
      Version = s$strings[2L], Note = s$strings[4L],
      "Data file" = jp_file_name(s$strings[1L])
    )),
    flags = read$flags, data = read$data, settings = set$table
  ), class = "jp_settings")
  used <- set$table[set$table$status == "inferred" & set$table$used, ]
  if (nrow(used)) {
    message("Settings whose meaning is likely but not certain (check them ",
            "against the session):\n",
            paste0("  ", used$setting, " = ", used$value, collapse = "\n"))
  }
  jp_report_unused(out$unused, file)
  out
}

# Reads the parts of a session file. Every length and count is checked
# against what is left of the file before it is used.
jp_parse_session <- function(file) {
  if (!file.exists(file) || dir.exists(file)) {
    stop("File not found: ", file, call. = FALSE)
  }
  name <- basename(file)
  size <- file.size(file)
  if (size > 5e7) {
    stop(name, " is too large for a session file.", call. = FALSE)
  }
  b <- readBin(file, "raw", size)
  at <- 0L
  fail <- function(...) {
    stop(name, " cannot be read as a Joinpoint session: ", ..., ". It may be ",
         "damaged, or written by a version with another format.",
         call. = FALSE)
  }
  take <- function(n) {
    if (n > length(b) - at) fail("it ends too early (byte ", length(b), ")")
    at <<- at + as.integer(n)
    b[seq.int(at - n + 1L, length.out = n)]
  }
  int <- function(size) {
    readBin(take(size), "integer", 1L, size = size, endian = "little")
  }
  count <- function(size, lo, hi, what) {
    n <- int(size)
    if (is.na(n) || n < lo || n > hi) fail("invalid ", what)
    n
  }
  # Zero terminated text after its length.
  text <- function() {
    r <- take(count(4L, 0L, length(b), "length of a text"))
    if (!length(r)) return("")
    zero <- which(r == as.raw(0))
    if (!identical(zero, length(r))) fail("invalid text")
    x <- rawToChar(r[-length(r)])
    if (validUTF8(x)) {
      Encoding(x) <- "UTF-8"
      x
    } else {
      iconv(x, "windows-1252", "UTF-8", sub = "?")
    }
  }
  mark <- c(as.raw(c(17, 0, 0, 0)), charToRaw("JoinPointSession"), as.raw(0))
  if (length(b) < length(mark) || !identical(b[seq_along(mark)], mark)) {
    stop(name, " is not a session file (.jps) of the NCI Joinpoint software.",
         call. = FALSE)
  }
  at <- length(mark)
  n <- count(2L, 1L, 1000L, "number of settings")
  if (n < 75L) {
    stop(name, " was written by a version of the software whose sessions ",
         "cannot be read (", n, " settings; at least 75 are expected). Open ",
         "and save it with a newer version.", call. = FALSE)
  }
  numbers <- readBin(take(8 * n), "double", n, size = 8L, endian = "little")
  if (!all(is.finite(numbers))) fail("invalid numbers")
  m <- count(2L, 14L, 1000L, "number of texts")
  strings <- vapply(seq_len(m), function(i) text(), "")
  p <- count(2L, 1L, 10000L, "number of variables")
  vars <- lapply(seq_len(p), function(i) {
    v <- list(name = text(), column = count(2L, 1L, 10000L, "column"),
              format = NULL)
    if (count(1L, 0L, 1L, "variable") == 1L) {
      take(1L)
      v$format <- text()
    }
    v
  })
  by <- vapply(seq_len(count(2L, 0L, p, "number of by-variables")),
               function(i) count(4L, 1L, 10000L, "column"), 1L)
  k <- count(2L, 7L, 1000L, "number of columns")
  columns <- vapply(seq_len(k), function(i) {
    count(4L, 0L, 10000L, "column")
  }, 1L)
  col <- vapply(vars, `[[`, 1L, "column")
  if (anyDuplicated(col) || !all(c(by, columns[1L]) %in% col)) {
    fail("invalid columns")
  }
  list(numbers = numbers, strings = strings, vars = vars[order(col)],
       by = by, columns = columns, rest = b[-seq_len(at)])
}

# Variables of the session in the form used for dictionaries.
jp_session_variables <- function(s) {
  col <- vapply(s$vars, `[[`, 1L, "column")
  label <- paste("Column", seq_len(max(col)))
  label[col] <- vapply(s$vars, `[[`, "", "name")
  name <- make.unique(label, sep = " ")
  table_var <- seq_along(label) %in% c(s$by, s$columns[c(1L, 7L)])
  formats <- list()
  for (v in s$vars) {
    if (is.null(v$format)) next
    l <- strsplit(v$format, "\r?\n")[[1L]]
    l <- l[grepl("=", l, fixed = TRUE)]
    formats[[name[v$column]]] <- list(
      codes = trimws(sub("=.*", "", l)),
      labels = jp_unquote(sub("^[^=]*=", "", l))
    )
  }
  vars <- data.frame(name = name, label = name, base = NA_character_,
                     dimension = ifelse(table_var, "Row", NA_character_),
                     displaytype = NA_character_, type = NA_character_,
                     format = NA_character_)
  list(vars = vars, formats = formats)
}

# Data of the session, or the variables alone when the file is not found.
jp_session_data <- function(s, file, data_file, encoding) {
  v <- jp_session_variables(s)
  out <- list(vars = v$vars, formats = v$formats)
  if (is.null(data_file)) {
    wanted <- jp_file_name(s$strings[1L])
    data_file <- jp_find_beside(wanted, file)
    if (is.null(data_file)) {
      message("The data file of the session (", jp_shorten(wanted),
              ") is not beside ", basename(file), "; only the settings are ",
              "read. Give `data_file`, or `data` in jp_run().")
      return(out)
    }
  }
  if (s$numbers[65L] != 0) {
    warning("The session uses a decimal separator other than the period; ",
            "read the data yourself and give them as `data` in jp_run().",
            call. = FALSE)
    return(out)
  }
  sep <- s$numbers[1L]
  layout <- list(
    sep = if (sep %in% 0:3) c("\t", " ", ",", ";")[sep + 1] else "",
    missing = c("", ".", "NA"), header = s$numbers[17L] == 1,
    labels = FALSE, column_stats = FALSE
  )
  raw <- jp_read_delimited(jp_read_text(data_file, encoding), v$vars$name,
                           layout, data_file)
  columns <- jp_dic_columns(raw, v$vars, v, layout)
  x <- v$vars$name[s$columns[1L]]
  if (all(is.na(columns$number[[x]]))) {
    stop("The independent variable `", x, "` has no numeric values.",
         call. = FALSE)
  }
  out$data <- jp_single_x(columns, x)$data
  out$flags <- columns$flags
  out
}

# Positions (from 0) of the settings whose meaning is confirmed: argument,
# usual value.
jp_session_confirmed <- list(
  kmin = c(3, 0), kmax = c(4, NA), min_obs_end = c(5, 2),
  min_obs_between = c(6, 2), n_grid = c(7, 0), log = c(9, 1),
  alpha = c(12, 0.05), n_perm = c(13, 4499), perm_seed = c(14, 7160),
  alpha_joinpoint = c(22, 0.05), alpha_apc = c(23, 0.05),
  alpha_aapc = c(24, 0.05), rate_per = c(34, 1e5), n_resample = c(37, 5001),
  alpha_jump = c(47, 0.05), eq_seed = c(51, 10000), seed_mode = c(52, 0),
  eq_final_only = c(53, 0)
)

# Settings that are understood but belong to another function or have no
# counterpart: position, usual value, whether they alter the analysis.
jp_session_elsewhere <- list(
  "unequal numbers of observations" = list(46, 0, TRUE,
                                           "see `infeasible` in jp_control()"),
  "minimum count for clustering" = list(31, 0, FALSE, "see jp_cluster()"),
  "maximum number of clusters" = list(41, 1, FALSE, "see jp_cluster()"),
  "clustering direction" = list(43, 0, FALSE, "see jp_cluster()"),
  "clustering method" = list(44, 2, FALSE, "see jp_cluster()"),
  "clustering MADWD" = list(66, 0, FALSE, "see jp_cluster()"),
  "custom groups" = list(67, 0, TRUE, "see jp_cluster()"),
  "pairwise significance level" = list(48, 0.05, FALSE,
                                       "an argument of jp_compare()"),
  "pairwise permutations" = list(49, 4499, FALSE,
                                 "an argument of jp_compare()"),
  "number of excluded values" = list(
    70, 0, TRUE, "give the values of the independent variable as `exclude`")
)

# Usual values of the positions without a known meaning.
jp_session_unknown <- c(
  "8" = 0, "10" = 0, "11" = 0, "15" = 2, "18" = 0, "19" = 0, "21" = 0,
  "32" = 0, "33" = 3, "35" = 0, "38" = -1, "39" = 0, "40" = 10, "42" = 0,
  "50" = 1, "55" = 0, "56" = 0, "57" = 0, "63" = 0, "68" = 0, "69" = 0,
  "71" = -1, "72" = -1
)

# Arguments of joinpoint() and jp_control() from the session.
jp_session_settings <- function(s, read, log) {
  at <- function(i) s$numbers[i + 1L]
  vars <- read$vars
  rows <- list()
  row <- function(setting, value, status, used = TRUE) {
    rows[[length(rows) + 1L]] <<- data.frame(
      setting = setting, value = paste(format(value, digits = 10, trim = TRUE),
                                       collapse = ", "),
      status = status, used = used
    )
  }
  unknown <- function(setting, value, reason) {
    row(setting, value, "unknown", FALSE)
    log$add(setting, format(value, digits = 10), reason, TRUE)
  }
  flagged <- function(v) if (v %in% c(0, 1)) v == 1 else v

  val <- lapply(jp_session_confirmed, function(d) at(d[1L]))
  val$log <- flagged(val$log)
  val$eq_final_only <- flagged(val$eq_final_only)
  val$seed_mode <- if (val$seed_mode %in% c(0, 1)) {
    c("constant", "vary")[val$seed_mode + 1]
  } else {
    val$seed_mode
  }
  if (at(61) == 1) val$madwd <- at(60)
  for (nm in names(val)) row(nm, val[[nm]], "confirmed")

  a <- list(x = vars$name[s$columns[1L]])
  if (length(s$by)) a$by <- vars$name[s$by]
  whole <- function(v) is.finite(v) && v == round(v) && v >= 0 && v <= 1000
  valid <- c(log = is.logical(val$log), kmin = whole(val$kmin),
             kmax = whole(val$kmax) && val$kmax >= val$kmin,
             rate_per = is.finite(val$rate_per) && val$rate_per > 0)
  for (nm in names(valid)) {
    if (valid[[nm]]) a[[nm]] <- val[[nm]] else {
      log$add(nm, format(val[[nm]]), "not a valid value", TRUE)
    }
  }
  if (nzchar(s$strings[8L])) a$interval <- s$strings[8L]

  inferred <- function(i, setting, values) {
    v <- at(i)
    if (as.character(v) %in% names(values)) {
      out <- values[[as.character(v)]]
      row(setting, out, "inferred")
      out
    } else {
      unknown(setting, v, "unknown value")
      NULL
    }
  }
  a$method <- inferred(17, "method", list(
    "0" = "permutation", "1" = "bic", "2" = "mbic", "3" = "bic3",
    "4" = "dds", "6" = "wbic"
  ))
  if (at(45) != 0) {
    if (is.finite(at(45)) && abs(at(45)) < 1) {
      a$autocorrelation <- at(45)
      row("autocorrelation", at(45), "inferred")
    } else {
      unknown("autocorrelation", at(45), "unknown value")
    }
  }

  # Columns by position, confirmed by the names stored beside them.
  roles <- jp_session_roles(s, vars, log)
  roles$x <- a$x
  roles$by <- a$by
  response <- jp_session_response(roles, inferred, a$rate_per, log)
  a$rate_per <- NULL
  a <- c(a, response$arguments)
  a <- jp_session_jump(a, at, row, unknown, log)

  ranges <- jp_session_ranges(s$rest)
  control <- val[setdiff(names(val), c("log", "kmin", "kmax", "rate_per"))]
  if (is.null(ranges)) {
    log$add("AAPC ranges, excluded points and cohorts", "(not read)",
            "check them in the session", TRUE)
  } else {
    if (!ranges$full) {
      control$aapc_full <- FALSE
      row("aapc_full", FALSE, "inferred")
    }
    if (length(ranges$last)) {
      control$aapc_last <- ranges$last
      row("aapc_last", ranges$last, "inferred")
    }
    if (!ranges$plain) {
      log$add("custom AAPC ranges, excluded points or cohorts", "(not read)",
              "check them in the session", TRUE)
    }
  }
  a <- jp_session_window(a, at, read, log)

  for (nm in names(jp_session_elsewhere)) {
    d <- jp_session_elsewhere[[nm]]
    row(nm, at(d[[1L]]), "confirmed", FALSE)
    if (at(d[[1L]]) != d[[2L]]) {
      log$add(nm, format(at(d[[1L]])), d[[4L]], d[[3L]])
    }
  }
  if (at(36) != 0) {
    unknown("delay adjusted rates", at(36), "choose the column with `y`")
  }
  if (nzchar(s$strings[6L])) {
    log$add("covariance matrix", jp_file_name(s$strings[6L]),
            "read the matrix and give it as `vcov`", TRUE)
  }
  pos <- as.integer(names(jp_session_unknown))
  extra <- setdiff(seq_along(s$numbers) - 1L, 0:74)
  usual <- c(jp_session_unknown, stats::setNames(0 * extra, extra))
  for (i in c(pos, extra)) {
    if (!identical(at(i), usual[[as.character(i)]])) {
      unknown(paste("position", i), at(i), "unknown meaning")
    }
  }
  version <- suppressWarnings(as.numeric(s$strings[3L]))
  if (is.na(version) || version > 6.2) {
    log$add("version", s$strings[2L],
            "newer than the versions known here; check every setting", TRUE)
  }
  list(roles = roles, arguments = Filter(Negate(is.null), a),
       control = jp_valid_control(control, log), adjust = response$adjust,
       table = do.call(rbind, rows))
}

jp_session_roles <- function(s, vars, log) {
  pos <- c(y = 2L, se = 3L, population = 4L, standard = 5L, count = 6L,
           age = 7L)
  text <- c(y = 9L, se = 10L, population = 12L, standard = 14L, count = 11L,
            age = 13L)
  roles <- list()
  for (r in names(pos)) {
    want <- s$strings[text[[r]]]
    if (!nzchar(want)) next
    col <- s$columns[pos[[r]]]
    if (col >= 1L && col <= nrow(vars) && vars$name[col] == want) {
      roles[[r]] <- want
    } else if (want %in% vars$name) {
      roles[[r]] <- want
      log$add(paste("column of", r), col, paste0("does not fit the name `",
                                                 want, "`; the name is used"),
              TRUE)
    } else {
      log$add(paste("column of", r), want, "not among the variables", TRUE)
    }
  }
  roles
}

# Response, standard errors and type.
jp_session_response <- function(roles, inferred, rate_per, log) {
  a <- list()
  adjust <- NULL
  calculated <- inferred(25, "calculated response",
                         list("0" = FALSE, "1" = TRUE)) %||% is.null(roles$y)
  type <- inferred(26, "type", list("1" = "crude_rate", "4" = "rate"))
  has_counts <- !is.null(roles$count) && !is.null(roles$population)
  if (is.null(roles$y) && !has_counts) {
    log$add("dependent variable", "(none)", "give it as `y`", TRUE)
  } else if (is.null(roles$y) || (calculated && has_counts)) {
    if (!is.null(roles$age) && !is.null(roles$standard)) {
      adjust <- list(count = roles$count, population = roles$population,
                     age = roles$age, standard = roles$standard)
      a$type <- "rate"
    } else {
      a[c("count", "population")] <- roles[c("count", "population")]
      a$type <- "crude_rate"
    }
    a$rate_per <- rate_per
  } else {
    a$y <- roles$y
    a$type <- type %||%
      stats::na.omit(c(jp_statistic_type(roles$y), "other"))[1L]
  }
  variance <- inferred(2, "variance", list("0" = "constant", "2" = "se"))
  if (identical(variance, "se") && !is.null(a$y) && is.null(roles$se)) {
    log$add("variance", "se", "the session names no standard errors", TRUE)
  } else if (!is.null(variance)) {
    a$variance <- variance
    if (variance == "se" && !is.null(a$y)) a$se <- roles$se
  }
  list(arguments = a, adjust = adjust)
}

# Coding change: 0 none, then jump, ratio, both and the same with the
# standard analysis.
jp_session_jump <- function(a, at, row, unknown, log) {
  mode <- at(27)
  if (mode == 0) return(a)
  if (!mode %in% 1:6 || !is.finite(at(28)) || at(28) == -1) {
    unknown("jump or comparability ratio model", mode, "unknown value")
    return(a)
  }
  ratio <- mode %in% c(2, 5)
  if (ratio && !(is.finite(at(29)) && at(29) >= 0.01 && at(29) <= 100)) {
    unknown("comparability ratio", at(29), "not a valid ratio")
    return(a)
  }
  a$jump <- at(28)
  row("jump", at(28), "inferred")
  if (ratio) {
    a$comparability_ratio <- at(29)
    row("comparability_ratio", at(29), "inferred")
    if (is.finite(at(30)) && at(30) >= 0) {
      a$cr_variance <- at(30)
      row("cr_variance", at(30), "inferred")
    }
  }
  if (mode %in% c(3, 6)) {
    row("comparability_ratio", at(29), "inferred", FALSE)
    row("cr_variance", at(30), "inferred", FALSE)
    log$add("comparability ratio model", paste0(
      format(at(29), digits = 10), " (variance ",
      format(at(30), digits = 10), ")"), paste(
        "only the jump model is set up; give `comparability_ratio` and",
        "`cr_variance` for a second fit"), TRUE)
  }
  if (mode %in% 4:6) {
    log$add("standard analysis", "included",
            "fit again with `jump = NULL` for the standard analysis", TRUE)
  }
  a
}

# AAPC ranges at the start of the last part of the file. `plain` is TRUE
# when nothing else is set there: all cohorts included and zeros.
jp_session_ranges <- function(b) {
  int <- function(i) {
    if (i + 3L > length(b)) return(NA_integer_)
    readBin(b[i:(i + 3L)], "integer", 1L, size = 4L, endian = "little")
  }
  n <- int(3L)
  if (is.na(n) || n < 0L || n > 2L || !all(b[1:2] %in% as.raw(0:1)) ||
      b[2L] != as.raw(0)) {
    return(NULL)
  }
  last <- vapply(seq_len(n), function(i) int(3L + 4L * i), 1L)
  if (anyNA(last) || any(last < 2L)) return(NULL)
  i <- 7L + 4L * n
  zeros <- function(r) all(r == as.raw(0))
  rest <- if (i <= length(b)) b[i:length(b)] else raw()
  # Number of custom ranges, 10 zeros, then a flag for each cohort.
  plain <- length(rest) >= 18L && zeros(rest[1:14])
  if (plain) {
    k <- readBin(rest[15:18], "integer", 1L, size = 4L, endian = "little")
    rest <- rest[-(1:18)]
    plain <- !is.na(k) && k >= 0L && k <= length(rest) &&
      all(rest[seq_len(k)] == as.raw(1)) &&
      zeros(rest[seq_along(rest) > k])
  }
  list(full = b[1L] == as.raw(1), last = last, plain = plain)
}

# First and last point (counted from 0): the points outside are excluded.
jp_session_window <- function(a, at, read, log) {
  x <- if (!is.null(read$data)) read$data[[a$x]] else {
    suppressWarnings(as.numeric(read$formats[[a$x]]$labels))
  }
  x <- sort(unique(x))
  first <- at(74)
  last <- at(73)
  if (length(x) && first == 0 && last >= length(x) - 1) return(a)
  use <- seq_along(x) - 1L
  keep <- use >= first & use <= last
  if (!length(x) || !is.finite(first) || !is.finite(last) || sum(keep) < 2L) {
    log$add("first and last point", paste(first, "to", last),
            "give the values of the independent variable as `exclude`", TRUE)
  } else {
    a$exclude <- x[!keep]
    message("Points outside ", x[keep][1L], " to ", utils::tail(x[keep], 1L),
            " are excluded, as in the session.")
  }
  a
}
