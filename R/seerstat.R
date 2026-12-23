# Reader of SEER*Stat exports: a delimited data file and a dictionary (.dic),
# an ini-like text file that describes it. All text in the files is data: it
# is compared and converted, never evaluated, and paths stored in the
# dictionary are only used for their file name.

#' Read data exported from SEER*Stat
#'
#' Reads a data file exported from SEER*Stat (`Matrix > Export > Results as
#' Text File`) together with its dictionary, the pair of files that also
#' starts a session in the NCI Joinpoint software. The result is a data frame
#' with labelled columns that remembers which column is the time, the rate,
#' its standard error and so on, so [jp_run()] can fit it directly.
#'
#' @section Data file:
#' The dictionary stores the full path the data had on the computer that
#' exported them. Only the file name is used: the file is looked for in the
#' folder of the dictionary (ignoring case), under that name or under the
#' name of the dictionary with the extension `.txt`, `.csv`, `.gz` or
#' `.txt.gz`. Give `data_file` for any other place.
#'
#' Delimiter, missing character, thousands separators, quoted fields and a
#' first line with variable names are handled as the dictionary says;
#' compressed files are recognized. Footnote symbols after a number (flags)
#' are removed and kept in `jp_settings(x)$flags`. A value that
#' is only a symbol, such as `~` for a statistic that could not be
#' calculated, is missing. The option "Column Variables as Stats" and the
#' two page layout of survival sessions are not supported.
#'
#' @section Labels:
#' Variables with a `[Format=...]` section become factors with their labels
#' in the order of the dictionary, whether the file holds the codes or the
#' labels. The independent variable becomes numeric. As in the NCI Joinpoint
#' software, its values that are not a single number, such as the total
#' `2000-2021`, are left out, with a message.
#'
#' @section Roles and settings:
#' The independent variable is the last table variable based on a year (or
#' whose labels are all numbers), the other table variables are by-variables,
#' and statistics are recognized by the names SEER*Stat gives them: the
#' dependent variable is the first of the age adjusted rate, crude rate,
#' proportion, percent and count, with its standard error when it was
#' exported. A column `Crude Rate Standard Error` belongs to the crude rate
#' only; a column `Standard Error` is used when the file has one rate,
#' proportion or percent without a standard error of its own. When none
#' belongs to the dependent variable a message says so and none is used.
#' Other roles are given in [jp_run()].
#'
#' Joinpoint settings in the section `[Session Options]`, such as
#' `Maximum joinpoints` or `Model selection method`, become arguments of
#' [joinpoint()] and [jp_control()]. Settings without a counterpart and
#' unknown entries are listed in a message, or in a warning when they would
#' change the analysis. Settings that are absent keep the defaults of this
#' package.
#'
#' @param file The dictionary (`.dic`).
#' @param data_file The data file, or `NULL` to look for it beside the
#'   dictionary.
#' @param labels Replace the codes of the by-variables by their labels. The
#'   independent variable is always converted.
#' @param encoding Encoding of both files, a name known to [iconv()].
#'   `"auto"` recognizes UTF-8 and UTF-16 and takes anything else for
#'   Windows-1252.
#' @return A data frame with the variables of the file as columns, under
#'   their original names. The attribute `"joinpoint"` holds the
#'   [jp_settings()].
#' @references
#' National Cancer Institute. Using SEER*Stat to create Joinpoint input data
#' files. Joinpoint Help System.
#' <https://surveillance.cancer.gov/help/joinpoint/>
#' @seealso [jp_run()] to fit the model, [age_adjust()] for age specific
#'   counts.
#' @export
#' @examples
#' # A small export: rates and standard errors by sex and year
#' folder <- tempfile("seerstat")
#' dir.create(folder)
#' dic <- file.path(folder, "example.dic")
#' writeLines(c(
#'   "[System]",
#'   "Output filename=C:\\Data\\example.txt",
#'   "Title1=Made-up rates by sex",
#'   "[Session Options]",
#'   "Type=Rate",
#'   "RatesAsCasesPer=100000",
#'   "[Export Options]",
#'   "Variable format=numeric",
#'   "Field delimiter=tab",
#'   "Missing character=period",
#'   "Variable names included=false",
#'   "[Variables]",
#'   "Var1Name=Sex",
#'   "Var1Dimension=Row",
#'   "Var2Name=Year of diagnosis",
#'   "Var2Dimension=Row",
#'   "Var3Name=Age-Adjusted Rate",
#'   "Var4Name=Standard Error",
#'   "[Format=Sex]",
#'   "0=Male",
#'   "1=Female",
#'   "[Format=Year of diagnosis]",
#'   "0=2000-2015",
#'   paste0(1:16, "=", 2000:2015)
#' ), dic)
#' d <- expand.grid(year = 0:16, sex = 0:1)
#' d$rate <- round(60 * exp(-0.03 * d$year + 0.01 * cos(5 * d$year)), 2)
#' writeLines(paste(d$sex, d$year, d$rate, 0.5, sep = "\t"),
#'            file.path(folder, "example.txt"))
#'
#' rates <- read_seerstat(dic)
#' head(rates)
#' fit <- jp_run(rates, kmax = 1, ci_method = "parametric")
#' apc(fit)
#' unlink(folder, recursive = TRUE)
read_seerstat <- function(file, data_file = NULL, labels = TRUE,
                          encoding = "auto") {
  path <- function(p) is.character(p) && length(p) == 1L && !is.na(p)
  if (!path(file) || !(is.null(data_file) || path(data_file)) ||
      !path(encoding)) {
    stop("`file`, `data_file` and `encoding` must be single character ",
         "strings.", call. = FALSE)
  }
  if (!isTRUE(labels) && !isFALSE(labels)) {
    stop("`labels` must be TRUE or FALSE.", call. = FALSE)
  }
  log <- jp_setting_log()
  dic <- jp_read_ini(jp_read_text(file, encoding), file, log)
  vars <- jp_dic_variables(dic, file, log)
  layout <- jp_dic_layout(dic, log)
  if (is.null(data_file)) data_file <- jp_dic_data_file(dic, file)
  raw <- jp_read_delimited(jp_read_text(data_file, encoding), vars$name,
                           layout, data_file)
  columns <- jp_dic_columns(raw, vars, dic, layout)
  vars$stat <- is.na(vars$dimension) & !vars$name %in% columns$labelled
  roles <- jp_dic_roles(vars, columns, case_listing = identical(
    tolower(dic$session$type %||% ""), "case listing"
  ))

  data <- columns$data
  if (!is.null(roles$x)) {
    keep <- !is.na(columns$number[[roles$x]])
    data[[roles$x]] <- columns$number[[roles$x]]
    if (any(!keep)) {
      left <- unique(as.character(columns$data[[roles$x]][!keep]))
      left[is.na(left)] <- "(missing)"
      message(sum(!keep), " rows are left out because `", roles$x,
              "` is not a single number: ",
              toString(jp_shorten(utils::head(left, 5L))),
              if (length(left) > 5L) ", ...", ".")
      data <- data[keep, , drop = FALSE]
      rownames(data) <- NULL
    }
  }
  if (!labels) {
    kept <- if (is.null(roles$x)) TRUE else keep
    for (nm in setdiff(columns$labelled, roles$x)) {
      data[[nm]] <- utils::type.convert(raw[[nm]][kept], as.is = TRUE,
                                        na.strings = layout$missing)
    }
  }
  set <- jp_dic_settings(dic$session, roles, vars, log)
  sys <- dic$system
  settings <- structure(list(
    source = basename(file), roles = roles, arguments = set$arguments,
    control = set$control, adjust = set$adjust, unused = log$get(),
    session = Filter(Negate(is.null), list(
      Type = dic$session$type, Database = sys$databasename,
      Title = if (length(t <- grep("^title", names(sys)))) {
        paste(unlist(sys[t]), collapse = "; ")
      }
    )),
    flags = columns$flags
  ), class = "jp_settings")
  jp_report_unused(settings$unused, file)
  structure(data, joinpoint = settings)
}

# Text ------------------------------------------------------------------

# Lines of a text file, as UTF-8, whatever its encoding, line ends and
# compression.
jp_read_text <- function(file, encoding = "auto") {
  if (!file.exists(file) || dir.exists(file)) {
    stop("File not found: ", file, call. = FALSE)
  }
  # gzfile() also reads files that are not compressed.
  con <- gzfile(file, "rb")
  on.exit(close(con))
  parts <- list()
  repeat {
    b <- tryCatch(readBin(con, "raw", 2^24), error = identity,
                  warning = identity)
    if (inherits(b, "condition")) {
      stop("Cannot read ", basename(file), ": ", conditionMessage(b),
           call. = FALSE)
    }
    if (!length(b)) break
    parts[[length(parts) + 1L]] <- b
  }
  b <- unlist(parts)
  if (!length(b)) stop(basename(file), " is empty.", call. = FALSE)
  starts <- function(...) {
    mark <- as.raw(c(...))
    length(b) >= length(mark) && identical(b[seq_along(mark)], mark)
  }
  utf16 <- if (starts(0xff, 0xfe)) "UTF-16LE" else if (starts(0xfe, 0xff)) {
    "UTF-16BE"
  }
  if (encoding == "auto" && !is.null(utf16)) {
    txt <- iconv(list(b[-(1:2)]), utf16, "UTF-8")
  } else if (grepl("^(UTF-?(16|32)|UCS-?[24])", encoding, ignore.case = TRUE)) {
    # Every second byte of plain text is zero in these encodings.
    txt <- sub("^\ufeff", "", iconv(list(b), encoding, "UTF-8"))
  } else {
    if (starts(0xef, 0xbb, 0xbf)) {
      b <- b[-(1:3)]
      if (encoding == "auto") encoding <- "UTF-8"
    }
    if (any(b == as.raw(0))) {
      stop(basename(file), " is not a text file.", call. = FALSE)
    }
    txt <- rawToChar(b)
    if (encoding == "auto") {
      encoding <- if (validUTF8(txt)) "UTF-8" else "windows-1252"
    }
    if (toupper(encoding) %in% c("UTF-8", "UTF8")) {
      Encoding(txt) <- "UTF-8"
      if (!validUTF8(txt)) txt <- NA_character_
    } else {
      txt <- iconv(txt, encoding, "UTF-8", sub = "?")
    }
  }
  if (is.na(txt)) {
    stop("The text of ", basename(file), " does not have the encoding ",
         encoding, "; try another `encoding`.", call. = FALSE)
  }
  txt <- gsub("\r", "\n", gsub("\r\n", "\n", txt, fixed = TRUE), fixed = TRUE)
  strsplit(txt, "\n", fixed = TRUE)[[1L]]
}

# Names of sections and keys are compared without case and punctuation.
jp_ini_key <- function(x) gsub("[^a-z0-9]", "", tolower(x))

jp_unquote <- function(x) {
  x <- trimws(x)
  q <- grepl("^\".*\"$", x) & nchar(x) >= 2L
  x[q] <- gsub("\"\"", "\"", substr(x[q], 2L, nchar(x[q]) - 1L), fixed = TRUE)
  trimws(x)
}

# Dictionary as a list: system, session, export (lists of values by key, with
# the original spelling in the attribute "keys"), variables and formats.
jp_read_ini <- function(lines, file, log) {
  is_head <- grepl("^\\s*\\[.+\\]\\s*$", lines)
  section <- cumsum(is_head)
  heads <- sub("^\\s*\\[(.*)\\]\\s*$", "\\1", lines[is_head])
  keys <- jp_ini_key(sub("=.*", "", heads))
  if (!any(grepl("variables$", keys))) {
    stop(basename(file), " is not a SEER*Stat dictionary: it has no section ",
         "[Variables].", call. = FALSE)
  }
  entries <- function(i) {
    l <- lines[section == i & !is_head]
    l <- l[nzchar(trimws(l))]
    at <- regexpr("=", l, fixed = TRUE)
    is_format <- grepl("^\\s*format\\s*=", heads[i], ignore.case = TRUE)
    bad <- at < 1L
    comment <- bad & grepl("^\\s*;", l)
    for (b in l[bad & !comment]) {
      log$add(paste0("[", heads[i], "]"), b, "line without \"=\"")
    }
    at <- at[!bad]
    l <- l[!bad]
    key <- trimws(substr(l, 1L, at - 1L))
    val <- jp_unquote(substr(l, at + 1L, nchar(l)))
    if (is_format) {
      return(list(codes = key, labels = val))
    }
    val <- as.list(val)
    names(val) <- jp_ini_key(key)
    attr(val, "keys") <- stats::setNames(key, names(val))
    val
  }
  out <- list(system = list(), session = list(), export = list(),
              variables = list(), pages = FALSE, formats = list())
  for (i in seq_along(heads)) {
    slot <- if (grepl("^\\s*format\\s*=", heads[i], ignore.case = TRUE)) {
      nm <- trimws(sub("^[^=]*=", "", heads[i]))
      out$formats[[nm]] <- entries(i)
      next
    } else {
      switch(keys[i], system = "system", sessionoptions = "session",
             exportoptions = , datafileoptions = "export",
             variables = "variables", "")
    }
    if (slot == "" && grepl("pagevariables$", keys[i])) {
      out$pages <- TRUE
      next
    }
    e <- entries(i)
    if (slot == "") {
      log$add(paste0("[", heads[i], "]"), paste(length(e), "entries"),
              "unknown section")
      next
    }
    a <- c(attr(out[[slot]], "keys"), attr(e, "keys"))
    dup <- unique(names(a)[duplicated(names(a))])
    for (k in dup) {
      log$add(a[[k]], unlist(c(out[[slot]], e)[names(a) == k]),
              "given more than once; the first value is used", TRUE)
    }
    out[[slot]] <- c(out[[slot]], e)[!duplicated(names(a))]
    attr(out[[slot]], "keys") <- a[!duplicated(names(a))]
  }
  if (out$pages) {
    stop(basename(file), " describes a survival session with separate life ",
         "and summary pages. Rate, frequency and trend sessions can be read.",
         call. = FALSE)
  }
  out
}

# Variables of the data file in column order.
jp_dic_variables <- function(dic, file, log) {
  v <- dic$variables
  m <- regmatches(names(v), regexec("^var([0-9]{1,6})([a-z]+)$", names(v)))
  known <- c("name", "base", "dimension", "displaytype")
  ok <- vapply(m, function(p) length(p) == 3L && p[3L] %in% known, logical(1))
  for (k in names(v)[!ok]) {
    log$add(attr(v, "keys")[[k]], v[[k]], "unknown entry")
  }
  idx <- as.integer(vapply(m[ok], `[`, "", 2L))
  what <- vapply(m[ok], `[`, "", 3L)
  val <- unlist(v[ok])
  n <- sum(what == "name")
  if (n == 0L || !setequal(idx[what == "name"], seq_len(n)) ||
      any(idx > n | idx < 1L)) {
    stop("The section [Variables] of ", basename(file), " must name the ",
         "variables Var1, Var2 and so on, without gaps.", call. = FALSE)
  }
  out <- lapply(stats::setNames(known, known), function(k) {
    z <- rep(NA_character_, n)
    z[idx[what == k]] <- val[what == k]
    z
  })
  out$name[!nzchar(out$name)] <- paste0("Var", which(!nzchar(out$name)))
  out$label <- out$name
  out$name <- make.unique(out$name, sep = " ")
  as.data.frame(out)
}

# Layout of the data file.
jp_dic_layout <- function(dic, log) {
  e <- dic$export
  keys <- attr(e, "keys")
  known <- c("gzipped", "variableformat", "fileformat", "fielddelimiter",
             "missingcharacter", "fieldswithdelimiterinquotes",
             "removethousandsseparators", "flagsincluded",
             "variablenamesincluded", "variablenamesinclude",
             "columnvariablesasstats", "datafilename")
  for (k in setdiff(names(e), known)) {
    log$add(keys[[k]], e[[k]], "unknown entry")
  }
  d <- tolower(e$fielddelimiter %||% "")
  sep <- switch(jp_ini_key(d), tab = "\t", space = " ", comma = ",",
                semicolon = ";", "")
  if (sep == "" && nchar(d) == 1L) sep <- d
  if (sep == "" && nzchar(d)) {
    stop("Unknown field delimiter in the dictionary: ", jp_shorten(d), ".",
         call. = FALSE)
  }
  miss <- e$missingcharacter %||% ""
  miss <- switch(tolower(miss), space = "", period = ".", miss)
  list(
    sep = sep, missing = unique(c("", miss)),
    header = tolower(e$variablenamesincluded %||% e$variablenamesinclude %||%
                       "false") == "true",
    labels = grepl("label", tolower(e$variableformat %||% "")),
    column_stats = tolower(e$columnvariablesasstats %||% "") == "true"
  )
}

# Finds the data file beside the dictionary. The path in the dictionary is
# text from a file: only its last part is used, and only to choose among the
# files that are in the folder.
jp_dic_data_file <- function(dic, file) {
  folder <- dirname(file)
  stored <- c(dic$system$outputfilename, dic$export$datafilename)
  stored <- sub(".*[/\\\\]", "", stored)
  stem <- sub("\\.dic$", "", basename(file), ignore.case = TRUE)
  wanted <- unique(c(stored[nzchar(stored)],
                     paste0(stem, c(".txt", ".csv", ".gz", ".txt.gz"))))
  there <- list.files(folder, all.files = TRUE, no.. = TRUE)
  there <- there[!dir.exists(file.path(folder, there))]
  there <- setdiff(there, basename(file))
  for (w in wanted) {
    hit <- c(there[there == w], there[tolower(there) == tolower(w)])
    if (length(hit)) return(file.path(folder, hit[1L]))
  }
  stop("No data file found beside ", basename(file), " (looked for ",
       toString(jp_shorten(wanted)), "). Give it as `data_file`.",
       call. = FALSE)
}

# All fields of the data file as character columns.
jp_read_delimited <- function(lines, names, layout, file) {
  p <- length(names)
  number <- which(nzchar(lines))
  lines <- lines[number]
  if (!length(lines)) stop(basename(file), " is empty.", call. = FALSE)
  tmp <- tempfile("joinpoint")
  on.exit(unlink(tmp))
  con <- file(tmp, "wb")
  writeLines(lines, con, useBytes = TRUE)
  close(con)
  count <- function(sep) {
    utils::count.fields(tmp, sep = sep, quote = "\"", comment.char = "",
                        blank.lines.skip = FALSE)
  }
  sep <- layout$sep
  if (sep == "") {
    # No delimiter in the dictionary: the one that gives the right number of
    # fields in every line.
    for (s in c("\t", ",", ";", " ")) {
      n <- count(s)
      if (!anyNA(n) && all(n == p)) {
        sep <- s
        break
      }
    }
    if (sep == "") {
      stop("The dictionary names no field delimiter, and none fits ",
           basename(file), ".", call. = FALSE)
    }
  }
  n <- count(sep)
  bad <- which(is.na(n) | n != p)
  if (length(bad)) {
    i <- bad[1L]
    stop("Line ", number[i], " of ", basename(file), " has ",
         if (is.na(n[i])) "an unfinished quoted field" else {
           paste(n[i], "fields")
         }, ", but the dictionary describes ", p, " variables.",
         if (layout$column_stats) {
           paste0(" Export the data again without \"Column Variables as ",
                  "Stats\".")
         } else if (sep == ",") {
           paste0(" With commas between the fields, export the data with ",
                  "\"Remove All Thousand Separators\" checked.")
         } else if (sep == " ") {
           paste0(" With spaces between the fields, choose another missing ",
                  "character than space.")
         }, call. = FALSE)
  }
  raw <- scan(tmp, what = rep(list(""), p), sep = sep, quote = "\"",
              na.strings = character(), comment.char = "", quiet = TRUE,
              multi.line = FALSE, encoding = "UTF-8",
              blank.lines.skip = FALSE)
  raw <- lapply(raw, trimws)
  names(raw) <- names
  # A first line of names is also recognized when the dictionary does not
  # announce it.
  first <- vapply(raw, `[`, "", 1L)
  if (layout$header || all(first == trimws(names))) {
    raw <- lapply(raw, `[`, -1L)
  }
  if (!length(raw[[1L]])) {
    stop(basename(file), " has no rows of data.", call. = FALSE)
  }
  raw
}

# Columns ---------------------------------------------------------------

# Converts the text columns: factors for variables with a format, numbers for
# the statistics. `number` has the numeric value of each table variable.
jp_dic_columns <- function(raw, vars, dic, layout) {
  number <- list()
  flags <- list()
  labelled <- character()
  bad <- character()
  data <- raw
  for (j in seq_along(raw)) {
    nm <- vars$name[j]
    v <- raw[[j]]
    v[v %in% layout$missing] <- NA_character_
    f <- jp_find_format(vars[j, ], dic$formats)
    if (!is.null(f)) {
      labelled <- c(labelled, nm)
      data[[j]] <- jp_apply_format(v, f, layout$labels, nm)
    } else if (is.na(vars$dimension[j]) && is.na(vars$displaytype[j])) {
      s <- jp_statistic(v)
      data[[j]] <- s$value
      if (length(s$text)) bad <- c(bad, paste0(nm, " (", s$text, ")"))
      if (any(s$flagged)) {
        flags[[nm]] <- data.frame(row = which(s$flagged), variable = nm,
                                  flag = s$flag[s$flagged])
      }
    } else {
      z <- utils::type.convert(v, as.is = TRUE, na.strings = character())
      data[[j]] <- if (is.numeric(z)) z else factor(v, unique(v[!is.na(v)]))
    }
    number[[nm]] <- suppressWarnings(as.numeric(as.character(data[[j]])))
  }
  if (length(bad)) {
    warning("Values that are not numbers are missing in the result: ",
            paste(bad, collapse = "; "), ".", call. = FALSE)
  }
  flags <- if (length(flags)) do.call(rbind, unname(flags))
  if (!is.null(flags)) {
    message("Footnote symbols were removed from ", nrow(flags), " values (",
            toString(unique(flags$flag)), "); see jp_settings(x)$flags.")
  }
  class(data) <- "data.frame"
  attr(data, "row.names") <- .set_row_names(length(raw[[1L]]))
  list(data = data, number = number, flags = flags, labelled = labelled)
}

jp_find_format <- function(var, formats) {
  wanted <- c(var$label, var$base)
  for (w in wanted[!is.na(wanted)]) {
    i <- match(jp_ini_key(w), jp_ini_key(names(formats)))
    hit <- if (w %in% names(formats)) formats[[w]] else if (!is.na(i)) {
      formats[[i]]
    }
    if (length(hit$codes)) return(hit)
  }
  NULL
}

jp_apply_format <- function(v, f, as_labels, name) {
  twice <- duplicated(f$codes)
  codes <- f$codes[!twice]
  labs <- f$labels[!twice]
  # Labels that differ only in their indentation would merge two groups.
  same <- labs %in% labs[duplicated(labs)]
  full <- ifelse(same, paste0(labs, " (", codes, ")"), labs)
  known <- v[!is.na(v)]
  # The dictionary says whether the file has codes or labels; when that does
  # not fit the values, the other reading is tried.
  by_code <- all(known %in% codes)
  by_label <- all(known %in% labs)
  use_labels <- if (as_labels) by_label || !by_code else !by_code && by_label
  if (use_labels) {
    lev <- unique(c(labs, known))
    return(factor(v, lev))
  }
  extra <- setdiff(known, codes)
  if (length(extra)) {
    warning("Codes of `", name, "` without a label in the dictionary are ",
            "kept as they are: ", toString(utils::head(extra, 5L)), ".",
            call. = FALSE)
  }
  out <- full[match(v, codes)]
  out[is.na(out)] <- v[is.na(out)]
  factor(out, unique(c(full, extra)))
}

# Numbers with optional thousands separators, a percent sign or footnote
# symbols. A comma that does not separate thousands is not guessed at.
jp_statistic <- function(v) {
  re <- paste0("^([-+]?(?:[0-9]{1,3}(?:,[0-9]{3})+(?![0-9])|[0-9]+)?",
               "(?:\\.[0-9]*)?(?:[eE][-+]?[0-9]+)?)\\s*(.*)$")
  num <- sub(re, "\\1", v, perl = TRUE)
  rest <- sub(re, "\\2", v, perl = TRUE)
  flagged <- !is.na(v) & nzchar(rest) & rest != "%"
  text <- flagged & grepl("[[:alnum:].,]", rest)
  value <- suppressWarnings(as.numeric(gsub(",", "", num, fixed = TRUE)))
  value[text] <- NA_real_
  text <- text | (!is.na(v) & !flagged & is.na(value))
  list(value = value, flagged = flagged & !text, flag = rest,
       text = toString(jp_shorten(utils::head(unique(v[text]), 3L), 20L))[
         any(text)])
}

# Roles and settings ----------------------------------------------------

# Type of dependent variable of a statistic, from its name.
jp_statistic_type <- function(name) {
  n <- tolower(name)
  ifelse(grepl("standard err|confidence|\\bse\\b|\\bci\\b|p-value|\\bapc\\b",
               n, perl = TRUE), NA_character_,
  ifelse(grepl("adjusted rate|^rate$", n), "rate",
  ifelse(grepl("crude rate", n), "crude_rate",
  ifelse(grepl("^proportion", n), "proportion",
  ifelse(grepl("^percent", n), "percent",
  ifelse(grepl("count$", n), "count", NA_character_))))))
}

# What a rate or a standard error is about: its name without the words that
# do not tell statistics apart.
jp_statistic_key <- function(name) {
  n <- gsub("[^a-z0-9]+", " ", tolower(name))
  n <- gsub("\\b(standard errors?|rates?|of|the|for)\\b", " ", n, perl = TRUE)
  trimws(gsub(" +", " ", n))
}

# The column with the standard errors of the statistic `y`, or NULL when none
# or more than one can be meant. A column that names a statistic belongs to it
# alone. One that names none ("Standard Error") belongs to the only rate,
# proportion or percent without a column of its own.
jp_dic_se <- function(y, vars) {
  low <- tolower(vars$label)
  key <- jp_statistic_key(vars$label)
  is_se <- vars$stat & grepl("standard error", low)
  st <- jp_statistic_type(vars$label)
  response <- vars$stat & st %in% c("rate", "crude_rate", "proportion",
                                    "percent")
  i <- match(y, vars$name)
  one <- function(hit) if (sum(hit) == 1L) vars$name[hit]
  named <- is_se & nzchar(key) & key == key[i]
  if (any(named)) return(if (sum(response & key == key[i]) < 2L) one(named))
  if (!response[i]) return(NULL)
  open <- response & !key %in% key[is_se & nzchar(key)]
  # "Standard Error (Delay)" with one delay adjusted rate.
  late <- grepl("delay", low)
  if (late[i] && any(is_se & key == "delay")) {
    return(if (sum(open & late) == 1L) one(is_se & key == "delay"))
  }
  if (any(is_se & key == "delay") && sum(open & late) == 1L) {
    open <- open & !late
  }
  plain <- is_se & key == "" &
    (st[i] %in% c("rate", "crude_rate") | !grepl("rate", low))
  if (sum(open) == 1L && open[i]) one(plain)
}

jp_dic_roles <- function(vars, columns, case_listing = FALSE) {
  if (case_listing) {
    message("The file is a case listing, not a table of rates or counts; ",
            "summarize it before fitting joinpoint models.")
    return(list())
  }
  r <- list()
  name <- vars$name
  low <- tolower(name)
  table_var <- !is.na(vars$dimension) | name %in% columns$labelled
  stat <- vars$stat
  single <- vapply(name, function(nm) any(!is.na(columns$number[[nm]])),
                   logical(1))
  all_num <- vapply(name, function(nm) {
    !anyNA(columns$number[[nm]][!is.na(columns$data[[nm]])])
  }, logical(1))
  year <- grepl("\\byear\\b", tolower(paste(vars$base, name)))
  pick <- which(table_var & single & year)
  if (!length(pick)) pick <- which(table_var & single & all_num)
  if (length(pick)) {
    r$x <- name[pick[length(pick)]]
  } else {
    message("No independent variable was recognized (a table variable ",
            "with years as single numbers).")
  }
  delayed <- grepl("delay", low)
  first <- function(pattern, delay = FALSE) {
    hit <- which(stat & grepl(pattern, low) & delayed == delay)
    if (length(hit)) name[hit[1L]]
  }
  r$count <- first("^count")
  r$standard <- first("standard pop")
  r$population <- first("^population")
  st <- jp_statistic_type(name)
  for (tp in c("rate", "crude_rate", "proportion", "percent")) {
    hit <- which(stat & st %in% tp & !delayed)
    if (length(hit)) {
      r$y <- name[hit[1L]]
      break
    }
  }
  # A delay adjusted rate and its standard error.
  delay <- which(stat & st %in% c("rate", "crude_rate") & delayed)
  if (length(delay)) {
    r$delay <- name[delay[1L]]
    r$delay_se <- jp_dic_se(r$delay, vars)
  }
  r$se <- if (!is.null(r$y)) jp_dic_se(r$y, vars)
  if (!is.null(r$standard)) {
    hit <- which(table_var & !name %in% r$x & grepl("^\\s*age", low))
    if (length(hit)) r$age <- name[hit[1L]]
  }
  by <- name[table_var & !name %in% c(r$x, r$age)]
  if (length(by)) r$by <- by
  r
}

# Entries that describe the SEER*Stat session and have no bearing on the
# joinpoint analysis.
jp_descriptive_keys <- c(
  "type", "statistic", "ratefilename", "ratesdisplayedas", "agestandard",
  "studycutoffdate", "losttofollowupdate", "numberofintervals",
  "monthsperinterval", "survivalmethod", "survivalbeginmonth",
  "survivalbeginyear", "survivalendmonth", "survivalendyear",
  "survivalvitalstatus"
)

# Joinpoint settings of the section [Session Options].
jp_dic_settings <- function(o, roles, vars, log) {
  keys <- attr(o, "keys")
  read <- jp_descriptive_keys
  note <- function(k, reason, alters = FALSE) {
    log$add(keys[[k]], o[[k]], reason, alters)
  }
  # Value of a key as a number, a flag or one of several words; anything
  # else is recorded and left out.
  num <- function(k, whole = FALSE) {
    read <<- c(read, k)
    if (is.null(o[[k]])) return(NULL)
    v <- suppressWarnings(as.numeric(o[[k]]))
    if (is.na(v) || !is.finite(v) || (whole && (v != round(v) || v < 0))) {
      note(k, "value not understood", TRUE)
      return(NULL)
    }
    v
  }
  word <- function(k, values) {
    read <<- c(read, k)
    if (is.null(o[[k]])) return(NULL)
    i <- match(jp_ini_key(o[[k]]), names(values))
    if (is.na(i)) {
      note(k, "value not understood", TRUE)
      return(NULL)
    }
    values[[i]]
  }
  yes <- function(k) {
    word(k, list(true = TRUE, yes = TRUE, "1" = TRUE,
                 false = FALSE, no = FALSE, "0" = FALSE, none = FALSE))
  }

  a <- list()
  a$x <- roles$x
  a$by <- roles$by
  a$log <- word("model", list(ln = TRUE, log = TRUE, loglinear = TRUE,
                              linear = FALSE))
  a$shift <- num("datashift")
  a$kmin <- num("minimumjoinpoints", TRUE)
  a$kmax <- num("maximumjoinpoints", TRUE)
  if (!is.null(a$kmin) && !is.null(a$kmax) && a$kmin > a$kmax) {
    note("minimumjoinpoints", "larger than the maximum", TRUE)
    a$kmin <- NULL
  }
  a$continuous <- word("method", list(grid = FALSE, gridsearch = FALSE,
                                      hudsons = TRUE, hudson = TRUE))
  a$method <- word("modelselectionmethod", list(
    permutationtest = "permutation", bic = "bic", mbic = "mbic",
    modifiedbic = "mbic", datadependentselection = "dds", wbic = "wbic",
    weightedbic = "wbic"
  ))
  a$ci_method <- word("cimethod", list(parametric = "parametric"))
  if (!is.null(o$autocorrerrors)) {
    w <- jp_ini_key(o$autocorrerrors)
    a$autocorrelation <- if (w %in% c("estimated", "estimate")) {
      read <- c(read, "autocorrerrors")
      "estimate"
    } else if (w %in% c("none", "uncorrelated", "false")) {
      read <- c(read, "autocorrerrors")
      0
    } else {
      rho <- num("autocorrerrors")
      if (!is.null(rho) && abs(rho) >= 1) {
        note("autocorrerrors", "must lie between -1 and 1", TRUE)
        rho <- NULL
      }
      rho
    }
  }

  response <- jp_dic_response(o, roles, vars, num, word, note)
  a <- jp_replace(a, response$arguments)

  # Coding change. 9999 stands for "not set".
  at <- num("jumplocation")
  jump <- yes("jumpmodel")
  ratio <- yes("comparabilityratio")
  cr <- num("comparabilityratiovalue")
  cr_var <- num("crvariance")
  if (isTRUE(jump) || isTRUE(ratio)) {
    if (is.null(at) || at == 9999) {
      k <- if (isTRUE(jump)) "jumpmodel" else "comparabilityratio"
      note(k, "no jump location is given", TRUE)
    } else {
      a$jump <- at
      if (isTRUE(ratio) && isTRUE(jump)) {
        note("comparabilityratio", paste(
          "only the jump model is set up; give `comparability_ratio` for a",
          "second fit"), TRUE)
      } else if (isTRUE(ratio)) {
        if (is.null(cr) || cr < 0.01 || cr > 100) {
          note("comparabilityratio", "no valid ratio is given", TRUE)
          a$jump <- NULL
        } else {
          a$comparability_ratio <- cr
          a$cr_variance <- cr_var
        }
      }
    }
  } else {
    for (k in intersect(c("jumplocation", "comparabilityratiovalue",
                          "crvariance"), names(o))) {
      note(k, "no jump or comparability ratio model is requested")
    }
  }
  if (isTRUE(yes("includestandardanalysis"))) {
    note("includestandardanalysis",
         "fit again with `jump = NULL` for the standard analysis", TRUE)
  }

  control <- list(
    min_obs_end = num("minobsend"), min_obs_between = num("minobsbetween"),
    n_grid = num("numobsbetween"),
    alpha = num("permutationssignificancelevel"),
    n_perm = num("numpermutations"),
    perm_seed = num("randomnumbergeneratorseed"),
    n_resample = num("numberofresamples"),
    eq_seed = num("empiricalquantileseed"),
    seed_mode = word("empiricalquantileseedtype",
                     list(constant = "constant", varying = "vary",
                          vary = "vary")),
    alpha_joinpoint = num("joinpointalphalevel"),
    alpha_apc = num("apcalphalevel"), alpha_aapc = num("aapcalphalevel"),
    alpha_jump = num("jumpcralphalevel")
  )
  psi <- num("madwdpsivalue")
  if (isTRUE(yes("madwd"))) {
    if (is.null(psi)) note("madwd", "no value is given", TRUE)
    control$madwd <- psi
  } else if (!is.null(psi)) {
    note("madwdpsivalue", "the option is not switched on")
  }
  control <- jp_valid_control(Filter(Negate(is.null), control), log)

  # Settings that are understood but have no argument in one joinpoint fit.
  off <- function(k) jp_ini_key(o[[k]]) %in% c("none", "false", "no", "")
  other <- list(
    earlystopping = list(
      "all permutations are run; see `n_exceed` in jp_control()", FALSE,
      "fixed"),
    pairwise = list("compare the groups of the fit with jp_compare()", TRUE),
    pairwisesignificancelevel = list("an argument of jp_compare()", FALSE),
    pairwisenumberofpermutations = list("an argument of jp_compare()", FALSE),
    numcores = list("the number of processor cores does not matter", FALSE)
  )
  for (k in intersect(names(other), names(o))) {
    w <- other[[k]]
    if (off(k) || (length(w) > 2L && jp_ini_key(o[[k]]) == w[[3L]])) next
    note(k, w[[1L]], w[[2L]])
  }
  for (k in setdiff(names(o), c(read, response$read, names(other)))) {
    note(k, "unknown setting")
  }
  list(arguments = Filter(Negate(is.null), a), control = control,
       adjust = response$adjust)
}

# Response, standard errors and variance option.
jp_dic_response <- function(o, roles, vars, num, word, note) {
  type_set <- word("dependentvariabletype", list(
    count = "count", cruderate = "crude_rate", ageadjustedrate = "rate",
    proportion = "proportion", percent = "percent"
  ))
  run <- word("runtype", list(
    calculated = "calculated", provided = "provided"
  ))
  delay <- word("delaytype", list(delay = "delay", nondelay = "nondelay",
                                  both = "both"))
  per <- num("ratespern") %||% num("ratesascasesper")
  if (!is.null(per) && per <= 0) {
    note(if (is.null(o$ratespern)) "ratesascasesper" else "ratespern",
         "must be positive", TRUE)
    per <- NULL
  }
  out <- list(adjust = NULL, read = c("heterrorvariablelocation",
                                      "ratespern", "ratesascasesper"))
  a <- list()
  y <- roles$y
  st <- jp_statistic_type(vars$label)
  if (!is.null(roles$delay)) {
    if (identical(delay, "delay") || (is.null(y) && is.null(delay))) {
      y <- roles$delay
    } else {
      if (identical(delay, "both")) {
        note("delaytype", paste0("only the unadjusted rate is set up; fit ",
                                 "again with `y = \"", roles$delay, "\"`"),
             TRUE)
      } else if (is.null(delay)) {
        message("The file also has delay adjusted rates; use `y = \"",
                roles$delay, "\"` for them.")
      }
    }
  } else if (!is.null(delay) && delay != "nondelay") {
    note("delaytype", "the file has no delay adjusted rates", TRUE)
  }
  has_counts <- !is.null(roles$count) && !is.null(roles$population)
  # A requested type chooses among the statistics of the file.
  if (!is.null(type_set) && !is.null(y) &&
      !identical(run, "calculated")) {
    late <- grepl("delay", tolower(vars$label))
    i <- match(y, vars$name)
    hit <- which(vars$stat & st %in% type_set)
    hit <- c(hit[late[hit] == late[i]], hit[late[hit] != late[i]])
    if (length(hit) && !i %in% hit) {
      y <- vars$name[hit[1L]]
    }
  }
  if (is.null(run)) {
    run <- if (is.null(y) && has_counts && !identical(type_set, "count")) {
      "calculated"
    } else {
      "provided"
    }
  }
  if (identical(type_set, "count")) run <- "provided"
  if (run == "calculated" && !has_counts) {
    if (!is.null(o$runtype)) {
      note("runtype", "the file has no count and population columns", TRUE)
    }
    run <- "provided"
  }
  if (run == "calculated") {
    adjusted <- !is.null(roles$standard) && !is.null(roles$age) &&
      (is.null(type_set) || type_set == "rate")
    if (adjusted) {
      out$adjust <- list(count = roles$count, population = roles$population,
                         age = roles$age, standard = roles$standard)
      a$type <- "rate"
    } else {
      if (identical(type_set, "rate")) {
        note("dependentvariabletype", paste(
          "the file has no age and standard population columns; crude rates",
          "are calculated"), TRUE)
        type_set <- NULL
      }
      a$count <- roles$count
      a$population <- roles$population
      a$type <- type_set %||% "crude_rate"
    }
  } else {
    if (is.null(y) || identical(type_set, "count")) y <- roles$count
    if (is.null(y)) {
      message("No dependent variable was recognized; give it as `y`.")
    } else {
      a$y <- y
      own <- st[match(y, vars$name)]
      # A column named only "Rate" can hold any kind of rate; otherwise the
      # values are of the kind that their name says.
      if (!is.null(type_set) && !identical(own, type_set) && !is.na(own) &&
          !(type_set == "crude_rate" &&
            jp_statistic_key(vars$label[match(y, vars$name)]) == "")) {
        note("dependentvariabletype", paste0(
          "the file has no such column; `", y, "` is used"), TRUE)
        type_set <- NULL
      }
      a$type <- type_set %||% stats::na.omit(c(own, "other"))[1L]
      a$se <- jp_dic_se(y, vars)
    }
  }
  # Rates in the file and rates calculated from its counts have this unit.
  a$rate_per <- per
  # An age variable that is not adjusted for separates cohorts.
  if (is.null(out$adjust) && !is.null(roles$age)) {
    a$by <- unique(c(roles$by, roles$age))
  }

  het <- word("heterror", list(
    constantvariance = "constant", standarderror = "se",
    poissoncount = "poisson", poissonrate = "poisson"
  ))
  loc <- num("heterrorvariablelocation", TRUE)
  if (!is.null(het)) {
    if (het == "se" && !is.null(loc)) {
      if (loc >= 1 && loc <= nrow(vars)) {
        a$se <- vars$name[loc]
      } else {
        note("heterrorvariablelocation", "the file has no such column", TRUE)
      }
    } else if (!is.null(loc)) {
      note("heterrorvariablelocation",
           "counts and populations are found by their names")
    }
    can <- switch(het, constant = TRUE,
                  se = !is.null(a$se) || run == "calculated",
                  poisson = is.null(out$adjust) && (
                    identical(a$type, "count") ||
                      (identical(a$type, "crude_rate") && has_counts)))
    if (can) {
      a$variance <- het
      if (het != "se") a$se <- NULL
      if (het == "poisson" && identical(a$type, "crude_rate")) {
        a$count <- roles$count
        a$population <- roles$population
      }
    } else {
      note("heterror", if (het == "se" && !is.null(a$y)) {
        paste0("no column holds the standard errors of `", a$y, "`")
      } else {
        "the file lacks the columns this needs"
      }, TRUE)
    }
  } else {
    if (!is.null(loc)) {
      note("heterrorvariablelocation", "no error option is given")
    }
    other <- vars$name[vars$stat & grepl("standard error", tolower(vars$label))]
    if (!is.null(a$y) && is.null(a$se) && length(other)) {
      message("No standard error is used: it is not clear that `",
              paste(other, collapse = "`, `"), "` belongs to `", a$y,
              "`. Give it as `se` in jp_run() if it does.")
    }
  }
  out$arguments <- a
  out
}
