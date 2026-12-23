# Settings read from the files of other programs: which column has which
# role, and the matching arguments of joinpoint() and jp_control(). They
# travel with the data as the attribute "joinpoint".

# Collects what a file holds that joinpoint() does not use. `alters` marks
# the settings that would change the analysis.
jp_setting_log <- function() {
  rows <- list()
  list(
    add = function(setting, value, reason, alters = FALSE) {
      rows[[length(rows) + 1L]] <<- data.frame(
        setting = setting, value = paste(value, collapse = ", "),
        reason = reason, alters = alters
      )
    },
    get = function() {
      if (length(rows)) {
        do.call(rbind, rows)
      } else {
        data.frame(setting = character(), value = character(),
                   reason = character(), alters = logical())
      }
    }
  )
}

# Values come from a file, so long ones are shortened for display.
jp_shorten <- function(x, n = 60L) {
  ifelse(nchar(x) > n, paste0(substr(x, 1L, n - 3L), "..."), x)
}

jp_report_unused <- function(unused, file) {
  lines <- paste0("  ", jp_shorten(unused$setting), " = ",
                  jp_shorten(unused$value), ": ", unused$reason)
  if (any(!unused$alters)) {
    message("Not used from ", basename(file), ":\n",
            paste(lines[!unused$alters], collapse = "\n"))
  }
  if (any(unused$alters)) {
    warning("Settings in ", basename(file), " that change the analysis but ",
            "are not applied:\n",
            paste(lines[unused$alters], collapse = "\n"), call. = FALSE)
  }
}

# Keeps the control settings that jp_control() accepts; the others are
# recorded, so that one bad value in a file does not stop the import.
jp_valid_control <- function(control, log) {
  ok <- vapply(names(control), function(nm) {
    tryCatch({
      do.call(jp_control, control[nm])
      TRUE
    }, error = function(e) FALSE)
  }, logical(1))
  for (nm in names(control)[!ok]) {
    log$add(nm, format(control[[nm]]), "outside the range of jp_control()",
            TRUE)
  }
  control[ok]
}

#' Settings that came with imported data
#'
#' Data read by [read_seerstat()] carry the roles of their columns and the
#' settings found in the dictionary. `jp_settings()` returns them, and
#' `jp_run()` fits the joinpoint model they describe.
#'
#' `jp_run()` calls [joinpoint()] with the arguments in the settings. When
#' the settings ask for age adjusted rates calculated from age specific
#' counts, [age_adjust()] is applied first. Arguments in `...` replace those
#' of the file. A new `y` drops the standard errors of the old one unless
#' `se` is given too, and has the type that its name shows unless `type` is
#' given. Poisson variance or a Poisson or binomial `family` uses the count
#' and population columns.
#'
#' The settings are an attribute of the data, which some operations keep and
#' others, such as [subset()], drop. When they are lost, give the original
#' object and the changed data as `data`.
#'
#' @param object Imported data, or their settings.
#' @param data Data to fit instead of the imported data, with the same
#'   column names, for example a selection of its rows.
#' @param ... Arguments of [joinpoint()] or [jp_control()] that replace the
#'   settings of the file. Columns are given as character strings.
#' @return `jp_settings()` returns a list of class `jp_settings` with
#'   \describe{
#'     \item{`roles`}{The columns found for each role.}
#'     \item{`arguments`, `control`}{Arguments for [joinpoint()] and
#'       [jp_control()]. Settings that are not in the file are left out, so
#'       the defaults of this package apply.}
#'     \item{`adjust`}{Columns for the age adjustment, or `NULL`.}
#'     \item{`unused`}{Settings that are not applied, with the reason.
#'       `alters` is `TRUE` for those that would change the analysis.}
#'     \item{`session`}{Description of the file: type of session, title and
#'       database.}
#'     \item{`flags`}{Footnote symbols removed from the values, by row of the
#'       file, or `NULL`.}
#'   }
#'   `jp_run()` returns an object of class `joinpoint`.
#' @export
#' @examples
#' dic <- file.path(tempdir(), "rates.dic")
#' writeLines(c(
#'   "[System]", "Output filename=C:\\Data\\rates.txt",
#'   "[Session Options]", "Type=Rate", "Maximum joinpoints=2",
#'   "[Export Options]", "Field delimiter=comma",
#'   "[Variables]", "Var1Name=Sex", "Var1Dimension=Row",
#'   "Var2Name=Year of diagnosis", "Var2Dimension=Row",
#'   "Var3Name=Crude Rate",
#'   "[Format=Sex]", "0=Male", "1=Female"
#' ), dic)
#' d <- expand.grid(year = 2000:2015, sex = 0:1)
#' d$rate <- round(50 * exp(-0.02 * (d$year - 2000) + 0.01 * sin(d$year)), 3)
#' writeLines(paste(d$sex, d$year, d$rate, sep = ","),
#'            file.path(tempdir(), "rates.txt"))
#'
#' rates <- read_seerstat(dic)
#' jp_settings(rates)
#' jp_run(rates, ci_method = "parametric")
#' male <- subset(rates, Sex == "Male")
#' jp_run(rates, data = male, ci_method = "parametric", n_grid = 1)
jp_settings <- function(object) {
  if (inherits(object, "jp_settings")) {
    return(object)
  }
  s <- attr(object, "joinpoint", exact = TRUE)
  if (!inherits(s, "jp_settings")) {
    stop("No joinpoint settings found. They come with imported data and are ",
         "lost in some operations, such as subset(): give the original ",
         "object, and the changed data as `data`.", call. = FALSE)
  }
  s
}

#' @rdname jp_settings
#' @export
jp_run <- function(object, data = NULL, ...) {
  s <- jp_settings(object)
  if (is.null(data)) data <- if (is.data.frame(object)) object else s$data
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame with the columns named in the ",
         "settings.", call. = FALSE)
  }
  new <- list(...)
  known <- setdiff(names(formals(joinpoint)), "data")
  ctrl <- names(formals(jp_control))
  if (length(new) && (is.null(names(new)) ||
                      !all(names(new) %in% c(known, ctrl)))) {
    stop("Arguments in `...` must be named arguments of joinpoint() or ",
         "jp_control(). Not known: ",
         toString(setdiff(names(new) %||% "(no name)", c(known, ctrl))), ".",
         call. = FALSE)
  }
  is_ctrl <- names(new) %in% ctrl
  if (any(is_ctrl) && "control" %in% names(new)) {
    stop("Give either `control` or single control settings.", call. = FALSE)
  }
  control <- new$control %||%
    do.call(jp_control, jp_replace(s$control, new[is_ctrl]))
  new <- new[!is_ctrl & names(new) != "control"]
  args <- s$arguments
  calculated <- !is.null(s$adjust) &&
    !any(c("y", "count", "population", "family") %in% names(new))
  if (calculated) {
    by <- if ("by" %in% names(new)) new$by else args$by
    rate_per <- new$rate_per %||% args$rate_per %||% 100000
    # The column names are strings, which age_adjust() accepts.
    data <- eval(as.call(c(
      list(quote(age_adjust), quote(data), x = new$x %||% args$x, by = by,
           rate_per = rate_per),
      s$adjust
    )))
    args$y <- "rate"
    args$se <- "se"
    args$type <- "rate"
  }
  args <- jp_replace(args, new)
  args <- jp_match_columns(args, new, s$roles)
  if (is.null(args$x)) {
    stop("The file does not say which column is the independent variable; ",
         "give it as `x`, for example jp_run(object, x = \"Year\").",
         call. = FALSE)
  }
  if (is.null(args$y) && is.null(args$count)) {
    stop("The file does not say which column is the dependent variable; ",
         "give it as `y`.", call. = FALSE)
  }
  # Built as a call so that the call kept in the fit stays short.
  eval(as.call(c(list(quote(joinpoint), data = quote(data)), args,
                 list(control = quote(control)))))
}

# Replaces elements; unlike modifyList(), a NULL is kept as a value, so
# `kmax = NULL` asks for the default again.
jp_replace <- function(old, new) {
  c(old[setdiff(names(old), names(new))], new)
}

# Makes the response, standard error and count columns agree with what the
# caller replaced.
jp_match_columns <- function(args, new, roles) {
  given <- names(new)
  if ("y" %in% given && !"type" %in% given) {
    # The type and a variance from counts belong to the old response.
    type <- jp_statistic_type(new$y %||% "")
    if (!is.na(type)) args$type <- type
    if (identical(args$variance, "poisson") && !"variance" %in% given &&
        !type %in% c("crude_rate", "count")) {
      message("Poisson variance is for counts and crude rates and is not ",
              "used with the new `y`.")
      args$variance <- NULL
      for (nm in setdiff(c("count", "population"), given)) args[[nm]] <- NULL
    }
  }
  if ("y" %in% given && !"se" %in% given && !is.null(args$se)) {
    message("The standard errors of the file belong to another column and ",
            "are not used with the new `y`; give `se` if there are any.")
    args$se <- NULL
    if (!"variance" %in% given) args$variance <- NULL
  }
  counts <- function(a) {
    if (!"count" %in% given) a$count <- roles$count
    if (!"population" %in% given) a$population <- roles$population
    a
  }
  if (!identical(args$family %||% "gaussian", "gaussian")) {
    for (nm in setdiff(c("y", "se", "variance", "type"), given)) {
      args[[nm]] <- NULL
    }
    args <- counts(args)
  } else if (identical(args$variance, "poisson")) {
    if (!"se" %in% given) args$se <- NULL
    args <- counts(args)
  }
  args
}

#' @export
print.jp_settings <- function(x, ...) {
  show <- function(fun, args) {
    if (!length(args)) return(paste0(fun, "()"))
    val <- vapply(args, function(a) {
      paste(deparse(a, width.cutoff = 500L), collapse = "")
    }, character(1))
    paste0(fun, "(\n", paste0("  ", names(args), " = ", val,
                              collapse = ",\n"), "\n)")
  }
  cat("Joinpoint settings from", x$source, "\n")
  for (nm in names(x$session)) {
    cat(" ", nm, ": ", jp_shorten(x$session[[nm]], 70L), "\n", sep = "")
  }
  cat("\n")
  if (!is.null(x$adjust)) cat(show("age_adjust", x$adjust), "\n", sep = "")
  cat(show("joinpoint", x$arguments), "\n", sep = "")
  cat(show("jp_control", x$control), "\n", sep = "")
  if (nrow(x$unused)) {
    cat("\nNot applied:\n")
    cat(paste0("  ", jp_shorten(x$unused$setting), " = ",
               jp_shorten(x$unused$value), ": ", x$unused$reason, "\n"),
        sep = "")
  }
  invisible(x)
}
