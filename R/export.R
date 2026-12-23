#' Export joinpoint results
#'
#' Writes the result tables of a joinpoint fit to delimited text files, one
#' file per table: data and modeled values, APCs, AAPCs, joinpoint
#' locations, model estimates, model selection (criteria, permutation tests,
#' data dependent selection, MADWD and the final selected models with their
#' search limits), coefficient covariances, jump estimates, pairwise and
#' AAPC comparisons, projections, clustering tables, skipped cohorts, the centered
#' covariate design, a supplied covariance matrix and every setting of the
#' run, including those of the comparison (named `comparison_...`), the
#' projection (`projection_...`) and the clustering (`cluster_...`).
#' `saveRDS()` keeps the complete fitted object.
#'
#' The rows and columns of the supplied covariance matrix are in the order of
#' the observations of the final model in `Data`, excluded ones included,
#' whatever their order in the input. The two files can be used together to
#' fit the model again.
#'
#' The files of an earlier export to the same directory with the same
#' prefix that this export does not write (tables that do not apply to this
#' fit) are removed, so the directory always holds one consistent set.
#'
#' `format = "xlsx"` writes the same tables to one Excel workbook,
#' `<prefix>.xlsx`, with one sheet per table (this needs the writexl
#' package, not Excel). Missing values are empty cells there.
#'
#' @section Layout of the NCI Joinpoint software:
#' `layout = "nci"` writes the files that the NCI Joinpoint software exports,
#' for scripts and spreadsheets that read them: `Data`, `APC`, `AAPC`,
#' `Model.Estimates`, `Model.Selection`, `Final.Selected.Model` and, for a
#' jump model, `Jump.Model`, named `<prefix>.Export.<table>.txt`. The help
#' system of the software describes the files and the choices offered here,
#' but not their columns; names, order and meaning of the columns were taken
#' from files exported by the software that its users
#' published with their analyses. In particular:
#'
#' * Segments are numbered from 0. In `Data` the column `Model` holds the
#'   modeled values and `Joinpoints` the number of joinpoints; an observation
#'   on a joinpoint is marked in `Flag` and has no APC, and an asterisk
#'   follows an APC that differs significantly from zero. Joinpoints between
#'   observations are found in `Model.Estimates` only.
#' * `Model.Selection` holds the sequence of tests for the permutation test
#'   and the criteria of every model for the other methods. The number of
#'   permutations includes the observed data, except for a test that stopped
#'   early, where it is the number of simulated data sets. The modified BIC, the weighted
#'   BIC of `method = "wbic_alt"` and the measures of the data dependent
#'   selection have no known column.
#'
#' The files hold results of this package under the settings of the fit; they
#' are not output of the NCI software. Parametric intervals of AAPCs over
#' several segments and of joinpoints follow `aapc_variance` and `tau_limits`
#' of [jp_control()], whose defaults differ from the software's.
#'
#' These columns are filled differently:
#'
#' * The covariances and correlations in `Model.Estimates` are those of the
#'   intercept and slope of the segment of the row. In the published files
#'   this holds for models without joinpoints; for others the values differ
#'   and do not agree with the standard errors in the same row.
#' * `Auto Corr` is `Uncorrelated` or the autocorrelation; how the software
#'   writes the latter could not be confirmed. The same holds for the
#'   `AAPC Index` of ranges other than `Full Range`, which has the range
#'   name of [aapc()].
#' * `#Param` and `DF` count the coefficient of a jump model. With
#'   `known_variance = TRUE` the intervals and p values use the degrees of
#'   freedom `variance_df` of the fit, not `DF`.
#' * The comparability ratio in `Jump.Model` has the test and the limits of
#'   [jump_estimates()]; the published files show a separate test of the ratio.
#' * Excluded observations are rows of `Data` with their modeled value.
#' * Statistics that empirical quantile intervals do not have are missing.
#' * Numbers have up to 15 significant digits unless `digits` is given; the
#'   software writes the decimals chosen for its display.
#'
#' * A response calculated from counts and populations is named `observed`,
#'   as in [as.data.frame.joinpoint()].
#' * A workbook (`format = "xlsx"`) has the same columns, but its name,
#'   `<prefix>.nci.xlsx`, and the names of its sheets are those of this
#'   package, since no public source shows them.
#'
#' The columns `APC 95% LCL`, `Joinpoint 95% LCL` and their upper limits name
#' their level, and no published file shows them for another one. Fits with
#' `alpha_apc` or `alpha_joinpoint` other than 0.05 are therefore refused.
#'
#' Results without a published example of their columns are left out, with a
#' message: the data dependent selection, the minimum difference worth
#' detecting, a supplied comparability ratio, comparisons, clustering and the
#' run summary, all of which the default layout has. Likelihood fits and covariates have no counterpart.
#'
#' @param object A `joinpoint` or `jp_cluster` object.
#' @param dir Output directory (created if needed).
#' @param prefix File name prefix, without a folder.
#' @param model `"all"` (every fitted model) or `"final"`.
#' @param comparison Optional result of [jp_compare()] to export with the
#'   fit.
#' @param sep Field separator of text files, for example `","`, `";"` or
#'   `"\t"`.
#' @param layout `"joinpoint"`, the tables of this package, or `"nci"`, those
#'   of the NCI Joinpoint software (see the section below).
#' @param format `"txt"`, one text file per table, or `"xlsx"`, one Excel
#'   workbook.
#' @param missing Text for missing values in text files, for example `"."`
#'   for SAS.
#' @param eol Line ends of text files: `"native"` (those of this computer),
#'   `"unix"` or `"windows"`.
#' @param dec Decimal separator of text files, `"."` or `","`.
#' @param digits Number of decimals, or `NULL` for full precision. Whole
#'   numbers and values of the time variable are not affected; the limits of
#'   joinpoints, which can lie between them, are rounded.
#' @param quote_labels With the NCI layout, put by-variable labels in quotes.
#' @param flags With the NCI layout, the columns of `Data` that mark the
#'   joinpoints (`"joinpoint"`) and give the final model (`"final"`); `NULL`
#'   removes both.
#' @param repeat_header With the NCI layout, repeat the variable names in
#'   text files before each cohort.
#' @param projection Optional result of [jp_project()] to export with the
#'   fit.
#' @return The paths of the written files, invisibly.
#' @references National Cancer Institute. Joinpoint Help System: Exporting
#'   Results to Text.
#'   <https://surveillance.cancer.gov/help/joinpoint/viewing-results/exporting-results-from-joinpoint-output-item>
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' dir <- file.path(tempdir(), "joinpoint-example")
#' files <- jp_export(fit, dir)
#' basename(files)
#' # Files as the NCI Joinpoint software writes them, for SAS
#' nci <- jp_export(fit, dir, layout = "nci", missing = ".", sep = "\t")
#' basename(nci)
#' unlink(dir, recursive = TRUE)
#' @export
jp_export <- function(object, dir, prefix = "joinpoint",
                      model = c("all", "final"), comparison = NULL,
                      sep = ",", layout = c("joinpoint", "nci"),
                      format = c("txt", "xlsx"), missing = "NA",
                      eol = c("native", "unix", "windows"), dec = ".",
                      digits = NULL, quote_labels = TRUE,
                      flags = c("joinpoint", "final"),
                      repeat_header = FALSE, projection = NULL) {
  model <- match.arg(model)
  layout <- match.arg(layout)
  format <- match.arg(format)
  eol <- match.arg(eol)
  text <- function(v) is.character(v) && length(v) == 1L && !is.na(v)
  if (!text(sep) || nchar(sep) != 1L || !text(missing) ||
      !text(dec) || !dec %in% c(".", ",")) {
    stop("`sep` must be one character, `missing` a text and `dec` \".\" or ",
         "\",\".", call. = FALSE)
  }
  if (format == "txt" && sep == dec) {
    stop("`sep` and `dec` must differ.", call. = FALSE)
  }
  if (!is.null(digits) &&
      !(is.numeric(digits) && length(digits) == 1L && digits %in% 0:15)) {
    stop("`digits` must be NULL or a whole number from 0 to 15.",
         call. = FALSE)
  }
  if (!(isTRUE(quote_labels) || isFALSE(quote_labels)) ||
      !(isTRUE(repeat_header) || isFALSE(repeat_header)) ||
      !all(flags %in% c("joinpoint", "final"))) {
    stop("`quote_labels` and `repeat_header` must be TRUE or FALSE and ",
         "`flags` a choice of \"joinpoint\" and \"final\".", call. = FALSE)
  }
  if (format == "xlsx" && !requireNamespace("writexl", quietly = TRUE)) {
    stop("Excel files need the package 'writexl'; install it with ",
         "install.packages(\"writexl\").", call. = FALSE)
  }
  cluster <- NULL
  if (inherits(object, "jp_cluster")) {
    cluster <- object
    object <- object$fit
  }
  stopifnot(inherits(object, "joinpoint"))
  # The files are written to `dir` and named <prefix>.<table>.txt, so the
  # prefix is one plain file name component (no path).
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) ||
      !nzchar(prefix) || grepl("[/\\\\:]", prefix) ||
      prefix %in% c(".", "..")) {
    stop("`prefix` must be a file name without a folder.", call. = FALSE)
  }
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  num <- jp_num_text(digits, if (format == "xlsx") "." else dec)
  tables <- if (layout == "nci") {
    left_out <- c(
      if (!is.null(comparison)) "comparisons",
      if (!is.null(cluster)) "clustering",
      if (!is.null(projection)) "projections",
      if (object$settings$method == "dds") "data dependent selection",
      if (!is.null(object$settings$comparability_ratio)) {
        "the supplied comparability ratio"
      },
      if (isTRUE(object$settings$control$madwd > 0)) {
        "minimum difference worth detecting"
      }
    )
    if (length(left_out)) {
      message("Not written in the NCI layout: ", toString(left_out),
              ". Use layout = \"joinpoint\" for these results.")
    }
    jp_nci_tables(object, model, flags, num)
  } else {
    jp_export_tables(object, model, comparison, cluster, projection)
  }
  stem <- if (layout == "nci") paste0(prefix, ".Export") else prefix
  empty <- vapply(tables, is.null, logical(1))
  # Text files of the NCI layout round their numbers when they are written.
  if (layout == "joinpoint" || format == "xlsx") {
    tables[!empty] <- lapply(tables[!empty], jp_set_decimals, digits,
                             object$settings$x)
    # The locations of joinpoints are values of the time variable.
    if (!is.null(tables$Joinpoints)) {
      tables$Joinpoints$estimate <- joinpoints(object, model)$estimate
    }
  }
  if (format == "xlsx") {
    path <- file.path(dir, paste0(prefix, if (layout == "nci") ".nci",
                                  ".xlsx"))
    # No public source shows the sheet names of the NCI software: the sheets
    # are named like the tables of this package.
    own <- c(APC = "APCs", AAPC = "AAPCs")
    at <- names(tables) %in% names(own)
    names(tables)[at] <- own[names(tables)[at]]
    writexl::write_xlsx(tables[!empty], path)
    return(invisible(path))
  }
  path_of <- function(names) file.path(dir, paste0(stem, ".", names, ".txt"))
  stale <- path_of(names(tables)[empty])
  # A prefix with brackets or stars is a name, not a pattern for other files.
  unlink(path.expand(stale[file.exists(stale)]), expand = FALSE)
  tables <- tables[!empty]
  paths <- path_of(names(tables))
  eol <- switch(eol, unix = "\n", windows = "\r\n",
                native = if (.Platform$OS.type == "windows") "\r\n" else "\n")
  for (i in seq_along(tables)) {
    if (layout == "nci") {
      jp_write_nci(tables[[i]], paths[i], object$by, object$settings$x, num,
                   sep, missing, eol, quote_labels, repeat_header)
    } else {
      jp_write_text(tables[[i]], paths[i], sep, missing, eol, dec)
    }
  }
  invisible(paths)
}

jp_write_text <- function(tab, path, sep, missing, eol, dec) {
  # A binary connection writes the line ends as they are.
  con <- file(path, "wb")
  on.exit(close(con))
  utils::write.table(tab, con, sep = sep, row.names = FALSE, quote = TRUE,
                     na = missing, eol = eol, dec = dec, qmethod = "double")
}

# Rounds the statistics of a table, but not values of the time variable.
jp_set_decimals <- function(tab, digits, x) {
  if (is.null(digits)) {
    return(tab)
  }
  exact <- c(jp_nci_exact(x), "x", "start", "end")
  for (nm in setdiff(names(tab), exact)) {
    if (is.double(tab[[nm]])) tab[[nm]] <- round(tab[[nm]], digits)
  }
  tab
}

# Every result table of the package; NULL for those that do not apply.
jp_export_tables <- function(object, model, comparison, cluster,
                             projection) {
  ms <- model_selection(object)
  s <- object$settings
  s$control$eq_support <- jp_eq_support(s$control)
  # The variance option is not used with a supplied covariance matrix.
  if (!is.null(s$vcov)) s$variance <- "supplied covariance"
  flat <- c(list(by = object$by), s[setdiff(names(s), c("control", "vcov"))],
            s$control,
            jp_step_settings("comparison", attr(comparison, "settings")),
            jp_step_settings("projection", if (!is.null(projection)) {
              how <- attributes(projection)[c("trend", "last", "level", "model")]
              if (!identical(how$trend, "average")) how["last"] <- list(NULL)
              how
            }),
            jp_step_settings("cluster", cluster$settings),
            list(package_version = as.character(utils::packageVersion("joinpoint"))))
  settings <- data.frame(
    setting = names(flat),
    value = vapply(flat, jp_setting_text, character(1))
  )
  covariance <- jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      V <- jp_vcov(mm)
      cbind(jp_model_cols(f, mm),
            data.frame(row = rownames(V)[row(V)], column = colnames(V)[col(V)],
                       covariance = as.vector(V)))
    }))
  }, model)
  list(
    Data = as.data.frame(object, model = model),
    APCs = apc(object, model),
    AAPCs = aapc(object, model),
    Joinpoints = joinpoints(object, model),
    Model.Estimates = model_estimates(object, model),
    Coefficient.Covariance = covariance,
    Model.Selection = ms$criteria,
    Permutation.Tests = ms$tests,
    Selection.Results = ms$dds,
    MADWD = ms$madwd,
    Final.Selected.Model = ms$selected,
    Jump.Model = jump_estimates(object, model),
    Comparison = if (!is.null(comparison)) jp_plain(comparison),
    AAPC.Comparison = attr(comparison, "aapc"),
    Projection = if (!is.null(projection)) jp_plain_projection(projection),
    Final.Cluster = cluster$clusters,
    Cluster.Summary = cluster$selection,
    Cluster.MADWD = cluster$madwd,
    Skipped.Cohorts = object$skipped,
    Covariate.Design = jp_collect(object, function(f, m) {
      if (!is.null(f$covariates)) {
        data.frame(x = f$data$x, f$covariates, check.names = FALSE)
      }
    }),
    Supplied.Covariance = jp_export_vcov(object),
    Run.Summary = settings
  )
}

# Settings of a comparison, projection or clustering, named after the step so
# that they stay apart from those of the fit.
jp_step_settings <- function(step, settings) {
  if (length(settings)) names(settings) <- paste0(step, "_", names(settings))
  settings
}

# A setting as text. Numbers have as many digits as they need to be read back
# unchanged.
jp_setting_text <- function(v) {
  if (is.null(v)) return("")
  if (inherits(v, "formula")) return(paste(deparse(v), collapse = " "))
  if (is.list(v)) {
    # Several ranges, or the groupings of a clustering.
    return(if (all(vapply(v, is.numeric, logical(1)))) {
      paste(vapply(v, jp_setting_text, character(1)), collapse = "; ")
    } else {
      paste(trimws(deparse(v, width.cutoff = 500L)), collapse = " ")
    })
  }
  txt <- as.character(v)
  if (is.double(v)) {
    ok <- is.finite(v)
    txt[ok] <- formatC(v[ok], digits = 15, format = "g", width = 1)
    long <- ok
    long[ok] <- as.numeric(txt[ok]) != v[ok]
    txt[long] <- formatC(v[long], digits = 17, format = "g", width = 1)
  }
  if (!is.null(names(v))) txt <- paste0(names(v), "=", txt)
  paste(txt, collapse = " ")
}

# The supplied covariance in the order of the exported observations: the
# input can have another order, and rows that belong to no fitted cohort.
jp_export_vcov <- function(object) {
  V <- object$settings$vcov
  if (is.null(V)) {
    return(NULL)
  }
  i <- unlist(lapply(object$fits, function(f) f$data$row))
  V <- V[i, i, drop = FALSE]
  dimnames(V) <- list(NULL, paste0("V", seq_along(i)))
  as.data.frame(V)
}
