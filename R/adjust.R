#' Directly age adjusted rates
#'
#' Computes directly age standardized rates and their standard errors from
#' age specific counts and populations. With delay factors the result is
#' the delay adjusted age adjusted rate.
#'
#' For age groups `a` with counts `C_a`, populations `P_a`, delay factors
#' `D_a` and standard population weights `w_a = S_a / sum(S)`, the rate is
#' `M * sum(w_a * D_a * C_a / P_a)` with variance
#' `M^2 * sum(w_a^2 * D_a^2 * C_a / P_a^2)`, assuming Poisson counts.
#'
#' @param data A data frame with one row per age group, time point and
#'   cohort.
#' @param x Column of the independent variable (time).
#' @param count,population Columns of counts and populations.
#' @param age Column of age groups. For clustering their order matters: the
#'   levels of a factor, numeric order, or the leading number of each label
#'   (for example \code{"0-4"}, \code{"5-9"}, \code{"85+"}).
#' @param standard A column of `data` holding the standard population of
#'   each row, a numeric vector named by age group, or the name of one of the
#'   [std_populations], for example `"us2000"` (19 age groups) or
#'   `"us2000_18"` (18 age groups). A column of that name in `data` takes
#'   precedence. With the name of a standard, the age groups are matched by
#'   their limits, so `"5-9"`, `"05-09"` and `"5 to 9 years"` are the same
#'   group.
#' @param by Optional character vector of by-variables.
#' @param delay Optional column of delay factors (1 to 20).
#' @param rate_per Rate multiplier.
#' @return A data frame with the by-variables, `x`, `rate`, `se`, `count`
#'   and `population`, ready for [joinpoint()] with `y = rate, se = se`.
#' @export
#' @examples
#' ages <- subset(std_populations, standard == "segi1960")$age_group
#' d <- expand.grid(year = 2000:2004, age = ages)
#' d$count <- 10 + seq_len(nrow(d)) %% 7
#' d$pop <- 1e5
#' age_adjust(d, year, count, pop, age, standard = "segi1960")
#' age_adjust(d, year, count, pop, age, standard = "canada2011_18")
#'
#' # Any other standard is a vector named by age group
#' std <- stats::setNames(rep(1, length(ages)), ages)
#' age_adjust(d, year, count, pop, age, std)
age_adjust <- function(data, x, count, population, age, standard, by = NULL,
                       delay = NULL, rate_per = 100000) {
  xn <- jp_col(substitute(x), data, "x")
  cn <- jp_col(substitute(count), data, "count")
  pn <- jp_col(substitute(population), data, "population")
  an <- jp_col(substitute(age), data, "age")
  dn <- jp_col(substitute(delay), data, "delay")
  std_expr <- substitute(standard)
  standard <- jp_named_standard(std_expr, standard, data, an)
  std <- jp_std_rows(std_expr, standard, data, an)
  cnt <- data[[cn]]
  pop <- data[[pn]]
  dl <- if (is.null(dn)) rep(1, nrow(data)) else data[[dn]]
  jp_check_age_data(data, xn, an, by, cnt, pop, std, dl, rate_per)
  clash <- intersect(c(by, xn), c("rate", "se", "count", "population"))
  if (length(clash)) {
    stop("The result has the columns rate, se, count and population; ",
         "rename the grouping or time column ", toString(clash), ".",
         call. = FALSE)
  }
  # A bare column name of `data` is not evaluated outside it.
  in_data <- is.name(std_expr) && as.character(std_expr) %in% names(data)
  if (!in_data && is.numeric(standard) && !is.null(names(standard))) {
    extra <- setdiff(names(standard), as.character(data[[an]]))
    if (length(extra)) {
      message("Standardized to the ", length(standard) - length(extra),
              " age groups in the data (of ", length(standard),
              " in `standard`).")
    }
  }
  keys <- data[c(by, xn)]
  out <- lapply(jp_split_keys(keys), function(i) {
    w <- std[i] / sum(std[i])
    data.frame(
      keys[i[1L], , drop = FALSE],
      rate = rate_per * sum(w * dl[i] * cnt[i] / pop[i]),
      se = rate_per * sqrt(sum(w^2 * dl[i]^2 * cnt[i] / pop[i]^2)),
      count = sum(cnt[i]), population = sum(pop[i]), check.names = FALSE
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# A name of `std_populations` that is not a column of `data` becomes the
# vector of that standard, named by the labels of the data where the age
# groups agree. Anything else is returned as it is; a bare column name of
# `data` is not evaluated.
jp_named_standard <- function(expr, standard, data, age) {
  if (is.name(expr) && as.character(expr) %in% names(data)) return(NULL)
  if (!is.character(standard) || length(standard) != 1L ||
      standard %in% names(data)) {
    return(standard)
  }
  all <- joinpoint::std_populations
  s <- all[all$standard %in% standard, ]
  if (!nrow(s)) {
    stop("`standard` is neither a column of `data` nor one of the standard ",
         "populations: ", toString(unique(all$standard)), ".", call. = FALSE)
  }
  lab <- unique(as.character(data[[age]]))
  lab <- lab[!is.na(lab)]
  key <- jp_age_key(lab)
  if (anyDuplicated(key)) {
    stop("Several labels of the same age group: ",
         toString(lab[key %in% key[duplicated(key)]]), ".", call. = FALSE)
  }
  at <- match(key, jp_age_key(s$age_group))
  if (anyNA(at)) {
    fits <- vapply(split(all$age_group, all$standard),
                   function(g) all(key %in% jp_age_key(g)), logical(1))
    stop("Age groups that are not in the standard \"", standard, "\": ",
         toString(lab[is.na(at)]), ".",
         if (any(fits)) paste0(" Standards with the age groups of the data: ",
                               toString(names(fits)[fits]), "."),
         call. = FALSE)
  }
  s$age_group[at] <- lab
  stats::setNames(s$population, s$age_group)
}

# Age labels reduced to their limits: "05-09", "5 to 9 years" and "5-9" are
# "5-9", "85 and over" is "85+", and "<1" is "0".
jp_age_key <- function(x) {
  x <- gsub("years?|yrs?|[[:space:]]", "", tolower(x))
  x <- gsub("to|\u2013", "-", x)
  x <- sub("(andover|andolder|orover|orolder)$", "+", x)
  x <- sub("^(<|under|lessthan)1$", "0", x)
  gsub("(^|-)0+([0-9])", "\\1\\2", x)
}

# Standard population of each row: `standard` names a column of `data` or
# is a vector named by age group.
jp_std_rows <- function(expr, standard, data, age) {
  if (is.name(expr) && as.character(expr) %in% names(data)) {
    return(data[[as.character(expr)]])
  }
  if (is.character(standard) && length(standard) == 1L &&
      standard %in% names(data)) {
    return(data[[standard]])
  }
  if (is.null(names(standard))) {
    stop("`standard` must be a column of `data` or a named vector.",
         call. = FALSE)
  }
  s <- standard[as.character(data[[age]])]
  if (anyNA(s)) {
    stop("Age groups without a standard population: ",
         paste(unique(data[[age]][is.na(s)]), collapse = ", "), call. = FALSE)
  }
  unname(s)
}

# Age specific data must have complete keys, positive populations and
# standard populations, nonnegative counts, delay factors in [1, 20], one
# row per age group and time, the same age groups at every time and in every
# cohort, and a standard population that does not change over time.
jp_check_age_data <- function(data, xn, an, by, cnt, pop, std, dl, rate_per) {
  if (anyNA(data[c(by, xn, an)])) {
    stop("Missing time, age group or by-variable values.", call. = FALSE)
  }
  if (!(is.numeric(rate_per) && length(rate_per) == 1L && is.finite(rate_per) &&
        rate_per > 0)) {
    stop("`rate_per` must be a positive number.", call. = FALSE)
  }
  vals <- cbind(cnt, pop, std, dl)
  if (anyNA(vals) || any(!is.finite(vals)) || any(pop <= 0) || any(cnt < 0) ||
      any(std <= 0) || any(dl < 1 | dl > 20)) {
    stop("Counts, populations, standard populations or delay factors are ",
         "missing or invalid.", call. = FALSE)
  }
  cohort <- if (length(by)) {
    jp_key_factor(data[by])
  } else {
    factor(rep(1L, nrow(data)))
  }
  if (anyDuplicated(data.frame(cohort, data[[xn]], data[[an]]))) {
    stop("Duplicated age group and time combinations.", call. = FALSE)
  }
  ages <- sort(unique(as.character(data[[an]])))
  for (g in split(seq_len(nrow(data)), cohort)) {
    tab <- table(data[[xn]][g], factor(data[[an]][g], ages))
    if (any(tab == 0)) {
      stop("Every age group needs a row at every time in every cohort.",
           call. = FALSE)
    }
    if (any(tapply(std[g], as.character(data[[an]][g]),
                   function(v) diff(range(v))) > 0)) {
      stop("The standard population of an age group varies over time.",
           call. = FALSE)
    }
  }
  invisible(TRUE)
}
