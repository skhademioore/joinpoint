# Yearly estimates from the records of a survey, through the survey package.

#' Yearly estimates from survey records
#'
#' Calculates the yearly means, proportions, ratios or totals of a survey
#' from its individual records, with weights, strata, clusters (also of
#' several stages), finite population corrections or replicate weights, and
#' returns them with their covariance between years as data for
#' [joinpoint()]. The survey package does the estimation.
#'
#' **What the design must say about the years.** Surveys that return to the
#' same clusters (areas, schools, households) every year give correlated
#' estimates; surveys that draw new clusters every year do not. The records
#' cannot tell the two apart, because a new sample may use the same cluster
#' numbers again. For a data frame in which cluster numbers occur in several
#' years, `repeated` is therefore required: `TRUE` if equal numbers are the
#' same clusters, `FALSE` if every year is a new sample. The strata are then
#' taken within the years. A design object is used as it is: with new samples it
#' should have the year as part of its strata, for example
#' `strata = ~interaction(year, stratum)` with `nest = TRUE`, and with the
#' same clusters it should not.
#'
#' **Subgroups.** Years, by-variables and age groups are treated as domains:
#' the variance counts all clusters of the design, also those without a
#' member of the subgroup. Do not remove records before the call; select
#' them with a by-variable. Records with a missing outcome are also left out
#' as a domain. This assumes that they are like the others of
#' their year and group; otherwise impute them first and use [jp_pool()].
#'
#' **Strata with one cluster** give no variance between clusters. The
#' function stops and names them, unless `lonely_psu` or the option
#' `survey.lonely.psu` says what to do: `"adjust"` compares the cluster with
#' the mean of all clusters (cautious), `"average"` gives the stratum the
#' average variance of the others, and `"certainty"` and `"remove"` leave it
#' out, which is right only for clusters that were certain to be in the
#' sample. Joining similar strata before the analysis is often better.
#'
#' **Age standardization.** With `age` and `standard` the estimates are
#' `sum(w_a * p_a)`, with `p_a` the estimate of age group `a` and `w_a` the
#' share of the standard population. The covariance follows from that of all
#' age groups and years. Every age group needs records in every year and series.
#'
#' The degrees of freedom are the clusters less the strata. When a series is
#' present in only some of the clusters they are counted in those, and the
#' smallest number of all series is used. As in [jp_survey()], a warning is
#' given when they are too few for the covariance; `smooth = TRUE` stabilizes
#' it.
#'
#' @param data A data frame with one row per person (or other unit), or a
#'   design made with `svydesign()` or `svrepdesign()` of the survey package.
#' @param x,y Columns of the time variable and the outcome. For a proportion
#'   the outcome is 0 or 1 (or logical).
#' @param by Optional character vector of by-variables, which define the
#'   series.
#' @param denominator Optional column: the estimate is the ratio of the
#'   totals of `y` and `denominator`.
#' @param statistic `"mean"` (also for proportions) or `"total"`.
#' @param weights,cluster,strata,fpc For a data frame: one sided formulas as
#'   in `survey::svydesign()`, for example `cluster = ~area + household` for
#'   two stages. `weights` is required (`~1` for equal weights). Without
#'   `cluster` the records are the sampling units.
#' @param repeated For a data frame: do equal cluster numbers in different
#'   years stand for the same clusters? See Details.
#' @param age Optional column of age groups.
#' @param standard With `age`: the name of one of the [std_populations] or a
#'   vector named by age group, as in [age_adjust()].
#' @param lonely_psu What to do with strata that have one cluster; see
#'   Details.
#' @param scale,smooth See [jp_survey()].
#' @return A data frame of class `jp_estimates`, as from [jp_survey()].
#' @seealso [jp_survey()] for tables made with `svyby()`, [joinpoint()]
#' @export
#' @examplesIf requireNamespace("survey", quietly = TRUE)
#' # 40 areas in 10 strata visited every year, 10 people in each
#' set.seed(1)
#' d <- expand.grid(person = 1:10, area = 1:40, year = 2011:2020)
#' d$stratum <- (d$area - 1) %/% 4
#' d$weight <- 100 + 10 * d$stratum
#' level <- rnorm(40, 0, 0.4)
#' d$smoker <- rbinom(nrow(d), 1, plogis(-1 - 0.05 * (d$year - 2011) +
#'                                         level[d$area]))
#' smoking <- jp_survey_records(d, year, smoker, weights = ~weight,
#'                              cluster = ~area, strata = ~stratum,
#'                              repeated = TRUE)
#' fit <- joinpoint(smoking, kmax = 1, ci_method = "parametric")
#' apc(fit)
jp_survey_records <- function(data, x, y, by = NULL, denominator = NULL,
                              statistic = c("mean", "total"), weights = NULL,
                              cluster = NULL, strata = NULL, fpc = NULL,
                              repeated = NULL, age = NULL, standard = NULL,
                              scale = c("response", "logit"), smooth = FALSE,
                              lonely_psu = NULL) {
  statistic <- match.arg(statistic)
  scale <- match.arg(scale)
  if (!requireNamespace("survey", quietly = TRUE)) {
    stop("Package survey is needed for survey records.", call. = FALSE)
  }
  is_design <- inherits(data, c("survey.design2", "svyrep.design"))
  if (!is_design && !is.data.frame(data)) {
    stop("`data` must be a data frame of records or a design made with ",
         "svydesign() or svrepdesign() (not a database).", call. = FALSE)
  }
  vars <- if (is_design) data$variables else data
  xn <- jp_col(substitute(x), vars, "x")
  yn <- jp_col(substitute(y), vars, "y")
  dn <- jp_col(substitute(denominator), vars, "denominator")
  an <- jp_col(substitute(age), vars, "age")
  if (length(by)) by <- jp_col(by, vars, "by")
  if (is.null(an) != is.null(standard)) {
    stop("Age standardization needs both `age` and `standard`.",
         call. = FALSE)
  }
  if (statistic == "total" && (!is.null(an) || !is.null(dn))) {
    stop("Totals cannot be age standardized and have no `denominator`.",
         call. = FALSE)
  }
  for (v in c(yn, dn)) {
    if (!is.numeric(vars[[v]]) && !is.logical(vars[[v]])) {
      stop("`", v, "` must be numeric or logical; for a proportion use 0 ",
           "and 1.", call. = FALSE)
    }
  }
  time <- jp_numeric_time(vars[[xn]], xn)
  if (is_design) {
    if (!is.null(weights) || !is.null(cluster) || !is.null(strata) ||
        !is.null(fpc) || !is.null(repeated)) {
      stop("The design already has its weights, clusters and strata.",
           call. = FALSE)
    }
    des <- data
  } else {
    des <- jp_records_design(data, xn, weights, cluster, strata, fpc,
                             repeated)
  }
  if (!is.null(lonely_psu)) {
    lonely_psu <- match.arg(lonely_psu, c("adjust", "average", "certainty",
                                          "remove"))
    old <- options(survey.lonely.psu = lonely_psu)
    on.exit(options(old))
  }
  jp_check_lonely(des)

  # Domain of the usable records; the design keeps all its clusters.
  need <- vars[c(xn, yn, dn, by, an)]
  ok <- stats::complete.cases(need)
  if (!any(ok)) {
    stop("No record has all of ", toString(names(need)), ".", call. = FALSE)
  }
  if (!all(ok)) {
    message(sum(!ok), " records with missing ",
            toString(names(need)[vapply(need, anyNA, logical(1))]),
            " are left out.")
  }
  keys <- c(by, xn, an)
  cell <- jp_key_factor(need[keys])
  cell[!ok] <- NA
  cell <- droplevels(cell)
  first <- match(levels(cell), cell)
  est <- jp_domain_estimates(des, cell, vars[[yn]],
                             if (!is.null(dn)) vars[[dn]], statistic)
  tab <- need[first, keys, drop = FALSE]
  tab[[xn]] <- time[first]
  if (!is.null(an)) {
    std <- jp_named_standard(NULL, standard, need[ok, ], an)
    st <- jp_standard_matrix(tab, by, xn, an,
                             jp_std_rows(NULL, std, tab, an))
    est <- list(estimate = drop(st$L %*% est$estimate),
                V = st$L %*% est$V %*% t(st$L))
    tab <- tab[st$first, , drop = FALSE]
  }
  o <- do.call(order, unname(tab[c(by, xn)]))
  tab <- tab[o, , drop = FALSE]
  V <- unname(est$V[o, o, drop = FALSE])
  series <- if (length(by)) jp_key_factor(need[by]) else factor(ok)
  series[!ok] <- NA
  df <- min(vapply(levels(droplevels(series)), function(g) {
    survey::degf(des[which(series == g), ])
  }, numeric(1)))
  out <- jp_estimates(tab[by], xn, tab[[xn]], unname(est$estimate[o]),
                      sqrt(diag(V)), V, df)
  jp_finish_estimates(out, df, smooth, scale)
}

# Survey design of a data frame of records. In new samples every year the
# strata, and with nest = TRUE the clusters, are those of the year.
jp_records_design <- function(data, xn, weights, cluster, strata, fpc,
                              repeated) {
  if (is.null(weights)) {
    stop("Give the sampling `weights`, for example `weights = ~weight` ",
         "(`~1` for equal weights).", call. = FALSE)
  }
  parts <- list(weights = weights, cluster = cluster, strata = strata,
                fpc = fpc)
  for (p in names(parts)) {
    f <- parts[[p]]
    if (is.null(f)) next
    if (!inherits(f, "formula") || length(f) != 2L) {
      stop("`", p, "` must be a one sided formula such as ~", p, ".",
           call. = FALSE)
    }
    miss <- setdiff(all.vars(f), names(data))
    if (length(miss)) {
      stop("Column `", miss[1L], "` of `", p, "` not found in `data`.",
           call. = FALSE)
    }
    if (anyNA(data[all.vars(f)])) {
      stop("Missing values in `", p, "`: every record of the design needs ",
           "them.", call. = FALSE)
    }
  }
  if (!is.null(repeated) && !isTRUE(repeated) && !isFALSE(repeated)) {
    stop("`repeated` must be TRUE or FALSE.", call. = FALSE)
  }
  units <- if (!is.null(cluster)) all.vars(cluster)
  if (!length(units)) {
    if (isTRUE(repeated)) {
      stop("`repeated = TRUE` needs `cluster`, the units that are repeated.",
           call. = FALSE)
    }
    cluster <- ~1
    repeated <- FALSE
  }
  if (is.null(repeated)) {
    id <- unique(data[c(all.vars(strata), units[1L], xn)])
    if (anyDuplicated(id[names(id) != xn])) {
      stop("The same cluster numbers occur in several years. Say whether ",
           "they are the same clusters (`repeated = TRUE`, correlated ",
           "years) or a new sample every year (`repeated = FALSE`).",
           call. = FALSE)
    }
    repeated <- FALSE
  }
  # One stratum column per stage, the first one within the year.
  if (!repeated) {
    s <- if (is.null(strata)) list() else {
      as.list(stats::model.frame(strata, data))
    }
    year <- unname(c(list(data[[xn]]), utils::head(s, 1L)))
    s[[1L]] <- jp_key_factor(as.data.frame(year, col.names = seq_along(year)))
    names(s) <- paste0("s", seq_along(s))
    strata <- as.data.frame(s)
  }
  survey::svydesign(ids = cluster, strata = strata, weights = weights,
                    fpc = fpc, data = data, nest = TRUE)
}

# Stops with the names of the strata that have one sampled cluster, unless
# the cluster is the whole stratum or the user has said what to do.
jp_check_lonely <- function(des) {
  if (is.null(des$cluster) ||
      !identical(getOption("survey.lonely.psu", "fail"), "fail")) {
    return(invisible())
  }
  n <- des$fpc$sampsize[, 1L]
  N <- des$fpc$popsize
  bad <- n == 1 & if (is.null(N)) TRUE else N[, 1L] > 1
  if (any(bad)) {
    s <- unique(as.character(des$strata[bad, 1L]))
    stop(length(s), " strata have only one cluster, which gives no variance: ",
         toString(utils::head(s, 5L)), if (length(s) > 5L) ", ...",
         ". Join them with similar strata or choose `lonely_psu`.",
         call. = FALSE)
  }
}

# Estimates of all cells with their joint covariance. A mean is the ratio of
# the totals of y and 1 over the records of the cell. The linearized values
# are zero outside the cell, so that every cluster of the design counts.
jp_domain_estimates <- function(des, cell, y, z, statistic) {
  use <- which(!is.na(cell))
  k <- as.integer(cell)[use]
  y <- as.numeric(y)[use]
  z <- if (is.null(z)) rep(1, length(use)) else as.numeric(z)[use]
  nc <- nlevels(cell)
  sums <- function(v) as.vector(rowsum(v, k))
  one <- function(w) {
    if (statistic == "total") sums(w * y) else sums(w * y) / sums(w * z)
  }
  w <- stats::weights(des, "sampling")
  est <- one(w[use])
  if (inherits(des, "svyrep.design")) {
    reps <- apply(stats::weights(des, "analysis")[use, , drop = FALSE], 2L,
                  one)
    reps <- t(matrix(reps, nc))
    if (!all(is.finite(reps))) {
      stop("Some replicates have no records for a year or group.",
           call. = FALSE)
    }
    V <- survey::svrVar(reps, des$scale, des$rscales, mse = des$mse,
                        coef = est)
    return(list(estimate = est, V = matrix(V, nc)))
  }
  u <- w[use] * if (statistic == "total") y else {
    (y - est[k] * z) / sums(w[use] * z)[k]
  }
  # The variance needs only the sums of the last stage units. Calibrated
  # weights are adjusted record by record.
  id <- if (is.null(des$postStrata)) {
    as.integer(jp_key_factor(data.frame(des$strata, des$cluster)))
  } else {
    seq_along(w)
  }
  first <- which(!duplicated(id))
  first <- first[order(id[first])]
  U <- matrix(0, length(first), nc)
  s <- rowsum(u, (k - 1) * length(first) + id[use])
  U[as.numeric(rownames(s))] <- s
  row <- function(m) if (is.null(m)) NULL else m[first, , drop = FALSE]
  V <- survey::svyrecvar(
    U, row(des$cluster), row(des$strata),
    structure(list(popsize = row(des$fpc$popsize),
                   sampsize = row(des$fpc$sampsize)),
              class = class(des$fpc)),
    postStrata = des$postStrata
  )
  list(estimate = est, V = matrix(V, nc))
}

# Weights that turn the cells of year, series and age group into age
# standardized values: one row per year and series.
jp_standard_matrix <- function(tab, by, xn, an, std) {
  g <- jp_key_factor(tab[c(by, xn)])
  ages <- unique(as.character(tab[[an]]))
  short <- tapply(as.character(tab[[an]]), g, length) < length(ages)
  if (any(short)) {
    i <- match(names(short)[short][1L], g)
    stop("No records in some age groups for ", sum(short), " of ",
         length(short), " years and series, first at ",
         paste(names(tab[c(by, xn)]), "=",
               vapply(tab[i, c(by, xn), drop = FALSE], as.character, ""),
               collapse = ", "), ". Use wider age groups.", call. = FALSE)
  }
  L <- matrix(0, nlevels(g), nrow(tab))
  L[cbind(as.integer(g), seq_len(nrow(tab)))] <- std
  list(L = L / rowSums(L), first = match(levels(g), g))
}
