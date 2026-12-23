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
#' Records without a time are left out as well; when every year is a new
#' sample they belong to no stratum and are removed from the design.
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
#' **Adjustment for covariates.** With `adjust` the yearly values come from a
#' weighted regression of the records of each series, with a separate effect
#' for every year and the covariates: on the log scale with the variance
#' proportional to the mean (`quasipoisson()`), so that proportions keep a
#' log link, or with `scale = "logit"` a logistic regression. The values are
#' the predictions of every year at one `reference`, and their covariance is
#' the design-based one of the regression, as from `survey::svyglm()`. They
#' show how the outcome changes among people with equal covariates. If the
#' trend of the population as a whole is of interest, changes in its
#' composition are part of it: then do not adjust.
#'
#' The effects of the covariates are taken as the same in every year. The
#' reference therefore moves the level of the series and not its percent
#' changes (with `scale = "logit"`, those of the odds); with `smooth = TRUE`
#' this holds only approximately. The assumption is tested against effects
#' that change steadily over the years (Wald test with the degrees of freedom
#' of the design), with a warning when it is rejected at 5%. Separate series
#' for the levels of the covariate (`by`) are then better. A year without any
#' event has no logarithm and is an error here.
#'
#' The degrees of freedom are the clusters less the strata. When a series is
#' present in only some of the clusters they are counted in those, and the
#' smallest number of all series is used. As in [jp_survey()], a warning is
#' given when they are too few for the covariance.
#'
#' Few clusters make the variance of every year uncertain too, and years with
#' a variance that is too small by chance get too much weight, which produces
#' false joinpoints. `smooth = TRUE` therefore draws the correlations towards
#' their average (or zero if that is negative), as in [jp_survey()], and also
#' the variances towards those of independent records times one design effect
#' for the whole series. The weight of the variances is estimated: it is 1 when
#' the design effects of the years differ no more than expected from their
#' degrees of freedom. In simulations with 12 to 40 clusters this brought the
#' number of joinpoints and the APC intervals closer to their nominal values,
#' but not fully.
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
#' @param adjust Optional one sided formula of covariates of the records, for
#'   example `~ sex + age_group`; see Details. Means and proportions only.
#' @param reference With `adjust`: a data frame of one row with the covariate
#'   values of the reference. By default the weighted means of the covariate
#'   columns (for a factor the shares of its levels) over all records used.
#' @param lonely_psu What to do with strata that have one cluster; see
#'   Details.
#' @param scale See [jp_survey()].
#' @param smooth Stabilize a covariance estimated from few clusters; see
#'   Details.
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
#'
#' # Adjusted for sex
#' d$sex <- rep(c("F", "M"), length.out = nrow(d))
#' adjusted <- jp_survey_records(d, year, smoker, weights = ~weight,
#'                               cluster = ~area, strata = ~stratum,
#'                               repeated = TRUE, adjust = ~sex)
#' head(adjusted, 3)
jp_survey_records <- function(data, x, y, by = NULL, denominator = NULL,
                              statistic = c("mean", "total"), weights = NULL,
                              cluster = NULL, strata = NULL, fpc = NULL,
                              repeated = NULL, age = NULL, standard = NULL,
                              scale = c("response", "logit"), smooth = FALSE,
                              lonely_psu = NULL, adjust = NULL,
                              reference = NULL) {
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
  if (!is.null(adjust)) {
    jp_check_formula(adjust, "adjust", vars)
    if (statistic == "total" || !is.null(an) || !is.null(dn)) {
      stop("`adjust` is for means and proportions, without `denominator` ",
           "and age standardization.", call. = FALSE)
    }
    if (any(all.vars(adjust) %in% c(xn, by))) {
      stop("`adjust` must not contain the time or a by-variable.",
           call. = FALSE)
    }
  } else if (!is.null(reference)) {
    stop("`reference` needs `adjust`.", call. = FALSE)
  }
  for (v in c(yn, dn)) {
    if (!is.numeric(vars[[v]]) && !is.logical(vars[[v]])) {
      stop("`", v, "` must be numeric or logical; for a proportion use 0 ",
           "and 1.", call. = FALSE)
    }
  }
  time <- jp_numeric_time(vars[[xn]], xn)
  lost <- is.na(time)
  if (all(lost)) {
    stop("No record has a value of `", xn, "`.", call. = FALSE)
  }
  # New samples every year have their strata within the year, so a record
  # without its year belongs to none of them. The same clusters in every year
  # keep it, outside all domains.
  if (!is_design && !isTRUE(repeated) && any(lost)) {
    message(sum(lost), " records with missing ", xn, " are left out.")
    data <- vars <- data[!lost, , drop = FALSE]
    time <- time[!lost]
  }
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
  need <- vars[unique(c(xn, yn, dn, by, an, all.vars(adjust)))]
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
  series <- if (length(by)) jp_key_factor(need[by]) else factor(ok)
  series[!ok] <- NA
  series <- droplevels(series)
  dfs <- vapply(levels(series), function(g) {
    survey::degf(des[which(series == g), ])
  }, numeric(1))
  est <- if (is.null(adjust)) {
    jp_domain_estimates(des, cell, vars[[yn]],
                        if (!is.null(dn)) vars[[dn]], statistic)
  } else {
    jp_adjusted_estimates(des, cell, series, time, as.numeric(vars[[yn]]),
                          need, adjust, reference, scale, dfs)
  }
  tab <- need[first, keys, drop = FALSE]
  tab[[xn]] <- time[first]
  if (!is.null(an)) {
    std <- jp_named_standard(NULL, standard, need[ok, ], an)
    st <- jp_standard_matrix(tab, by, xn, an,
                             jp_std_rows(NULL, std, tab, an))
    est <- list(estimate = drop(st$L %*% est$estimate),
                V = st$L %*% est$V %*% t(st$L),
                v0 = drop(st$L^2 %*% est$v0))
    tab <- tab[st$first, , drop = FALSE]
    first <- first[st$first]
  }
  o <- do.call(order, unname(tab[c(by, xn)]))
  tab <- tab[o, , drop = FALSE]
  V <- unname(est$V[o, o, drop = FALSE])
  df <- min(dfs)
  if (isTRUE(smooth)) {
    g <- if (length(by)) jp_key_factor(tab[by]) else factor(rep(1, nrow(tab)))
    row <- jp_key_factor(need[c(by, xn)])
    row[!ok] <- NA
    row <- droplevels(row)
    dfr <- jp_cell_df(des, row, rep(df, nlevels(row)))
    V <- jp_smooth_variances(V, est$v0[o], g, dfr[row[first[o]]])
  }
  out <- jp_estimates(tab[by], xn, tab[[xn]], unname(est$estimate[o]),
                      sqrt(diag(V)), V, df)
  years <- max(table(jp_series(out)))
  if (!isTRUE(smooth) && is.null(attr(out, "vcov")) && df < 3 * years) {
    warning("The variances of ", years, " years rest on ", df, " degrees of ",
            "freedom (sampling units less strata), too few for reliable ",
            "estimates; use smooth = TRUE.", call. = FALSE)
  }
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
    jp_check_formula(f, p, data)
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

jp_check_formula <- function(f, arg, data) {
  if (!inherits(f, "formula") || length(f) != 2L) {
    stop("`", arg, "` must be a one sided formula such as ~", arg, ".",
         call. = FALSE)
  }
  miss <- setdiff(all.vars(f), names(data))
  if (length(miss)) {
    stop("Column `", miss[1L], "` of `", arg, "` not found in `data`.",
         call. = FALSE)
  }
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
  u <- w[use] * if (statistic == "total") y else {
    (y - est[k] * z) / sums(w[use] * z)[k]
  }
  v0 <- sums(u^2)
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
    return(list(estimate = est, V = matrix(V, nc), v0 = v0))
  }
  un <- jp_design_units(des)
  U <- matrix(0, un$n, nc)
  s <- rowsum(u, (k - 1) * un$n + un$id[use])
  U[as.numeric(rownames(s))] <- s
  list(estimate = est, V = un$variance(U), v0 = v0)
}

# Variances drawn towards those of independent records (`v0`) times one design
# effect for the series, on the log scale. The weight is the share of the
# spread of the log design effects that is expected from their estimation:
# the log of a variance with `df` degrees of freedom has the variance
# trigamma(df / 2). The correlations do not change.
jp_smooth_variances <- function(V, v0, series, df) {
  v <- diag(V)
  f <- rep(1, length(v))
  for (i in split(seq_along(v), series, drop = TRUE)) {
    i <- i[v[i] > 0 & v0[i] > 0]
    if (length(i) < 2L) next
    r <- log(v[i] / v0[i])
    w <- min(1, mean(trigamma(pmax(df[i], 1) / 2)) / stats::var(r))
    f[i] <- exp(w * (mean(r) - r) / 2)
  }
  V * outer(f, f)
}

# Clusters less strata among the records of each level of `cell`; for
# replicate weights the degrees of freedom of the whole series.
jp_cell_df <- function(des, cell, all) {
  if (inherits(des, "svyrep.design")) {
    return(all)
  }
  use <- which(!is.na(cell) & stats::weights(des, "sampling") != 0)
  n <- function(m) {
    id <- unique(data.frame(cell = cell, unit = m[, 1L])[use, ])
    as.vector(table(id$cell))
  }
  n(des$cluster) - n(des$strata)
}

# The variance needs only the sums of the linearized values in the last stage
# units: `id` is the unit of each record, and `variance()` takes the matrix
# of sums. Calibrated weights are adjusted record by record.
jp_design_units <- function(des) {
  id <- if (is.null(des$postStrata)) {
    as.integer(jp_key_factor(data.frame(des$strata, des$cluster)))
  } else {
    seq_len(nrow(des$cluster))
  }
  first <- which(!duplicated(id))
  first <- first[order(id[first])]
  row <- function(m) if (is.null(m)) NULL else m[first, , drop = FALSE]
  fpc <- structure(list(popsize = row(des$fpc$popsize),
                        sampsize = row(des$fpc$sampsize)),
                   class = class(des$fpc))
  list(id = id, n = length(first), variance = function(U) {
    V <- survey::svyrecvar(U, row(des$cluster), row(des$strata), fpc,
                           postStrata = des$postStrata)
    matrix(V, ncol(U))
  })
}

# Yearly values of every series given the covariates: predictions at the
# reference from a weighted regression with one effect for every year.
jp_adjusted_estimates <- function(des, cell, series, time, y, data, adjust,
                                  reference, scale, dfs) {
  use <- which(!is.na(cell))
  logit <- scale == "logit"
  if (any(y[use] < 0) || (logit && any(y[use] > 1))) {
    stop("`adjust` needs outcomes ", if (logit) "between 0 and 1" else
      "that are not negative", ".", call. = FALSE)
  }
  w <- stats::weights(des, "sampling")
  Z <- jp_reference_design(adjust, data[use, , drop = FALSE], w[use],
                           reference)
  rep <- inherits(des, "svyrep.design")
  un <- if (rep) {
    list(w = stats::weights(des, "analysis"), variance = function(B, b) {
      V <- survey::svrVar(B, des$scale, des$rscales, mse = des$mse, coef = b)
      matrix(V, length(b))
    })
  } else {
    jp_design_units(des)
  }
  nc <- nlevels(cell)
  eta <- v0 <- numeric(nc)
  U <- matrix(0, if (rep) ncol(un$w) else un$n, nc)
  drift <- numeric(0)
  for (g in levels(series)) {
    j <- which(series[use] == g)
    i <- use[j]
    k <- droplevels(cell[i])
    at <- match(levels(k), levels(cell))
    X <- matrix(0, length(i), nlevels(k))
    X[cbind(seq_along(i), as.integer(k))] <- 1
    m <- as.vector(rowsum(w[i] * y[i], as.integer(k)))
    none <- m <= 0 | (logit & m >= as.vector(rowsum(w[i], as.integer(k))))
    if (any(none)) {
      stop("No events", if (logit) ", or only events,", " in ",
           toString(time[i][match(levels(k)[none], k)]), ": such a year has ",
           "no value on the ", if (logit) "logit" else "log",
           " scale. Join it with a neighboring year or leave out `adjust`.",
           call. = FALSE)
    }
    ft <- jp_design_glm(cbind(X, Z[j, , drop = FALSE]), y[i], w[i], logit,
                        un, i)
    yr <- seq_along(at)
    eta[at] <- ft$coef[yr]
    v0[at] <- ft$v0[yr]
    U[ft$rows, at] <- ft$U[, yr]
    # Covariate effects that change steadily over time.
    q <- ncol(Z)
    t <- time[i] - mean(range(time[i]))
    big <- if (dfs[[g]] > q && length(at) > 2L) {
      tryCatch(jp_design_glm(cbind(X, Z[j, , drop = FALSE],
                                   Z[j, , drop = FALSE] * t),
                             y[i], w[i], logit, un, i),
               error = function(e) NULL)
    }
    drift[g] <- if (is.null(big)) NA else {
      d <- length(at) + q + seq_len(q)
      B <- matrix(0, nrow(U), q)
      B[big$rows, ] <- big$U[, d]
      b <- big$coef[d]
      V <- if (rep) un$variance(B, b) else un$variance(B)
      f <- tryCatch(sum(b * solve(V, b)) / q, error = function(e) NA)
      df <- dfs[[g]] - q + 1
      stats::pf(f * df / dfs[[g]], q, df, lower.tail = FALSE)
    }
  }
  bad <- which(drift < 0.05)
  if (length(bad)) {
    warning("The effects of the covariates change over the years",
            if (length(drift) > 1L) {
              paste(" in", length(bad), "of", length(drift), "series")
            },
            " (smallest p = ", signif(min(drift[bad]), 2), "): the adjusted ",
            "trend then depends on the covariates. Consider a by-variable.",
            call. = FALSE)
  }
  V <- if (rep) un$variance(U, eta) else un$variance(U)
  p <- if (logit) stats::plogis(eta) else exp(eta)
  g <- if (logit) p * (1 - p) else p
  list(estimate = p, V = V * outer(g, g), v0 = v0 * g^2)
}

# Covariate columns less their values at the reference.
jp_reference_design <- function(adjust, data, w, reference) {
  mf <- stats::model.frame(adjust, data, drop.unused.levels = TRUE)
  tt <- stats::terms(mf)
  Z <- stats::model.matrix(tt, mf)
  one <- colnames(Z) == "(Intercept)"
  at <- if (is.null(reference)) {
    colSums(w * Z) / sum(w)
  } else {
    if (!is.data.frame(reference) || nrow(reference) != 1L ||
        !all(all.vars(adjust) %in% names(reference))) {
      stop("`reference` must be a data frame of one row with ",
           toString(all.vars(adjust)), ".", call. = FALSE)
    }
    r <- stats::model.frame(tt, reference,
                            xlev = stats::.getXlevels(tt, mf))
    drop(stats::model.matrix(tt, r, contrasts.arg = attr(Z, "contrasts")))
  }
  if (all(one)) stop("`adjust` has no covariates.", call. = FALSE)
  sweep(Z, 2L, at)[, !one, drop = FALSE]
}

# Weighted regression with the values that give the covariance of the
# coefficients: the sums of the linearized values by unit (`rows`), or the
# coefficients of every replicate.
jp_design_glm <- function(X, y, w, logit, un, i) {
  fam <- if (logit) stats::quasibinomial() else stats::quasipoisson()
  w0 <- mean(w)
  fit <- function(w, ...) {
    suppressWarnings(stats::glm.fit(X, y, weights = w, family = fam, ...))
  }
  ft <- fit(w / w0)
  if (ft$rank < ncol(X)) {
    stop("The covariates in `adjust` are linearly dependent on each other or ",
         "on the years.", call. = FALSE)
  }
  b <- ft$coefficients
  gd <- list(y = y, w = w / w0, off = numeric(length(y)))
  if (!ft$converged || jp_glm_diverges(X, gd, fam, b)) {
    stop("The regression for `adjust` has no finite estimates (a level of a ",
         "covariate without events?). Join small levels.", call. = FALSE)
  }
  mu <- ft$fitted.values
  A <- solve(crossprod(X, X * (w * fam$variance(mu))))
  E <- (X * (w * (y - mu))) %*% A
  v0 <- colSums(E^2)
  if (!is.null(un$w)) {
    B <- vapply(seq_len(ncol(un$w)), function(r) {
      v <- un$w[i, r]
      fit(v / mean(v), start = b)$coefficients
    }, b)
    if (anyNA(B)) {
      stop("Some replicates have no records for a year or group.",
           call. = FALSE)
    }
    return(list(coef = b, U = t(B), rows = seq_len(ncol(un$w)), v0 = v0))
  }
  s <- rowsum(E, un$id[i])
  list(coef = b, U = s, rows = as.integer(rownames(s)), v0 = v0)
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
