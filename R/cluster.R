# Multi-group clustering of contiguous age groups.

# Pre-analysis count compression: adjacent age groups are combined until the
# count of every combined group exceeds `min_count` at every time point.
# Forward compression merges sparse groups into the preceding group and
# backward compression into the following group.
jp_compress <- function(C, min_count, direction) {
  A <- ncol(C)
  ord <- if (direction == "forward") seq_len(A) else rev(seq_len(A))
  blocks <- list()
  cur <- integer(0)
  for (a in ord) {
    small <- any(C[, a] <= min_count)
    cur_small <- length(cur) && any(rowSums(C[, cur, drop = FALSE]) <= min_count)
    if (!length(cur) || small || cur_small) {
      cur <- c(cur, a)
    } else {
      blocks[[length(blocks) + 1L]] <- cur
      cur <- a
    }
  }
  blocks[[length(blocks) + 1L]] <- cur
  nb <- length(blocks)
  if (nb > 1L && any(rowSums(C[, blocks[[nb]], drop = FALSE]) <= min_count)) {
    blocks[[nb - 1L]] <- c(blocks[[nb - 1L]], blocks[[nb]])
    blocks[[nb]] <- NULL
  }
  blocks <- lapply(blocks, sort)
  if (direction == "backward") blocks <- rev(blocks)
  blocks
}

# Parallel joinpoint model for a block of compressed age groups: log crude
# (or delay adjusted) rates with group specific intercepts and common
# joinpoints and slopes, weighted by the delta method variance of the log
# rate under Poisson counts.
jp_parallel_fit <- function(x, DC, D2C, P, cols, method, ctrl, kmin, kmax,
                            cand, cons) {
  nt <- length(x)
  xs <- rep(x, length(cols))
  y <- log(as.vector(DC[, cols] / P[, cols]))
  S <- as.vector(D2C[, cols] / DC[, cols]^2)
  extra <- if (length(cols) > 1L) {
    g <- factor(rep(seq_along(cols), each = nt))
    stats::model.matrix(~g)[, -1L, drop = FALSE]
  }
  models <- jp_light_models(xs, y, S, cand, cons, kmin, kmax, extra,
                            ctrl$engine)
  k <- jp_light_select(xs, y, S, models, method, ctrl, cand, cons, extra,
                       ctrl$perm_seed)
  list(models = models, k = k)
}

#' Multi-group clustering of age specific trends and of other groups
#'
#' Clusters contiguous age groups whose trends are as parallel as possible
#' and fits a joinpoint model to the age adjusted rates of each cluster:
#' pre-analysis count compression, parallel joinpoint fits
#' for every block of contiguous age groups, the partition into `m`
#' clusters with minimum total residual sum of squares, selection of `m` by
#' BIC, and optional clustering MADWD.
#'
#' Every contiguous block of age groups is searched for joinpoints in the
#' first stage. With `kmax = NULL` the recommended maximum is lowered, with
#' a message, when that search would exceed the time budget of [jp_control()]
#' for all blocks together; an explicit `kmax` is kept, with a message giving
#' the expected time when it exceeds the budget.
#'
#' @section Groups without an order:
#' Regions, states or other groups without an order can form any clusters:
#' `order = "none"` drops the restriction to neighbors. The criterion is the
#' same, the total residual sum of squares of the parallel models, which also
#' finds the true clusters of groups without an order when the series are
#' long (Kim et al. 2014, Remark 2). Kim et al. give no search for this case;
#' the search and its penalty are those of this package:
#'
#' * Up to 10 groups, all partitions are compared, through the parallel
#'   models of all sets of groups. For more groups the search is
#'   agglomerative: starting from one cluster per group, the two clusters
#'   whose union raises the total least are merged (as in Ward 1963), and
#'   every partition is then improved by moving single groups to other
#'   clusters. It need not find the best partition.
#' * There are many more partitions of unordered groups to choose from, so
#'   chance finds a better one more easily. The BIC of ordered groups
#'   therefore gets the term 2 log(U / A) / N, as in the extended BIC of Chen
#'   and Chen (2008): U and A are the numbers of partitions into `m` clusters
#'   without and with an order, and N is the number of observations.
#' * The number of joinpoints of a set of groups is the one selected for its
#'   parallel model. For ordered groups it is the largest of this number and
#'   those of the single groups, as in Kim et al., but among all sets one
#'   chance joinpoint in a single group splits clusters too often.
#'
#' Sparse groups are not combined, since they have no neighbors: every group
#' needs a count above `min_count` at every time point. The clustering MADWD
#' applies to every pair of clusters. The tables call the groups `age_group`
#' in both cases.
#'
#' @section Comparing given groupings:
#' With `partitions`, no clusters are searched. The given groupings are
#' compared by the BIC of ordered groups, with `m - 1` parameters for the
#' grouping, and the final models are fitted to the best one. The groupings
#' should be chosen before looking at the trends. A cluster may hold groups
#' that are not neighbors.
#'
#' @inheritParams age_adjust
#' @param data A data frame with one row per age group and time point (and
#'   cohort).
#' @param age Age group column, or the column of other groups with
#'   `order = "none"`.
#' @param standard Standard population, as in [age_adjust()]: weights of the
#'   groups in the final rates of the clusters. With `order = "none"` it can
#'   be left out, and every group is weighted by its population over all time
#'   points, so that a shift of population between groups makes no trend.
#' @param min_count Age groups are combined until counts exceed this value
#'   at every time point.
#' @param compression `"forward"` or `"backward"` count compression.
#' @param standardize Age groups of the direct standardization of the final
#'   cluster rates: `"original"` (default) standardizes each cluster with its
#'   original age groups, their own rates and standard weights, as
#'   [age_adjust()] does; `"compressed"` uses the compressed age groups, as
#'   the NCI Joinpoint program does, and is the default with
#'   `jp_control(preset = "nci")`. Compression pools the counts and
#'   populations of the merged age groups, so when their population shares
#'   change over time the compressed rates can show a trend that no original
#'   age-specific rate has. Compression always serves the choice of the
#'   clusters.
#' @param method Method for the number of joinpoints within clustering:
#'   `"wbic"`, `"bic"`, `"bic3"` or `"permutation"`.
#' @param max_clusters Maximum number of clusters (default: number of
#'   compressed age groups; at most 10 with `order = "none"`).
#' @param madwd Clustering minimum APC difference worth detecting, in
#'   percentage points (`NULL` to disable).
#' @param kmin,kmax Minimum and maximum number of joinpoints.
#' @param final_method Model selection method for the final fits of the
#'   cluster age adjusted rates (see [joinpoint()]).
#' @param control Settings from [jp_control()], used for the clustering
#'   fits and the final fits.
#' @param order `"adjacent"` (default) clusters neighboring age groups;
#'   `"none"` clusters groups without an order, such as regions.
#' @param partitions Groupings to compare instead of a search: a (named) list
#'   of groupings, each a list of character vectors that together hold every
#'   group once.
#' @param ... Further arguments to [joinpoint()] for the final cluster fits
#'   (for example `ci_method`).
#' @return An object of class `jp_cluster` with the compressed age groups,
#'   the cluster selection table, the final clusters, the MADWD steps, the
#'   cluster rates, `fit`, the [joinpoint()] fit of the cluster age
#'   adjusted rates, and `settings`, the settings of the clustering
#'   (standardization, minimum count, maximum clusters, joinpoint limits and
#'   selection methods).
#' @references Kim HJ, Luo J, Kim J, Chen HS, Feuer EJ (2014). Clustering of
#'   trend data using joinpoint regression models. Statistics in Medicine
#'   33:4087-4103. \doi{10.1002/sim.6221}
#'
#'   Chen J, Chen Z (2008). Extended Bayesian information criteria for model
#'   selection with large model spaces. Biometrika 95:759-771.
#'   \doi{10.1093/biomet/asn034}
#'
#'   Ward JH (1963). Hierarchical grouping to optimize an objective function.
#'   Journal of the American Statistical Association 58:236-244.
#'   \doi{10.1080/01621459.1963.10500845}
#' @examples
#' set.seed(1)
#' ages <- c("40-49", "50-59", "60-69", "70-79")
#' d <- expand.grid(year = 2000:2019, age = ages, stringsAsFactors = FALSE)
#' d$pop <- 1e5
#' slope <- ifelse(d$age %in% ages[1:2], 0.03, -0.02)
#' d$count <- rpois(nrow(d), 200 * exp(slope * (d$year - 2000)))
#' cl <- jp_cluster(d, year, count, pop, age, standard = setNames(rep(1, 4), ages),
#'                  kmax = 1, ci_method = "parametric")
#' cl$clusters
#'
#' # Two groupings chosen in advance
#' jp_cluster(d, year, count, pop, age, standard = setNames(rep(1, 4), ages),
#'            kmax = 1, ci_method = "parametric",
#'            partitions = list(
#'              "at 60" = list(ages[1:2], ages[3:4]),
#'              "at 70" = list(ages[1:3], ages[4])))$selection
#' @export
jp_cluster <- function(data, x, count, population, age, standard, by = NULL,
                       delay = NULL, min_count = 0,
                       compression = c("forward", "backward"),
                       method = c("wbic", "bic", "bic3", "permutation"),
                       max_clusters = NULL, madwd = NULL, kmin = 0,
                       kmax = NULL, final_method = "wbic",
                       rate_per = 100000, control = jp_control(),
                       standardize = c("original", "compressed"),
                       order = c("adjacent", "none"), partitions = NULL,
                       ...) {
  order <- match.arg(order)
  compression <- match.arg(compression)
  method <- match.arg(method)
  standardize <- if (missing(standardize) && jp_is_nci(control)) {
    "compressed"
  } else {
    match.arg(standardize)
  }
  whole <- function(v, lo, name, null_ok = TRUE) {
    if (is.null(v) && null_ok) return(invisible())
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v != round(v) ||
        v < lo) {
      stop("`", name, "` must be a whole number of at least ", lo, ".",
           call. = FALSE)
    }
  }
  whole(max_clusters, 1, "max_clusters")
  whole(kmin, 0, "kmin", FALSE)
  whole(kmax, 0, "kmax")
  if (!is.numeric(min_count) || length(min_count) != 1L ||
      is.na(min_count) || min_count < 0) {
    stop("`min_count` must be a nonnegative number.", call. = FALSE)
  }
  if (!is.null(madwd) && (!is.numeric(madwd) || length(madwd) != 1L ||
                          is.na(madwd) || madwd < 0)) {
    stop("`madwd` must be NULL or a nonnegative number.", call. = FALSE)
  }
  if (!is.null(partitions) && !(is.null(max_clusters) && is.null(madwd))) {
    stop("`max_clusters` and `madwd` belong to the search for clusters and ",
         "cannot be used with `partitions`.", call. = FALSE)
  }
  xn <- jp_col(substitute(x), data, "x")
  cn <- jp_col(substitute(count), data, "count")
  pn <- jp_col(substitute(population), data, "population")
  an <- jp_col(substitute(age), data, "age")
  dn <- jp_col(substitute(delay), data, "delay")
  # The column, name or weights of the standard, kept with the settings.
  std_used <- if (!missing(standard)) {
    e <- substitute(standard)
    if (is.name(e) && as.character(e) %in% names(data)) {
      as.character(e)
    } else {
      standard
    }
  }
  if (missing(standard) && order == "none") {
    # Fixed weights: the share of each group in the population of all times,
    # so that shifts of population between groups make no trend.
    data$.std <- stats::ave(as.numeric(data[[pn]]), as.character(data[[an]]),
                            FUN = sum)
  } else {
    std_expr <- substitute(standard)
    standard <- jp_named_standard(std_expr, standard, data, an)
    data$.std <- jp_std_rows(std_expr, standard, data, an)
  }
  data$.delay <- if (is.null(dn)) 1 else data[[dn]]
  jp_check_age_data(data, xn, an, by, data[[cn]], data[[pn]], data$.std,
                    data$.delay, rate_per)
  # Age order: factor levels, numeric order, or the leading number of each
  # label ("0-4", "5-9", "85+").
  a <- data[[an]]
  ages <- if (is.factor(a)) {
    levels(droplevels(a))
  } else if (is.numeric(a)) {
    as.character(sort(unique(a)))
  } else if (order == "none") {
    sort(unique(as.character(a)), method = "radix")
  } else {
    u <- unique(as.character(a))
    lead <- suppressWarnings(as.numeric(sub("^\\D*(\\d+(\\.\\d+)?).*$", "\\1", u)))
    if (anyNA(lead) || anyDuplicated(lead)) {
      stop("The order of the age groups is ambiguous; give `age` as numbers ",
           "or as a factor with levels in age order.", call. = FALSE)
    }
    u[order(lead)]
  }
  cohorts <- if (is.null(by)) list(seq_len(nrow(data))) else {
    unname(jp_split_keys(data[by]))
  }
  prepare <- function(i) {
    d <- data[i, , drop = FALSE]
    x <- sort(unique(d[[xn]]))
    pos <- cbind(match(d[[xn]], x), match(as.character(d[[an]]), ages))
    M <- function(v) {
      out <- matrix(NA_real_, length(x), length(ages))
      out[pos] <- v
      out
    }
    C <- M(d[[cn]])
    P <- M(d[[pn]])
    D <- M(d$.delay)
    Sd <- M(d$.std)
    if (anyNA(C)) {
      stop("Every age group of the data needs a row in every cohort.",
           call. = FALSE)
    }
    list(x, C, P, D, Sd[1L, ], ages, min_count, compression, method,
         max_clusters, madwd, kmin, kmax, control, rate_per, standardize,
         order, partitions)
  }
  cluster_one <- jp_parallel(cohorts, prepare, jp_cluster_task, control$cores,
                             method == "permutation" &&
                               is.null(control$perm_seed))
  res <- lapply(seq_along(cohorts), cluster_one)
  keys <- if (is.null(by)) NULL else {
    do.call(rbind, lapply(cohorts, function(i) data[i[1L], by, drop = FALSE]))
  }
  tab <- function(name) {
    out <- do.call(rbind, lapply(seq_along(res), function(g) {
      t <- res[[g]][[name]]
      if (is.null(t)) NULL else if (is.null(keys)) t else {
        cbind(keys[rep(g, nrow(t)), , drop = FALSE], t)
      }
    }))
    if (!is.null(out)) rownames(out) <- NULL
    out
  }
  rates <- tab("rates")
  fit <- joinpoint(rates, x = "x", y = "rate", se = "se",
                   by = c(by, "cluster"), kmin = kmin,
                   kmax = if (!is.null(kmax)) {
                     min(kmax, max(vapply(res, `[[`, numeric(1), "kmax")))
                   },
                   method = final_method, control = control, ...)
  fit$settings$x <- xn
  # The rates carry the time variable under its own name, as the fit
  # expects for predictions.
  if (!xn %in% names(rates)) names(rates)[names(rates) == "x"] <- xn
  structure(list(
    compression = tab("compression"), selection = tab("selection"),
    clusters = tab("clusters"), madwd = tab("madwd"), rates = rates,
    fit = fit,
    settings = list(count = cn, population = pn, age = an, delay = dn,
                    standard = std_used, compression = compression,
                    madwd = madwd,
                    standardize = standardize, min_count = min_count,
                    max_clusters = max_clusters, kmin = kmin, kmax = kmax,
                    method = method, final_method = final_method,
                    rate_per = rate_per, order = order,
                    partitions = partitions)
  ), class = "jp_cluster")
}

# One task of jp_parallel(): `a` holds the arguments of jp_cluster_one().
jp_cluster_task <- function(a) do.call("jp_cluster_one", a)

jp_cluster_one <- function(x, C, P, D, std, ages, min_count, compression,
                           method, max_clusters, madwd, kmin, kmax, ctrl,
                           rate_per, standardize = "original",
                           order = "adjacent", partitions = NULL) {
  blocks <- if (order == "none") {
    # Without an order there is no neighbor to combine a sparse group with.
    small <- colSums(C <= min_count) > 0
    if (any(small)) {
      stop("Every group needs a count above `min_count` (", min_count,
           ") at every time point; combine or leave out: ",
           paste(ages[small], collapse = ", "), ".", call. = FALSE)
    }
    as.list(seq_along(ages))
  } else {
    jp_compress(C, min_count, compression)
  }
  if (length(blocks) == 1L && any(rowSums(C) <= min_count)) {
    stop("Counts are too small even after combining all age groups.",
         call. = FALSE)
  }
  lab <- vapply(blocks, function(b) {
    if (length(b) == 1L) ages[b] else paste0(ages[b[1L]], " to ", ages[max(b)])
  }, character(1))
  # Compressed groups: summed counts, delay adjusted counts (D C), their
  # variance terms (D^2 C), populations and standard populations.
  comb <- function(A) {
    matrix(vapply(blocks, function(b) rowSums(A[, b, drop = FALSE]),
                  numeric(length(x))), length(x))
  }
  Cc <- comb(C)
  DCc <- comb(D * C)
  D2Cc <- comb(D^2 * C)
  Pc <- comb(P)
  Sc <- vapply(blocks, function(b) sum(std[b]), numeric(1))
  G <- length(blocks)
  nt <- length(x)
  cand <- jp_candidates(x, ctrl$n_grid)
  cons <- jp_constraints(x, cand, ctrl$min_obs_end, ctrl$min_obs_between)
  user <- if (!is.null(partitions)) {
    jp_user_partitions(partitions, ages, blocks)
  }
  M <- min(G, if (!is.null(max_clusters)) max_clusters else
    if (order == "none") 10 else G)
  kmax <- jp_cluster_kmax(kmax, kmin, nt, G, cons, method, ctrl,
                          jp_cluster_sets(G, M, order, user))

  # The parallel model of a set of groups, fitted once.
  fits <- new.env(parent = emptyenv())
  fit_set <- function(set) {
    id <- paste(set, collapse = " ")
    if (is.null(fits[[id]])) {
      fits[[id]] <- jp_parallel_fit(x, DCc, D2Cc, Pc, set, method, ctrl, kmin,
                                    kmax, cand, cons)
    }
    fits[[id]]
  }
  # The number of joinpoints of ordered groups is the largest of the set and
  # its single groups (Kim et al. 2014). In the search over all sets, one
  # chance joinpoint of a single group would favor every set that holds it,
  # so the number selected for the set itself is used.
  best <- function(set) {
    k <- fit_set(set)$k
    if (order != "none") {
      k <- max(k, vapply(set, function(l) fit_set(l)$k, numeric(1)))
    }
    ms <- fit_set(set)$models
    k <- min(k, max(as.numeric(names(ms))))
    ms[[as.character(k)]]
  }
  parts <- if (!is.null(user)) {
    user
  } else if (order == "none") {
    jp_unordered_partitions(G, M, function(set) best(set)$sse)
  } else {
    jp_adjacent_partitions(G, M, function(set) best(set)$sse)
  }
  blk_lab <- function(b) {
    if (order == "none" || any(diff(b) != 1)) {
      return(paste(ages[unlist(blocks[b])], collapse = ", "))
    }
    a <- c(blocks[[min(b)]][1L], max(blocks[[max(b)]]))
    if (a[1L] == a[2L]) ages[a[1L]] else paste(ages[a[1L]], ages[a[2L]], sep = " to ")
  }
  N <- nt * G
  # Residual sums of squares below the rounding error of the weighted log
  # rates are numerically zero: partitions that all fit exactly are tied,
  # and the penalty chooses the fewest clusters instead of rounding error.
  yw <- log(DCc / Pc) / sqrt(D2Cc / DCc^2)
  yw <- yw[is.finite(yw)]
  qtiny <- max(100 * N * (.Machine$double.eps * max(abs(yw), 0))^2,
               .Machine$double.xmin)
  # The m - 1 cut points between adjacent clusters count as parameters. A
  # search over unordered groups chooses among many more partitions, and is
  # charged for their number relative to that of ordered groups, as in the
  # extended BIC (Chen and Chen 2008).
  free <- order == "none" && is.null(user)
  extra <- if (free) {
    2 * (jp_log_partitions(G, M) - lchoose(G - 1, seq_len(M) - 1))
  }
  sel <- do.call(rbind, lapply(seq_along(parts), function(i) {
    models <- lapply(parts[[i]], best)
    m <- length(models)
    Q <- sum(vapply(models, `[[`, numeric(1), "sse"))
    S <- sum(vapply(models, `[[`, numeric(1), "k"))
    p <- m - 1 + 2 * S + m + G
    data.frame(clusters = m, Q = Q, joinpoints = S, parameters = p,
               bic = log(max(Q, qtiny) / N) + p * log(N) / N +
                 if (free) extra[m] / N else 0,
               partition = paste(vapply(parts[[i]], blk_lab, ""),
                                 collapse = " | "))
  }))
  if (!is.null(user)) sel <- cbind(grouping = names(user), sel)
  i_best <- which.min(sel$bic)
  sel$selected <- seq_along(parts) == i_best
  if (free && is.null(max_clusters) && i_best == M && M < G) {
    message("The BIC selects the most clusters searched (", M,
            "); set max_clusters to search more.")
  }

  mad <- NULL
  if (!is.null(madwd) && madwd > 0) {
    rows <- list()
    m <- i_best
    repeat {
      pt <- parts[[m]]
      dist <- if (m > 1L) {
        # Neighbors in order; without an order every pair of clusters.
        pairs <- if (order == "none") {
          utils::combn(m, 2L)
        } else {
          rbind(seq_len(m - 1L), seq_len(m)[-1L])
        }
        apply(pairs, 2L, function(c) {
          jp_apc_distance(best(pt[[c[1L]]]), best(pt[[c[2L]]]),
                          min(x), max(x))
        })
      } else {
        numeric(0)
      }
      pass <- m == 1L || all(dist >= madwd)
      rows[[length(rows) + 1L]] <- data.frame(
        clusters = m, min_distance = if (length(dist)) min(dist) else NA,
        result = if (pass) "Pass" else "Fail"
      )
      if (pass) break
      m <- m - 1L
    }
    mad <- do.call(rbind, rows)
    i_best <- m
  }

  final <- parts[[i_best]]
  # Long lists of groups are shortened to their first three, which are
  # different for every cluster.
  cl_lab <- vapply(final, function(b) {
    a <- ages[unlist(blocks[b])]
    if ((order == "none" || any(diff(b) != 1)) && length(a) > 5L) {
      paste0(paste(a[1:3], collapse = ", "), " and ", length(a) - 3L, " more")
    } else {
      blk_lab(b)
    }
  }, "")
  # The age adjusted rate of each cluster: direct standardization of its
  # original age groups (their own counts, populations, delay factors and
  # standard weights, as age_adjust() computes it) or of its compressed
  # age groups.
  rates <- do.call(rbind, lapply(seq_along(final), function(c) {
    if (standardize == "original") {
      a <- unlist(blocks[final[[c]]])
      w <- std[a] / sum(std[a])
      Pa <- P[, a, drop = FALSE]
      dc <- D[, a, drop = FALSE] * C[, a, drop = FALSE]
      d2c <- D[, a, drop = FALSE]^2 * C[, a, drop = FALSE]
    } else {
      b <- final[[c]]
      w <- Sc[b] / sum(Sc[b])
      Pa <- Pc[, b, drop = FALSE]
      dc <- DCc[, b, drop = FALSE]
      d2c <- D2Cc[, b, drop = FALSE]
    }
    data.frame(
      cluster = cl_lab[c], x = x,
      rate = rate_per * drop((dc / Pa) %*% w),
      se = rate_per * sqrt(drop((d2c / Pa^2) %*% w^2))
    )
  }))
  rates$cluster <- factor(rates$cluster, cl_lab)
  list(
    compression = data.frame(
      age_group = lab,
      min_count = apply(Cc, 2L, min), mean_count = colMeans(Cc),
      max_count = apply(Cc, 2L, max)
    ),
    selection = sel, madwd = mad, rates = rates, kmax = kmax,
    clusters = data.frame(
      cluster = rep(cl_lab, lengths(final)),
      age_group = lab[unlist(final)]
    )
  )
}

# Number of joinpoints searched for every contiguous block of the first
# stage, under one time budget for all G (G + 1) / 2 blocks together.
jp_cluster_kmax <- function(kmax, kmin, nt, G, cons, method, ctrl,
                            blocks = G * (G + 1) / 2) {
  rec <- jp_recommended_kmax(nt)
  # Counted up to the most joinpoints the candidates could hold.
  cnt <- jp_node_counts(cons, min(max(rec, kmax, kmin),
                                  length(cons$first_ok)))
  nodes <- c(1, 1 + cumsum(cnt$nodes))
  feasible <- min(sum(cumprod(cnt$models > 0)), max(0, floor((nt - 3) / 2)))
  cost <- function(k) {
    blocks * jp_grid_seconds(nodes[k + 1L], (method == "permutation") *
                               ctrl$n_perm * max(0, k - kmin))
  }
  if (is.null(kmax)) {
    k0 <- kmax <- min(rec, feasible)
    while (kmax > kmin && cost(kmax) > ctrl$time_budget) kmax <- kmax - 1
    if (kmax < k0) {
      message("Clustering: ", jp_budget_message(
        k0, kmax, cost(kmax + 1), ctrl$time_budget,
        sprintf(" in each of %d age group blocks", blocks)
      ))
    }
  } else {
    # The final fit cannot use more joinpoints than the data allow, so the
    # blocks of the first stage are not scored with more either.
    if (kmax > feasible) {
      warning("Clustering: ", nt, " time points allow at most ", feasible,
              " joinpoints; `kmax` lowered from ", kmax, ".", call. = FALSE)
      kmax <- feasible
    }
    if (cost(kmax) > ctrl$time_budget) {
      message(sprintf(paste(
        "Clustering: searching %d joinpoints in each of %d age group blocks",
        "is estimated to take about %s."
      ), kmax, blocks, jp_duration(cost(kmax))))
    }
  }
  if (kmin > kmax) {
    stop("`kmin` exceeds the largest feasible number of joinpoints (", kmax,
         ").", call. = FALSE)
  }
  kmax
}

# Duration weighted mean absolute APC difference of two fits over [a, b].
jp_apc_distance <- function(m1, m2, a, b) {
  br <- sort(unique(c(a, m1$tau, m2$tau, b)))
  mids <- (utils::head(br, -1L) + utils::tail(br, -1L)) / 2
  len <- diff(br)
  apc_at <- function(m, t) 100 * expm1(m$slopes[findInterval(t, m$tau) + 1L])
  sum(len * abs(apc_at(m1, mids) - apc_at(m2, mids))) / (b - a)
}

#' @export
print.jp_cluster <- function(x, ...) {
  free <- identical(x$settings$order, "none")
  user <- !is.null(x$settings$partitions)
  cat(if (user) "Comparison of given groupings" else "Multi-group clustering",
      if (free) "of groups without an order\n\n" else
        if (user) "of age groups\n\n" else "of contiguous age groups\n\n")
  cat(if (free) "Groups:\n" else "Compressed age groups:\n")
  print(x$compression, digits = 4, row.names = FALSE)
  cat("\nCluster selection (BIC):\n")
  print(x$selection, digits = 4, row.names = FALSE)
  if (!is.null(x$madwd)) {
    cat("\nClustering MADWD:\n")
    print(x$madwd, digits = 4, row.names = FALSE)
  }
  cat("\nFinal clusters:\n")
  print(x$clusters, row.names = FALSE)
  if (jp_is_nci(x$fit$settings$control)) {
    cat("\nCluster rates standardized with the ", x$settings$standardize,
        " groups.\n", sep = "")
  }
  cat("\nJoinpoint fits of the cluster ",
      if (free) "standardized" else "age adjusted", " rates:\n", sep = "")
  print(x$fit)
  invisible(x)
}
