# Partitions of groups into clusters: groups without an order, and groupings
# chosen by the user. Partitions are lists of sorted integer vectors.

# Best partition of G ordered groups into m = 1, ..., M contiguous clusters
# by dynamic programming.
jp_adjacent_partitions <- function(G, M, cost) {
  rss <- matrix(Inf, G, G)
  for (i in seq_len(G)) for (j in i:G) rss[i, j] <- cost(i:j)
  Q <- matrix(Inf, M, G)
  arg <- matrix(NA_integer_, M, G)
  Q[1L, ] <- rss[1L, ]
  for (m in seq_len(M)[-1L]) {
    for (j in m:G) {
      v <- Q[m - 1L, (m - 1L):(j - 1L)] + rss[m:j, j]
      Q[m, j] <- min(v)
      arg[m, j] <- (m - 1L) + which.min(v) - 1L
    }
  }
  lapply(seq_len(M), function(m) {
    ends <- G
    while (m > 1L) {
      ends <- c(arg[m, ends[1L]], ends)
      m <- m - 1L
    }
    unname(Map(seq.int, c(1L, ends[-length(ends)] + 1L), ends))
  })
}

# Approximate number of sets of groups fitted by the search.
jp_cluster_sets <- function(G, M, order, user = NULL, exhaustive = 10L) {
  if (!is.null(user)) {
    return(length(unique(c(as.list(seq_len(G)), unlist(user, FALSE)))))
  }
  if (order == "adjacent") return(G * (G + 1) / 2)
  if (G <= exhaustive) return(2^G - 1)
  # All pairs, the merges, and about two rounds of moves for m = 2, ..., M.
  G * (G + 1) + G * (M * (M + 1) - 2)
}

# Best partition of G unordered groups into m = 1, ..., M clusters by the
# total of `cost(set)`, the residual sum of squares of the parallel model of
# a set of groups. All partitions are compared for up to `exhaustive` groups;
# for more they are too many, and the search is agglomerative.
jp_unordered_partitions <- function(G, M, cost, exhaustive = 10L) {
  parts <- if (G <= exhaustive) {
    jp_all_partitions(G, M, cost)
  } else {
    jp_merge_partitions(G, M, cost)
  }
  # Clusters in the order of their first group.
  lapply(parts, function(p) p[order(vapply(p, min, numeric(1)))])
}

# Exact search by dynamic programming over the subsets of the groups, coded
# as bit masks: the best partition of a subset into m clusters is the
# cluster of its first group with the best partition of the rest into m - 1.
jp_all_partitions <- function(G, M, cost) {
  full <- 2^G - 1
  bits <- outer(seq_len(full), 2^(seq_len(G) - 1), bitwAnd) > 0
  single <- vapply(seq_len(full), function(s) cost(which(bits[s, ])),
                   numeric(1))
  Q <- matrix(Inf, full, M)
  pick <- matrix(NA_integer_, full, M)
  Q[, 1L] <- single
  for (s in seq_len(full)) {
    g <- which(bits[s, ])
    if (length(g) < 2L || M < 2L) next
    # Every proper subset that holds the first group of `s`.
    first <- 2^(g[1L] - 1)
    sub <- first
    for (b in 2^(g[-1L] - 1)) sub <- c(sub, sub + b)
    sub <- sub[-length(sub)]
    for (m in 2:min(M, length(g))) {
      v <- single[sub] + Q[s - sub, m - 1L]
      i <- which.min(v)
      Q[s, m] <- v[i]
      pick[s, m] <- sub[i]
    }
  }
  lapply(seq_len(M), function(m) {
    s <- full
    out <- list()
    while (m > 1L) {
      out <- c(out, list(which(bits[pick[s, m], ])))
      s <- s - pick[s, m]
      m <- m - 1L
    }
    c(out, list(which(bits[s, ])))
  })
}

# Agglomerative search: from one cluster per group, the two clusters whose
# union raises the total least are merged (Ward 1963, with the parallel model
# as the cluster), and every partition into at most M clusters is improved
# by moving single groups to other clusters as long as that lowers the total.
jp_merge_partitions <- function(G, M, cost) {
  p <- as.list(seq_len(G))
  v <- vapply(p, cost, numeric(1))
  rise <- matrix(Inf, G, G)
  for (i in seq_len(G - 1L)) {
    for (j in (i + 1L):G) rise[i, j] <- cost(c(i, j)) - v[i] - v[j]
  }
  parts <- vector("list", M)
  repeat {
    m <- length(p)
    if (m <= M) parts[[m]] <- jp_move_groups(p, cost)
    if (m == 1L) break
    w <- arrayInd(which.min(rise), dim(rise))
    i <- w[1L]
    j <- w[2L]
    p[[i]] <- sort(c(p[[i]], p[[j]]))
    v[i] <- cost(p[[i]])
    p <- p[-j]
    v <- v[-j]
    rise <- rise[-j, -j, drop = FALSE]
    for (l in seq_along(p)[-i]) {
      rise[min(i, l), max(i, l)] <- cost(sort(c(p[[i]], p[[l]]))) - v[i] - v[l]
    }
  }
  parts
}

jp_move_groups <- function(p, cost) {
  if (length(p) == 1L) return(p)
  repeat {
    moved <- FALSE
    for (g in seq_len(sum(lengths(p)))) {
      a <- which(vapply(p, function(s) g %in% s, logical(1)))
      if (length(p[[a]]) == 1L) next
      rest <- setdiff(p[[a]], g)
      gain <- cost(p[[a]]) - cost(rest)
      add <- vapply(seq_along(p), function(b) {
        if (b == a) Inf else cost(sort(c(p[[b]], g))) - cost(p[[b]])
      }, numeric(1))
      b <- which.min(add)
      # A clear gain only, so that rounding cannot move a group in circles.
      if (gain - add[b] > 1e-8 * abs(gain)) {
        p[[a]] <- rest
        p[[b]] <- sort(c(p[[b]], g))
        moved <- TRUE
      }
    }
    if (!moved) return(p)
  }
}

# Logarithm of the number of partitions of G groups into m = 1, ..., M
# nonempty clusters (Stirling numbers of the second kind).
jp_log_partitions <- function(G, M) {
  l <- c(0, rep(-Inf, M - 1L))
  for (g in seq_len(G)[-1L]) {
    a <- log(seq_len(M)) + l
    b <- c(-Inf, l[-M])
    hi <- pmax(a, b)
    l <- ifelse(is.finite(hi), hi + log1p(exp(pmin(a, b) - hi)), -Inf)
  }
  l
}

# User defined groupings as partitions of the compressed groups `blocks`
# (indices into `groups`).
jp_user_partitions <- function(partitions, groups, blocks) {
  if (!is.list(partitions) || !length(partitions) ||
      !all(vapply(partitions, is.list, logical(1)))) {
    stop("`partitions` must be a list of groupings, each a list of vectors ",
         "of group names.", call. = FALSE)
  }
  nm <- names(partitions)
  if (is.null(nm)) nm <- rep("", length(partitions))
  nm[nm == ""] <- paste("Grouping", seq_along(partitions))[nm == ""]
  if (anyDuplicated(nm)) {
    stop("The names of `partitions` must be unique.", call. = FALSE)
  }
  out <- lapply(seq_along(partitions), function(i) {
    sets <- lapply(partitions[[i]], as.character)
    all_groups <- unlist(sets)
    if (any(lengths(sets) == 0L) || anyDuplicated(all_groups) ||
        !setequal(all_groups, groups)) {
      stop("Grouping \"", nm[i], "\" of `partitions` must hold every group ",
           "exactly once: ", paste(groups, collapse = ", "), ".",
           call. = FALSE)
    }
    cl <- rep(seq_along(sets), lengths(sets))[match(groups, all_groups)]
    split <- vapply(blocks, function(b) length(unique(cl[b])) > 1L,
                    logical(1))
    if (any(split)) {
      stop("Grouping \"", nm[i], "\" of `partitions` separates groups that ",
           "`min_count` combines (",
           paste(groups[blocks[[which(split)[1L]]]], collapse = ", "), ").",
           call. = FALSE)
    }
    b_cl <- cl[vapply(blocks, `[`, numeric(1), 1L)]
    unname(split(seq_along(blocks), factor(b_cl, unique(b_cl))))
  })
  names(out) <- nm
  out
}
