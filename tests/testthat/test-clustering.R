# Groups with the trends of `slopes`, and one with a joinpoint where `bend`.
regions <- function(slopes, bend = 0, nt = 20, count = 500) {
  g <- sprintf("r%02d", seq_along(slopes))
  d <- expand.grid(year = 2000 + seq_len(nt), region = g,
                   stringsAsFactors = FALSE)
  i <- match(d$region, g)
  t <- d$year - 2001
  d$pop <- 1e5 * (1 + i %% 3)
  d$n <- rpois(nrow(d), count * d$pop / 1e5 *
                 exp(slopes[i] * t + rep_len(bend, length(g))[i] *
                       pmax(t - nt / 2, 0)))
  d
}
cluster <- function(d, ..., kmax = 1) {
  suppressMessages(jp_cluster(d, year, n, pop, region, kmax = kmax,
                              ci_method = "parametric", ...))
}
best <- function(cl) cl$selection[cl$selection$selected, ]

# Every partition of 1, ..., G.
partitions <- function(G) {
  p <- list(list(1L))
  for (g in seq_len(G)[-1L]) {
    p <- unlist(lapply(p, function(q) {
      c(lapply(seq_along(q), function(i) {
        q[[i]] <- c(q[[i]], g)
        q
      }), list(c(q, list(g))))
    }), FALSE)
  }
  p
}

test_that("the exact search finds the best of all partitions", {
  G <- 5
  all <- partitions(G)
  expect_length(all, 52)
  m <- lengths(all)
  expect_equal(joinpoint:::jp_log_partitions(G, G), log(as.vector(table(m))))
  set.seed(1)
  for (r in 1:5) {
    v <- runif(2^G)
    cost <- function(s) v[sum(2^(s - 1)) + 1]
    total <- function(p) sum(vapply(p, cost, numeric(1)))
    found <- joinpoint:::jp_unordered_partitions(G, G, cost)
    expect_equal(lengths(found), 1:G)
    for (p in found) expect_equal(sort(unlist(p)), 1:G)
    expect_equal(vapply(found, total, numeric(1)),
                 as.vector(tapply(vapply(all, total, numeric(1)), m, min)))
  }
})

test_that("the agglomerative search finds separated clusters", {
  z <- c(0, 5, 10, .1, 5.2, 10.1, .2, 5.1, 9.8, .3, 5.3, 10.2)
  cost <- function(s) sum((z[s] - mean(z[s]))^2)
  for (exhaustive in c(0L, 12L)) {
    p <- joinpoint:::jp_unordered_partitions(12, 4, cost, exhaustive)
    expect_equal(p[[3]], list(c(1, 4, 7, 10), c(2, 5, 8, 11), c(3, 6, 9, 12)),
                 ignore_attr = TRUE)
  }
})

test_that("moving groups repairs a poor merge", {
  # Merging pairs first takes 4 with 5, so three equal groups are split.
  z <- c(0, 0, 1, 1.9, 2.7, 3.6)
  cost <- function(s) sum((z[s] - mean(z[s]))^2)
  total <- function(p) sum(vapply(p, cost, numeric(1)))
  bad <- list(c(1, 2, 3, 4), c(5, 6))
  expect_equal(joinpoint:::jp_move_groups(bad, cost), list(1:3, 4:6),
               ignore_attr = TRUE)
  expect_lt(total(joinpoint:::jp_move_groups(bad, cost)), total(bad))
})

test_that("clusters of unordered groups are recovered", {
  set.seed(4)
  # The names do not follow the clusters.
  s <- c(.02, -.02, .02, -.02, -.02, .02, .02)
  cl <- cluster(regions(s), order = "none")
  expect_equal(best(cl)$partition, "r01, r03, r06, r07 | r02, r04, r05")
  expect_setequal(unique(cl$clusters$cluster),
                  c("r01, r03, r06, r07", "r02, r04, r05"))
  expect_equal(nrow(aapc(cl$fit)), 2)
  # More than ten groups: the agglomerative search.
  s <- rep_len(c(.02, 0, -.02), 12)
  cl <- cluster(regions(s), order = "none", max_clusters = 5)
  expect_equal(best(cl)$clusters, 3)
  expect_equal(best(cl)$partition, paste(
    "r01, r04, r07, r10 | r02, r05, r08, r11 | r03, r06, r09, r12"))
  # A common joinpoint in half of the groups.
  cl <- cluster(regions(rep(.01, 6), bend = c(0, -.06)), order = "none")
  expect_equal(best(cl)$partition, "r01, r03, r05 | r02, r04, r06")
  expect_equal(best(cl)$joinpoints, 1)
})

test_that("one common trend is not split", {
  set.seed(5)
  for (r in 1:3) {
    cl <- cluster(regions(rep(.01, 7)), order = "none")
    expect_equal(best(cl)$clusters, 1)
  }
})

test_that("the BIC charges for the number of partitions", {
  set.seed(6)
  s <- cluster(regions(rep(.01, 5)), order = "none")$selection
  N <- 5 * 20
  # Stirling numbers of the second kind for five groups.
  expect_equal(s$bic, log(s$Q / N) + s$parameters * log(N) / N +
                 2 * log(c(1, 15, 25, 10, 1) / choose(4, 0:4)) / N)
  expect_equal(s$parameters, 2 * s$joinpoints + 2 * s$clusters - 1 + 5)
})

test_that("the order of the rows and names of unordered groups is irrelevant", {
  set.seed(7)
  d <- regions(c(.02, -.02, .02, -.02, .02))
  a <- cluster(d, order = "none")
  b <- cluster(d[sample(nrow(d)), ], order = "none")
  expect_equal(a$selection, b$selection)
  new <- c(r01 = "e", r02 = "a", r03 = "d", r04 = "b", r05 = "c")
  d$region <- unname(new[d$region])
  k <- cluster(d, order = "none")
  expect_equal(k$selection$Q, a$selection$Q, tolerance = 1e-8)
  expect_equal(best(k)$partition, "a, b | c, d, e")
})

test_that("unordered groups are weighted by their total population", {
  set.seed(8)
  d <- regions(rep(.01, 3))
  a <- cluster(d, order = "none", max_clusters = 1)
  w <- tapply(d$pop, d$region, sum)
  b <- cluster(d, order = "none", max_clusters = 1,
               standard = stats::setNames(as.vector(w), names(w)))
  expect_equal(a$rates, b$rates)
})

test_that("given groupings are compared by the BIC of the clustering", {
  set.seed(9)
  d <- regions(rep(c(.02, -.02), each = 3))
  g <- sprintf("r%02d", 1:6)
  std <- stats::setNames(rep(1, 6), g)
  free <- cluster(d, standard = std)
  cl <- cluster(d, standard = std, partitions = list(
    half = list(g[1:3], g[4:6]), list(g), odd = list(g[c(1, 3, 5)], g[c(2, 4, 6)])))
  expect_equal(cl$selection$grouping, c("half", "Grouping 2", "odd"))
  expect_equal(best(cl)$grouping, "half")
  # The same models and criterion as in the search.
  both <- c("clusters", "Q", "joinpoints", "parameters", "bic", "partition")
  expect_equal(cl$selection[1:2, both], free$selection[2:1, both],
               ignore_attr = TRUE)
  expect_equal(cl$rates, free$rates)
  expect_equal(cl$selection$partition[3], "r01, r03, r05 | r02, r04, r06")
  out <- capture.output(print(cl))
  expect_match(out[1], "Comparison of given groupings of age groups")
  un <- cluster(d, order = "none", partitions = list(list(g), list(g[1:3], g[4:6])))
  expect_match(capture.output(print(un))[1], "groups without an order")
  expect_equal(best(un)$grouping, "Grouping 2")
})

test_that("unusable groupings and sparse groups are refused", {
  set.seed(10)
  d <- regions(rep(.01, 3))
  std <- c(r01 = 1, r02 = 1, r03 = 1)
  run <- function(...) cluster(d, standard = std, ...)
  expect_error(run(partitions = list("r01", "r02")), "list of groupings")
  expect_error(run(partitions = list(list("r01", "r02"))), "every group")
  expect_error(run(partitions = list(list(c("r01", "r02"), c("r02", "r03")))),
               "every group")
  ok <- list(list(c("r01", "r02"), "r03"))
  expect_error(run(partitions = ok, max_clusters = 2), "cannot be used")
  expect_error(run(partitions = stats::setNames(c(ok, ok), c("a", "a"))),
               "unique")
  d$n[d$region == "r02"] <- 3
  expect_error(run(order = "none", min_count = 10), "above `min_count`.*r02")
  # r01 and r02 are combined, so they cannot be in different clusters.
  expect_error(run(min_count = 10,
                   partitions = list(list("r01", c("r02", "r03")))),
               "separates groups")
})

test_that("the clustering MADWD holds for every pair of unordered clusters", {
  set.seed(11)
  # The first and third clusters are close, but not neighbors in the table.
  d <- regions(rep(c(.03, -.03, .015), 2), count = 5000)
  expect_equal(best(cluster(d, order = "none"))$clusters, 3)
  cl <- cluster(d, order = "none", madwd = 2)
  expect_equal(sort(table(cl$clusters$cluster)), c(2, 4), ignore_attr = TRUE)
})
