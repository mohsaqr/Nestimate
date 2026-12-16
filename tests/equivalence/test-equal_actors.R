# equal_actors in permutation() and bootstrap_network(): groups compared and resampled at the same number of actors.
# The differences and p-values are compared with every subset and every shuffle of a few actors, with coin's exact
# test where the statistic is a difference of means, and the bootstrap with tna::bootstrap() (the smallest group,
# the same random stream) and with every resample of the larger group.

ea_states <- c("A", "B", "C")
ea_build <- function(log, method, ...) {
  build_network(log[names(log) != "session"], method = method, actor = "actor", action = "action", order = "step", group = "grp", ...)
}

# Differences of two groups over every choice of `size` actors from each side: an array states x states x choices.
ea_subset_differences <- function(counts, first, method, rule) {
  size <- min(sum(first), sum(!first))
  sides <- expand.grid(x = seq_len(choose(sum(first), size)), y = seq_len(choose(sum(!first), size)))
  choose_x <- utils::combn(which(first), size, simplify = FALSE)
  choose_y <- utils::combn(which(!first), size, simplify = FALSE)
  simplify2array(Map(\(x, y) {
    nets <- aw_networks(list(X = counts[choose_x[[x]]], Y = counts[choose_y[[y]]]), ea_states, method, rule)
    nets$X - nets$Y
  }, sides$x, sides$y))
}
ea_largest <- function(differences) apply(differences, 1:2, \(d) d[which.max(abs(d))])

ea_cases <- list(c("relative", "pooled"), c("relative", "icc"), c("frequency", "sqrt"))

test_that("equal_actors = \"max\" is the largest difference over every subset of equal size", {
  # 5 against 3 actors: 10 subsets. 200 random subsets miss one of them with probability 10 * 0.9^200 = 7e-9.
  log <- aw_log(c(X = 5L, Y = 3L), seed = 31L)
  invisible(lapply(ea_cases, \(case) {
    counts <- aw_counts(log, ea_states, case[1L])
    statistic <- \(first) ea_largest(ea_subset_differences(counts, first, case[1L], case[2L]))
    found <- summary(permutation(ea_build(log, case[1L], actor_weight = case[2L]), iter = 2L, seed = 1,
                                 equal_actors = "max"))
    expected <- aw_reported(rs_edge_table(diff = statistic(seq_len(8L) <= 5L)), found)
    expect_reference(found, expected, reference = "independent: every subset of 3 of 5 actors", covers = "permutation()",
                     quantity = sprintf("equal_actors = \"max\", difference, %s network, actor_weight = \"%s\"", case[1L],
                                        case[2L]),
                     tolerance = 1e-10, measure = "scaled", key = c("from", "to"))
  }))
})

test_that("equal_actors = \"max\" of an icc-weighted network gives the exact p-values of all 56 shuffles", {
  log <- aw_log(c(X = 5L, Y = 3L), seed = 36L)
  counts <- aw_counts(log, ea_states, "relative")
  exact <- aw_exact_p(\(first) ea_largest(ea_subset_differences(counts, first, "relative", "icc")), 8L, 5L)
  found <- summary(permutation(ea_build(log, "relative", actor_weight = "icc"), iter = 1500L, seed = 1,
                               equal_actors = "max"))
  # 1,500 random shuffles: the standard error of a p-value is at most 0.013.
  expect_reference(found, aw_reported(rs_edge_table(p_value = exact), found),
                   reference = "independent: every subset in all 56 ways to split 8 actors", covers = "permutation()",
                   quantity = "equal_actors = \"max\", p-values, relative network, actor_weight = \"icc\"",
                   tolerance = 0.065, key = c("from", "to"))
})

test_that("equal_actors = \"mean\" is the mean difference over every subset of equal size", {
  log <- aw_log(c(X = 7L, Y = 4L), seed = 32L)
  invisible(lapply(ea_cases, \(case) {
    differences <- ea_subset_differences(aw_counts(log, ea_states, case[1L]), seq_len(11L) <= 7L, case[1L], case[2L])
    # the difference averages 200 random subsets: in units of its standard error, five at most
    se <- apply(differences, 1:2, \(d) sqrt(mean((d - mean(d))^2) / 200))
    found <- summary(permutation(ea_build(log, case[1L], actor_weight = case[2L]), iter = 2L, seed = 1,
                                 equal_actors = "mean"))
    expected <- merge(rs_edge_table(z = apply(differences, 1:2, mean) / se), rs_edge_table(se = se))
    found <- merge(found, expected[c("from", "to", "se")])
    found$z <- found$diff / found$se
    expect_reference(found, aw_reported(expected[c("from", "to", "z")], found),
                     reference = "independent: the mean over all 35 subsets of 4 of 7 actors", covers = "permutation()",
                     quantity = sprintf("equal_actors = \"mean\", difference in standard errors, %s, actor_weight = \"%s\"",
                                        case[1L], case[2L]),
                     tolerance = 5, key = c("from", "to"))
  }))
})

test_that("equal_actors = \"mean\" on counts gives the p-values of coin's exact test of two means", {
  skip_without_reference("coin")
  # The mean over subsets of m actors per group is m times the difference of the group means, which the exact
  # two-sample permutation test orders the shuffles by.
  log <- aw_log(c(X = 8L, Y = 6L), lens = c(60L, 75L, 90L), seed = 33L)
  counts <- aw_counts(log, ea_states, "frequency")
  found <- summary(permutation(ea_build(log, "frequency"), iter = 1500L, seed = 1, equal_actors = "mean"))
  exact <- rs_edge_table(p_value = Reduce(`+`, counts) * 0)
  exact$p_value <- mapply(\(from, to) {
    one <- data.frame(count = vapply(counts, \(m) as.numeric(m[from, to]), numeric(1)),
                      grp = factor(rep(c("X", "Y"), c(8L, 6L))))
    as.numeric(coin::pvalue(coin::oneway_test(count ~ grp, data = one, distribution = "exact")))
  }, exact$from, exact$to)
  # 1,500 shuffles (standard error at most 0.013) of a statistic that averages 200 random subsets.
  expect_reference(found, aw_reported(exact, found), reference = "coin", covers = "permutation()",
                   quantity = "equal_actors = \"mean\", p-values of a frequency network", tolerance = 0.08,
                   key = c("from", "to"))
})

test_that("bootstrap_network(equal_actors = \"mean\") leaves the smallest group as tna::bootstrap() has it", {
  skip_without_reference("tna")
  log <- aw_log(c(X = 12L, Y = 8L), lens = 20L, seed = 34L)
  small <- log[log$grp == "Y", ]
  wide <- as.data.frame(do.call(rbind, split(small$action, small$actor)), stringsAsFactors = FALSE)
  set.seed(5)
  boot <- tna::bootstrap(tna::tna(wide), iter = 300L)
  expected <- merge(as.data.frame(boot$summary), rs_edge_table(mean = boot$weights_mean, sd = boot$weights_sd))
  found <- summary(bootstrap_network(ea_build(log, "relative"), iter = 300L, seed = 5, equal_actors = "mean"))
  expect_reference(found[found$group == "Y", ], expected, reference = "tna", covers = "bootstrap_network()",
                   quantity = "equal_actors = \"mean\", smallest group, 300 draws", tolerance = 1e-10,
                   key = c("from", "to"))
})

test_that("bootstrap_network(equal_actors = \"mean\") draws the larger group at the smaller one's size", {
  # 5 actors drawn 3 at a time: 125 equally likely resamples.
  log <- aw_log(c(X = 5L, Y = 3L), lens = c(25L, 50L, 90L), seed = 35L)
  invisible(lapply(c("pooled", "sqrt", "equal"), \(rule) {
    counts <- aw_counts(log[log$grp == "X", ], ea_states, "relative")
    expected <- aw_exact_moments(lapply(aw_resamples(5L, 3L), \(draw) {
      aw_network(counts[draw], ea_states, "relative", rule)
    }))
    found <- summary(bootstrap_network(ea_build(log, "relative", actor_weight = rule), iter = 10000L, seed = 1,
                                       equal_actors = "mean"))
    found <- found[found$group == "X", ]
    # SDs below 0.2: the standard errors of 10,000 draws are below 0.002.
    expect_reference(found, aw_reported(expected, found), reference = "independent: all 125 ordered draws of 3 of 5 actors",
                     covers = "bootstrap_network()",
                     quantity = sprintf("equal_actors = \"mean\", mean and SD, actor_weight = \"%s\"", rule),
                     tolerance = 0.01, key = c("from", "to"))
  }))
})
