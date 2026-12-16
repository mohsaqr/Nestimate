# build_network(scaling_scope = "all"): the networks of a group on one scale. The weights are compared with the
# scales package and base::rank() applied to the cells of all groups together, and permutation() and
# bootstrap_network() with all shuffles and all joint resamples of a few actors.

ss_states <- c("A", "B", "C")
ss_build <- function(log, method, ...) {
  build_network(log, method = method, actor = "actor", action = "action", session = "session", order = "step",
                group = "grp", ...)
}
ss_weights <- function(nets) lapply(stats::setNames(names(nets), names(nets)), \(g) unclass(extract_transition_matrix(nets[[g]])))

test_that("every scaling of three groups equals scales / rank() over the cells of all groups", {
  skip_without_reference("scales")
  log <- aw_log(c(X = 6L, Y = 5L, Z = 7L), seed = 21L)
  cases <- expand.grid(method = c("relative", "frequency", "co_occurrence"), scaling = c("max", "minmax", "rank"),
                       stringsAsFactors = FALSE)
  invisible(Map(\(method, scaling) {
    plain <- lapply(split(log, log$grp), \(one) aw_network(aw_counts(one, ss_states, method), ss_states, method))
    expected <- aw_joint_scale(plain, scaling)
    found <- ss_weights(ss_build(log, method, scaling = scaling, scaling_scope = "all"))
    invisible(lapply(names(plain), \(g) {
      expect_reference(found[[g]], expected[[g]], reference = if (identical(scaling, "rank")) "stats" else "scales",
                       covers = "build_network()",
                       quantity = sprintf("%s network of group %s, scaling = \"%s\" over three groups", method, g, scaling),
                       tolerance = 1e-12)
    }))
  }, cases$method, cases$scaling))
})

test_that("a shared scale after row normalisation, actor weighting and a threshold equals the steps one by one", {
  skip_without_reference("scales")
  log <- aw_log(c(X = 6L, Y = 5L), seed = 22L)
  counts <- lapply(split(log, log$grp), aw_counts, states = ss_states, method = "frequency")
  weighted <- aw_networks(counts, ss_states, "frequency", "icc")
  expected <- aw_joint_scale(lapply(weighted, prop.table, margin = 1L), "max")
  expected <- lapply(expected, \(m) replace(m, m < 0.4, 0))
  found <- ss_weights(ss_build(log, "frequency", actor_weight = "icc", scaling = c("normalize", "max"),
                               scaling_scope = "all", threshold = 0.4))
  invisible(lapply(c("X", "Y"), \(g) {
    expect_reference(found[[g]], expected[[g]], reference = "scales", covers = "build_network()",
                     quantity = sprintf("group %s: icc weights, normalize, max over both groups, threshold 0.4", g),
                     tolerance = 1e-10)
  }))
})

test_that("permutation() on a shared scale gives the exact p-values of all 70 shuffles, the third group held", {
  skip_without_reference("scales")
  log <- aw_log(c(X = 4L, Y = 4L, Z = 3L), seed = 23L)
  counts <- aw_counts(log, ss_states, "frequency")
  held <- aw_network(counts[9:11], ss_states, "frequency")
  invisible(lapply(c("max", "minmax", "rank"), \(scaling) {
    difference <- \(first) {
      pair <- counts[1:8]
      scaled <- aw_joint_scale(list(aw_network(pair[first], ss_states, "frequency"),
                                    aw_network(pair[!first], ss_states, "frequency"), held), scaling)
      scaled[[1L]] - scaled[[2L]]
    }
    nets <- ss_build(log, "frequency", scaling = scaling, scaling_scope = "all")
    found <- summary(permutation(nets$X, nets$Y, iter = 10000L, seed = 1, actor = "actor"))
    expected <- aw_reported(rs_edge_table(diff = difference(seq_len(8L) <= 4L),
                                          p_value = aw_exact_p(difference, 8L, 4L)), found)
    expect_reference(found, expected[c("from", "to", "diff")], reference = "scales", covers = "permutation()",
                     quantity = sprintf("observed differences, scaling = \"%s\" over three groups", scaling),
                     tolerance = 1e-12, key = c("from", "to"))
    # 10,000 random shuffles: the standard error of a p-value is at most 0.005.
    expect_reference(found, expected[c("from", "to", "p_value")],
                     reference = "independent: all 70 ways to split 8 actors, the third group held",
                     covers = "permutation()", quantity = sprintf("p-values, scaling = \"%s\" over three groups", scaling),
                     tolerance = 0.025, key = c("from", "to"))
  }))
})

test_that("bootstrap_network() on a shared scale has the mean and SD of all 729 joint resamples", {
  skip_without_reference("scales")
  log <- aw_log(c(X = 3L, Y = 3L), lens = c(25L, 40L, 60L), seed = 24L)
  counts <- lapply(split(log, log$grp), aw_counts, states = ss_states, method = "frequency")
  draws <- aw_resamples(3L)
  pairs <- expand.grid(x = seq_along(draws), y = seq_along(draws))
  joint <- Map(\(x, y) {
    aw_joint_scale(list(X = aw_network(counts$X[draws[[x]]], ss_states, "frequency"),
                        Y = aw_network(counts$Y[draws[[y]]], ss_states, "frequency")), "max")
  }, pairs$x, pairs$y)
  found <- summary(bootstrap_network(ss_build(log, "frequency", scaling = "max", scaling_scope = "all"),
                                     iter = 10000L, seed = 1))
  expected <- do.call(rbind, lapply(c("X", "Y"), \(g) cbind(group = g, aw_exact_moments(lapply(joint, `[[`, g)))))
  # Weights within 0-1 with SDs below 0.3: the standard errors of 10,000 draws are below 0.003.
  expect_reference(found, aw_reported(expected, found, c("group", "from", "to")),
                   reference = "independent: all 27 x 27 resamples of two groups of 3 actors, scaled together",
                   covers = "bootstrap_network()", quantity = "mean and SD, scaling = \"max\" over both groups",
                   tolerance = 0.015, key = c("group", "from", "to"))
})
