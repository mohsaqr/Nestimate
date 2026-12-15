# permutation(equal_actors =) and bootstrap_network(equal_actors =):
# groups compared and resampled at the same number of actors.

# `sizes` actors per group, each one sequence of a length drawn from `lens`
.eq_log <- function(sizes = c(G15 = 15L, G9 = 9L), lens = c(4, 10, 40),
                    seed = 3L) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  n <- sum(sizes)
  len <- sample(lens, n, replace = TRUE)
  data.frame(
    actor = rep(sprintf("a%02d", seq_len(n)), len),
    grp = rep(rep(names(sizes), sizes), len),
    step = sequence(len),
    action = sample(c("A", "B", "C"), sum(len), replace = TRUE),
    stringsAsFactors = FALSE
  )
}

.eq_net <- function(log = .eq_log(), method = "relative", ...) {
  build_network(log, method = method, action = "action", actor = "actor",
                order = "step", group = "grp", ...)
}

test_that("groups of equal size: every subset is every actor", {
  g <- .eq_net(.eq_log(sizes = c(X = 6L, Y = 6L)))
  res <- permutation(g, iter = 20L, seed = 1, equal_actors = "mean")[[1L]]
  expect_equal(res$diff, g$X$weights - g$Y$weights)
  expect_identical(res$equal_actors$n_actors, 6L)
  expect_identical(res$equal_actors$subsets, 200L)
  res_max <- permutation(g, iter = 20L, seed = 1, equal_actors = "max")[[1L]]
  expect_equal(res_max$diff, g$X$weights - g$Y$weights)
})

test_that("the equal-size difference is the mean over the drawn subsets", {
  g <- .eq_net(method = "frequency")
  x <- g$G15
  y <- g$G9
  nodes <- x$nodes$label
  tx <- .precompute_per_sequence(x$data, "frequency", x$params, nodes)
  ty <- .precompute_per_sequence(y$data, "frequency", y$params, nodes)
  ids <- c(.permutation_block_ids(x, "actor", nrow(tx), "x"),
           .permutation_block_ids(y, "actor", nrow(ty), "y"))
  ctx <- list(pooled = rbind(tx, ty), kind = .count_kind("frequency", x$params, 3L),
              n_nodes = 3L, nets = list(x, y), peers = list(),
              include_zeros = FALSE, transform = identity)
  is_x <- rep(c(TRUE, FALSE), c(nrow(tx), nrow(ty)))
  set.seed(9)
  eq <- .equal_actor_setup(ctx, ids, is_x, "mean")
  expect_identical(eq$size, 9L)
  stat <- .equal_actor_stat(eq, eq$observed_side)
  # by hand: subset m keeps each side's 9 actors of highest priority in m
  counts <- eq$ctx$pooled
  by_hand <- rowMeans(vapply(seq_len(nrow(eq$priority)), function(m) {
    top <- function(s) {
      on <- which(s)
      on[order(eq$priority[m, on])][seq_len(9L)]
    }
    cx <- colSums(counts[top(eq$observed_side), , drop = FALSE])
    cy <- colSums(counts[top(!eq$observed_side), , drop = FALSE])
    as.vector(matrix(cx - cy, 3L, 3L, byrow = TRUE))
  }, numeric(9L)))
  expect_equal(stat, by_hand)
  # the statistic is a fixed function of the labels
  expect_identical(.equal_actor_stat(eq, eq$observed_side), stat)
  # "max" picks, per cell, the subset difference of largest size
  eq$contrast <- "max"
  biggest <- .equal_actor_stat(eq, eq$observed_side)
  expect_true(all(abs(biggest) >= abs(stat) - 1e-12))
})

test_that("an equal-actor permutation runs, prints and stays reproducible", {
  g <- .eq_net()
  a <- permutation(g, iter = 30L, seed = 4, equal_actors = "mean")
  b <- permutation(g, iter = 30L, seed = 4, equal_actors = "mean")
  expect_identical(a[[1L]]$p_values, b[[1L]]$p_values)
  expect_true(all(a[[1L]]$p_values >= 1 / 31))
  expect_output(print(a[[1L]]), "Equal actors: 9 per group, the mean difference")
  m <- permutation(g, iter = 30L, seed = 4, equal_actors = "max")
  expect_output(print(m[[1L]]), "the largest difference")
  # the default adds nothing
  expect_null(permutation(g, iter = 5L, seed = 4)[[1L]]$equal_actors)
})

test_that("actor-weighted networks are reweighted in every subset", {
  g <- .eq_net(.eq_log(sizes = c(X = 5L, Y = 5L)), actor_weight = "icc")
  res <- permutation(g, iter = 10L, seed = 2, equal_actors = "mean")[[1L]]
  # equal sizes: the subsets are the networks themselves
  expect_equal(res$diff, g$X$weights - g$Y$weights)
})

test_that("bootstrap draws the smallest group's actor count", {
  # three units of 1, 10 and 100 transitions, two drawn per replicate
  units <- rbind(c(1, 0, 0, 0), c(0, 10, 0, 0), c(0, 0, 100, 0))
  set.seed(1)
  boot <- .bootstrap_counts(units, "frequency", c("A", "B"), NULL, 0,
                            iter = 50L, size = 2L)
  expect_true(all(rowSums(boot) %in% c(2, 11, 20, 101, 110, 200)))
  g <- .eq_net()
  plain <- bootstrap_network(g, iter = 40L, seed = 1)
  equal <- bootstrap_network(g, iter = 40L, seed = 1, equal_actors = "mean")
  # the smallest group draws as many actors as it has: unchanged
  expect_equal(equal$G9$boot_matrices, plain$G9$boot_matrices)
  expect_identical(equal$G15$equal_actors$n_actors, 9L)
  expect_output(print(equal), "every group resampled with 9 actors")
  expect_output(print(equal$G15), "Equal actors: 9 per resample")
  # fewer actors, wider intervals
  width <- function(b) mean(summary(b)$ci_upper - summary(b)$ci_lower)
  expect_gt(width(equal$G15), width(plain$G15))
})

test_that("equal_actors refusals are classed", {
  g <- .eq_net()
  expect_error(bootstrap_network(g$G15, iter = 5L, equal_actors = "mean"),
               class = "nestimate_bad_input")
  expect_error(permutation(g, iter = 5L, equal_actors = "mean",
                           measures = "InStrength"),
               class = "nestimate_unsupported_setting")
  expect_error(permutation(g$G15, g$G9, iter = 5L, paired = TRUE,
                           equal_actors = "mean"),
               class = "nestimate_unsupported_setting")
  # an actor with data in both groups
  log <- .eq_log(sizes = c(X = 4L, Y = 4L))
  log$grp[log$actor == "a01"][1L] <- "Y"
  crossed <- .eq_net(log)
  expect_error(permutation(crossed, iter = 5L, equal_actors = "mean"),
               class = "nestimate_bad_actor")
  # one actor in a group (two sessions, so the group can be resampled)
  log1 <- .eq_log(sizes = c(X = 4L, Y = 1L))
  log1$session <- paste0(log1$actor, "_s1")
  one <- log1[log1$grp == "Y", ]
  one$session <- paste0(one$actor, "_s2")
  log1 <- rbind(log1, one)
  tiny <- build_network(log1, method = "relative", action = "action",
                        actor = "actor", session = "session", order = "step",
                        group = "grp")
  expect_error(bootstrap_network(tiny, iter = 5L, equal_actors = "mean"),
               class = "nestimate_bad_actor")
  # a network with no actors
  traj <- as.data.frame(trajectories)
  traj$arm <- rep(c("a", "b"), length.out = nrow(traj))
  wide <- build_network(traj, method = "relative", group = "arm")
  expect_error(permutation(wide, iter = 5L, equal_actors = "mean"),
               class = "nestimate_bad_actor")
  # under actor_weight, the drawn actors are the weighting actors
  log2 <- .eq_log(sizes = c(X = 4L, Y = 4L))
  log2$team <- substr(log2$actor, 1L, 2L)
  w <- .eq_net(log2, actor_weight = "equal")
  expect_error(permutation(w, iter = 5L, actor = "team",
                           equal_actors = "mean"),
               class = "nestimate_bad_actor")
  set.seed(1)
  cors <- data.frame(g = rep(c("a", "b"), each = 40), v1 = rnorm(80),
                     v2 = rnorm(80), v3 = rnorm(80))
  assoc <- build_network(cors, method = "cor", group = "g")
  expect_error(permutation(assoc, iter = 5L, actor = "g",
                           equal_actors = "mean"),
               class = "nestimate_unsupported_setting")
})
