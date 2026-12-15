# build_network(actor_weight =, scaling_scope =) and their use in
# permutation() and bootstrap_network() (R/actor_weight.R).

# Two actors, two states, cells row-major: AA, AB, BA, BB.
# actor 1 leaves A ten times (9 to A, 1 to B); actor 2 leaves A twice (to B)
# and B six times (3 and 3).
.aw_units <- function() {
  matrix(c(9, 1, 0, 0,
           0, 2, 3, 3), nrow = 2L, byrow = TRUE)
}

# Long event log: `n_actors` actors, each one sequence of `len` states.
.aw_log <- function(n_actors = 12L, len = 6L, seed = 1L, same = FALSE) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  one <- sample(c("A", "B", "C"), len, replace = TRUE)
  states <- if (same) rep(one, n_actors) else
    sample(c("A", "B", "C"), n_actors * len, replace = TRUE)
  data.frame(
    actor = rep(sprintf("a%02d", seq_len(n_actors)), each = len),
    step = rep(seq_len(len), n_actors),
    action = states,
    arm = rep(rep(c("X", "Y"), length.out = n_actors), each = len),
    stringsAsFactors = FALSE
  )
}

.aw_regulation <- function(...) {
  build_network(group_regulation_long, method = "relative", action = "Action",
                actor = "Actor", time = "Time", ...)
}

# human_long with its 34 projects dealt into three arms
.aw_human <- function(...) {
  h <- human_long
  arms <- stats::setNames(rep(c("A", "B", "C"), length.out = 34L),
                          sort(unique(h$project)))
  h$arm <- unname(arms[h$project])
  suppressMessages(build_network(
    h, method = "relative", action = "code", actor = "project",
    session = "session_id", order = "order_in_session", group = "arm", ...))
}

# a .shuffled_pair() context at the observed rows of two networks
.aw_ctx <- function(x, y) {
  ux <- .count_units(x, x$actor_weight$actor, "x")
  uy <- .count_units(y, y$actor_weight$actor, "y")
  list(pooled = rbind(ux$trans, uy$trans),
       weight_ids = c(ux$ids, uy$ids), actor_weight = x$actor_weight,
       groups = c(x$actor_weight$group, y$actor_weight$group),
       kind = ux$kind, n_nodes = nrow(x$weights), nets = list(x, y),
       peers = .held_scale_peers(x, y),
       include_zeros = .scaling_includes_zeros(x$method), transform = identity,
       n_x = nrow(ux$trans), n_y = nrow(uy$trans))
}

test_that("unit weights follow each rule, and an actor with no data weighs 0", {
  n <- c(0, 1, 10, 100)
  expect_equal(.actor_unit_weight(n, "pooled"), n)
  expect_equal(.actor_unit_weight(n, "icc", 0.01), c(0, 1, 10 / 1.09, 100 / 1.99))
  expect_equal(.actor_unit_weight(n, "sqrt"), c(0, 1, sqrt(10), 10))
  expect_equal(.actor_unit_weight(n, "equal"), c(0, 1, 1, 1))
  # rho = 1: every actor with data weighs 1, an empty one 0 (not 0 / 0)
  expect_equal(.actor_unit_weight(n, "icc", 1), c(0, 1, 1, 1))
  # the Kish weight never passes 1 / rho
  expect_lt(max(.actor_unit_weight(1e6, "icc", 0.05)), 20)
})

test_that("relative networks weight actors row by row (hand-computed)", {
  u <- .aw_units()
  rel <- function(rule, icc = NULL) {
    .postprocess_counts(.actor_weighted_flat(u, rule, icc, 2L, TRUE),
                        2L, TRUE, NULL, 0)
  }
  # pooled: row A = (9, 3) / 12, row B = (3, 3) / 6
  expect_equal(rel("pooled"), matrix(c(0.75, 0.25, 0.5, 0.5), 2, byrow = TRUE))
  expect_equal(.actor_weighted_flat(u, "pooled", NULL, 2L, TRUE), colSums(u))
  # equal: row A is the mean of (0.9, 0.1) and (0, 1); row B has one actor
  expect_equal(rel("equal"), matrix(c(0.45, 0.55, 0.5, 0.5), 2, byrow = TRUE))
  expect_equal(rel("sqrt")[1, 1], sqrt(10) * 0.9 / (sqrt(10) + sqrt(2)))
  w1 <- 10 / (1 + 9 * 0.5)
  w2 <- 2 / (1 + 1 * 0.5)
  expect_equal(rel("icc", c(A = 0.5, B = 0))[1, 1], w1 * 0.9 / (w1 + w2))
  # rho = 0 is the pooled network
  expect_equal(rel("icc", c(A = 0, B = 0)), rel("pooled"))
  # every row is a distribution under every rule
  rules <- c("pooled", "equal", "sqrt")
  sums <- vapply(rules, function(r) rowSums(rel(r)), numeric(2))
  expect_equal(unname(sums), matrix(1, 2, 3))
})

test_that("count networks weight whole actors and keep their total", {
  u <- .aw_units()
  flat <- .actor_weighted_flat(u, "equal", NULL, 2L, FALSE)
  # 18 transitions, each actor half: 18 * (C1 / 10 + C2 / 8) / 2
  expect_equal(flat, 18 * (u[1, ] / 10 + u[2, ] / 8) / 2)
  expect_equal(sum(flat), sum(u))
  expect_equal(sum(.actor_weighted_flat(u, "sqrt", NULL, 2L, FALSE)), sum(u))
  # actors of equal size: every rule is the pooled sum
  even <- rbind(c(4, 1, 2, 1), c(1, 3, 1, 3))
  expect_equal(.actor_weighted_flat(even, "equal", NULL, 2L, FALSE),
               colSums(even))
})

test_that("co-occurrence counts an actor's unordered pairs, never row by row", {
  kind <- .count_kind("co_occurrence", list(type = "relative"), 2L)
  expect_false(kind$by_row)
  expect_true(kind$normalize)
  # cells AA, AB, BA, BB: the pair cells are AA, AB and BB
  expect_identical(kind$pair_cells, c(TRUE, TRUE, FALSE, TRUE))
  # actor "AA" holds one pair, actor "AB" one pair stored in two cells:
  # equal weighting of two one-pair actors is the pooled sum
  u <- rbind(c(1, 0, 0, 0), c(0, 1, 1, 0))
  flat <- .actor_weighted_flat(u, "equal", NULL, 2L, FALSE, kind$pair_cells)
  expect_equal(flat, colSums(u))
  expect_true(.count_kind("relative", list(), 2L)$by_row)
  expect_true(.count_kind("relative", list(), 2L)$normalize)
})

test_that("the within-group moment ICC (hand-checked cases)", {
  set.seed(11)
  N <- matrix(rpois(24, 6), 8, 3)
  # one group is the moment estimator of bayes_certainty()
  expect_equal(.moment_icc_strata(list(N)), .ct_moment_icc(N))
  # actors identical inside each group, groups far apart: no clustering
  same_x <- matrix(c(8, 2), 5, 2, byrow = TRUE)
  same_y <- matrix(c(2, 8), 5, 2, byrow = TRUE)
  expect_identical(.moment_icc_strata(list(same_x, same_y)), 0)
  # pooled, the group difference reads as clustering: each of the 10
  # actors adds chi-square 3.6, so rho = (36 - 9) / 81 = 1 / 3
  expect_equal(.ct_moment_icc(rbind(same_x, same_y)), 1 / 3)
  # one actor per group: clustering cannot be seen
  expect_identical(.moment_icc_strata(list(same_x[1, , drop = FALSE],
                                           same_y[1, , drop = FALSE])), 0)
})

test_that("rho is estimated within groups, so a group effect is not clustering", {
  set.seed(7)
  mk <- function(a, p, len) {
    data.frame(actor = a, step = seq_len(len),
               action = sample(c("A", "B"), len, TRUE, prob = p))
  }
  log <- do.call(rbind, Map(mk, sprintf("a%02d", 1:40),
                            rep(list(c(.8, .2), c(.2, .8)), each = 20),
                            rep(c(5, 80), 20)))
  log$grp <- ifelse(as.integer(sub("a", "", log$actor)) <= 20, "X", "Y")
  g <- build_network(log, method = "relative", action = "action",
                     actor = "actor", order = "step", group = "grp",
                     actor_weight = "icc")
  # the groups' actors are iid inside each group
  expect_true(all(g$X$actor_weight$icc < 0.05))
  expect_identical(g$X$actor_weight$icc, g$Y$actor_weight$icc)
  expect_named(g$X$actor_weight$icc, g$X$nodes$label)
  expect_named(g$X$actor_weight$tables, c("X", "Y"))
  expect_identical(g$X$actor_weight$group, "X")
  # at the observed tables, re-estimation returns the network's rho
  kind <- .count_kind("relative", g$X$params, 2L)
  expect_identical(
    .reestimate_rho(g$X$actor_weight, g$X$actor_weight$tables["X"], kind, 2L),
    g$X$actor_weight$icc)
  # a shuffle that moves every actor into one group sees the group effect
  tabs <- g$X$actor_weight$tables
  merged <- list(X = rbind(tabs$X, tabs$Y), Y = tabs$Y[0L, , drop = FALSE])
  expect_true(all(.reestimate_rho(g$X$actor_weight, merged, kind, 2L) > 0.2))
})

test_that("identical actors give rho 0, so icc weighting is the pooled network", {
  log <- .aw_log(same = TRUE)
  plain <- build_network(log, method = "frequency", action = "action",
                         actor = "actor", order = "step")
  icc <- build_network(log, method = "frequency", action = "action",
                       actor = "actor", order = "step", actor_weight = "icc")
  expect_identical(icc$actor_weight$icc, 0)
  expect_equal(icc$weights, plain$weights)
})

test_that("actor-weighted networks keep their totals and record the setting", {
  log <- .aw_log(n_actors = 20L, len = 8L)
  log$action[log$actor %in% c("a01", "a02")] <- "A"   # two unusual actors
  plain <- build_network(log, method = "frequency", action = "action",
                         actor = "actor", order = "step")
  eq <- build_network(log, method = "frequency", action = "action",
                      actor = "actor", order = "step", actor_weight = "equal")
  expect_equal(sum(eq$weights), sum(plain$weights))
  expect_identical(eq$actor_weight$rule, "equal")
  expect_identical(eq$actor_weight$actor, "actor")
  expect_null(eq$actor_weight$icc)
  # the default adds no field
  expect_null(plain$actor_weight)
  expect_null(plain$shared_scale)
  expect_output(print(eq), "Actor weight: equal by actor")
})

test_that("labels are applied after the counts are reweighted", {
  log <- data.frame(actor = rep(1:3, each = 2), step = rep(1:2, 3),
                    action = rep(c("A", "B"), 3))
  net <- build_network(log, method = "frequency", action = "action",
                       actor = "actor", order = "step",
                       actor_weight = "equal", labels = c(A = "*"))
  expect_equal(sum(net$weights), 3)
  expect_identical(net$nodes$label, c("*", "B"))
})

test_that("scaling_scope = 'all' puts every group on one scale", {
  raw <- .aw_regulation(group = "Achiever")
  own <- .aw_regulation(group = "Achiever", scaling = "max")
  all <- .aw_regulation(group = "Achiever", scaling = "max",
                        scaling_scope = "all")
  top <- max(vapply(raw, function(n) max(abs(n$weights)), numeric(1)))
  expect_equal(all$High$weights, raw$High$weights / top)
  expect_equal(all$Low$weights, raw$Low$weights / top)
  expect_equal(vapply(own, function(n) max(n$weights), numeric(1)),
               c(High = 1, Low = 1))
  expect_identical(attr(all, "scaling_scope"), "all")
  expect_identical(all$High$shared_scale$group, "High")
  expect_equal(all$High$shared_scale$weights$Low, raw$Low$weights)
  expect_identical(all$High$shared_scale$weights, all$Low$shared_scale$weights)
  expect_output(print(all$High), "one scale for all groups")
  # ranks run over the weights of both groups together
  ranked <- .aw_regulation(group = "Achiever", scaling = "rank",
                           scaling_scope = "all")
  nz <- c(raw$High$weights[raw$High$weights != 0],
          raw$Low$weights[raw$Low$weights != 0])
  expect_identical(max(c(ranked$High$weights, ranked$Low$weights)),
                   max(rank(nz)))
  # row-wise scaling is the same on one scale as on several
  norm_all <- .aw_regulation(group = "Achiever", scaling = "normalize",
                             scaling_scope = "all")
  norm_own <- .aw_regulation(group = "Achiever", scaling = "normalize")
  expect_equal(norm_all$Low$weights, norm_own$Low$weights)
})

test_that("a shared scope without scaling leaves `scaling` NULL (no partial match)", {
  g <- .aw_regulation(group = "Achiever", actor_weight = "sqrt",
                      scaling_scope = "all")
  expect_null(g$High$scaling)
  expect_true("scaling" %in% names(g$High))
  # no range to share: the networks are not on a shared scale
  expect_null(g$High$shared_scale)
  expect_null(attr(g, "scaling_scope"))
  norm <- .aw_regulation(group = "Achiever", scaling = "normalize",
                         scaling_scope = "all")
  expect_null(norm$High$shared_scale)
  expect_s3_class(centrality_stability(norm$High, iter = 5L), "net_stability")
  out <- capture.output(print(g$High))
  expect_false(any(grepl("Scaling:", out)))
})

test_that("the shuffle helper at the observed rows returns the built networks", {
  g <- .aw_human(actor_weight = "icc", scaling = "minmax",
                 scaling_scope = "all")
  x <- g[[1L]]
  y <- g[[3L]]
  ctx <- .aw_ctx(x, y)
  expect_named(ctx$peers, names(g)[2L])
  rows_x <- seq_len(ctx$n_x)
  pair <- .shuffled_pair(ctx, rows_x, -rows_x)
  expect_identical(unname(pair$mat_x), unname(x$weights))
  expect_identical(unname(pair$mat_y), unname(y$weights))
  # logical rows select the same
  in_x <- rep(c(TRUE, FALSE), c(ctx$n_x, ctx$n_y))
  expect_identical(.shuffled_pair(ctx, in_x, !in_x)$diff, pair$diff)
  res <- permutation(g, iter = 20L, seed = 1, actor = "project")
  label <- paste(names(g)[1L], "vs", names(g)[3L])
  expect_equal(res[[label]]$diff, x$weights - y$weights)
  expect_true(all(res[[label]]$p_values >= 1 / 21))
})

test_that("the observed weights come from the counts a shuffle rebuilds", {
  # a one-state network weighted by 1 / length: 3 x AAA against 4 x AA give
  # the same total, which a separate summation used to round apart
  log <- data.frame(id = c(rep(1:3, each = 3), rep(4:7, each = 2)),
                    step = c(rep(1:3, 3), rep(1:2, 4)), action = "A",
                    grp = c(rep("X", 9), rep("Y", 8)))
  g <- build_network(log, method = "frequency", action = "action",
                     actor = "id", order = "step", group = "grp",
                     params = list(weighted = TRUE),
                     scaling = "rank", scaling_scope = "all")
  ctx <- .aw_ctx(g$X, g$Y)
  rows_x <- seq_len(ctx$n_x)
  pair <- .shuffled_pair(ctx, rows_x, -rows_x)
  expect_identical(unname(pair$mat_x), unname(g$X$weights))
  expect_identical(unname(pair$mat_y), unname(g$Y$weights))
})

test_that("networks from different builds are not compared on a shared scale", {
  ranked <- .aw_regulation(group = "Achiever", scaling = "rank",
                           scaling_scope = "all")
  maxed <- .aw_regulation(group = "Achiever", scaling = "max",
                          scaling_scope = "all")
  own <- .aw_regulation(group = "Achiever", scaling = "max")
  expect_error(permutation(ranked$High, maxed$Low, iter = 5L),
               class = "nestimate_bad_input")
  expect_error(permutation(maxed$High, own$Low, iter = 5L),
               class = "nestimate_bad_input")
  # a group compared with itself shares no build pair
  expect_error(permutation(maxed$High, maxed$High, iter = 5L),
               class = "nestimate_bad_input")
})

test_that("the weighted bootstrap resamples whole actors", {
  log <- .aw_log(n_actors = 16L, len = 7L)
  log$team <- rep(rep(sprintf("t%d", 1:4), each = 4L), each = 7L)
  net <- build_network(log, method = "relative", action = "action",
                       actor = "actor", order = "step", actor_weight = "icc")
  states <- net$nodes$label
  u <- .count_units(net, "actor", "net")
  aw <- net$actor_weight
  # drawing every actor once rebuilds the network
  units <- .weighting_units(u$ids, NULL, NULL, "actor")
  expect_length(units, 16L)
  flat <- .weighted_replicate(u$trans, units, seq_along(units), u$ids, aw,
                              u$kind, length(states))
  expect_equal(.postprocess_counts(flat, length(states), TRUE, NULL, 0),
               unname(net$weights), ignore_attr = TRUE)
  # the reference draws sequences that join their own actor: drawing each
  # sequence once also rebuilds the network
  ref <- .weighted_replicate(u$trans, as.list(seq_len(nrow(u$trans))),
                             seq_len(nrow(u$trans)), u$ids, aw, u$kind,
                             length(states), new_actor_per_draw = FALSE)
  expect_equal(ref, flat)
  # blocks that contain the actors: same draws as the plain cluster bootstrap
  team <- .permutation_block_ids(net, "team", nrow(u$trans), "net")
  pooled_rule <- list(rule = "pooled", icc = NULL)
  draw <- function(f) {
    set.seed(5)
    f()
  }
  a <- draw(function() .bootstrap_counts(
    rowsum(u$trans, team, reorder = FALSE), "relative", states, NULL, 0,
    iter = 15L))
  b <- draw(function() .bootstrap_counts_weighted(
    u$trans, .weighting_units(u$ids, team, "team", "actor"), u$ids,
    pooled_rule, u$kind, states, NULL, 0, 15L, TRUE))
  expect_equal(a, b)
})

test_that("a bootstrap unit that splits a weighting actor is refused", {
  log <- data.frame(actor = c(1, 1, 1, 1, 2, 2),
                    session = c("s1", "s1", "s2", "s2", "s3", "s3"),
                    step = c(1, 2, 1, 2, 1, 2),
                    action = c("A", "A", "A", "A", "A", "B"))
  net <- build_network(log, method = "relative", action = "action",
                       actor = "actor", session = "session", order = "step",
                       actor_weight = "equal")
  expect_equal(unname(net$weights["A", ]), c(0.5, 0.5))
  expect_error(bootstrap_network(net, iter = 5L, actor = "session"),
               class = "nestimate_bad_actor")
  expect_s3_class(bootstrap_network(net, iter = 5L, seed = 1), "net_bootstrap")
  # one weighting actor leaves nothing to resample
  one <- build_network(subset(log, actor == 1), method = "relative",
                       action = "action", actor = "actor",
                       session = "session", order = "step",
                       actor_weight = "sqrt")
  expect_error(bootstrap_network(one, iter = 5L),
               class = "nestimate_single_sequence")
})

test_that("groups on one scale are bootstrapped together, from one stream", {
  g <- .aw_regulation(group = "Achiever", scaling = "max",
                      scaling_scope = "all")
  set.seed(2)
  draws <- lapply(g, function(net) {
    .bootstrap_draws(net, iter = 12L, actor = NULL, raw = TRUE)
  })
  done <- .finish_draws_jointly(draws, unclass(g))
  # in every replicate the larger of the two groups' maxima is 1
  top <- pmax(apply(done[[1L]]$boot_matrices, 1L, max),
              apply(done[[2L]]$boot_matrices, 1L, max))
  expect_equal(top, rep(1, 12L))
  boot <- bootstrap_network(g, iter = 12L, seed = 2)
  expect_s3_class(boot, "net_bootstrap_group")
  expect_equal(boot$High$original$weights, g$High$weights)
  # one group alone is scaled with the other held at its observed weights
  expect_s3_class(bootstrap_network(g$Low, iter = 12L, seed = 2),
                  "net_bootstrap")
  # two groups of the same size do not get the same draws
  log <- data.frame(id = rep(1:4, c(2, 4, 2, 4)),
                    step = c(1:2, 1:4, 1:2, 1:4), action = "A",
                    grp = rep(c("X", "X", "Y", "Y"), c(2, 4, 2, 4)))
  twin <- build_network(log, method = "frequency", action = "action",
                        actor = "id", order = "step", group = "grp",
                        scaling = "max", scaling_scope = "all")
  expect_gt(bootstrap_network(twin, iter = 100L, seed = 8)$X$sd[1, 1], 0)
})

test_that("the shared-scale bootstrap keeps each group's size and drops failed replicates", {
  net_of <- function(k) {
    list(weights = matrix(0, k, k), method = "cor", scaling = "max",
         threshold = 0, shared_scale = list(group = "g"))
  }
  nets <- list(net_of(2L), net_of(3L))
  small <- rbind(c(1, 2, 3, 4), c(1, 1, 1, 1))
  big <- rbind(c(1:9), c(NA, 2:9))
  done <- .finish_draws_jointly(
    list(list(boot_matrices = small), list(boot_matrices = big)), nets)
  expect_identical(dim(done[[1L]]$boot_matrices), c(2L, 4L))
  expect_identical(dim(done[[2L]]$boot_matrices), c(2L, 9L))
  # replicate 1: the shared maximum is 9
  expect_equal(done[[1L]]$boot_matrices[1L, ], c(1, 2, 3, 4) / 9)
  expect_equal(done[[2L]]$boot_matrices[1L, ], (1:9) / 9)
  # replicate 2 failed in the second group: no shared scale for either
  expect_true(all(is.na(done[[1L]]$boot_matrices[2L, ])))
  expect_true(all(is.na(done[[2L]]$boot_matrices[2L, ])))
})

test_that("a default build keeps the estimator's direction, as before", {
  net <- build_network(group_regulation_long, method = "co_occurrence",
                       action = "Action", actor = "Actor", time = "Time",
                       scaling = "normalize")
  boot <- bootstrap_network(net, iter = 5L, seed = 1)
  expect_false(boot$model$directed)
})

test_that("a network made directed by normalising keeps both directions", {
  g <- build_network(.aw_log(n_actors = 12L, len = 6L), method = "co_occurrence",
                     action = "action", actor = "actor", order = "step",
                     group = "arm", scaling = "normalize",
                     actor_weight = "equal")
  flipped <- Filter(function(net) isTRUE(net$directed), g)
  expect_gt(length(flipped), 0L)
  net <- flipped[[1L]]
  boot <- bootstrap_network(net, iter = 10L, seed = 1)
  expect_true(boot$model$directed)
  expect_identical(nrow(summary(boot)), sum(net$weights != 0))
})

test_that("predictability is recomputed for the shaped weights", {
  set.seed(3)
  df <- data.frame(g = rep(c("a", "b"), each = 60), x1 = rnorm(120),
                   x2 = rnorm(120), x3 = rnorm(120))
  df$x2 <- df$x2 + df$x1
  g <- build_network(df, method = "cor", group = "g", scaling = "max",
                     scaling_scope = "all", threshold = 1.1)
  expect_identical(g$a$n_edges, 0L)
  pred <- predictability(g$a)
  expect_equal(unname(g$a$predictability), pred$R2)
})

test_that("a non-numeric mgm threshold stays with the estimator", {
  set.seed(4)
  df <- data.frame(g = rep(c("a", "b"), each = 80), x1 = rnorm(160),
                   x2 = rnorm(160), x3 = rnorm(160))
  g <- build_network(df, method = "mgm", group = "g", threshold = "none",
                     scaling = "max", scaling_scope = "all")
  expect_s3_class(g, "netobject_group")
  expect_identical(attr(g, "scaling_scope"), "all")
})

test_that("an edge-betweenness network keeps the shaping of its source", {
  g <- .aw_regulation(group = "Achiever", actor_weight = "equal",
                      scaling = "max", scaling_scope = "all")
  eb <- net_edge_betweenness(g)
  expect_identical(eb$High$actor_weight, g$High$actor_weight)
  expect_identical(eb$High$shared_scale, g$High$shared_scale)
  expect_s3_class(permutation(eb, iter = 5L, seed = 1),
                  "net_permutation_group")
})

test_that("the blocked permutation reports the effective number of actors", {
  log <- .aw_log(n_actors = 12L, len = 6L)
  g <- build_network(log, method = "relative", action = "action",
                     actor = "actor", order = "step", group = "arm")
  res <- permutation(g, iter = 20L, seed = 1, actor = "actor")[[1L]]
  # equal-sized actors are worth exactly their number
  expect_equal(res$clustering$effective_actors, 12)
  expect_output(print(res), "Effective actors .*: 12.0 of 12")
})

test_that("an order column that is not declared is named", {
  log <- data.frame(actor = 1, order = c(3, 1, 2), action = c("C", "A", "B"))
  expect_message(build_network(log, method = "frequency", action = "action",
                               actor = "actor"),
                 "`order` not used", class = "nestimate_column_role")
  expect_no_message(build_network(log, method = "frequency",
                                  action = "action", actor = "actor",
                                  order = "order"),
                    class = "nestimate_column_role")
})

test_that("refusals are classed", {
  expect_error(build_network(trajectories, method = "relative",
                             actor_weight = "equal"),
               class = "nestimate_bad_input")
  log <- .aw_log()
  expect_error(build_network(log, method = "attention", action = "action",
                             actor = "actor", order = "step",
                             actor_weight = "equal"),
               class = "nestimate_bad_input")
  expect_error(build_network(log, method = "frequency", action = "action",
                             actor = "actor", order = "step",
                             params = list(weighted = TRUE),
                             actor_weight = "icc"),
               class = "nestimate_bad_input")
  set.seed(1)
  ml <- data.frame(id = rep(1:20, each = 5), g = rep(c("a", "b"), each = 50),
                   x1 = rnorm(100), x2 = rnorm(100), x3 = rnorm(100))
  expect_error(build_network(ml, method = "cor", actor = "id",
                             level = "within", group = "g", scaling = "max",
                             scaling_scope = "all"),
               class = "nestimate_bad_input")
  expect_error(suppressMessages(build_network(
    human_long[seq_len(3000L), ], method = "latency", action = "code",
    actor = "project", session = "session_id", time = "timestamp",
    group = "cluster", latency_cap = "120s", scaling = "max",
    scaling_scope = "all")),
    class = "nestimate_bad_input")
  weighted <- .aw_regulation(group = "Achiever", actor_weight = "equal")
  plain <- .aw_regulation(group = "Achiever")
  expect_error(permutation(weighted$High, plain$Low, iter = 5L),
               class = "nestimate_bad_input")
  shared <- .aw_regulation(group = "Achiever", scaling = "max",
                           scaling_scope = "all")
  expect_error(centrality_stability(weighted$High, iter = 5L),
               class = "nestimate_unsupported_setting")
  expect_error(casedrop_reliability(shared$High, iter = 5L),
               class = "nestimate_unsupported_setting")
  expect_error(mosaic_test(weighted$High),
               class = "nestimate_unsupported_setting")
  expect_error(entropy_bayes(weighted$High, draws = 100L),
               class = "nestimate_unsupported_setting")
  # two ungrouped "icc" builds hold different actors
  icc_a <- .aw_regulation(actor_weight = "icc")
  icc_b <- build_network(subset(group_regulation_long, Achiever == "High"),
                         method = "relative", action = "Action",
                         actor = "Actor", time = "Time", actor_weight = "icc")
  expect_error(permutation(icc_a, icc_b, iter = 5L),
               class = "nestimate_bad_input")
  # mixtures and clusterings
  base <- .aw_regulation(actor_weight = "equal")
  mmm <- build_mmm(.aw_regulation(), k = 2L, n_starts = 1L, max_iter = 10L,
                   seed = 1)
  expect_error(build_network(mmm, scaling = "max", scaling_scope = "all"),
               class = "nestimate_bad_input")
  cl <- build_clusters(base, k = 2L, seed = 1)
  expect_error(build_network(cl, actor_weight = "equal"),
               class = "nestimate_bad_input")
  expect_error(build_network(cl, inherit = TRUE),
               class = "nestimate_bad_input")
})
