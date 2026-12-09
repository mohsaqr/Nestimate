# ---- stability_landscape() / landscape_surface() / landscape_trend() ----

# A A B A C B C A -> AA 1, AB 1, AC 1, BA 1, BC 1, CA 1, CB 1.
# Stay probabilities: A 1/3, B 0, C 0. Occupancy: A 4/8, B 2/8, C 2/8.
toy <- data.frame(T1 = "A", T2 = "A", T3 = "B", T4 = "A", T5 = "C",
                  T6 = "B", T7 = "C", T8 = "A")

test_that("cup depth is the log of the hand-computed expected stay", {
  cups <- summary(stability_landscape(toy, iter = 0))
  expect_equal(cups$state, c("A", "B", "C"))
  expect_equal(cups$stay, c(1 / 3, 0, 0), tolerance = 1e-12)
  expect_equal(cups$dwell, c(1.5, 1, 1), tolerance = 1e-12)
  expect_equal(cups$depth, c(log(1.5), 0, 0), tolerance = 1e-12)
  expect_equal(cups$share, c(4, 2, 2) / 8, tolerance = 1e-12)
  expect_true(all(is.na(cups$ci_lower)))          # no resamples, no interval
  exits <- summary(stability_landscape(toy, iter = 0), table = "exits")
  expect_equal(exits$probability[exits$from == "A"], c(1, 1) / 3,
               tolerance = 1e-12)
})

test_that("depth follows the diagonal of build_network() and exp(depth) = dwell", {
  net <- build_network(trajectories, method = "relative")
  cups <- summary(stability_landscape(net, iter = 0))
  stay <- unname(diag(net$weights)[cups$state])
  expect_equal(cups$depth, -log(1 - stay), tolerance = 1e-12)
  expect_equal(exp(cups$depth), cups$dwell, tolerance = 1e-12)
})

test_that("three states: the circulation is the net flux on every edge", {
  set.seed(11)
  df <- as.data.frame(matrix(sample(c("A", "B", "C"), 30 * 8, replace = TRUE,
                                    prob = c(0.5, 0.3, 0.2)), nrow = 30))
  circ <- summary(stability_landscape(df, iter = 0), table = "circulation")
  P <- build_network(df, method = "relative")$weights[c("A", "B", "C"),
                                                     c("A", "B", "C")]
  pi <- passage_time(P)$stationary
  edge <- \(i, j) pi[i] * P[i, j] - pi[j] * P[j, i]
  expect_equal(circ$current, abs(unname(edge(1, 2))), tolerance = 1e-12)
  expect_equal(unname(edge(1, 2)), unname(edge(2, 3)), tolerance = 1e-12)
  expect_equal(unname(edge(1, 2)), unname(edge(3, 1)), tolerance = 1e-12)
  expect_error(summary(stability_landscape(
    data.frame(T1 = c("A", "B"), T2 = c("B", "A")), iter = 0),
    table = "circulation"), class = "nestimate_bad_input")
})

test_that("states sets the order and is validated", {
  land <- stability_landscape(toy, states = c("C", "A", "B"), iter = 0)
  expect_equal(summary(land)$state, c("C", "A", "B"))
  expect_error(stability_landscape(toy, states = c("A", "B"), iter = 0),
               class = "nestimate_bad_input")
  expect_error(stability_landscape(toy, states = c("A", "A", "B", "C"),
                                   iter = 0),
               class = "nestimate_bad_input")
})

test_that("non-transition networks and never-left states are refused", {
  set.seed(3)
  num <- as.data.frame(matrix(rnorm(60), ncol = 3))
  expect_error(stability_landscape(build_network(num, method = "cor")),
               class = "nestimate_not_markov")
  absorbing <- data.frame(T1 = c("A", "B"), T2 = c("B", "C"),
                          T3 = c("A", "C"), T4 = c("B", "C"))
  expect_error(stability_landscape(absorbing, iter = 0),
               class = "nestimate_landscape_unestimable")
})

test_that("grouped networks give one landscape per group", {
  df <- data.frame(T1 = c("A", "B", "A", "C", "A", "B"),
                   T2 = c("B", "A", "A", "A", "C", "C"),
                   T3 = c("A", "C", "B", "B", "B", "A"),
                   T4 = c("C", "B", "C", "A", "B", "C"),
                   grp = c("x", "x", "x", "y", "y", "y"))
  g <- build_network(df, method = "relative", group = "grp")
  cups <- summary(stability_landscape(g, iter = 0))
  expect_equal(unique(cups$group), c("x", "y"))
  expect_equal(nrow(cups), 6L)
})

test_that("seed makes the resampling reproducible and restores the RNG", {
  set.seed(99)
  before <- .Random.seed
  a <- summary(stability_landscape(trajectories, iter = 20, seed = 5))
  expect_identical(.Random.seed, before)
  b <- summary(stability_landscape(trajectories, iter = 20, seed = 5))
  expect_identical(a, b)
  expect_true(all(a$ci_lower <= a$depth & a$depth <= a$ci_upper))
})

test_that("a state left once can have an unbounded upper interval", {
  # C is left once: resamples without that sequence never leave C
  df <- data.frame(T1 = c("A", "A", "B", "C", "C"),
                   T2 = c("B", "A", "A", "C", "A"),
                   T3 = c("A", "B", "B", "C", "B"),
                   T4 = c("B", "A", "A", "C", "A"))
  cups <- summary(stability_landscape(df, iter = 200, seed = 1))
  expect_true(is.infinite(cups$ci_upper[cups$state == "C"]))
  expect_true(is.finite(cups$depth[cups$state == "C"]))
})

test_that("landscape_surface slices match an independent recomputation", {
  surf <- landscape_surface(trajectories, measure = "self_loop_tendency",
                            k = 20, n_grid = 5)
  full <- summary(surf, ends = FALSE)
  expect_equal(nrow(full), 5L * 3L)
  expect_true(all(full$effective_n <= 20 + 1e-9))
  met <- sequence_metrics(trajectories)
  keep <- which(met$valid_n >= 2)
  m <- met$self_loop_tendency[keep]
  y <- sort(unique(full$value))[3]
  d <- abs(m - y)
  h <- max(sort(d)[20], diff(range(m)) / 50)
  w <- ifelse(d < h, (1 - (d / h)^3)^3, 0)
  st <- c("Active", "Average", "Disengaged")
  tabs <- lapply(keep, \(i) {
    v <- trajectories[i, ]
    v <- v[!is.na(v)]
    table(factor(utils::head(v, -1), st), factor(v[-1], st))
  })
  n <- Reduce(`+`, Map(`*`, tabs, w))
  slice <- full[abs(full$value - y) < 1e-12, ]
  expect_equal(slice$depth, unname(-log(1 - diag(n) / rowSums(n))),
               tolerance = 1e-10)
})

test_that("landscape_surface summary and errors", {
  surf <- landscape_surface(trajectories,
                            measure = c("self_loop_tendency",
                                        "longitudinal_entropy"),
                            n_grid = 4)
  ends <- summary(surf)
  expect_equal(nrow(ends), 2L * 3L)
  expect_true(all(ends$low_value < ends$high_value))
  expect_error(landscape_surface(trajectories, measure = "dominant_state"),
               class = "nestimate_bad_input")
  expect_error(landscape_surface(trajectories, measure = "no_such_measure"),
               class = "nestimate_bad_input")
})

test_that("landscape_trend over phase: one full-length window is the landscape", {
  net <- build_network(trajectories, method = "relative")
  one <- summary(landscape_trend(net, window = 15, iter = 0))
  expect_equal(one$depth, summary(stability_landscape(net, iter = 0))$depth,
               tolerance = 1e-12)
  tr <- summary(landscape_trend(net, window = 5, iter = 0))
  expect_equal(nrow(tr), 11L * 3L)
  expect_equal(unique(tr$label)[1], "1-5")
  # window 2 at position 1 is the first transition of every sequence
  w2 <- summary(landscape_trend(net, window = 2, iter = 0))
  first <- table(factor(trajectories[, 1], c("Active", "Average", "Disengaged")),
                 factor(trajectories[, 2], c("Active", "Average", "Disengaged")))
  expect_equal(w2$depth[w2$value == 1.5],
               unname(-log(1 - diag(first) / rowSums(first))), tolerance = 1e-12)
})

test_that("landscape_trend over a covariate matches an independent slice", {
  set.seed(4)
  df <- data.frame(trajectories, grade = round(stats::rnorm(138, 70, 10), 1))
  net <- build_network(df, method = "relative")
  tr <- summary(landscape_trend(net, along = "grade", k = 25, n_grid = 4,
                                iter = 0))
  expect_equal(nrow(tr), 4L * 3L)
  seqs <- as.matrix(df[, 1:15])
  keep <- which(rowSums(!is.na(seqs)) >= 2)
  m <- df$grade[keep]
  y <- sort(unique(tr$value))[2]
  d <- abs(m - y)
  h <- max(sort(d)[25], diff(range(m)) / 50)
  w <- ifelse(d < h, (1 - (d / h)^3)^3, 0)
  st <- c("Active", "Average", "Disengaged")
  tabs <- lapply(keep, \(i) {
    v <- seqs[i, ]
    v <- v[!is.na(v)]
    table(factor(utils::head(v, -1), st), factor(v[-1], st))
  })
  n <- Reduce(`+`, Map(`*`, tabs, w))
  expect_equal(tr$depth[abs(tr$value - y) < 1e-12],
               unname(-log(1 - diag(n) / rowSums(n))), tolerance = 1e-10)
})

test_that("landscape_trend occupancy: cups -log pi and flux ridges", {
  net <- build_network(trajectories, method = "relative")
  st <- c("Disengaged", "Average", "Active")
  one <- summary(landscape_trend(net, depth = "occupancy", window = 15,
                                 states = st, iter = 0))
  P <- net$weights[st, st]
  pi <- passage_time(net, states = st)$stationary
  flux <- \(i, j) (pi[i] * P[i, j] + pi[j] * P[j, i]) / 2
  expect_equal(one$potential[one$feature == "well"], unname(-log(pi)),
               tolerance = 1e-10)
  expect_equal(one$potential[one$feature == "ridge"],
               unname(-log(c(flux(1, 2), flux(2, 3), flux(3, 1)))),
               tolerance = 1e-10)
  expect_equal(one$state[one$feature == "ridge"],
               c("Disengaged | Average", "Average | Active",
                 "Active | Disengaged"))
})

test_that("landscape_trend window: a share of the length within limits", {
  net <- build_network(trajectories, method = "relative")
  default <- landscape_trend(net, iter = 0)
  expect_identical(default$window, 3L)
  expect_identical(default$n_positions, 15L)
  # a share that resolves to 3 steps is the 3-step window itself
  expect_identical(summary(default),
                   summary(landscape_trend(net, window = 3, iter = 0)))
  expect_output(print(default), "3-step windows, 20% of 15 steps")
  # 0.1 * 15 = 1.5 is lifted to the lower limit, 0.5 * 15 = 7.5 rounds up,
  # 0.99 * 15 stops at the length minus one, which leaves two windows
  wins <- vapply(c(0.1, 0.5, 0.99), \(w)
    landscape_trend(net, window = w, iter = 0)$window, integer(1))
  expect_identical(wins, c(3L, 8L, 14L))
  expect_identical(landscape_trend(net, window_limits = c(5, Inf),
                                   iter = 0)$window, 5L)
  expect_identical(landscape_trend(net, window = 0.9, window_limits = c(3, 6),
                                   iter = 0)$window, 6L)
  # a whole number is used as given, outside the limits too
  expect_identical(landscape_trend(net, window = 7, window_limits = c(3, 4),
                                   iter = 0)$window, 7L)
  expect_true(is.na(landscape_trend(net, window = 7, iter = 0)$window_share))
  # 50 positions: a 10-step window
  m <- as.matrix(trajectories)
  long <- cbind(m, m, m, m[, 1:5])
  colnames(long) <- paste0("T", 1:50)
  expect_identical(landscape_trend(as.data.frame(long), iter = 0)$window, 10L)
  # a grouped network takes the share of its shortest group, for every group
  grp <- structure(list(A = build_network(trajectories[, 1:10], method = "relative"),
                        B = net), class = c("netobject_group", "list"))
  both <- landscape_trend(grp, window = 0.5, iter = 0)
  expect_identical(c(both$window, both$n_positions), c(5L, 10L))
  expect_identical(as.vector(table(summary(both)$group)), c(6L, 11L) * 3L)
})

test_that("landscape_trend flows: net movement of each pair from the window's counts", {
  net <- build_network(trajectories, method = "relative")
  st <- c("Disengaged", "Average", "Active")
  tr <- landscape_trend(net, window = 2, states = st, iter = 0)
  expect_identical(summary(tr), tr$table)
  fl <- summary(tr, table = "flows")
  expect_identical(nrow(fl), 14L * 3L)
  expect_identical(unique(paste(fl$from, fl$to)),
                   c("Disengaged Average", "Disengaged Active", "Average Active"))
  # window 2 at position 1 holds the first transition of every sequence
  n <- table(factor(trajectories[, 1], st), factor(trajectories[, 2], st))
  first <- fl[fl$value == 1.5, ]
  expect_equal(first$net, c(n[1, 2] - n[2, 1], n[1, 3] - n[3, 1], n[2, 3] - n[3, 2]) / sum(n),
               tolerance = 1e-12)
  # no resamples: no interval, so excludes_zero is unavailable
  expect_true(all(is.na(fl$ci_lower)) && all(is.na(fl$excludes_zero)))
  # the reversed state order turns each movement round
  back <- summary(landscape_trend(net, window = 2, states = rev(st), iter = 0),
                  table = "flows")
  expect_equal(back$net[back$value == 1.5 & back$from == "Active" & back$to == "Disengaged"],
               -first$net[2], tolerance = 1e-12)
})

test_that("landscape_trend circulation: the stationary net flux, equal on three states", {
  net <- build_network(trajectories, method = "relative")
  st <- c("Disengaged", "Average", "Active")
  one <- summary(landscape_trend(net, depth = "occupancy", window = 15, states = st,
                                 iter = 0), table = "circulation")
  P <- net$weights[st, st]
  pi <- passage_time(net, states = st)$stationary
  expect_identical(paste(one$from, one$to),
                   c("Disengaged Average", "Average Active", "Active Disengaged"))
  expect_equal(one$net, rep(unname(pi[1] * P[1, 2] - pi[2] * P[2, 1]), 3), tolerance = 1e-10)
  expect_error(summary(landscape_trend(net, iter = 0), table = "nope"))
})

test_that("landscape_trend flow plots draw every view and refuse circulation of stays", {
  skip_on_cran()
  tr <- landscape_trend(trajectories, iter = 20, seed = 1)
  invisible(lapply(c("timeline", "rings", "wheel"), \(type) {
    p <- plot(tr, type = type)
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
    expect_silent(ggplot2::ggplot_build(plot(tr, type = type, arrows = "all")))
    expect_silent(ggplot2::ggplot_build(plot(tr, type = type, arrows = "none")))
  }))
  clusters <- build_network(build_clusters(trajectories, k = 3, seed = 2026))
  grouped <- landscape_trend(clusters, iter = 10, seed = 1)
  expect_silent(ggplot2::ggplot_build(plot(grouped, type = "timeline")))
  expect_silent(ggplot2::ggplot_build(plot(grouped, type = "wheel")))
  expect_error(plot(tr, type = "circulation"), class = "nestimate_bad_input")
  occ <- landscape_trend(trajectories, depth = "occupancy", iter = 10, seed = 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(occ, type = "circulation"), occ)
  expect_identical(plot(occ, type = "circulation", arrows = "all"), occ)
})

test_that("landscape_trend flow tables count the resamples behind each interval", {
  net <- build_network(trajectories, method = "relative")
  tr <- landscape_trend(net, iter = 10, seed = 1)
  fl <- summary(tr, table = "flows")
  expect_identical(fl$resamples, rep(10L, nrow(fl)))
  ci <- summary(tr, table = "circulation")
  expect_true(all(ci$resamples <= 10L & ci$resamples >= 0L))
  expect_identical(summary(landscape_trend(net, iter = 0), table = "flows")$resamples,
                   rep(0L, nrow(fl)))
})

test_that("landscape_trend flow views: positions and end caps follow each network", {
  set.seed(4)
  df <- data.frame(trajectories, grade = round(stats::rnorm(138, 70, 10), 1),
                   cl = rep(c("X", "Y"), 69))
  g2 <- suppressMessages(build_network(df, method = "relative", group = "cl"))
  along_grade <- landscape_trend(g2, along = "grade", n_grid = 5, iter = 0)
  b <- .ls_flow_blocks(along_grade)
  # each network has a grid of its own, numbered 1 to n_grid
  expect_identical(lapply(split(b$pos, b$group), \(p) sort(unique(p))),
                   list(X = 1:5, Y = 1:5))
  expect_false(.ls_position_labels(b)$shared)
  arrows <- .ls_flow_arrows(along_grade, "all")
  expect_true(all(arrows$pos %in% 1:5))
  # a network with fewer windows ends earlier, and its end cap holds its own last window
  net <- build_network(trajectories, method = "relative")
  grp <- structure(list(A = build_network(trajectories[, 1:10], method = "relative"),
                        B = net), class = c("netobject_group", "list"))
  ends <- .ls_end_rows(.ls_flow_blocks(landscape_trend(grp, window = 0.5, iter = 0)))
  last <- ends[ends$end == "last", ]
  expect_identical(vapply(split(last$pos, last$group), max, integer(1)), c(A = 6L, B = 11L))
  expect_identical(as.vector(table(ends$group)), c(6L, 6L))
})

test_that("landscape_trend flow views draw one window and blocks of size 0", {
  skip_on_cran()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  one <- landscape_trend(trajectories, depth = "occupancy", window = 15, iter = 0)
  expect_identical(plot(one, type = "circulation"), one)
  # no state is ever repeated: every cup depth is 0, so no block has a size
  cycle <- as.data.frame(t(vapply(1:60, \(i) rep(c("A", "B", "C"), 3)[(i %% 3) + 1:6],
                                  character(6))))
  names(cycle) <- paste0("T", 1:6)
  flat <- landscape_trend(cycle, iter = 5, seed = 1)
  invisible(lapply(c("timeline", "rings", "wheel"), \(type)
    expect_silent(ggplot2::ggplot_build(plot(flat, type = type)))))
  set.seed(4)
  df <- data.frame(trajectories, grade = round(stats::rnorm(138, 70, 10), 1),
                   cl = rep(c("X", "Y"), 69))
  g2 <- suppressMessages(build_network(df, method = "relative", group = "cl"))
  along_grade <- landscape_trend(g2, along = "grade", n_grid = 5, iter = 0)
  invisible(lapply(c("timeline", "rings", "wheel"), \(type)
    expect_silent(ggplot2::ggplot_build(plot(along_grade, type = type, arrows = "all")))))
})

test_that("landscape_trend validates along and window, and scopes the seed", {
  net <- build_network(trajectories, method = "relative")
  expect_error(landscape_trend(net, along = "grade", iter = 0),
               class = "nestimate_bad_input")
  expect_error(landscape_trend(net, window = 16, iter = 0),
               class = "nestimate_bad_input")
  bad_windows <- list(0, 1, 2.5, -0.1, "a", c(0.2, 0.3), NA_real_)
  invisible(lapply(bad_windows, \(w)
    expect_error(landscape_trend(net, window = w, iter = 0),
                 class = "nestimate_bad_input")))
  bad_limits <- list(c(1, 5), c(5, 3), c(NA, 3), c(2.5, 4), 3, c(Inf, Inf))
  invisible(lapply(bad_limits, \(l)
    expect_error(landscape_trend(net, window_limits = l, iter = 0),
                 class = "nestimate_bad_input")))
  set.seed(7)
  before <- .Random.seed
  a <- summary(landscape_trend(net, iter = 10, seed = 3))
  expect_identical(.Random.seed, before)
  expect_identical(a, summary(landscape_trend(net, iter = 10, seed = 3)))
})

test_that("print and plot methods run", {
  skip_on_cran()
  land <- stability_landscape(trajectories,
                              states = c("Disengaged", "Average", "Active"),
                              iter = 20, seed = 1)
  expect_output(print(land), "Net circulation")
  p <- plot(land)
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))
  surf <- landscape_surface(trajectories, measure = "self_loop_tendency",
                            n_grid = 4)
  expect_output(print(surf), "Cup depth")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(surf), surf)
  tr <- landscape_trend(trajectories, iter = 10, seed = 1)
  expect_output(print(tr), "Cup depth")
  expect_silent(ggplot2::ggplot_build(plot(tr)))
  occ <- landscape_trend(trajectories, depth = "occupancy", window = 6,
                         iter = 5, seed = 1)
  expect_identical(plot(occ, type = "surface"), occ)
})

# A covariate with few distinct values: between two of them the k nearest
# sequences all lie at the half-width itself, so the tricube weights were all
# 0 and the depths NA. Those sequences now weigh equally, and the slice is
# the landscape of the nearest value's sequences.
test_that("landscape_trend over a covariate with few values has no empty slice", {
  df <- data.frame(trajectories, grade = rep(c(1, 2, 3), length.out = 138))
  net <- suppressMessages(build_network(df, method = "relative"))
  tr <- suppressMessages(summary(landscape_trend(net, along = "grade", k = 30,
                                                 n_grid = 6, iter = 0)))
  expect_identical(nrow(tr), 6L * 3L)
  expect_false(anyNA(tr$depth))
  # the slice at 1.4 lies nearest to the 46 sequences with grade 1
  expect_equal(sort(unique(tr$value)), c(1, 1.4, 1.8, 2.2, 2.6, 3))
  seqs <- as.matrix(df[df$grade == 1, 1:15])
  seqs <- seqs[rowSums(!is.na(seqs)) >= 2, ]
  st <- c("Active", "Average", "Disengaged")
  n <- table(factor(seqs[, -15], st), factor(seqs[, -1], st))
  expect_equal(tr$depth[abs(tr$value - 1.4) < 1e-9],
               unname(-log(1 - diag(n) / rowSums(n))), tolerance = 1e-12)
  expect_equal(.ls_kernel_weights(c(0.5, 0.5, 0.5, 1.5), 3, 0.1),
               c(1, 1, 1, 0))
  # with a sequence inside the half-width the weights are the tricube's
  expect_equal(.ls_kernel_weights(c(0.25, 0.5, 0.5, 1.5), 3, 0.1),
               c((1 - 0.5^3)^3, 0, 0, 0))
})

test_that("long input's per-sequence metadata works as a landscape covariate", {
  # build_network() averages a numeric column per actor; the result must be a
  # plain vector, which landscape_trend(along = ) can weight (a 1-d array
  # from tapply() failed with "non-conformable arrays").
  set.seed(4)
  actors <- 40L
  steps <- 8L
  long <- data.frame(actor = rep(seq_len(actors), each = steps),
                     step = rep(seq_len(steps), actors))
  long$state <- sample(c("A", "B", "C"), nrow(long), replace = TRUE)
  long$score <- rep(stats::runif(actors), each = steps) +
    stats::rnorm(nrow(long), sd = 0.01)
  net <- build_network(long, method = "relative", actor = "actor",
                       action = "state", order = "step")
  expect_null(dim(net$metadata$score))
  expect_equal(unname(net$metadata$score),
               as.vector(tapply(long$score, long$actor, mean)), tolerance = 1e-12)
  trend <- landscape_trend(net, along = "score", iter = 0, k = 10)
  expect_s3_class(trend, "net_landscape_trend")
  expect_true(all(summary(trend)$along == "score"))
})

test_that("categorical metadata of long input is a plain vector too", {
  long <- data.frame(actor = rep(1:6, each = 3), step = rep(1:3, 6),
                     state = rep(c("A", "B", "C"), 6),
                     school = rep(c("x", "y"), each = 9))
  net <- build_network(long, method = "relative", actor = "actor",
                       action = "state", order = "step")
  expect_null(dim(net$metadata$school))
  expect_identical(unname(net$metadata$school), rep(c("x", "y"), each = 3))
})

test_that("a tied most frequent value of factor or date metadata stays a label", {
  long <- data.frame(actor = rep(1:3, each = 2), step = rep(1:2, 3),
                     state = rep(c("A", "B"), 3),
                     school = factor(c("x", "y", "y", "y", "x", "x")),
                     when = as.Date("2026-01-01") + c(0, 1, 1, 1, 2, 2))
  net <- suppressMessages(build_network(long, method = "relative",
                                        actor = "actor", action = "state",
                                        order = "step"))
  # Actor 1 ties (x and y once each) and keeps its first value, as a label.
  expect_identical(unname(net$metadata$school), c("x", "y", "x"))
  expect_identical(unname(net$metadata$when),
                   c("2026-01-01", "2026-01-02", "2026-01-03"))
})

test_that("per-session metadata is looked up by session, not by position", {
  data <- data.frame(session = c(20, 20, 10, 10, 30),
                     score = c(1, 3, 5, 7, 9),
                     school = c("x", "x", "y", "y", "z"))
  meta <- .aggregate_metadata(data, "session", c("score", "school"))
  expect_equal(unname(meta$score), c(2, 6, 9))
  expect_identical(unname(meta$school), c("x", "y", "z"))
})


test_that("plot.net_landscape_trend leaves out windows almost no sequence reaches", {
  # 20 sequences of 6 steps and one of 12: windows past step 6 hold 1/21
  pat <- rep(c("A", "A", "B", "B"), 4)
  d <- as.data.frame(t(vapply(1:21, \(i) {
    s <- pat[(i %% 4) + 1:12]
    if (i < 21) s[7:12] <- NA
    s
  }, character(12))))
  names(d) <- paste0("T", 1:12)
  tr <- landscape_trend(d, window = 3, iter = 0)
  drawn <- .ls_drop_sparse(tr, 0.1)
  # ten windows, centred on 2 to 11: 5-7 (centre 6) still holds a transition
  # of every short sequence, the five after it hold none
  expect_identical(max(drawn$table$value), 6)
  expect_identical(drawn$sparse, 5L)
  expect_identical(max(drawn$flows$value), 6)
  expect_identical(.ls_drop_sparse(tr, 0), tr)
  expect_match(plot(tr)$labels$caption, "5 windows with under 10%", fixed = TRUE)
  expect_no_match(paste(plot(tr, min_share = 0)$labels$caption), "min_share")
  expect_error(plot(tr, min_share = 1), class = "nestimate_bad_input")
  # sequences of one length keep every window
  full <- landscape_trend(trajectories, iter = 0)
  expect_identical(.ls_drop_sparse(full, 0.1)$table, full$table)
})

test_that(".ls_spread keeps labels apart, in order and inside the panel", {
  expect_equal(.ls_spread(c(1, 1), 0.2, c(0, 2)), c(0.9, 1.1))
  expect_equal(.ls_spread(c(0, 0, 1.5), 0.2, c(0, 2)), c(0, 0.2, 1.5))
  expect_equal(.ls_spread(c(1.5, 0.5), 0.2, c(0, 2)), c(1.5, 0.5))
  expect_equal(.ls_spread(rep(1, 3), 5, c(0, 2)), c(0, 1, 2))
})

test_that("the trend lines carry no markers, except a point without a neighbour", {
  tab <- data.frame(group = "g", state = "A", value = 1:4, run = c(0, 0, 1, 2))
  expect_identical(.ls_alone(tab), c(FALSE, FALSE, TRUE, TRUE))
  built <- ggplot2::ggplot_build(plot(landscape_trend(trajectories, iter = 0)))
  geoms <- vapply(built$plot$layers, \(l) class(l$geom)[1L], character(1))
  expect_identical(nrow(built$data[[which(geoms == "GeomPoint")]]), 0L)
})

# two students, three days, one sequence per student-day
.ls_daily <- function(days = c("day 1", "day 2", "day 10")) {
  data.frame(
    student = rep(c("s1", "s2"), each = 12),
    day = rep(rep(days, each = 4), 2),
    action = c("A", "A", "B", "A", "A", "B", "B", "A", "B", "A", "A", "B",
               "B", "A", "A", "A", "B", "B", "A", "A", "A", "B", "A", "A"))
}
.ls_daily_net <- function(d, ...) {
  build_network(d, method = "relative", actor = "student", action = "action",
                session = "day", time_threshold = FALSE, ...)
}

test_that("landscape_trend(periods =) gives one landscape per period in the data", {
  d <- .ls_daily()
  tr <- landscape_trend(.ls_daily_net(d), periods = "day", iter = 0)
  s <- summary(tr)
  # by number, not alphabetically, and only the days that occur
  expect_identical(unique(s$label), c("day 1", "day 2", "day 10"))
  expect_identical(unique(s$value), c(1, 2, 3))
  # day 1: A A B A and B A A A. From A: A, B, A, A (3 of 4 stay), so log 4;
  # from B: A, A, so depth 0
  expect_equal(s$depth[s$label == "day 1"], c(log(4), 0))
  expect_equal(s$n_from[s$label == "day 1"], c(4, 2))
  # every period equals the landscape of that day alone
  only <- subset(d, day == "day 10")
  alone <- summary(stability_landscape(.ls_daily_net(only), iter = 0))
  expect_equal(s$depth[s$label == "day 10"], alone$depth)
  expect_identical(tr$along, "day")
})

test_that("landscape periods keep numbers and dates at their place", {
  num <- summary(landscape_trend(.ls_daily_net(.ls_daily(c(1L, 2L, 10L))),
                                 periods = "day", iter = 0))
  expect_identical(unique(num$value), c(1, 2, 10))
  dates <- as.Date("2026-03-01") + c(0, 1, 9)
  dt <- landscape_trend(.ls_daily_net(.ls_daily(dates)), periods = "day", iter = 0)
  expect_identical(unique(summary(dt)$label), as.character(dates))
  expect_equal(diff(unique(summary(dt)$value)), c(1, 8))
  # the ticks of the plot are the periods of the data
  b <- ggplot2::ggplot_build(plot(dt))
  x_scale <- b$layout$panel_params[[1]]$x
  expect_equal(x_scale$get_breaks(), as.numeric(dates))
  expect_identical(x_scale$get_labels(), as.character(dates))
  fac <- factor(c("pre", "mid", "post"), levels = c("pre", "mid", "post"))
  f <- summary(landscape_trend(.ls_daily_net(.ls_daily(fac)), periods = "day",
                               iter = 0))
  expect_identical(unique(f$label), c("pre", "mid", "post"))
})

test_that("landscape periods resample actors, with all their days", {
  # identical students: every resample of students equals the data
  one <- subset(daily_actions, student == "s01")
  twins <- do.call(rbind, lapply(1:5, \(i) transform(one, student = paste0("s", i))))
  s <- summary(landscape_trend(.ls_daily_net(twins), periods = "day", iter = 20,
                               seed = 1))
  ok <- is.finite(s$depth)
  expect_true(any(ok))
  expect_equal(s$ci_lower[ok], s$depth[ok])
  expect_equal(s$ci_upper[ok], s$depth[ok])
  expect_error(landscape_trend(.ls_daily_net(one), periods = "day", iter = 5),
               class = "nestimate_single_sequence")
})

test_that("landscape periods read groups and clusters", {
  skip_on_cran()
  d <- transform(daily_actions, class = ifelse(student < "s16", "A", "B"))
  grouped <- landscape_trend(.ls_daily_net(d, group = "class"), periods = "day",
                             iter = 5, seed = 1)
  expect_identical(grouped$groups, c("A", "B"))
  expect_identical(unique(summary(grouped)$label), paste("day", 1:7))
  invisible(lapply(c("lines", "timeline", "rings", "wheel"), \(type)
    expect_silent(ggplot2::ggplot_build(plot(grouped, type = type)))))
  expect_output(print(grouped), "along day (7 periods)", fixed = TRUE)
  clusters <- cluster_network(.ls_daily_net(d), k = 2)
  expect_length(landscape_trend(clusters, periods = "day", iter = 0)$groups, 2L)
  expect_error(landscape_trend(trajectories, periods = "day", iter = 0),
               class = "nestimate_bad_input")
  expect_error(landscape_trend(.ls_daily_net(d), along = "phase", periods = "day"),
               class = "nestimate_bad_input")
})

test_that("the block views of a long trend draw separate windows", {
  long <- as.data.frame(matrix(rep(c("A", "A", "B", "B", "A"), length.out = 5 * 301),
                               nrow = 5))
  names(long) <- paste0("T", seq_len(301))
  tr <- landscape_trend(long, window = 50, iter = 0)
  thin <- .ls_thin_windows(tr)
  # 252 windows, starts 1 to 252
  expect_identical(unique(thin$table$label),
                   c("1-50", "51-100", "101-150", "151-200", "201-250", "251-300"))
  expect_identical(unique(thin$flows$label), unique(thin$table$label))
  # short windows: 12 evenly spaced ones, not 30
  many <- .ls_thin_windows(landscape_trend(long, window = 10, iter = 0))
  expect_lte(length(unique(many$table$label)), 12L)
  # overlapping when separate windows would leave too few
  wide <- .ls_thin_windows(landscape_trend(long, window = 100, iter = 0))
  expect_length(unique(wide$table$label), 12L)
  short <- landscape_trend(trajectories, iter = 0)
  expect_identical(.ls_thin_windows(short), short)
  invisible(lapply(c("timeline", "rings", "wheel"), \(type) {
    p <- plot(tr, type = type)
    expect_match(p$labels$caption, "every 50 time steps", fixed = TRUE)
    expect_silent(ggplot2::ggplot_build(p))
  }))
})

test_that("landscape periods need no session: the day of every event is read", {
  skip_on_cran()
  d <- transform(daily_actions, class = ifelse(student < "s16", "A", "B"))
  whole <- function(...) suppressMessages(build_network(
    d, method = "relative", actor = "student", action = "action", ...))
  trend <- function(net) landscape_trend(net, periods = "day", iter = 5, seed = 1)
  expect_equal(trend(whole()), trend(.ls_daily_net(d)))
  expect_equal(trend(whole(group = "class")), trend(.ls_daily_net(d, group = "class")))
  # clusters of students, followed over the days
  clusters <- trend(cluster_network(whole(), k = 2))
  expect_length(clusters$groups, 2L)
  expect_setequal(summary(clusters)$label, paste("day", 1:7))
  # an unknown column, and a network that lost its events
  expect_error(landscape_trend(whole(), periods = "week", iter = 0),
               class = "nestimate_bad_input")
  old <- whole()
  old$event_metadata <- NULL
  expect_error(landscape_trend(old, periods = "day", iter = 0),
               class = "nestimate_bad_input")
})

test_that("a sequence is split by period with its start and end markers", {
  d <- data.frame(id = "a", month = c("Jan", "Jan", "Feb", "Feb"),
                  act = c("x", "y", "y", "x"))
  net <- suppressMessages(build_network(d, method = "relative", actor = "id",
                                        action = "act", start = TRUE, end = TRUE))
  parts <- .split_by_period(.ls_sequences(net)$states, net$event_metadata,
                            "month", begin = TRUE)
  expect_identical(unname(parts$states),
                   rbind(c("Start", "x", "y"), c("y", "x", "End")))
  expect_identical(parts$period, c("Jan", "Feb"))
})

test_that("landscape figures carry no caption unless something is not drawn", {
  skip_on_cran()
  net <- .ls_daily_net(daily_actions)
  tr <- landscape_trend(net, periods = "day", iter = 5, seed = 1)
  invisible(lapply(c("lines", "timeline", "rings", "wheel"), \(type)
    expect_null(plot(tr, type = type)$labels$caption)))
  expect_null(plot(stability_landscape(net, iter = 5, seed = 1))$labels$caption)
  none <- landscape_trend(net, periods = "day", iter = 0)
  expect_match(plot(none, type = "timeline")$labels$caption, "iter = 0", fixed = TRUE)
})

test_that("long arrows of one column stand apart, and light text is darkened", {
  a <- data.frame(group = "g", pos = c(1, 1, 1, 2), source = c(2, 3, 1, 1),
                  target = c(4, 1, 2, 3), size = 1)
  placed <- .ls_place_arrows(a)
  expect_equal(placed$offset, c(0.3, 0.1, -0.15, 0.2))
  expect_equal(unique(placed$shrink), 1)
  # ten states, every long arrow drawn: still inside the column
  all_pairs <- subset(expand.grid(source = 1:10, target = 1:10), source < target)
  crowd <- .ls_place_arrows(transform(all_pairs, group = "g", pos = 1, size = 1))
  expect_true(all(abs(crowd$offset) < 0.47))
  ink <- .ls_text_colors(c(a = "#F0E442", b = "#0072B2"))
  expect_identical(ink[["b"]], "#0072B2")
  expect_false(ink[["a"]] == "#F0E442")
  expect_named(ink, c("a", "b"))
  expect_identical(.ls_wrap(c("Ambivalent motivation", "Active")),
                   c("Ambivalent\nmotivation", "Active"))
})

test_that("surfaces draw a wider box; its projection maps the original coordinates", {
  skip_on_cran()
  x <- seq(0, 4, length.out = 9)
  y <- 1:7
  z <- outer(sin(x), cos(y)) + 2
  zlim <- range(z)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  own <- graphics::persp(x, y, z, zlim = zlim, theta = 10, phi = 30, expand = 0.7)
  same <- .ls_persp(x, y, z, zlim, width = 1, theta = 10, phi = 30)
  expect_equal(unname(same), unname(own))
  wide <- .ls_persp(x, y, z, zlim, width = 2, theta = 0, phi = 0)
  # persp() fits the whole box to the device, so compare its shape: the
  # width of the front edge over its height, seen straight on
  shape <- \(pm) {
    across <- diff(grDevices::trans3d(range(x), 1, zlim[1], pm)$x)
    tall <- diff(grDevices::trans3d(0, 1, zlim, pm)$y)
    across / tall
  }
  square <- .ls_persp(x, y, z, zlim, width = 1, theta = 0, phi = 0)
  expect_equal(shape(wide) / shape(square), 2, tolerance = 1e-6)
  expect_equal(.ls_box_width(3), 1)
  expect_equal(.ls_box_width(5), 5 / 3)
  expect_equal(.ls_box_width(12), 2.5)
})
