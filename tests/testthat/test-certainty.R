test_that("certainty returns a net_bootstrap-format object", {
  set.seed(1)
  seqs <- data.frame(
    V1 = sample(LETTERS[1:4], 40, TRUE), V2 = sample(LETTERS[1:4], 40, TRUE),
    V3 = sample(LETTERS[1:4], 40, TRUE), V4 = sample(LETTERS[1:4], 40, TRUE)
  )
  net <- build_network(seqs, method = "relative")
  cert <- bayes_certainty(net)

  expect_true(inherits(cert, "net_certainty"))
  expect_true(inherits(cert, "net_bootstrap"))   # drop-in
  # exact net_bootstrap slot set
  boot_slots <- c("original", "mean", "sd", "p_values", "significant",
                  "ci_lower", "ci_upper", "cr_lower", "cr_upper", "summary",
                  "model", "method", "params", "iter", "ci_level", "inference",
                  "consistency_range", "edge_threshold", "ci_method")
  expect_true(all(boot_slots %in% names(cert)))
  # summary has the same columns as a bootstrap stability summary
  expect_true(all(c("from", "to", "weight", "mean", "sd", "p_value", "sig",
                    "ci_lower", "ci_upper", "cr_lower", "cr_upper")
                  %in% names(summary(cert))))
})

test_that("inherited net_bootstrap summary method works (true drop-in)", {
  seqs <- data.frame(V1 = c("A","B","A","C","B"), V2 = c("B","C","B","A","C"),
                     V3 = c("C","A","C","B","A"))
  net <- build_network(seqs, method = "relative")
  cert <- bayes_certainty(net)
  # summary() dispatches to summary.net_bootstrap and returns the data frame
  expect_identical(summary(cert), cert$summary)
  expect_s3_class(cert$model, "netobject")
})

test_that("posterior mean and ci match the closed-form Beta", {
  seqs <- data.frame(V1 = c("A","A","B","B","C","C"),
                     V2 = c("B","C","A","C","A","B"))
  net <- build_network(seqs, method = "relative")
  cert <- bayes_certainty(net, prior = 0.5, ci_level = 0.05)

  nodes <- net$nodes$label
  C <- net$frequency_matrix[nodes, nodes]
  a <- C + 0.5
  rowA <- rowSums(a)
  expected_mean <- a / rowA
  expect_equal(cert$mean, expected_mean, tolerance = 1e-12)

  b <- matrix(rowA, length(nodes), length(nodes)) - a
  expect_equal(cert$ci_lower, matrix(qbeta(0.025, a, b), length(nodes),
               dimnames = dimnames(C)), tolerance = 1e-12)
})

test_that("stability p-value is posterior mass outside the consistency band", {
  seqs <- data.frame(V1 = c("A","B","A","C","B"), V2 = c("B","C","B","A","C"),
                     V3 = c("C","A","C","B","A"))
  net <- build_network(seqs, method = "relative")
  cert <- bayes_certainty(net, consistency_range = c(0.75, 1.25))
  nodes <- net$nodes$label
  C <- net$frequency_matrix[nodes, nodes]; W <- net$weights[nodes, nodes]
  a <- C + 0.5; b <- matrix(rowSums(a), length(nodes), length(nodes)) - a
  cr_lo <- pmin(W * 0.75, W * 1.25); cr_hi <- pmax(W * 0.75, W * 1.25)
  expected_p <- pbeta(cr_lo, a, b) + (1 - pbeta(cr_hi, a, b))
  expect_equal(cert$p_values, matrix(expected_p, length(nodes),
               dimnames = dimnames(C)), tolerance = 1e-12)
})

test_that("certainty rejects non-relative networks", {
  set.seed(1)
  d <- as.data.frame(matrix(rnorm(120), ncol = 4))
  net <- build_network(d, method = "cor")
  expect_error(bayes_certainty(net), "transition-probability network")
})

test_that("certainty rejects scaled networks (posterior is on probability scale)", {
  set.seed(1)
  seqs <- data.frame(V1 = sample(LETTERS[1:4], 40, TRUE),
                     V2 = sample(LETTERS[1:4], 40, TRUE),
                     V3 = sample(LETTERS[1:4], 40, TRUE))
  net <- build_network(seqs, method = "relative", scaling = "max")
  expect_error(bayes_certainty(net), "unscaled transition network")
  # unscaled is accepted
  expect_s3_class(bayes_certainty(build_network(seqs, method = "relative")),
                  "net_certainty")
})

test_that("certainty dispatches over netobject_group", {
  s <- data.frame(V1 = c("A","B","A","C","B","A"),
                  V2 = c("B","C","B","A","C","B"),
                  V3 = c("C","A","C","B","A","C"),
                  grp = c("X","X","X","Y","Y","Y"))
  nets <- build_network(s, method = "relative", group = "grp")
  cg <- bayes_certainty(nets)
  expect_true(inherits(cg, "net_certainty_group"))
  expect_true(inherits(cg, "net_bootstrap_group"))
  expect_length(cg, 2L)
  expect_true(inherits(cg[[1]], "net_certainty"))
})

test_that("a bare cograph_network is recounted from its sequences", {
  # Every off-diagonal transition observed once: row A of counts + 0.5 is
  # (0.5, 1.5, 1.5), sum 3.5, so A->A = 1/7 and A->B = 3/7.
  seqs <- data.frame(V1 = c("A", "A", "B", "B", "C", "C"),
                     V2 = c("B", "C", "A", "C", "A", "B"))
  net <- build_network(seqs, method = "relative")
  bare <- net
  class(bare) <- "cograph_network"
  cert <- bayes_certainty(bare, prior = 0.5)
  expect_equal(cert$mean["A", "A"], 1 / 7)
  expect_equal(cert$mean["A", "B"], 3 / 7)
  expect_equal(cert$mean, bayes_certainty(net, prior = 0.5)$mean)
  # Without sequences, or with weights its sequences do not reproduce: refused.
  no_data <- bare
  no_data$data <- NULL
  expect_error(bayes_certainty(no_data), class = "nestimate_bad_input")
  changed <- bare
  changed$weights["A", "B"] <- 0
  expect_error(bayes_certainty(changed), class = "nestimate_bad_input")
})

test_that("certainty refuses an mcml with a classed error", {
  seqs <- data.frame(T1 = c("A", "B", "A", "C"), T2 = c("B", "C", "C", "D"),
                     T3 = c("C", "D", "D", "A"))
  mc <- build_mcml(seqs, list(Z = c("A", "B"), G = c("C", "D")))
  expect_error(bayes_certainty(mc), class = "nestimate_bad_input")
})

# ---- bayes_certainty(actor = ): counts scaled to their effective size ----

.ct_nested_net <- function() {
  set.seed(42)
  st <- c("A", "B", "C")
  # two kinds of actor with different habits, five sequences each
  rows <- lapply(seq_len(60), function(s) {
    habit <- if ((s - 1L) %/% 5L %% 2L == 0L) c(0.7, 0.2, 0.1) else c(0.1, 0.2, 0.7)
    x <- character(10)
    x[1] <- sample(st, 1)
    for (t in 2:10) x[t] <- sample(st, 1, prob = habit)   # each step drawn from the actor's habit
    x
  })
  wide <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(wide) <- paste0("T", 1:10)
  wide$person <- sprintf("P%02d", rep(1:12, each = 5))
  suppressMessages(build_network(wide, method = "relative"))
}

test_that("bayes_certainty(actor = ) divides each row's counts by the moment design effect", {
  net <- .ct_nested_net()
  cert <- bayes_certainty(net, actor = "person")
  de <- summary(cert, table = "states")
  expect_identical(de$state, c("A", "B", "C"))
  expect_true(all(de$nested))
  # design effect from its definition, with the estimated intraclass correlation
  units <- rowsum(Nestimate:::.precompute_per_sequence(
    Nestimate:::.resampling_transition_data(net$data, net$metadata, net$params),
    "frequency", net$params, c("A", "B", "C")), rep(sprintf("P%02d", 1:12), each = 5))
  deff <- vapply(1:3, function(r) {
    n <- rowSums(units[, (r - 1) * 3 + 1:3])
    sum(n * (1 + (n - 1) * de$icc[r])) / sum(n)
  }, numeric(1))
  expect_equal(de$design_effect, deff)
  # the Beta posterior of the scaled counts
  counts <- net$frequency_matrix[c("A", "B", "C"), c("A", "B", "C")] / de$design_effect
  a <- counts + 0.5
  b <- rowSums(a) - a
  expect_equal(cert$mean, a / rowSums(a), ignore_attr = TRUE)
  expect_equal(cert$ci_upper, matrix(qbeta(0.975, a, b), 3, 3), ignore_attr = TRUE)
})

test_that("nesting lowers the effective count, and widens the intervals when actors differ", {
  net <- .ct_nested_net()
  pooled <- summary(bayes_certainty(net))
  nested <- summary(bayes_certainty(net, actor = "person"))
  de <- summary(bayes_certainty(net, actor = "person"), table = "states")
  expect_true(all(de$design_effect >= 1))
  expect_true(all(de$effective_transitions <= de$transitions))
  # two kinds of actor: the clustering is strong, and with three states the prior stays weak
  expect_true(all(de$design_effect > 1.5))
  expect_true(all(nested$ci_upper - nested$ci_lower > pooled$ci_upper - pooled$ci_lower))
  expect_true(all(nested$nested))
})

test_that("with equal actor sizes the design effect is Pearson's X2 over its df (Brier 1980)", {
  # six actors, 40 departures each, clustered toward different destinations
  N <- rbind(c(30, 6, 4), c(28, 8, 4), c(10, 20, 10), c(12, 18, 10), c(5, 10, 25), c(6, 9, 25))
  x2 <- unname(stats::chisq.test(N, correct = FALSE)$statistic)
  rho <- Nestimate:::.ct_moment_icc(N)
  expect_equal(1 + (40 - 1) * rho, x2 / ((6 - 1) * (3 - 1)))
})

test_that("identical actors and a single destination give design effect 1", {
  # every actor with the same counts: X2 = 0
  expect_identical(Nestimate:::.ct_moment_icc(rbind(c(5, 3, 2), c(10, 6, 4), c(5, 3, 2))), 0)
  # every actor leaving for the same state: nothing varies between actors
  expect_identical(Nestimate:::.ct_moment_icc(cbind(0, c(40, 50, 60, 30), 0)), 0)
  # less spread than chance: truncated at 0
  expect_identical(Nestimate:::.ct_moment_icc(rbind(c(10, 10), c(10, 10), c(11, 9))), 0)
  # every actor left the state once: clustering cannot be seen
  expect_identical(Nestimate:::.ct_moment_icc(rbind(c(1, 0), c(0, 1), c(1, 0))), 0)
})

test_that("with too few actors per state bayes_certainty(actor = ) is the pooled certainty", {
  net <- .ct_nested_net()
  pooled <- bayes_certainty(net)
  unnested <- bayes_certainty(net, actor = "person", min_actors = 100)
  expect_false(any(summary(unnested, table = "states")$nested))
  expect_equal(unnested$ci_lower, pooled$ci_lower)
  expect_equal(unnested$p_values, pooled$p_values)
  # and says so, per edge and in print
  expect_false(any(summary(unnested)$nested))
  expect_true(any(grepl("Not nested : A, B, C", capture.output(print(unnested)), fixed = TRUE)))
})

test_that("bayes_certainty(actor = ) refuses bad arguments by class", {
  net <- .ct_nested_net()
  expect_error(bayes_certainty(net, actor = c("a", "b")), class = "nestimate_bad_input")
  expect_error(bayes_certainty(net, actor = "nope"), class = "nestimate_actor_missing")
  expect_error(bayes_certainty(net, actor = "person", min_actors = 1), class = "nestimate_bad_input")
  expect_error(summary(bayes_certainty(net), table = "states"), class = "nestimate_bad_input")
})

test_that("bayes_certainty(actor = ) reaches every network of a group and prints the nesting", {
  net <- .ct_nested_net()
  d <- net$data
  d$person <- net$metadata$person
  d$g <- rep(c("x", "y"), each = 30)
  nets <- suppressMessages(build_network(d, method = "relative", group = "g"))
  res <- bayes_certainty(nets, actor = "person")
  expect_true(inherits(res, "net_certainty_group"))
  expect_true(all(vapply(res, function(r) identical(r$actor, "person"), logical(1))))
  out <- capture.output(print(res[[1]]))
  expect_true(any(grepl("Nested in  : person", out, fixed = TRUE)))
  # summary() of the group stacks the table asked for
  states <- summary(res, table = "states")
  expect_identical(names(states)[1:2], c("group", "state"))
  expect_identical(unique(states$group), c("x", "y"))
  expect_identical(names(summary(res))[1:3], c("group", "from", "to"))
})

test_that("bayes_certainty(actor = ) maps one-hot rows to the network's units", {
  d <- data.frame(person = rep(c("p1", "p2", "p3", "p4"), each = 4),
                  team = rep(c("t1", "t1", "t2", "t2"), each = 4),
                  A = c(1, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 1),
                  B = c(0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0))
  net <- suppressMessages(build_network(d, method = "relative", codes = c("A", "B"),
                                        actor = "person"))
  # one id per unit (person), in order of appearance
  expect_identical(Nestimate:::.permutation_block_ids(net, "team", 4L, "x"),
                   c("t1", "t1", "t2", "t2"))
  expect_identical(Nestimate:::.permutation_block_ids(net, "person", 4L, "x"),
                   c("p1", "p2", "p3", "p4"))
  cert <- bayes_certainty(net, actor = "person", min_actors = 2)
  expect_true(inherits(cert, "net_certainty"))
  # a team that changes within a person cannot be a level above it
  d$team[5] <- "t9"
  net2 <- suppressMessages(build_network(d, method = "relative", codes = c("A", "B"),
                                         actor = "person"))
  expect_error(bayes_certainty(net2, actor = "team"), class = "nestimate_actor_misaligned")
})

test_that("certainty() is bayes_certainty() under its earlier name", {
  seqs <- data.frame(V1 = c("A", "B", "A", "C", "B"), V2 = c("B", "C", "B", "A", "C"),
                     V3 = c("C", "A", "C", "B", "A"))
  net <- build_network(seqs, method = "relative")
  expect_identical(certainty, bayes_certainty)
  expect_equal(certainty(net)$summary, bayes_certainty(net)$summary)
})
