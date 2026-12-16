testthat::skip_on_cran()

# ---- Tests for centrality_stability() ----

test_that("centrality_stability works for cor (association) method", {
  set.seed(5)
  df <- as.data.frame(matrix(rpois(100 * 5, 10), nrow = 100))
  colnames(df) <- paste0("V", 1:5)
  net <- build_network(df, method = "cor")
  cs <- centrality_stability(net, iter = 20L,
                             measures = c("InStrength", "OutStrength"),
                             drop_prop = c(0.2, 0.4),
                             seed = 5)

  expect_s3_class(cs, "net_stability")
  expect_true(all(cs$cs %in% c(0, cs$drop_prop)))
})


# ---- association build_matrix function (L181-197) ----

test_that("centrality_stability association path tolerates estimator errors gracefully", {
  set.seed(9)
  df <- as.data.frame(matrix(rpois(60 * 4, 10), nrow = 60))
  colnames(df) <- paste0("V", 1:4)
  net <- build_network(df, method = "pcor")
  cs <- centrality_stability(net, iter = 20L,
                             measures = c("InStrength"),
                             drop_prop = c(0.3, 0.6),
                             seed = 9)

  expect_s3_class(cs, "net_stability")
  # CS should be 0 or a valid drop_prop value
  expect_true(cs$cs["InStrength"] %in% c(0, cs$drop_prop))
})


# ---- single-measure storage path (L216 and L222) ----

test_that(".calculate_cs returns 0 when no prop_above meets certainty", {
  # Build a correlation matrix where certainty is never met
  iter <- 10L
  n_prop <- 3L
  corr_mat <- matrix(0, nrow = iter, ncol = n_prop)  # all zeros < threshold
  result <- Nestimate:::.calculate_cs(corr_mat, threshold = 0.7, certainty = 0.95,
                                      drop_prop = c(0.1, 0.3, 0.5))
  expect_equal(result, 0)
})

test_that(".calculate_cs returns max valid drop_prop when certainty is met", {
  iter <- 20L
  n_prop <- 3L
  corr_mat <- matrix(1, nrow = iter, ncol = n_prop)  # all ones >= threshold
  result <- Nestimate:::.calculate_cs(corr_mat, threshold = 0.7, certainty = 0.95,
                                      drop_prop = c(0.1, 0.3, 0.5))
  expect_equal(result, 0.5)
})


# ---- cograph_network input (L76) ----

test_that("centrality.netobject returns correct directed defaults (L163-177)", {
  seqs <- data.frame(
    V1 = c("A","B","A","C","B","A"),
    V2 = c("B","C","B","A","C","B"),
    V3 = c("C","A","C","B","A","C")
  )
  net <- build_network(seqs, method = "relative")
  # every state is visited in turn, so Diffusion is constant and warns
  c1 <- expect_warnings_of_class(net_centrality(net), "nestimate_constant_measure")
  expect_true(is.data.frame(c1))
  expect_s3_class(c1, "net_centrality")
  expect_equal(nrow(c1), 3)
  # default is the compact trio
  expect_identical(setdiff(names(c1), "state"),
                   c("InStrength", "Betweenness", "Diffusion"))
  # measures = "all" expands to every built-in measure
  c_all <- expect_warnings_of_class(net_centrality(net, measures = "all"),
                                   "nestimate_constant_measure")
  expect_true(all(c("InStrength", "OutStrength", "Betweenness",
                    "BetweennessRSP", "Diffusion", "Clustering") %in%
                    names(c_all)))
})

test_that("centrality.netobject returns correct undirected defaults (L163-177)", {
  set.seed(42)
  panel <- data.frame(V1 = rnorm(50), V2 = rnorm(50), V3 = rnorm(50))
  net_ud <- build_network(panel, method = "cor")
  c2 <- net_centrality(net_ud)
  expect_true(is.data.frame(c2))
  expect_s3_class(c2, "net_centrality")
  # Betweenness is part of the default trio
  expect_true("Betweenness" %in% names(c2))
  # the full closeness family appears under measures = "all"
  expect_true(all(c("Closeness", "Betweenness") %in%
                    names(net_centrality(net_ud, measures = "all"))))
})

test_that("centrality of a netobject_group is one data frame with a group column", {
  seqs <- data.frame(
    V1 = c("A","B","A","C","B","A"),
    V2 = c("B","C","B","A","C","B"),
    V3 = c("C","A","C","B","A","C"),
    grp = c("X","X","X","Y","Y","Y")
  )
  nets <- build_network(seqs, method = "relative", group = "grp")
  c3 <- expect_warnings_of_class(net_centrality(nets), "nestimate_constant_measure")
  expect_s3_class(c3, "net_centrality_group")
  expect_s3_class(c3, "data.frame")
  expect_identical(names(c3)[1:2], c("group", "state"))
  expect_identical(unique(c3$group), c("X", "Y"))
  # invariant: each network's rows are that network's own centralities
  one <- suppressWarnings(suppressMessages(net_centrality(nets[["X"]])))
  x_rows <- subset(c3, group == "X")
  expect_equal(x_rows$Betweenness, one$Betweenness)
  expect_identical(x_rows$state, as.character(one$state))
  # wide holds the same numbers, one row per state
  wide <- suppressWarnings(suppressMessages(
    net_centrality(nets, format = "wide")))
  expect_identical(nrow(wide), length(unique(c3$state)))
  expect_equal(wide$Betweenness_Y[match(subset(c3, group == "Y")$state,
                                        wide$state)],
               subset(c3, group == "Y")$Betweenness)
  expect_identical(class(summary(c3)), "data.frame")
  # a subset is a plain data frame, which plots as one network's table
  x_only <- subset(c3, group == "X")
  expect_identical(class(x_only), "data.frame")
  expect_identical(class(head(c3, 2)), "data.frame")
  shown <- capture.output(print(c3))
  expect_match(shown[1L], "Centralities of 2 networks \\(X, Y\\)")
})

test_that(".betweenness returns zeros for n < 3 (L53)", {
  W <- matrix(c(0, 1, 1, 0), nrow = 2, dimnames = list(c("A","B"), c("A","B")))
  btw <- Nestimate:::.betweenness(W, directed = TRUE)
  expect_equal(unname(btw), c(0, 0))
  expect_equal(names(btw), c("A", "B"))
})

test_that(".compute_centralities handles external centrality_fn (L325-340)", {
  seqs <- data.frame(
    V1 = c("A","B","A","C"), V2 = c("B","C","B","A"),
    V3 = c("C","A","C","B")
  )
  net <- build_network(seqs, method = "relative")
  custom_fn <- function(mat) {
    list(MyMeasure = setNames(rowSums(abs(mat)), rownames(mat)))
  }
  c4 <- net_centrality(net, measures = c("InStrength", "MyMeasure"),
                    centrality_fn = custom_fn)
  expect_true("MyMeasure" %in% names(c4))
  expect_true(is.data.frame(c4))
})

test_that(".compute_centralities errors when external measure lacks centrality_fn (L325-329)", {
  seqs <- data.frame(
    V1 = c("A","B","A"), V2 = c("B","C","B"), V3 = c("C","A","C")
  )
  net <- build_network(seqs, method = "relative")
  expect_error(
    net_centrality(net, measures = c("InStrength", "BadMeasure")),
    "centrality_fn is required"
  )
})

test_that("net_centrality plots work for single and grouped outputs", {
  seqs <- data.frame(
    V1 = c("A","B","A","C","B","A"),
    V2 = c("B","C","B","A","C","B"),
    V3 = c("C","A","C","B","A","C"),
    grp = c("X","X","X","Y","Y","Y")
  )
  net <- build_network(seqs[1:3], method = "relative")
  cent <- expect_warnings_of_class(suppressMessages(net_centrality(
    net, measures = c("InStrength", "OutStrength", "Diffusion")
  )), "nestimate_constant_measure")
  expect_s3_class(plot(cent), "ggplot")
  expect_s3_class(plot(cent, type = "line"), "ggplot")
  expect_s3_class(plot(cent, type = "profile"), "ggplot")  # back-compat alias
  expect_s3_class(plot(cent, type = "heatmap"), "ggplot")
  expect_s3_class(plot(cent, type = "bar", drop_zero = TRUE), "ggplot")

  nets <- build_network(seqs, method = "relative", group = "grp")
  cents <- expect_warnings_of_class(suppressMessages(net_centrality(
    nets, measures = c("InStrength", "OutStrength", "Diffusion")
  )), "nestimate_constant_measure")
  expect_s3_class(plot(cents), "ggplot")
  expect_s3_class(plot(cents, type = "line"), "ggplot")
  expect_s3_class(plot(cents, type = "profile"), "ggplot")  # back-compat alias
  expect_s3_class(plot(cents, type = "delta"), "ggplot")
})

test_that("centrality heatmap and delta views behave correctly", {
  seqs <- data.frame(
    V1 = c("A","B","A","C","B","A"),
    V2 = c("B","C","B","A","C","B"),
    V3 = c("C","A","C","B","A","C"),
    grp = c("X","X","X","Y","Y","Y")
  )
  # drop_zero removes an all-zero measure panel
  net <- build_network(seqs[1:3], method = "relative")
  cent <- suppressMessages(net_centrality(
    net, measures = c("OutStrength", "Betweenness")
  ))
  # Betweenness is all zero on this tiny ring -> dropped
  p_keep <- plot(cent, type = "bar", drop_zero = FALSE)
  p_drop <- plot(cent, type = "bar", drop_zero = TRUE)
  expect_true(length(levels(p_keep$data$measure)) >=
              length(levels(droplevels(p_drop$data$measure))))

  # delta supports 3+ groups via deviation-from-mean
  three <- within(seqs, grp <- c("X","X","Y","Y","Z","Z"))
  nets3 <- build_network(three, method = "relative", group = "grp")
  cents3 <- suppressMessages(net_centrality(nets3, measures = "OutStrength"))
  expect_s3_class(plot(cents3, type = "delta", labels = TRUE), "ggplot")
})

# ---- Regression: non-square matrix $data (pre-2026-04-21 bug) ----

test_that("centrality_stability works when $data is a raw numeric matrix", {
  # For association methods (glasso/pcor/cor), build_network() stores $data
  # as a numeric matrix (not data.frame). When centrality_stability resamples
  # rows and re-invokes the estimator, .prepare_association_input was
  # failing the nrow==ncol check and silently producing NULL, which showed
  # up as all-NaN correlations or a zero-variance warning. Fixed by making
  # the matrix branch coerce non-square inputs to data.frame.
  skip_if_not_installed("glasso")
  set.seed(1)
  n <- 150; p <- 6
  Sigma <- diag(p)
  for (i in seq_len(p - 1L)) for (j in (i + 1L):p) {
    Sigma[i, j] <- Sigma[j, i] <- 0.4 ^ (j - i)
  }
  L   <- chol(Sigma)
  df  <- as.data.frame(matrix(rnorm(n * p), n, p) %*% L)
  colnames(df) <- paste0("V", seq_len(p))
  net <- build_network(df, method = "glasso", params = list(nlambda = 20))
  # Critical invariant: $data IS a matrix for association methods
  expect_true(is.matrix(net$data))
  # Fix should allow the re-estimation loop to run without all-NaN fallout
  cs <- suppressWarnings(suppressMessages(
    centrality_stability(net, iter = 5L)
  ))
  expect_true(inherits(cs, "net_stability"))
  # At least one correlation must be finite — if the bug regressed, every
  # re-estimation returns NULL and all correlations are NaN.
  corrs <- cs$correlations
  if (is.data.frame(corrs)) corrs <- corrs$correlation
  expect_true(any(is.finite(unlist(corrs))))
})

test_that("centrality_stability default is the trio and accepts measures = 'all'", {
  set.seed(1)
  seqs <- as.data.frame(matrix(sample(c("A","B","C","D"), 160, TRUE), ncol = 4))
  net <- build_network(seqs, method = "relative")

  # Default measures. Kept at the 0.6.0 trio (OutStrength, not Diffusion):
  # htna's CRAN release compares its own explicit trio against this default,
  # so changing it breaks the reverse dependency. See CLAUDE.md, "Reverse
  # Dependency: htna".
  expect_identical(eval(formals(centrality_stability)$measures),
                   c("InStrength", "OutStrength", "Betweenness"))
  s_def <- suppressWarnings(suppressMessages(
    centrality_stability(net, iter = 40, seed = 1)))
  expect_identical(s_def$measures, c("InStrength", "OutStrength", "Betweenness"))

  # "all" expands to every built-in measure (and no longer errors on
  # degenerate resamples where Diffusion/RSP can be NA)
  s_all <- suppressWarnings(suppressMessages(
    centrality_stability(net, measures = "all", iter = 40, seed = 1)))
  expect_true(all(c("OutStrength", "InStrength", "Closeness", "Betweenness",
                    "BetweennessRSP", "Diffusion", "Clustering") %in%
                    s_all$measures))
})


# ---- undefined correlations count against the certainty ----

test_that(".calculate_cs counts an undefined correlation as below threshold", {
  corr_mat <- cbind(rep(1, 20L), c(rep(1, 18L), NA, NA))
  # second column: 18 of 20 reach it, .90 < .95; the NAs stay in the denominator
  expect_equal(
    Nestimate:::.calculate_cs(corr_mat, 0.7, 0.95, drop_prop = c(0.1, 0.5)), 0.1
  )
  expect_equal(
    Nestimate:::.calculate_cs(cbind(rep(NA_real_, 5L)), 0.7, 0.95, drop_prop = 0.1), 0
  )
})

# Ten A-B-C-A cycles and one A-B. Every subset without the A-B has equal
# in-strengths, so its correlation is undefined; every subset with it correlates
# 1 with the original. Dropping half keeps 6 of 11, so the A-B is kept in 6 draws
# of 11: about .55 of draws reach the threshold, far below .95, and the
# CS-coefficient is 0. Leaving the undefined draws out made it 1 of 1, CS .5.
.cs_undefined_data <- function() {
  rbind(
    data.frame(T1 = rep("A", 10L), T2 = "B", T3 = "C", T4 = "A"),
    data.frame(T1 = "A", T2 = "B", T3 = NA_character_, T4 = NA_character_)
  )
}

test_that("centrality_stability counts subsets with a constant measure", {
  net <- build_network(.cs_undefined_data(), method = "frequency")
  cs <- centrality_stability(net, measures = "InStrength", iter = 50L,
                             drop_prop = 0.5, seed = 1)
  expect_true(anyNA(cs$correlations$InStrength))
  expect_equal(unname(cs$cs[["InStrength"]]), 0)
  # the table reports the share the coefficient used, about 6/11 here
  expect_equal(summary(cs)$prop_above,
               mean(!is.na(cs$correlations$InStrength)))
  expect_lt(abs(summary(cs)$prop_above - 6 / 11), 0.2)
})

test_that("CS is the largest passing proportion, whatever the order", {
  # Columns pass, fail, pass: proportions 0.5 and 0.1 pass, so CS = 0.5
  corr_mat <- cbind(rep(0.9, 4), rep(0.2, 4), rep(0.9, 4))
  expect_equal(.calculate_cs(corr_mat, threshold = 0.7, certainty = 0.95,
                             drop_prop = c(0.5, 0.9, 0.1)), 0.5)
  # same draws, sorted proportions: same CS
  expect_equal(.calculate_cs(corr_mat[, c(3, 1, 2)], threshold = 0.7,
                             certainty = 0.95, drop_prop = c(0.1, 0.5, 0.9)),
               0.5)
})

test_that("a measure constant up to rounding is dropped, not correlated", {
  # OutStrength of a relative network with loops is 1 for every state up to
  # ~1e-16: it has no variance to correlate.
  net <- build_network(group_regulation_long, method = "relative",
                       action = "Action", actor = "Actor", time = "Time")
  expect_true(.is_constant_vector(c(1, 1 - 1.1e-16, 1)))
  expect_false(.is_constant_vector(c(1, 1.001, 1)))
  st <- centrality_stability(net, measures = c("InStrength", "OutStrength"),
                             loops = TRUE, iter = 5L, drop_prop = 0.5,
                             seed = 1)
  expect_identical(names(st$cs), "InStrength")
})


# ---- actor: whole actors are dropped ----

# Every actor holds the same three sequences, so a subset of whole actors
# gives the full network exactly, and a subset of single sequences does not.
.cs_identical_actors <- function(n_actor = 6L) {
  one <- data.frame(
    T1 = c("A", "B", "C"), T2 = c("B", "C", "A"), T3 = c("C", "A", "D"),
    T4 = c("D", "D", "B"), T5 = c("A", "C", "C"), T6 = c("C", "B", "A"),
    stringsAsFactors = FALSE)
  seqs <- do.call(rbind, replicate(n_actor, one, simplify = FALSE))
  seqs$student <- rep(paste0("s", seq_len(n_actor)), each = nrow(one))
  seqs$session <- paste0("c", seq_len(nrow(seqs)))
  seqs
}

.cs_actor_net <- function(...) {
  build_network(.cs_identical_actors(...), method = "relative",
                state_cols = paste0("T", 1:6))
}

test_that("actor drops whole actors: identical actors reproduce the network", {
  net <- .cs_actor_net()
  by_actor <- centrality_stability(net, measures = "InStrength", iter = 30L,
                                   drop_prop = c(0.3, 0.5), seed = 1,
                                   actor = "student")
  by_sequence <- centrality_stability(net, measures = "InStrength",
                                      iter = 30L, drop_prop = c(0.3, 0.5),
                                      seed = 1)
  expect_equal(as.vector(by_actor$correlations$InStrength), rep(1, 60))
  expect_true(any(by_sequence$correlations$InStrength < 1 - 1e-8))
  expect_equal(unname(by_actor$cs), 0.5)
  expect_identical(by_actor$actor, "student")
  expect_identical(by_actor$n_actors, 6L)
  expect_output(print(by_actor), "whole actors \\(student, 6 actors\\)")
})

test_that("one sequence per actor gives the result of actor = NULL", {
  net <- .cs_actor_net()
  by_actor <- centrality_stability(net, measures = "InStrength", iter = 20L,
                                   drop_prop = c(0.2, 0.5), seed = 3,
                                   actor = "session")
  plain <- centrality_stability(net, measures = "InStrength", iter = 20L,
                                drop_prop = c(0.2, 0.5), seed = 3)
  expect_identical(by_actor$correlations, plain$correlations)
  expect_identical(by_actor$cs, plain$cs)
  # without actor the result carries no actor fields
  expect_false(any(c("actor", "n_actors") %in% names(plain)))
})

test_that("actor units sum the sequences of each actor", {
  net <- .cs_actor_net(4L)
  per_sequence <- .precompute_per_sequence(
    .resampling_transition_data(net$data, net$metadata, net$params),
    "relative", net$params, net$nodes$label)
  units <- .actor_count_units(net, per_sequence, "student")
  expect_identical(nrow(units), 4L)
  expect_equal(colSums(units), colSums(per_sequence))
  expect_equal(unname(units[1L, ]), unname(colSums(per_sequence[1:3, ])))
  expect_identical(.actor_count_units(net, per_sequence, NULL), per_sequence)
})

test_that("actor errors are classed", {
  net <- .cs_actor_net()
  expect_error(centrality_stability(net, iter = 5L, actor = "nobody"),
               class = "nestimate_actor_missing")
  expect_error(centrality_stability(net, iter = 5L, actor = 1L),
               class = "nestimate_bad_actor")
  one <- .cs_identical_actors()
  one$student <- "s1"
  one_net <- build_network(one, method = "relative",
                           state_cols = paste0("T", 1:6))
  expect_error(centrality_stability(one_net, iter = 5L, actor = "student"),
               class = "nestimate_bad_actor")
  set.seed(5)
  df <- as.data.frame(matrix(rpois(100 * 5, 10), nrow = 100))
  colnames(df) <- paste0("V", 1:5)
  expect_error(
    centrality_stability(build_network(df, method = "cor"), iter = 5L,
                         actor = "V1"),
    class = "nestimate_actor_unsupported")
})

test_that("with actor, a proportion that drops no actor is not run", {
  net <- .cs_actor_net(6L)
  expect_warning(
    cs <- centrality_stability(net, measures = "InStrength", iter = 10L,
                               drop_prop = c(0.1, 0.5, 0.9), seed = 1,
                               actor = "student"),
    class = "nestimate_drop_prop_skipped")
  corr <- cs$correlations$InStrength
  expect_true(all(is.na(corr[, 1L])))      # floor(6 * 0.1) = 0 actors
  expect_equal(corr[, 2L], rep(1, 10))     # 3 actors remain
  expect_equal(corr[, 3L], rep(1, 10))     # 1 actor remains: still run
  expect_equal(unname(cs$cs), 0.9)
})

# A network built with `level` stores already-decomposed data without its id
# column, so no resample can be decomposed again: the resampling verbs refuse
# it instead of returning NaN, p = 1 and CS = 0 from draws that all failed.
test_that("resampling verbs refuse a network built with level", {
  .local_seed(2)
  person <- rep(1:30, each = 6)
  shared <- stats::rnorm(30)[person]
  values <- data.frame(person, a = shared + stats::rnorm(180),
                       b = shared + stats::rnorm(180), c = stats::rnorm(180))
  within <- build_network(values, method = "cor",
                          params = list(id = "person"), level = "within")
  expect_error(bootstrap_network(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  expect_error(centrality_stability(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  expect_error(casedrop_reliability(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  expect_error(network_reliability(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
})

# mgm returns its per-variable category counts under the same name, `level`,
# which used to replace the decomposition and let the refusal pass.
test_that("an mgm network built with level keeps the decomposition", {
  skip_if_not_installed("glmnet")
  .local_seed(2)
  person <- rep(1:30, each = 6)
  shared <- stats::rnorm(30)[person]
  values <- data.frame(person, a = shared + stats::rnorm(180),
                       b = shared + stats::rnorm(180), c = stats::rnorm(180))
  within <- build_network(values, method = "mgm", actor = "person",
                          level = "within")
  expect_identical(within$level, "within")
  expect_error(bootstrap_network(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  expect_error(centrality_stability(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  expect_error(casedrop_reliability(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  expect_error(network_reliability(within, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  both <- build_network(values, method = "mgm", actor = "person",
                        level = "both")
  expect_identical(both$between$level, "between")
  expect_identical(both$within$level, "within")
  # without a decomposition the category counts stay where they were
  pooled <- build_network(values, method = "mgm", metadata_cols = "person")
  expect_equal(unname(pooled$level), c(1, 1, 1))
})

# A sequence network with no observed transition gives all-zero resamples;
# the resampling verbs refuse it, as transition_entropy() and the
# landscapes do.
test_that("resampling verbs refuse a network with no observed transition", {
  lone <- build_network(data.frame(T1 = c("A", "B", "C", "A"),
                                   T2 = NA_character_), method = "relative")
  expect_error(bootstrap_network(lone, iter = 5, seed = 1),
               class = "nestimate_no_transition")
  expect_error(permutation(lone, lone, iter = 5, seed = 1),
               class = "nestimate_no_transition")
  expect_error(network_reliability(lone, iter = 5, seed = 1),
               class = "nestimate_no_transition")
})

# The refusal covers every sequence method on every verb: attention, ngram,
# gap and reverse networks are resampled by refitting and used to pass it,
# returning zero-width intervals, undefined reliability and p = 1.
test_that("refitted sequence networks with no transition are refused too", {
  lone <- data.frame(T1 = rep(c("A", "B"), 4), T2 = NA_character_,
                     half = rep(c("x", "y"), each = 4))
  refused <- function(method) {
    net <- build_network(lone, method = method, state_cols = c("T1", "T2"))
    grouped <- build_network(lone, method = method,
                             state_cols = c("T1", "T2"), group = "half")
    expect_error(bootstrap_network(net, iter = 3, seed = 1),
                 class = "nestimate_no_transition")
    expect_error(network_reliability(net, iter = 3, seed = 1),
                 class = "nestimate_no_transition")
    expect_error(permutation(net, net, iter = 3, seed = 1),
                 class = "nestimate_no_transition")
    expect_error(compare_networks(net, net, test = "permutation", iter = 3,
                                  seed = 1),
                 class = "nestimate_no_transition")
    expect_error(bootstrap_network(grouped, iter = 3, seed = 1),
                 class = "nestimate_no_transition")
    expect_error(network_reliability(grouped, iter = 3, seed = 1),
                 class = "nestimate_no_transition")
    expect_error(permutation(grouped, iter = 3, seed = 1),
                 class = "nestimate_no_transition")
  }
  invisible(lapply(c("attention", "ngram", "gap", "reverse"), refused))
})

test_that("a refitted sequence network with transitions is still resampled", {
  seen <- data.frame(T1 = c("A", "B", "A", "B", "A", "B"),
                     T2 = c("B", "A", "B", "B", "A", "A"),
                     T3 = c("A", "A", "B", "A", "B", "B"))
  net <- build_network(seen, method = "attention")
  boot <- bootstrap_network(net, iter = 5, seed = 1)
  expect_true(inherits(boot, "net_bootstrap"))
  expect_true(any(boot$summary$sd > 0))
  expect_true(inherits(network_reliability(net, iter = 5, seed = 1),
                       "net_reliability"))
  expect_true(inherits(permutation(net, net, iter = 5, seed = 1),
                       "net_permutation"))
})

# level = "both" returns a netobject_ml, neither a netobject nor a group:
# network_reliability() named the wrong reason (its type gate) for it.
test_that("network_reliability() names the level of a two-level fit", {
  .local_seed(2)
  person <- rep(1:30, each = 6)
  shared <- stats::rnorm(30)[person]
  values <- data.frame(person, a = shared + stats::rnorm(180),
                       b = shared + stats::rnorm(180), c = stats::rnorm(180))
  both <- build_network(values, method = "cor",
                        params = list(id = "person"), level = "both")
  expect_error(network_reliability(both, iter = 5, seed = 1),
               class = "nestimate_multilevel_resampling")
  expect_error(network_reliability(list(1), iter = 5, seed = 1),
               class = "nestimate_bad_input")
})

test_that("a wide grouped centrality keeps each network's states on the way back", {
  seqs <- data.frame(V1 = c("A", "B", "A", "C", "B", "A"),
                     V2 = c("B", "C", "B", "A", "C", "B"),
                     V3 = c("C", "A", "C", "B", "A", "C"),
                     grp = c("X", "X", "X", "Y", "Y", "Y"))
  nets <- build_network(seqs, method = "relative", group = "grp")
  # a measure that is NA for one state, so that state has no value at all
  odd <- function(mat) {
    v <- rowSums(mat)
    v[1L] <- NA
    list(Odd = stats::setNames(v, rownames(mat)))
  }
  long <- suppressWarnings(suppressMessages(
    net_centrality(nets, measures = "Odd", centrality_fn = odd)))
  wide <- suppressWarnings(suppressMessages(
    net_centrality(nets, measures = "Odd", centrality_fn = odd,
                   format = "wide")))
  expect_true(anyNA(summary(long)$Odd))
  expect_equal(Nestimate:::.centrality_long(wide), summary(long))
})

test_that("Diffusion is always on the 0-1 scale", {
  net <- build_network(data.frame(V1 = c("A", "B", "A", "C"), V2 = c("B", "C", "B", "A"),
                                  V3 = c("C", "A", "C", "B")), method = "frequency")
  expect_equal(range(net_centrality(net, measures = "Diffusion")$Diffusion), c(0, 1))
  expect_error(net_centrality(net, normalize_diffusion = FALSE), class = "nestimate_bad_input")
  expect_error(net_centrality(net, normalize_diffusion = TRUE), class = "nestimate_bad_input")
  expect_error(net_centrality(net, normalize_d = FALSE), class = "nestimate_bad_input")
  # other extra arguments are ignored without being evaluated
  expect_no_error(net_centrality(net, unused = stop("evaluated")))
  expect_false("normalize_diffusion" %in% names(formals(net_centrality)))
  expect_false("normalize_diffusion" %in% names(formals(centrality_stability)))
})

test_that("Diffusion sums the weighted walks of length 1 to n before it is scaled", {
  w <- matrix(c(0, 0.25, 0.5, 0), 2, dimnames = list(c("A", "B"), c("A", "B")))
  # W = [0 .5; .25 0], W^2 = diag(.125, .125)
  expect_equal(.diffusion_centrality(w), c(A = 0.625, B = 0.375))
})

test_that("the warning for constant measures offers raw values only where they exist", {
  net <- build_network(data.frame(V1 = c("A", "B", "A", "C"), V2 = c("B", "C", "B", "A"),
                                  V3 = c("C", "A", "C", "B")), method = "relative")
  alone <- tryCatch(net_centrality(net, "Diffusion", loops = TRUE),
                    nestimate_constant_measure = conditionMessage)
  expect_false(grepl("raw values", alone))
  both <- tryCatch(net_centrality(net, c("OutStrength", "Diffusion"), loops = TRUE, normalize = TRUE),
                   nestimate_constant_measure = conditionMessage)
  expect_match(both, "raw values of OutStrength.", fixed = TRUE)
  expect_true(all(is.nan(suppressWarnings(net_centrality(net, "Diffusion", loops = TRUE))$Diffusion)))
})
