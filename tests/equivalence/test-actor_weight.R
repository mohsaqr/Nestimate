# build_network(actor_weight =): how much each actor's transitions count. Equal weighting against the mean of the
# actors' own tna models; every rule against survey::svytable() with one weight per transition; the intraclass
# correlation against aod::quasibin() where the two estimators coincide, and against stats::chisq.test() elsewhere;
# permutation() and bootstrap_network() of weighted networks against all shuffles and all resamples of a few actors.

aw_states <- c("A", "B", "C")
aw_methods <- c("relative", "frequency", "co_occurrence")
aw_rules <- c("pooled", "icc", "sqrt", "equal")

aw_build <- function(log, method, ...) {
  build_network(log, method = method, actor = "actor", action = "action", session = "session", order = "step", ...)
}
aw_weights <- function(net) unclass(extract_transition_matrix(net))

test_that("actor_weight = \"equal\" is the mean of the actors' own tna models", {
  skip_without_reference("tna")
  log <- aw_log(c(all = 12L), lens = c(30L, 60L, 120L), seed = 11L)
  own <- lapply(split(log$action, log$actor), \(actions) {
    aw_expand(tna::tna(as.data.frame(t(actions)))$weights, aw_states)
  })
  # row r is the mean over the actors that leave r at all
  leaves <- Reduce(`+`, lapply(own, \(m) rowSums(m) > 0))
  expect_reference(aw_weights(aw_build(log, "relative", actor_weight = "equal")), Reduce(`+`, own) / leaves,
                   reference = "tna", covers = "build_network()",
                   quantity = "relative network, actor_weight = \"equal\"", tolerance = 1e-12,
                   note = "the mean of tna::tna() of each of the 12 actors")
})

test_that("transition networks under every rule equal survey::svytable() with one weight per transition", {
  skip_without_reference("survey")
  log <- aw_log(c(all = 14L), n_sessions = 2L, seed = 12L)
  moves <- aw_transitions(log)
  moves$from <- factor(moves$from, aw_states)
  moves$to <- factor(moves$to, aw_states)
  counts <- aw_counts(log, aw_states, "relative")
  cases <- expand.grid(method = c("relative", "frequency"), rule = aw_rules, stringsAsFactors = FALSE)
  invisible(Map(\(method, rule) {
    by_row <- identical(method, "relative")
    # a transition's share of its actor's weight: the actor's data are those of the row in a relative network
    unit <- if (by_row) interaction(moves$actor, moves$from) else factor(moves$actor)
    n <- as.vector(table(unit)[unit])
    rho <- if (identical(rule, "icc")) aw_group_rho(list(counts), aw_states, method) else 0
    rho <- if (by_row) rep_len(rho, 3L)[as.integer(moves$from)] else rho
    moves$w <- mapply(aw_weight, n, rule, rho) / n
    tab <- survey::svytable(~ from + to, survey::svydesign(ids = ~ 1, weights = ~ w, data = moves))
    tab <- if (by_row) prop.table(tab, 1L) else tab * nrow(moves) / sum(tab)
    expected <- matrix(tab, 3L, dimnames = list(aw_states, aw_states))
    expect_reference(aw_weights(aw_build(log, method, actor_weight = rule)), expected, reference = "survey",
                     covers = "build_network()", quantity = sprintf("%s network, actor_weight = \"%s\"", method, rule),
                     tolerance = 1e-10, measure = "relative")
  }, cases$method, cases$rule))
})

test_that("co-occurrence networks under every rule equal the weighted sum of the actors' own tna co-occurrences", {
  skip_without_reference("tna")
  log <- aw_log(c(all = 10L), seed = 13L, lens = c(12L, 20L, 45L))
  own <- lapply(split(log$action, log$actor), \(actions) {
    aw_expand(tna::ctna(as.data.frame(t(actions)))$weights, aw_states)
  })
  invisible(lapply(aw_rules, \(rule) {
    rho <- if (identical(rule, "icc")) aw_group_rho(list(own), aw_states, "co_occurrence") else 0
    expect_reference(aw_weights(aw_build(log, "co_occurrence", actor_weight = rule)),
                     aw_network(own, aw_states, "co_occurrence", rule, rho), reference = "tna",
                     covers = "build_network()", quantity = sprintf("co-occurrence network, actor_weight = \"%s\"", rule),
                     tolerance = 1e-10, measure = "relative", note = "tna::ctna() of each actor, weighted and added")
  }))
})

test_that("the intraclass correlation equals aod::quasibin()'s phi: equal actors, two destinations", {
  skip_without_reference("aod")
  # Every actor leaves A ten times and B ten times (twenty sessions of two events), so the moment equation of Brier
  # (1980) is the one Williams' quasi-likelihood solves. In two groups phi is estimated within groups (y ~ group).
  set.seed(14L)
  actors <- sprintf("a%02d", seq_len(24L))
  group <- rep(c("X", "Y"), each = 12L)
  leave <- \(shift) stats::rbinom(24L, 10L, stats::rbeta(24L, 2, 3) * 0.7 + shift * (group == "Y"))
  to_b <- list(A = leave(0.2), B = leave(0.1))
  log <- do.call(rbind, lapply(names(to_b), \(from) do.call(rbind, lapply(seq_along(actors), \(i) {
    to <- rep(c("B", "A"), c(to_b[[from]][i], 10L - to_b[[from]][i]))
    session <- sprintf("%s_%s%02d", actors[i], from, seq_len(10L))
    data.frame(actor = actors[i], session = rep(session, each = 2L), grp = group[i], step = rep(1:2, 10L),
               action = as.vector(rbind(from, to)), stringsAsFactors = FALSE)
  }))))
  phi <- \(formula) vapply(to_b, \(y) {
    aod::quasibin(formula, data = data.frame(y = y, n = 10L, group = group), tol = 1e-12)@phi
  }, numeric(1))
  one <- aw_build(log, "relative", actor_weight = "icc")
  expect_reference(one$actor_weight$icc, phi(cbind(y, n - y) ~ 1), reference = "aod", covers = "build_network()",
                   quantity = "intraclass correlation per state, one network", tolerance = 1e-8)
  two <- aw_build(log, "relative", actor_weight = "icc", group = "grp")
  expect_reference(two$X$actor_weight$icc, phi(cbind(y, n - y) ~ group), reference = "aod", covers = "build_network()",
                   quantity = "intraclass correlation per state, within two groups", tolerance = 1e-8)
})

test_that("the intraclass correlation of unequal actors equals the moment equation on stats::chisq.test()", {
  log <- aw_log(c(X = 9L, Y = 7L), n_sessions = 2L, seed = 15L)
  invisible(lapply(aw_methods, \(method) {
    counts <- lapply(split(log, log$grp), aw_counts, states = aw_states, method = method)
    nets <- aw_build(log, method, actor_weight = "icc", group = "grp")
    expect_reference(nets$X$actor_weight$icc, aw_group_rho(counts, aw_states, method), reference = "stats",
                     covers = "build_network()", quantity = sprintf("intraclass correlation, %s, two groups", method),
                     tolerance = 1e-10)
    expected <- aw_networks(counts, aw_states, method, "icc")
    invisible(lapply(c("X", "Y"), \(g) {
      expect_reference(aw_weights(nets[[g]]), expected[[g]], reference = "stats", covers = "build_network()",
                       quantity = sprintf("%s network of group %s, actor_weight = \"icc\"", method, g),
                       tolerance = 1e-10, measure = "relative")
    }))
  }))
})

test_that("the intraclass correlation recovers the one the data were drawn with", {
  # Dirichlet-multinomial: an actor's probabilities have variance rho * p * (1 - p). 1500 actors, 4 to 24 moves out
  # of A each, in two groups with different p; the SE of the estimate is about 0.006.
  set.seed(16L)
  rho <- 0.15
  p <- list(X = c(0.6, 0.3, 0.1), Y = c(0.2, 0.3, 0.5))
  log <- do.call(rbind, lapply(seq_len(1500L), \(i) {
    grp <- c("X", "Y")[1L + i %% 2L]
    own <- stats::rgamma(3L, p[[grp]] * (1 - rho) / rho)
    n <- sample(4:24, 1L)
    data.frame(actor = sprintf("a%04d", i), session = rep(sprintf("a%04d_%02d", i, seq_len(n)), each = 2L), grp = grp,
               step = rep(1:2, n), action = as.vector(rbind("A", sample(aw_states, n, replace = TRUE, prob = own))),
               stringsAsFactors = FALSE)
  }))
  nets <- aw_build(log, "relative", actor_weight = "icc", group = "grp")
  expect_reference(nets$X$actor_weight$icc["A"], c(A = rho), reference = "independent: the rho of the simulated data",
                   covers = "build_network()", quantity = "intraclass correlation of state A, known truth",
                   tolerance = 0.03)
})

test_that("permutation() of weighted networks gives the exact p-values of all 70 shuffles of 8 actors", {
  log <- aw_log(c(X = 4L, Y = 4L), n_sessions = 2L, seed = 17L)
  cases <- list(c("relative", "icc"), c("frequency", "icc"), c("relative", "equal"), c("co_occurrence", "sqrt"))
  invisible(lapply(cases, \(case) {
    counts <- aw_counts(log, aw_states, case[1L])
    difference <- \(first) {
      nets <- aw_networks(list(X = counts[first], Y = counts[!first]), aw_states, case[1L], case[2L])
      nets$X - nets$Y
    }
    found <- permutation(aw_build(log, case[1L], actor_weight = case[2L], group = "grp"), iter = 10000L, seed = 1,
                         actor = "actor")
    found <- summary(found)
    expected <- aw_reported(rs_edge_table(diff = difference(seq_len(8L) <= 4L),
                                          p_value = aw_exact_p(difference, 8L, 4L)), found)
    label <- sprintf("%s network, actor_weight = \"%s\"", case[1L], case[2L])
    expect_reference(found, expected[c("from", "to", "diff")],
                     reference = "independent: the weighted networks of the two groups, base R", covers = "permutation()",
                     quantity = paste("observed differences,", label), tolerance = 1e-10, measure = "scaled",
                     key = c("from", "to"))
    # 10,000 random shuffles: the standard error of a p-value is at most 0.005.
    expect_reference(found, expected[c("from", "to", "p_value")],
                     reference = "independent: all 70 ways to split 8 actors, rho estimated again in each",
                     covers = "permutation()", quantity = paste("p-values,", label), tolerance = 0.025,
                     key = c("from", "to"))
  }))
})

test_that("bootstrap_network() of a weighted network has the mean and SD of all 256 resamples of 4 actors", {
  log <- aw_log(c(all = 4L), lens = c(20L, 45L, 90L), seed = 18L)
  invisible(lapply(c("icc", "sqrt", "equal"), \(rule) {
    counts <- aw_counts(log, aw_states, "relative")
    # an actor drawn twice is two actors
    all_draws <- lapply(aw_resamples(4L), \(draw) aw_networks(list(counts[draw]), aw_states, "relative", rule)[[1L]])
    found <- summary(bootstrap_network(aw_build(log, "relative", actor_weight = rule), iter = 10000L, seed = 1))
    # An SD of a proportion is below 0.2 here: the standard errors of 10,000 draws are below 0.002.
    expect_reference(found, aw_reported(aw_exact_moments(all_draws), found),
                     reference = "independent: all 256 ordered draws of 4 actors, rho estimated again in each",
                     covers = "bootstrap_network()", quantity = sprintf("mean and SD, actor_weight = \"%s\"", rule),
                     tolerance = 0.01, key = c("from", "to"))
  }))
})
