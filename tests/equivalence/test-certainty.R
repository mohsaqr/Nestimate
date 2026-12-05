# bayes_certainty(): the closed-form Dirichlet-Multinomial posterior of each transition probability. With a
# Dirichlet(c_i + prior) posterior for the outgoing transitions of state i, each edge is marginally
# Beta(c_ij + prior, n_i + K * prior - c_ij - prior); its mean, standard deviation, equal-tailed interval and the
# posterior mass outside the band consistency_range * weight are written here from that definition with
# stats::qbeta() and stats::pbeta(). The posterior table is read with summary() (the net_bootstrap method the
# result inherits).

wide <- tn_simulate(n_actors = 40L, n_states = 5L, seq_length = 10L, seed = 401L, ragged = TRUE)

# The posterior of every non-zero edge, one row per edge, from the transition counts.
tn_certainty <- function(counts, prior, ci_level, band) {
  k <- ncol(counts)
  totals <- rowSums(counts)
  weights <- tn_row_normalise(counts)
  cells <- which(weights > 0, arr.ind = TRUE)
  alpha <- counts[cells] + prior
  beta <- totals[cells[, "row"]] + k * prior - alpha
  edge_weight <- weights[cells]
  data.frame(from = rownames(counts)[cells[, "row"]], to = colnames(counts)[cells[, "col"]],
             weight = edge_weight, mean = alpha / (alpha + beta),
             sd = sqrt(alpha * beta / ((alpha + beta)^2 * (alpha + beta + 1))),
             ci_lower = stats::qbeta(ci_level / 2, alpha, beta), ci_upper = stats::qbeta(1 - ci_level / 2, alpha, beta),
             cr_lower = min(band) * edge_weight, cr_upper = max(band) * edge_weight,
             p_value = 1 - (stats::pbeta(max(band) * edge_weight, alpha, beta) -
                              stats::pbeta(min(band) * edge_weight, alpha, beta)))
}

test_that("posterior means, standard deviations, intervals and tail masses equal the Beta marginals", {
  counts <- tn_pair_counts(tn_sequences(wide))
  cases <- list(list(prior = 0.5, ci_level = 0.05, band = c(0.75, 1.25)),
                list(prior = 1, ci_level = 0.1, band = c(0.5, 1.5)))
  invisible(lapply(cases, \(case) {
    found <- summary(bayes_certainty(build_tna(wide), prior = case$prior, ci_level = case$ci_level,
                               consistency_range = case$band))
    # Closed-form Beta quantities: agreement to rounding, but qbeta() inverts numerically (about 1e-12).
    expect_reference(found, tn_certainty(counts, case$prior, case$ci_level, case$band),
                     reference = "independent: Beta marginals of the Dirichlet posterior, stats::qbeta() and pbeta()",
                     covers = c("bayes_certainty()", "certainty()"), quantity = sprintf("posterior, prior %s, level %s", case$prior, case$ci_level),
                     tolerance = 1e-10, key = c("from", "to"))
  }))
})

# Outside reference: the Dirichlet posterior simulated with gtools::rdirichlet() (seeded Monte Carlo, three seeds).
# Tolerances fixed before the run at 4 standard errors of the Monte Carlo estimate: a mean 4 sd / sqrt(draws) with
# the largest SD of the reference's draws, a probability 4 sqrt(0.25 / draws).
test_that("posterior means and tail masses equal a gtools::rdirichlet() simulation of the posterior", {
  skip_without_reference("gtools")
  draws <- 50000L
  counts <- tn_pair_counts(tn_sequences(wide))
  weights <- tn_row_normalise(counts)
  band <- c(0.75, 1.25)
  invisible(lapply(c(411L, 412L, 413L), \(seed) {
    sample <- out_dirichlet_draws(counts + 0.5, draws, seed)
    means <- apply(sample, c(2L, 3L), mean)
    outside <- apply(sweep(sample, c(2L, 3L), min(band) * weights, `<`) | sweep(sample, c(2L, 3L), max(band) * weights, `>`),
                     c(2L, 3L), mean)
    dimnames(means) <- dimnames(outside) <- dimnames(counts)
    cells <- which(weights > 0, arr.ind = TRUE)
    expected <- data.frame(from = rownames(counts)[cells[, "row"]], to = colnames(counts)[cells[, "col"]],
                           mean = means[cells], p_value = outside[cells])
    found <- summary(bayes_certainty(build_tna(wide), prior = 0.5, ci_level = 0.05, consistency_range = band))
    expect_reference(found, subset(expected, select = c(from, to, mean)), reference = "gtools", covers = c("bayes_certainty()", "certainty()"),
                     quantity = sprintf("posterior mean, reference seed %d, gtools", seed),
                     tolerance = 4 * max(apply(sample, c(2L, 3L), stats::sd)) / sqrt(draws), key = c("from", "to"))
    expect_reference(found, subset(expected, select = c(from, to, p_value)), reference = "gtools",
                     covers = c("bayes_certainty()", "certainty()"), quantity = sprintf("posterior mass outside the band, reference seed %d, gtools", seed),
                     tolerance = 4 * sqrt(0.25 / draws), key = c("from", "to"))
  }))
})

# bayes_certainty(actor = ): each state's counts divided by a design effect estimated by moments from the Pearson
# chi-square of the actors x destinations table (Brier, 1980; Koehler & Wilson, 1986): rho solves
# X2 = (K - 1) sum_u (1 - n_u / N)(1 + (n_u - 1) rho), truncated to [0, 1]; deff = sum_u n_u (1 + (n_u - 1) rho) / N.
# The reference counts each team's transitions with tn_pair_counts(), takes X2 from stats::chisq.test() and the
# Beta marginals of the scaled counts from stats::qbeta().

# Teams of 6 sequences that each favour their own states, so the design effects are well above 1.
ct_team_wide <- function(n_teams, per_team, seq_length, seed) {
  set.seed(seed)
  states <- LETTERS[1:4]
  rows <- lapply(seq_len(n_teams), \(t) {
    habit <- stats::rgamma(4, 2)
    lapply(seq_len(per_team), \(i) sample(states, seq_length, replace = TRUE, prob = habit))
  })
  wide <- as.data.frame(do.call(rbind, unlist(rows, recursive = FALSE)), stringsAsFactors = FALSE)
  names(wide) <- paste0("T", seq_len(seq_length))
  wide$team <- sprintf("team%02d", rep(seq_len(n_teams), each = per_team))
  wide
}

# chisq.test() warns that its p-value approximation may be poor on small cells; only the statistic is used.
ct_x2 <- function(N) {
  withCallingHandlers(unname(stats::chisq.test(N, correct = FALSE)$statistic),
                      warning = \(w) if (grepl("approximation may be incorrect", conditionMessage(w), fixed = TRUE))
                        invokeRestart("muffleWarning"))
}

ct_design_reference <- function(wide, states) {
  seqs <- tn_sequences(wide[paste0("T", 1:12)])
  per_team <- lapply(split(seqs, wide$team), tn_pair_counts, states = states)
  t(vapply(states, \(s) {
    N <- t(vapply(per_team, \(m) m[s, ], numeric(length(states))))
    N <- N[rowSums(N) > 0, colSums(N) > 0, drop = FALSE]
    n <- rowSums(N); total <- sum(n); w <- 1 - n / total
    rho <- (ct_x2(N) / (ncol(N) - 1) - sum(w)) / sum(w * (n - 1))
    rho <- min(max(rho, 0), 1)
    c(icc = rho, design_effect = sum(n * (1 + (n - 1) * rho)) / total)
  }, numeric(2)))
}

test_that("with actor the design effects and the scaled Beta posterior equal the moment estimate", {
  wide <- ct_team_wide(n_teams = 15L, per_team = 6L, seq_length = 12L, seed = 421L)
  states <- LETTERS[1:4]
  net <- suppressMessages(build_tna(wide))   # the team column is set aside as metadata, with a message
  cert <- bayes_certainty(net, actor = "team")
  design <- ct_design_reference(wide, states)
  expect_reference(summary(cert, table = "states")[c("state", "icc", "design_effect")],
                   data.frame(state = states, icc = design[, "icc"], design_effect = design[, "design_effect"]),
                   reference = "independent: moment estimate from stats::chisq.test() (Brier 1980; Koehler & Wilson 1986)",
                   covers = c("bayes_certainty()", "certainty()", "summary.net_certainty()"), quantity = "design effect per state",
                   tolerance = 1e-12, key = "state")
  counts <- tn_pair_counts(tn_sequences(wide[paste0("T", 1:12)]), states) / design[, "design_effect"]
  cells <- which(counts > 0, arr.ind = TRUE)
  a <- counts[cells] + 0.5
  b <- rowSums(counts + 0.5)[cells[, "row"]] - a
  expected <- data.frame(from = states[cells[, "row"]], to = states[cells[, "col"]], mean = a / (a + b),
                         ci_lower = stats::qbeta(0.025, a, b), ci_upper = stats::qbeta(0.975, a, b))
  expect_reference(summary(cert)[c("from", "to", "mean", "ci_lower", "ci_upper")], expected,
                   reference = "independent: Beta marginals of the scaled counts, stats::qbeta()",
                   covers = c("bayes_certainty()", "certainty()", "summary.net_certainty()"), quantity = "posterior with actor",
                   tolerance = 1e-10, key = c("from", "to"))
})

test_that("a grouped network's states tables are each group's own design effects", {
  wide <- ct_team_wide(n_teams = 16L, per_team = 6L, seq_length = 12L, seed = 422L)
  wide$arm <- ifelse(wide$team < "team09", "a", "b")
  nets <- suppressMessages(build_network(wide, method = "relative", group = "arm"))
  found <- summary(bayes_certainty(nets, actor = "team"), table = "states")
  expected <- do.call(rbind, lapply(c("a", "b"), \(g) {
    d <- ct_design_reference(wide[wide$arm == g, ], LETTERS[1:4])
    data.frame(group = g, state = LETTERS[1:4], design_effect = d[, "design_effect"])
  }))
  expect_reference(found[c("group", "state", "design_effect")], expected,
                   reference = "independent: moment estimate from stats::chisq.test() (Brier 1980; Koehler & Wilson 1986)",
                   covers = c("bayes_certainty()", "certainty()", "summary.net_certainty_group()"), quantity = "design effect per group and state",
                   tolerance = 1e-12, key = c("group", "state"))
})
