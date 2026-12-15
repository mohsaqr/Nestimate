test_that("bayes_compare returns a well-formed net_bayes object", {
  set.seed(1)
  d1 <- data.frame(V1 = sample(LETTERS[1:4], 60, TRUE),
                   V2 = sample(LETTERS[1:4], 60, TRUE),
                   V3 = sample(LETTERS[1:4], 60, TRUE))
  d2 <- data.frame(V1 = sample(LETTERS[1:4], 60, TRUE),
                   V2 = sample(LETTERS[1:4], 60, TRUE),
                   V3 = sample(LETTERS[1:4], 60, TRUE))
  n1 <- build_network(d1, method = "relative")
  n2 <- build_network(d2, method = "relative")
  b <- bayes_compare(n1, n2, draws = 2000, seed = 42)

  expect_true(inherits(b, "net_bayes"))
  expect_true(inherits(b, "netdifference"))
  expect_true(all(c("diff", "ci_lower", "ci_upper", "prob_x", "prob_y",
                    "sig", "summary", "difference_matrix") %in% names(b)))
  expect_equal(b$difference_matrix, b$diff)
  expect_true(is.data.frame(b$summary))
  expect_true(all(c("from", "to", "weight_x", "weight_y", "count_x", "count_y",
                    "diff", "effect_size", "ci_lower", "ci_upper", "ci_width",
                    "p_difference", "p_value", "sig")
                  %in% names(b$summary)))
  # CI brackets the posterior mean difference
  expect_true(all(b$summary$ci_lower <= b$summary$diff + 1e-8))
  expect_true(all(b$summary$ci_upper >= b$summary$diff - 1e-8))
  expect_true(all(b$summary$ci_width >= 0))
})

test_that("bayes_compare result is a net_permutation drop-in", {
  set.seed(2)
  d1 <- data.frame(V1 = sample(LETTERS[1:4], 60, TRUE),
                   V2 = sample(LETTERS[1:4], 60, TRUE),
                   V3 = sample(LETTERS[1:4], 60, TRUE))
  d2 <- data.frame(V1 = sample(LETTERS[1:4], 60, TRUE),
                   V2 = sample(LETTERS[1:4], 60, TRUE),
                   V3 = sample(LETTERS[1:4], 60, TRUE))
  b <- bayes_compare(build_network(d1, method = "relative"),
                     build_network(d2, method = "relative"),
                     draws = 1000, seed = 1)
  expect_true(inherits(b, "net_permutation"))
  expect_true(inherits(b, "netdifference"))
  # all net_permutation slots present
  expect_true(all(c("x", "y", "diff", "diff_sig", "p_values", "effect_size",
                    "summary", "method", "iter", "alpha", "paired", "adjust",
                    "difference_matrix")
                  %in% names(b)))
  # permutation summary columns present
  perm_cols <- c("from", "to", "weight_x", "weight_y", "diff",
                 "effect_size", "p_value", "sig")
  expect_true(all(perm_cols %in% names(summary(b))))
  # diff_sig is diff masked by significance
  expect_equal(b$diff_sig, b$diff * b$sig)
})

test_that("bayes_compare can be represented as a netdifference with CI metadata", {
  d1 <- data.frame(V1 = c("A","A","B","B","C","C"),
                   V2 = c("B","C","A","C","A","B"))
  d2 <- data.frame(V1 = c("A","A","B","C","C","C"),
                   V2 = c("B","B","A","A","A","B"))
  b <- bayes_compare(build_network(d1, method = "relative"),
                     build_network(d2, method = "relative"),
                     draws = 500, seed = 1)
  d <- as_netdifference(b)

  expect_s3_class(d, "netdifference")
  expect_s3_class(b, "netdifference")
  # the coercion is a PURE netdifference: net_permutation/net_bayes classes
  # dropped so cograph's splot routes it to the difference renderer, not the
  # permutation renderer
  expect_false(inherits(d, "net_permutation"))
  expect_false(inherits(d, "net_bayes"))
  expect_equal(unname(d$weights), unname(b$diff_sig))
  expect_equal(d$difference_matrix, b$diff)
  expect_equal(d$ci_lower, b$ci_lower)
  expect_equal(d$ci_upper, b$ci_upper)
  expect_equal(d$p_values, b$p_values)
  expect_equal(d$sig, b$sig)
  # source posterior means carried as plain matrices; print() works
  expect_equal(d$x, b$prob_x)
  expect_equal(d$y, b$prob_y)
  expect_equal(d$p_difference, b$p_difference)
  expect_silent(invisible(capture.output(print(d))))

  d_full <- as_netdifference(b, significant_only = FALSE)
  expect_equal(unname(d_full$weights), unname(b$diff))
})

test_that("posterior mean difference matches the closed-form Dirichlet mean", {
  d1 <- data.frame(V1 = c("A","A","B","B","C","C"),
                   V2 = c("B","C","A","C","A","B"))
  d2 <- data.frame(V1 = c("A","A","B","C","C","C"),
                   V2 = c("B","B","A","A","A","B"))
  n1 <- build_network(d1, method = "relative")
  n2 <- build_network(d2, method = "relative")
  b <- bayes_compare(n1, n2, prior = 0.5, draws = 200, seed = 1)

  nodes <- n1$nodes$label
  c1 <- n1$frequency_matrix[nodes, nodes]
  c2 <- n2$frequency_matrix[nodes, nodes]
  a1 <- c1 + 0.5; a2 <- c2 + 0.5
  mean1 <- a1 / rowSums(a1)
  mean2 <- a2 / rowSums(a2)
  expect_equal(b$diff, mean1 - mean2, tolerance = 1e-12)
  expect_equal(b$prob_x, mean1, tolerance = 1e-12)
})

test_that("seed makes credible intervals reproducible", {
  d1 <- data.frame(V1 = c("A","B","C","A"), V2 = c("B","C","A","C"))
  d2 <- data.frame(V1 = c("A","C","B","A"), V2 = c("C","B","A","B"))
  n1 <- build_network(d1, method = "relative")
  n2 <- build_network(d2, method = "relative")
  b1 <- bayes_compare(n1, n2, draws = 1000, seed = 7)
  b2 <- bayes_compare(n1, n2, draws = 1000, seed = 7)
  expect_identical(b1$ci_lower, b2$ci_lower)
  expect_identical(b1$ci_upper, b2$ci_upper)
})

test_that("significance rule honours both magnitude and bound thresholds", {
  d1 <- data.frame(V1 = c("A","B","C","A"), V2 = c("B","C","A","C"))
  d2 <- data.frame(V1 = c("A","C","B","A"), V2 = c("C","B","A","B"))
  n1 <- build_network(d1, method = "relative")
  n2 <- build_network(d2, method = "relative")
  b <- bayes_compare(n1, n2, draws = 4000, seed = 3)
  s <- b$summary
  ci_excl <- (s$ci_lower > 0) | (s$ci_upper < 0)
  nearest <- pmin(abs(s$ci_lower), abs(s$ci_upper))
  expected <- ci_excl & abs(s$diff) > b$mean_threshold &
    nearest > b$bound_threshold
  expect_identical(s$sig, expected)
})

test_that("non-transition methods are rejected", {
  set.seed(1)
  d <- as.data.frame(matrix(rnorm(120), ncol = 4))
  n1 <- build_network(d, method = "cor")
  n2 <- build_network(d + rnorm(120, 0, 0.1), method = "cor")
  expect_error(bayes_compare(n1, n2), "transition-count method")
})

test_that("mismatched methods and node sets error", {
  d1 <- data.frame(V1 = c("A","B","C"), V2 = c("B","C","A"))
  n_rel <- build_network(d1, method = "relative")
  n_freq <- build_network(d1, method = "frequency")
  expect_error(bayes_compare(n_rel, n_freq), "Methods must match")

  d2 <- data.frame(V1 = c("A","B","D"), V2 = c("B","D","A"))
  n_other <- build_network(d2, method = "relative")
  expect_error(bayes_compare(n_rel, n_other), "Nodes must be the same")
})

test_that("grouped dispatch returns all pairwise comparisons", {
  s <- data.frame(
    V1 = c("A","B","A","C","B","A"),
    V2 = c("B","C","B","A","A","C"),
    grp = c("X","X","Y","Y","Z","Z")
  )
  nets <- build_network(s, method = "relative", group = "grp")
  bg <- bayes_compare(nets, draws = 500, seed = 1)
  expect_true(inherits(bg, "net_bayes_group"))
  expect_length(bg, 3L)  # choose(3, 2)
  expect_true(all(c("comparison", "from", "to", "diff") %in%
                    names(summary(bg))))
})

test_that("frequency-method networks are accepted", {
  d1 <- data.frame(V1 = c("A","B","C","A"), V2 = c("B","C","A","C"))
  d2 <- data.frame(V1 = c("A","C","B","A"), V2 = c("C","B","A","B"))
  n1 <- build_network(d1, method = "frequency")
  n2 <- build_network(d2, method = "frequency")
  b <- bayes_compare(n1, n2, draws = 500, seed = 1)
  expect_true(inherits(b, "net_bayes"))
  # transition probabilities are row-normalised, hence in [0, 1]
  expect_true(all(b$prob_x >= 0 & b$prob_x <= 1))
})

test_that("bayes_compare works on edge-betweenness networks", {
  w1 <- data.frame(
    T1 = c("A", "A", "B", "C", "A", "B", "C", "A"),
    T2 = c("B", "B", "C", "A", "C", "A", "B", "B"),
    T3 = c("C", "C", "A", "B", "B", "C", "A", "C"),
    stringsAsFactors = FALSE
  )
  w2 <- data.frame(
    T1 = c("A", "C", "B", "C", "B", "A", "C", "B"),
    T2 = c("C", "A", "A", "B", "C", "B", "A", "A"),
    T3 = c("B", "B", "C", "A", "A", "C", "B", "C"),
    stringsAsFactors = FALSE
  )
  eb1 <- net_edge_betweenness(build_network(w1, method = "relative"))
  eb2 <- net_edge_betweenness(build_network(w2, method = "relative"))

  b <- bayes_compare(eb1, eb2, draws = 300, seed = 1)
  b_again <- bayes_compare(eb1, eb2, draws = 300, seed = 1)

  expect_true(inherits(b, "net_bayes"))
  expect_identical(b$method, "edge_betweenness")
  expect_identical(b$source_method, "relative")
  expect_equal(b$p_values, b_again$p_values)               # seed-reproducible
  expect_equal(b$observed_diff, eb1$weights - eb2$weights)
  expect_true(all(b$ci_lower <= b$ci_upper))
  expect_true(all(b$p_values >= 0 & b$p_values <= 1))
  expect_true(all(b$diff >= b$ci_lower - 1e-9 & b$diff <= b$ci_upper + 1e-9))
  expect_true(is.data.frame(summary(b)))
  expect_true(any(grepl("Edge-Betweenness", capture.output(print(b)))))
})

test_that("bayes_compare edge-betweenness self-comparison finds nothing credible", {
  seqs <- data.frame(
    T1 = c("A", "B", "C", "A", "B"), T2 = c("B", "C", "A", "B", "C"),
    T3 = c("C", "A", "B", "C", "A"), stringsAsFactors = FALSE
  )
  eb <- net_edge_betweenness(build_network(seqs, method = "relative"))
  b <- bayes_compare(eb, eb, draws = 300, seed = 2)
  expect_equal(sum(b$sig), 0)
  expect_true(all(abs(b$diff) < 1))    # posterior mean diff hovers near zero
})

test_that("bayes_compare edge-betweenness validates its inputs", {
  seqs <- data.frame(
    T1 = c("A", "B", "C", "A"), T2 = c("B", "C", "A", "B"),
    T3 = c("C", "A", "B", "C"), stringsAsFactors = FALSE
  )
  net <- build_network(seqs, method = "relative")
  eb_rel <- net_edge_betweenness(net)
  eb_freq <- net_edge_betweenness(build_network(seqs, method = "frequency"))
  eb_noinv <- net_edge_betweenness(net, invert = FALSE)

  expect_error(bayes_compare(eb_rel, net, draws = 50),
               "Both x and y")
  expect_error(bayes_compare(eb_rel, eb_freq, draws = 50),
               "relative")
  expect_error(bayes_compare(eb_rel, eb_noinv, draws = 50),
               "same edge-betweenness `invert` setting")
})

test_that("bayes_compare recounts bare cograph_networks and refuses mcml", {
  # x: every off-diagonal transition once, so prob_x[A, B] = 1.5 / 3.5.
  s1 <- data.frame(V1 = c("A", "A", "B", "B", "C", "C"),
                   V2 = c("B", "C", "A", "C", "A", "B"))
  s2 <- data.frame(V1 = c("A", "A", "A", "B", "C", "C"),
                   V2 = c("B", "B", "C", "C", "A", "B"))
  n1 <- build_network(s1, method = "relative")
  n2 <- build_network(s2, method = "relative")
  b1 <- n1; class(b1) <- "cograph_network"
  b2 <- n2; class(b2) <- "cograph_network"
  res <- bayes_compare(b1, b2, draws = 100, seed = 1)
  expect_equal(res$prob_x["A", "B"], 3 / 7)
  expect_equal(res$diff, bayes_compare(n1, n2, draws = 100, seed = 1)$diff)

  seqs <- data.frame(T1 = c("A", "B", "A", "C"), T2 = c("B", "C", "C", "D"),
                     T3 = c("C", "D", "D", "A"))
  mc <- build_mcml(seqs, list(Z = c("A", "B"), G = c("C", "D")))
  expect_error(bayes_compare(mc, draws = 50), class = "nestimate_bad_input")
  expect_error(bayes_compare(mc, mc, draws = 50),
               class = "nestimate_bad_input")
})

test_that("plot() draws every comparison of a grouped Bayesian comparison", {
  skip_on_cran()
  states <- c("A", "B", "C")
  logs <- do.call(rbind, lapply(seq_len(30), \(i) data.frame(
    id = i, t = seq_len(12),
    act = states[(i + seq_len(12) * c(1, 2, 1)[i %% 3 + 1]) %% 3 + 1],
    team = c("x", "y", "z")[i %% 3 + 1])))
  grp <- build_network(logs, method = "relative", actor = "id",
                       action = "act", time = "t", group = "team")
  comparisons <- bayes_compare(grp, seed = 1, draws = 500)
  expect_s3_class(comparisons, "net_bayes_group")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- plot(comparisons, significant_only = FALSE)
  expect_type(drawn, "list")
  expect_named(drawn, names(comparisons))
  pair <- build_network(subset(logs, team != "z"), method = "relative",
                        actor = "id", action = "act", time = "t",
                        group = "team")
  one <- bayes_compare(pair, seed = 1, draws = 500)
  expect_s3_class(one, "net_bayes_group")
  expect_length(one, 1L)
  # a group of one comparison returns that comparison's plot, not a list
  expect_false(identical(class(plot(one, significant_only = FALSE)), "list"))
})

test_that("plot() of a Bayesian comparison draws blue and red differences", {
  skip_on_cran()
  skip_if_not_installed("cograph")
  states <- c("A", "B", "C")
  logs <- do.call(rbind, lapply(seq_len(40), \(i) data.frame(
    id = i, t = seq_len(12),
    act = states[(i + seq_len(12) * (1 + i %% 2)) %% 3 + 1],
    team = c("x", "y")[i %% 2 + 1])))
  grp <- build_network(logs, method = "relative", actor = "id",
                       action = "act", time = "t", group = "team")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- plot(bayes_compare(grp, seed = 1, draws = 500),
                significant_only = FALSE)
  colours <- unique(substr(drawn$edges$edge_color, 1, 7))
  expect_true(all(colours %in% c("#4A6FE3", "#D33F6A")))
  expect_true(any(drawn$edges$weight > 0) && any(drawn$edges$weight < 0))
})

test_that("the hierarchical DM log posterior equals its definition on a small table", {
  N <- matrix(c(3, 0, 1,
                0, 2, 2,
                5, 1, 0), 3, byrow = TRUE)
  par <- c(log(4), 0.3, -1.2)
  b <- c(0, par[-1]); mu <- exp(b) / sum(exp(b)); A <- exp(par[1]); a <- A * mu
  # Dirichlet-multinomial marginal of each actor, without the multinomial coefficient
  ll <- sum(lgamma(A) - lgamma(rowSums(N) + A) + rowSums(lgamma(sweep(N, 2, a, "+")) - rep(lgamma(a), each = 3)))
  by_hand <- -(ll + 0.5 * sum(log(mu)) + dnorm(par[1], log(20), 1.5, log = TRUE))
  nlp <- Nestimate:::.bc_hdm_nlp(N, a0 = 0.5, la_mean = log(20), la_sd = 1.5)
  expect_equal(nlp(par), by_hand, tolerance = 1e-12)
  # a matrix of draws gives one value per column
  expect_equal(nlp(matrix(c(par, par + 0.1), 3)), c(by_hand, nlp(par + 0.1)), tolerance = 1e-12)
})

test_that("importance resampling recovers a skewed posterior that a normal approximation misses", {
  # target: log of a Gamma(2, 1) variable, whose lower tail is long; the proposal is centred on its mode
  shape <- 2
  nlp <- function(P) -(shape * P[1, ] - exp(P[1, ]))
  mode <- log(shape)
  V <- matrix(1 / shape, 1, 1)                      # curvature at the mode
  set.seed(3)
  d <- Nestimate:::.bc_sir_draws(mode, V, nlp, n = 20000)
  q <- quantile(exp(d$P[1, ]), c(0.025, 0.975), names = FALSE)
  expect_equal(q, qgamma(c(0.025, 0.975), shape), tolerance = 0.05)
  expect_true(d$reliable)
  # the normal approximation alone puts the lower 2.5% point far too high
  normal_lower <- exp(qnorm(0.025, mode, sqrt(V[1, 1])))
  expect_gt(normal_lower / qgamma(0.025, shape), 1.5)
})

test_that("the log rising factorial stays exact at very large concentrations", {
  # lgamma(v + a) - lgamma(a) by its definition, a sum of logs, against the stable version;
  # the plain difference returns 0 at a = 1e17
  a <- 10^c(-3, 0, 2, 4, 4.5, 8, 15, 17, 18)
  exact <- vapply(a, \(x) sum(log(x + 0:5)), numeric(1))
  expect_equal(Nestimate:::.bc_lrise(6, a), exact, tolerance = 1e-12)
  # so a huge concentration gets the small posterior it has, not a spuriously large one
  N <- matrix(c(4, 1, 0, 0, 3, 2, 5, 0, 0), 3, byrow = TRUE)
  nlp <- Nestimate:::.bc_hdm_nlp(N, a0 = 0.5, la_mean = log(20), la_sd = 1.5)
  expect_gt(nlp(c(log(1e17), 0, 0)) - nlp(c(log(20), 0, 0)), 200)
})

test_that("the adaptive stage recovers a posterior the first proposal misses", {
  # target N(3, 0.3^2), proposal centred at 0 with scale 1: the first pool alone
  # keeps few effective draws; the second, moved to the weighted mean and spread, keeps many
  nlp <- function(P) (P[1, ] - 3)^2 / (2 * 0.3^2)
  set.seed(5)
  one <- Nestimate:::.bc_sir_draws(0, matrix(1), nlp, n = 5000, stages = 1L)
  set.seed(5)
  two <- Nestimate:::.bc_sir_draws(0, matrix(1), nlp, n = 5000)
  expect_gt(two$ess, 5 * one$ess)
  expect_true(two$reliable)
  expect_equal(quantile(two$P[1, ], c(0.025, 0.5, 0.975), names = FALSE),
               qnorm(c(0.025, 0.5, 0.975), 3, 0.3), tolerance = 0.02)
})

test_that("the adaptive stage keeps the bundled teams' fits reliable", {
  # teams differ little (ICC near 0): before the adaptive stage one or two states warned at any seed
  nets <- build_network(group_regulation_long, method = "relative", action = "Action",
                        actor = "Actor", time = "Time", group = "Achiever")
  expect_no_warning(bayes_compare(nets, actor = "Group", draws = 2000, seed = 1))
})

test_that("a failed line search at the mode counts as converged, away from it does not", {
  # (x - 1)^2 + 2 (y + 3)^2: mode (1, -3), Hessian diag(2, 4)
  nlp <- function(P) {
    P <- as.matrix(P)
    (P[1L, ] - 1)^2 + 2 * (P[2L, ] + 3)^2
  }
  H <- diag(c(2, 4))
  expect_true(.bc_optim_converged(list(par = c(1, -3), convergence = 0L), nlp, H))
  expect_true(.bc_optim_converged(list(par = c(1, -3), convergence = 52L), nlp, H))
  expect_true(.bc_optim_converged(list(par = c(1, -3), convergence = 51L), nlp, H))
  # gradient (0.2, 0) away from the mode, a non-definite Hessian, other codes
  expect_false(.bc_optim_converged(list(par = c(1.1, -3), convergence = 52L), nlp, H))
  expect_false(.bc_optim_converged(list(par = c(1, -3), convergence = 52L), nlp, diag(c(2, -1))))
  expect_false(.bc_optim_converged(list(par = c(1, -3), convergence = 1L), nlp, H))
})

test_that("importance resampling with no finite posterior returns unreliable draws, not an error", {
  set.seed(1)
  d <- Nestimate:::.bc_sir_draws(c(0, 0), diag(2), function(P) rep(Inf, ncol(P)), n = 50)
  expect_false(d$reliable)
  expect_equal(d$ess, 0)
  expect_equal(dim(d$P), c(2L, 50L))
})

test_that("one usable proposal is not a reliable sample", {
  set.seed(1)
  # a target far narrower than the proposal: one or two proposals carry the weight
  nlp <- function(P) 1e4 * P[1, ]^2
  d <- Nestimate:::.bc_sir_draws(0, matrix(1), nlp, n = 5)
  expect_lt(d$ess, 10)
  expect_false(d$reliable)
})

test_that("the log rising factorial handles zero and fractional counts", {
  expect_equal(Nestimate:::.bc_lrise(0, c(0.5, 1e6, 1e17)), c(0, 0, 0))
  a <- c(0.3, 3, 50, 2e4, 1e6)
  expect_equal(Nestimate:::.bc_lrise(2.5, a), lgamma(2.5 + a) - lgamma(a), tolerance = 1e-9)
})

test_that("the Dirichlet prior in log-ratio coordinates includes its Jacobian (two destinations)", {
  # b = log(mu2 / mu1); mu2 = plogis(b). The density of b is the Beta(a0, a0) density of mu2 times
  # dmu2/db = mu1 * mu2, so log density(b) - a0 * (log mu1 + log mu2) must be constant in b.
  a0 <- 0.5
  b <- c(-3, -1, 0, 0.7, 2.5)
  mu2 <- stats::plogis(b); mu1 <- 1 - mu2
  log_density_b <- stats::dbeta(mu2, a0, a0, log = TRUE) + log(mu1) + log(mu2)
  N <- matrix(0, 1, 2)                       # no data: the posterior is the prior
  nlp <- Nestimate:::.bc_hdm_nlp(N, a0 = a0, la_mean = 0, la_sd = 1)
  implemented <- -nlp(rbind(0, b)) - stats::dnorm(0, 0, 1, log = TRUE)
  expect_equal(diff(log_density_b - implemented), rep(0, length(b) - 1L), tolerance = 1e-10)
})

test_that("the concentration bounds follow the prior, so a mode far from the old range is found", {
  N <- matrix(c(10, 0, 0,  0, 10, 0,  0, 0, 10,  10, 0, 0), 4, byrow = TRUE)
  la_mean <- log(0.01 / 0.99)                 # prior ICC 0.99: log alpha = -4.6, below the old bound -4
  f <- Nestimate:::.bc_fit_hdm(N, a0 = 0.5, la_mean = la_mean, la_sd = 0.05)
  expect_lt(f$par[1], -4.2)
  expect_true(f$converged)
})
