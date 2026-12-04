# bayes_sensitivity(), summary.net_bayes_sensitivity(): a Bayesian comparison rerun with one setting changed at a
# time. The reference runs bayes_compare() itself with each setting and the same seed, reads which edges each run
# flags (sig, with the sign of the difference), and counts flagged, retained, removed and added edges and the runs
# that flag each edge by set arithmetic.

bs_nets <- build_network(group_regulation_long, method = "relative", actor = "Actor", action = "Action",
                         time = "Time", group = "Achiever")

bs_flags <- function(fit) {
  s <- summary(fit)
  stats::setNames(ifelse(s$sig, sign(s$diff), 0), paste(s$from, "->", s$to))
}

test_that("run counts and per-edge counts equal the comparisons rerun directly", {
  fit <- bayes_compare(bs_nets, draws = 2000, seed = 1)
  sens <- bayes_sensitivity(fit, prior = c(0.1, 2), mean_threshold = 0.05, seed = 1)
  runs <- list(original = bayes_compare(bs_nets, draws = 2000, seed = 1),
               `prior = 0.1` = bayes_compare(bs_nets, prior = 0.1, draws = 2000, seed = 1),
               `prior = 2` = bayes_compare(bs_nets, prior = 2, draws = 2000, seed = 1),
               `mean_threshold = 0.05` = bayes_compare(bs_nets, mean_threshold = 0.05, draws = 2000, seed = 1))
  flags <- lapply(runs, \(r) bs_flags(r[[1L]]))
  base <- flags$original
  counts <- t(vapply(flags, \(f) c(flagged = sum(f != 0), retained = sum(f != 0 & base != 0 & f == base),
                                   removed = sum(base != 0 & f != base), added = sum(f != 0 & base == 0)),
                     numeric(4)))
  expected <- data.frame(run = names(flags), counts, row.names = NULL)
  expect_reference(summary(sens)[c("run", "flagged", "retained", "removed", "added")], expected,
                   reference = "independent: set arithmetic on bayes_compare() reruns",
                   covers = c("bayes_sensitivity()", "summary.net_bayes_sensitivity()"),
                   quantity = "edges flagged, retained, removed and added per run", tolerance = 0, key = "run")
  decisions <- do.call(cbind, flags)
  ever <- rowSums(decisions != 0) > 0
  expected_edges <- data.frame(edge = rownames(decisions)[ever], runs_flagged = rowSums(decisions[ever, , drop = FALSE] != 0))
  expect_reference(summary(sens, what = "edges")[c("edge", "runs_flagged")], expected_edges,
                   reference = "independent: set arithmetic on bayes_compare() reruns",
                   covers = "summary.net_bayes_sensitivity()", quantity = "runs flagging each edge", tolerance = 0,
                   key = "edge")
})
