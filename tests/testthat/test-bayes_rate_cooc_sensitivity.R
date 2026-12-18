# Rate comparison (frequency networks), co-occurrence comparison and
# sensitivity reruns (Johnston & Jendoubi, 2026). Tiny data: every check here
# runs in well under a second.

.bc_seqs <- function() {
  list(
    x = data.frame(V1 = c("A", "B", "C", "A", "B", "A"),
                   V2 = c("B", "C", "A", "B", "A", "C"),
                   V3 = c("C", "A", "B", "C", "C", "B")),
    y = data.frame(V1 = c("A", "C", "B", "A"),
                   V2 = c("C", "B", "A", "A"),
                   V3 = c("B", "A", "C", "B"))
  )
}

.bc_cooc_data <- function() {
  data.frame(
    unit = rep(1:12, each = 3), grp = rep(c("g1", "g2"), each = 18),
    code = c("A", "B", "C", "A", "B", "D", "A", "C", "D", "B", "C", "D",
             "A", "B", "C", "A", "B", "B", "A", "D", "C", "B", "D", "D",
             "C", "D", "A", "B", "C", "A", "D", "D", "C", "A", "C", "B"))
}

test_that("frequency networks get the rate comparison", {
  s <- .bc_seqs()
  n1 <- build_network(s$x, method = "frequency")
  n2 <- build_network(s$y, method = "frequency")
  b <- bayes_compare(n1, n2, draws = 300, seed = 1)
  expect_true(inherits(b, "net_bayes_rate"))
  expect_true(inherits(b, "net_bayes"))
  expect_true(inherits(b, "net_permutation"))
  sm <- summary(b)
  expect_true(is.data.frame(sm))
  expect_true(all(c("ratio", "ratio_lower", "ratio_upper", "volume_ratio",
                    "choice_ratio", "rare", "sig") %in% names(sm)))
  expect_true(all(sm$ratio_lower <= sm$ratio & sm$ratio <= sm$ratio_upper))
  expect_identical(b$exposure$type, "sequences")
  expect_equal(c(b$exposure$x, b$exposure$y), c(6, 4))
})

test_that("the volume posterior mean is the Gamma closed form", {
  # Lambda_i ~ Gamma(moves_i + prior * edges supported_i, exposure)
  s <- .bc_seqs()
  n1 <- build_network(s$x, method = "frequency")
  n2 <- build_network(s$y, method = "frequency")
  b <- bayes_compare(n1, n2, draws = 20000, seed = 1)
  nodes <- b$volume$state
  cx <- n1$frequency_matrix[nodes, nodes]
  cy <- n2$frequency_matrix[nodes, nodes]
  supported <- rowSums((cx + cy) > 0)
  expected_x <- (rowSums(cx) + b$prior * supported) / b$exposure$x
  expected_y <- (rowSums(cy) + b$prior * supported) / b$exposure$y
  expect_equal(b$volume$moves_x, unname(rowSums(cx)))
  expect_equal(b$volume$rate_x, unname(expected_x), tolerance = 0.02)
  expect_equal(b$volume$rate_y, unname(expected_y), tolerance = 0.02)
})

test_that("a network compared with itself shows no credible difference", {
  n1 <- build_network(.bc_seqs()$x, method = "frequency")
  b <- bayes_compare(n1, n1, draws = 300, seed = 1)
  expect_false(any(b$sig))
  expect_false(any(b$volume$sig))
})

test_that("swapping x and y inverts the volume ratio", {
  s <- .bc_seqs()
  n1 <- build_network(s$x, method = "frequency")
  n2 <- build_network(s$y, method = "frequency")
  a <- bayes_compare(n1, n2, draws = 20000, seed = 1)
  b <- bayes_compare(n2, n1, draws = 20000, seed = 1)
  expect_equal(a$volume$ratio, 1 / b$volume$ratio, tolerance = 0.03)
})

test_that("relative networks keep the Dirichlet comparison", {
  s <- .bc_seqs()
  n1 <- build_network(s$x, method = "relative")
  n2 <- build_network(s$y, method = "relative")
  b <- bayes_compare(n1, n2, draws = 200, seed = 1)
  expect_false(inherits(b, "net_bayes_rate"))
  expect_false(isTRUE(b$hierarchical))
  expect_true(all(c("mean_threshold", "bound_threshold") %in% names(b)))
})

test_that("bayes_cooccurrence returns a tidy summary", {
  co <- bayes_cooccurrence(.bc_cooc_data(), field = "code", by = "unit",
                           group = "grp", draws = 200, seed = 1)
  expect_true(inherits(co, "net_bayes_cooc"))
  sm <- summary(co)
  expect_true(is.data.frame(sm))
  expect_equal(nrow(sm), choose(4, 2))
  expect_true(all(c("a", "b", "both_x", "both_y", "lift_x", "lift_y",
                    "ratio", "ratio_lower", "ratio_upper", "sig") %in% names(sm)))
  expect_true(all(sm$ratio_lower <= sm$ratio & sm$ratio <= sm$ratio_upper))
})

test_that("cooccurrence_pair reports the hand-computed shares and lift", {
  co <- bayes_cooccurrence(.bc_cooc_data(), field = "code", by = "unit",
                           group = "grp", draws = 200, seed = 1)
  sm <- summary(co)
  ab <- subset(sm, a == "A" & b == "B")
  # g1: units 1-6; A and B both in units 1, 2, 5, 6
  expect_equal(ab$both_x, 4)
  expect_equal(ab$share_x, 4 / 6)
  p <- cooccurrence_pair(co, "A", "B")
  expect_true(inherits(p, "net_bayes_cooc_pair"))
  out <- capture.output(print(p))
  # unadjusted lift g1 = (4/6) / ((5/6) * (5/6)) = 0.96
  expect_true(any(grepl("Lift, unadjusted 0.960", out, fixed = TRUE)))
})

test_that("bayes_cooccurrence refuses a missing column", {
  expect_error(
    bayes_cooccurrence(.bc_cooc_data(), field = "nope", by = "unit", group = "grp"),
    class = "nestimate_bad_input")
})

test_that("bayes_sensitivity reruns one setting at a time", {
  s <- .bc_seqs()
  n1 <- build_network(s$x, method = "relative")
  n2 <- build_network(s$y, method = "relative")
  fit <- bayes_compare(n1, n2, draws = 200, seed = 1)
  sens <- bayes_sensitivity(fit, prior = c(0.5, 1))
  expect_true(inherits(sens, "net_bayes_sensitivity"))
  sm <- summary(sens)
  expect_true(is.data.frame(sm))
  expect_identical(sm$run, c("original", "prior = 0.5", "prior = 1"))
  # the original's own value reproduces the original
  expect_equal(sm$removed[2L], 0)
  expect_equal(sm$added[2L], 0)
})

test_that("bayes_sensitivity reruns a rate comparison with a numeric exposure", {
  s <- .bc_seqs()
  n1 <- build_network(s$x, method = "frequency")
  n2 <- build_network(s$y, method = "frequency")
  fit <- bayes_compare(n1, n2, exposure = c(12, 8), draws = 200, seed = 1)
  sens <- bayes_sensitivity(fit, prior = 1)
  orig <- sens$fits$original
  expect_identical(orig$exposure$type, "numeric")
  expect_equal(c(orig$exposure$x, orig$exposure$y), c(12, 8))
  # same seed, same settings: the original comparison is reproduced
  expect_equal(orig$summary, fit$summary)
  # varying the exposure itself: the original numeric value is one label
  varied <- bayes_sensitivity(fit, exposure = "sequences")
  expect_identical(varied$runs$original_value[2], "12, 8")
})

test_that("bayes_sensitivity takes a grouped comparison of two groups", {
  d <- rbind(cbind(.bc_seqs()$x, g = "x"), cbind(.bc_seqs()$y, g = "y"))
  nets <- build_network(d, method = "relative", group = "g")
  fit <- bayes_compare(nets, draws = 200, seed = 1)
  sens <- bayes_sensitivity(fit, prior = 1)
  expect_true(inherits(sens, "net_bayes_sensitivity"))
})

test_that("bayes_sensitivity refuses unknown settings and wrong input", {
  s <- .bc_seqs()
  fit <- bayes_compare(build_network(s$x, method = "relative"),
                       build_network(s$y, method = "relative"),
                       draws = 200, seed = 1)
  expect_error(bayes_sensitivity(fit, bogus = 1), class = "nestimate_bad_input")
  expect_error(bayes_sensitivity(fit), class = "nestimate_bad_input")
  expect_error(bayes_sensitivity(list(), prior = 1), class = "nestimate_bad_input")
})

test_that("the rate, split, co-occurrence and sensitivity plots draw", {
  skip_on_cran()
  skip_if_not_installed("cograph")
  s <- .bc_seqs()
  b <- bayes_compare(build_network(s$x, method = "frequency"),
                     build_network(s$y, method = "frequency"),
                     draws = 200, seed = 1)
  co <- bayes_cooccurrence(.bc_cooc_data(), field = "code", by = "unit",
                           group = "grp", draws = 200, seed = 1)
  fit <- bayes_compare(build_network(s$x, method = "relative"),
                       build_network(s$y, method = "relative"),
                       draws = 200, seed = 1)
  sens <- bayes_sensitivity(fit, prior = c(0.5, 1))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # tiny data: nothing is credible, so draw every edge
  expect_no_error(plot(b, significant_only = FALSE))
  expect_no_error(plot(b, type = "split"))
  expect_no_error(plot(co, significant_only = FALSE))
  expect_error(plot(co), class = "nestimate_bad_input")
  expect_no_error(print(plot(sens)))
})

test_that("a hierarchical fit that does not converge warns", {
  d <- rbind(cbind(.bc_seqs()$x, g = "x", team = rep(c("t1", "t2", "t3"), 2)),
             cbind(.bc_seqs()$y, g = "y", team = rep(c("t4", "t5"), 2)))
  nets <- build_network(d, method = "frequency", group = "g")
  # converged fits: no warning
  expect_no_warning(bayes_compare(nets, actor = "team", min_actors = 2,
                                  draws = 100, seed = 1))
  fit_nb <- Nestimate:::.bc_fit_nb
  fit_hdm <- Nestimate:::.bc_fit_hdm
  local_mocked_bindings(
    .bc_fit_nb = function(...) utils::modifyList(fit_nb(...), list(converged = FALSE)),
    .bc_fit_hdm = function(...) utils::modifyList(fit_hdm(...), list(converged = FALSE))
  )
  collect <- function(expr) {
    seen <- character(0)
    withCallingHandlers(expr, nestimate_no_converge = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    seen
  }
  # rates: volume and choice, in each network
  w <- collect(bayes_compare(nets, actor = "team", min_actors = 2,
                             draws = 100, seed = 1))
  expect_length(w, 4L)
  expect_true(all(grepl("did not converge, or its posterior could not be sampled reliably, for A, B, C", w,
                        fixed = TRUE)))
  # proportions: choice, in each network
  rel <- build_network(d, method = "relative", group = "g")
  w <- collect(bayes_compare(rel, actor = "team", min_actors = 2,
                             draws = 100, seed = 1))
  expect_length(w, 2L)
})

test_that("prior_icc and prior_spread set the prior of the actor concentration", {
  d <- rbind(cbind(.bc_seqs()$x, g = "x", team = rep(c("t1", "t2", "t3"), 2)),
             cbind(.bc_seqs()$y, g = "y", team = rep(c("t4", "t5"), 2)))
  rel <- build_network(d, method = "relative", group = "g")
  seen <- list()
  fit_hdm <- Nestimate:::.bc_fit_hdm
  local_mocked_bindings(.bc_fit_hdm = function(N, a0, la_mean, la_sd) {
    seen[[length(seen) + 1L]] <<- c(la_mean, la_sd)
    fit_hdm(N, a0, la_mean, la_sd)
  })
  # default: centred on ICC 0.05, i.e. log alpha ~ N(log 19, 2.5)
  fit <- bayes_compare(rel, actor = "team", min_actors = 2, draws = 100, seed = 1)
  expect_true(length(seen) > 0L)
  expect_true(all(vapply(seen, \(v) isTRUE(all.equal(v, c(log(19), 2.5))), logical(1))))
  seen <- list()
  bayes_compare(rel, actor = "team", min_actors = 2, draws = 100, seed = 1,
                prior_icc = 0.2, prior_spread = 1)
  expect_true(length(seen) > 0L)
  expect_true(all(vapply(seen, \(v) isTRUE(all.equal(v, c(log(4), 1))), logical(1))))
  # stored on the result and printed
  expect_equal(c(fit[[1]]$prior_icc, fit[[1]]$prior_spread), c(0.05, 2.5))
  expect_true(any(grepl("Actor prior: ICC 0.05, spread 2.5", capture.output(print(fit[[1]])), fixed = TRUE)))
})

test_that("a prior centred on a larger ICC raises the estimated ICC", {
  d <- rbind(cbind(.bc_seqs()$x, g = "x", team = rep(c("t1", "t2", "t3"), 2)),
             cbind(.bc_seqs()$y, g = "y", team = rep(c("t4", "t5"), 2)))
  rel <- build_network(d, method = "relative", group = "g")
  icc_at <- function(c0) {
    s <- summary(bayes_compare(rel, actor = "team", min_actors = 2, draws = 2000, seed = 1,
                               prior_icc = c0, prior_spread = 0.5), what = "icc")
    mean(s$icc_x, na.rm = TRUE)
  }
  expect_gt(icc_at(0.5), icc_at(0.01))
})

test_that("the actor prior is validated and can be varied in a sensitivity run", {
  d <- rbind(cbind(.bc_seqs()$x, g = "x", team = rep(c("t1", "t2", "t3"), 2)),
             cbind(.bc_seqs()$y, g = "y", team = rep(c("t4", "t5"), 2)))
  rel <- build_network(d, method = "relative", group = "g")
  expect_error(bayes_compare(rel, actor = "team", prior_icc = 1), class = "nestimate_bad_input")
  expect_error(bayes_compare(rel, actor = "team", prior_spread = 0), class = "nestimate_bad_input")
  fit <- bayes_compare(rel, actor = "team", min_actors = 2, draws = 100, seed = 1)
  sens <- bayes_sensitivity(fit, prior_spread = c(1.5, 4))
  runs <- summary(sens)
  expect_equal(nrow(runs), 3L)
  expect_equal(sum(grepl("prior_spread", runs$run, fixed = TRUE)), 2L)
  # each rerun used its own spread
  expect_setequal(vapply(sens$fits, \(f) f$prior_spread, numeric(1)), c(2.5, 1.5, 4))
})

test_that("an actor with a one-state sequence does not break the hierarchical volume fit", {
  # exposure = "transitions": the actor can make no move (m = 0, e = 0), 0 * log(0) broke the fit
  x <- rbind(.bc_seqs()$x, data.frame(V1 = "A", V2 = NA, V3 = NA))
  d <- rbind(cbind(x, g = "x", team = c(rep(c("t1", "t2", "t3"), 2), "t9")),
             cbind(.bc_seqs()$y, g = "y", team = rep(c("t4", "t5"), 2)))
  nets <- build_network(d, method = "frequency", group = "g")
  fit <- bayes_compare(nets, actor = "team", exposure = "transitions", min_actors = 2,
                       draws = 200, seed = 1)
  expect_true(inherits(fit[[1]], "net_bayes_rate"))
  expect_true(all(is.finite(summary(fit)$ratio)))
})

test_that("a seed given by position still binds to seed", {
  s <- .bc_seqs()
  n1 <- build_network(s$x, method = "frequency"); n2 <- build_network(s$y, method = "frequency")
  a <- bayes_compare(n1, n2, NULL, "sequences", 0.5, 200L, 0.95, 0.01, 0.001, 1.1, 1.02, 5L, 3L, 42L)
  b <- bayes_compare(n1, n2, draws = 200L, seed = 42L)
  expect_equal(summary(a), summary(b))
})

test_that("a hierarchical fit saved before the actor prior existed prints and reruns", {
  d <- rbind(cbind(.bc_seqs()$x, g = "x", team = rep(c("t1", "t2", "t3"), 2)),
             cbind(.bc_seqs()$y, g = "y", team = rep(c("t4", "t5"), 2)))
  rel <- build_network(d, method = "relative", group = "g")
  old <- bayes_compare(rel, actor = "team", min_actors = 2, draws = 100, seed = 1)[[1]]
  old$prior_icc <- NULL; old$prior_spread <- NULL
  out <- capture.output(print(old))
  expect_true(any(grepl("Nested in: team", out, fixed = TRUE)))
  expect_true(any(grepl("spread 1.5", out, fixed = TRUE)))      # the prior it was fitted with
  sens <- bayes_sensitivity(old, ci = 0.9)
  expect_equal(sens$fits[[1]]$prior_spread, 1.5)
})

test_that("draws that the sampler could not weight reliably warn after a converged fit", {
  d <- rbind(cbind(.bc_seqs()$x, g = "x", team = rep(c("t1", "t2", "t3"), 2)),
             cbind(.bc_seqs()$y, g = "y", team = rep(c("t4", "t5"), 2)))
  rel <- build_network(d, method = "relative", group = "g")
  sir <- Nestimate:::.bc_sir_draws
  local_mocked_bindings(.bc_sir_draws = function(...) utils::modifyList(sir(...), list(reliable = FALSE)))
  warned <- character(0)
  withCallingHandlers(bayes_compare(rel, actor = "team", min_actors = 2, draws = 100, seed = 1),
                      warning = function(w) { warned <<- c(warned, class(w)[1L]); invokeRestart("muffleWarning") })
  expect_equal(unique(warned), "nestimate_no_converge")   # one per group, nothing else
})
