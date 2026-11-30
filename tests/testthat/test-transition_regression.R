# Transition regression: formula checks on small data, input paths, error classes.

.tr_toy <- function() {
  set.seed(11)
  n_seq <- 40
  grp <- rep(c("a", "b"), each = n_seq / 2)
  student <- rep(seq_len(n_seq / 2), times = 2)
  x <- rep(seq(0, 1, length.out = n_seq / 2), times = 2)
  rows <- lapply(seq_len(n_seq), function(i) {
    # group b moves A -> B more often; x makes B -> C more likely
    p_ab <- if (grp[i] == "a") 0.3 else 0.7
    s <- character(12)
    s[1] <- "A"
    for (t in 2:12) {   # sequential by construction: each state depends on the previous one
      s[t] <- switch(s[t - 1],
                     A = sample(c("B", "C"), 1, prob = c(p_ab, 1 - p_ab)),
                     B = sample(c("A", "C"), 1, prob = c(1 - 0.3 - 0.4 * x[i], 0.3 + 0.4 * x[i])),
                     C = sample(c("A", "B", "C"), 1, prob = c(0.4, 0.3, 0.3)))
    }
    data.frame(id = i, step = seq_len(12), state = s, grp = grp[i], x = x[i], student = student[i])
  })
  do.call(rbind, rows)
}

.tr_net <- function(d = .tr_toy()) build_ftna(d, action = "state", actor = "id", order = "step")

test_that("with no covariates the regression reproduces the TNA weights", {
  net <- .tr_net()
  fit <- transition_regression(net)
  expect_true(inherits(fit, "net_transition_regression"))
  expected <- prop.table(unclass(net$weights), 1)
  expect_equal(unclass(predicted_network(fit)$weights), expected, tolerance = 1e-6,
               ignore_attr = TRUE)
})

test_that("one categorical covariate gives the proportions within each level", {
  d <- .tr_toy()
  fit <- transition_regression(.tr_net(d), covariates = "grp")
  within_b <- prop.table(unclass(build_ftna(d[d$grp == "b", ], action = "state", actor = "id",
                                            order = "step")$weights), 1)
  expect_equal(unclass(predicted_network(fit, term = "grp", value = "b")$weights), within_b,
               tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("predicted networks are row-stochastic netobjects", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  p <- predicted_network(fit, term = "x", value = 0.8)
  expect_true(inherits(p, "netobject"))
  expect_equal(unname(rowSums(p$weights)), rep(1, 3), tolerance = 1e-10)
})

test_that("contrasts are comparison minus reference and swap sign with the values", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"), actor = "student")
  set.seed(1)
  ab <- transition_effects(fit, term = "grp", values = c("a", "b"), iter = 5, sort = FALSE)
  set.seed(1)
  ba <- transition_effects(fit, term = "grp", values = c("b", "a"), iter = 5, sort = FALSE)
  expect_equal(ab$difference, ab$prob_comparison - ab$prob_reference)
  expect_equal(ab$difference, -ba$difference)
  expect_equal(ab$ratio, ab$prob_comparison / ab$prob_reference)
  expect_equal(ab$ratio, 1 / ba$ratio)
  expect_identical(ab$ratio > 1, ab$difference > 0)
  expect_true(all(ab$ratio_lower <= ab$ratio_upper))
  expect_true(all(ab$pooled >= 0.05))
  s <- summary(ab)
  expect_true(inherits(s, "data.frame"))
  expect_equal(nrow(s), sum(ab$excludes_zero))
  expect_true(all(s$excludes_zero))
  expect_output(print(s), sprintf("%d transitions tested; %d intervals exclude zero", nrow(ab), nrow(s)))
  if (nrow(s) > 1L) expect_output(print(utils::head(s, 1)), sprintf("%d intervals exclude zero.*; 1 shown", nrow(s)))
  expect_identical(names(ab)[match("excludes_zero", names(ab)) - 1L], "upper")
})

test_that("named values label the table and its print", {
  fit <- transition_regression(.tr_net(), covariates = "x")
  set.seed(8)
  e <- transition_effects(fit, term = "x", values = c(low = 0.2, high = 0.8), iter = 4)
  expect_identical(unique(e$reference), "low")
  expect_identical(unique(e$comparison), "high")
  expect_output(print(e), "high \\(0.8\\) against low \\(0.2\\)")
  expect_output(print(e), "low +high")
  set.seed(8)
  plain <- transition_effects(fit, term = "x", values = c(0.2, 0.8), iter = 4)
  expect_equal(plain$difference, e$difference)
})

test_that("without values a numeric covariate is compared at its quartiles, a factor at its levels", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  q <- stats::quantile(fit$transitions$x, c(0.25, 0.75), names = FALSE)
  set.seed(10)
  e <- transition_effects(fit, term = "x", iter = 4, sort = FALSE)
  set.seed(10)
  given <- transition_effects(fit, term = "x", values = q, iter = 4, sort = FALSE)
  expect_equal(e$difference, given$difference)
  expect_identical(unique(e$reference), "p25")
  expect_identical(unique(e$comparison), "p75")
  set.seed(10)
  g <- transition_effects(fit, term = "grp", iter = 4)
  expect_identical(c(unique(g$reference), unique(g$comparison)), c("a", "b"))
  td <- transition_data(.tr_net())
  three <- transition_regression(transform(td, k = rep_len(c("u", "v", "w"), nrow(td))), covariates = "k")
  set.seed(11)
  k3 <- transition_effects(three, term = "k", iter = 2)
  expect_identical(unique(paste(k3$reference, k3$comparison)), c("u v", "u w"))
  self <- effects_agreement(k3, k3)
  expect_identical(nrow(self), 2L)
  expect_identical(self$comparison, c("v", "w"))
  expect_true(all(self$same_verdict == 1))
})

test_that("without term every covariate is reported, read from one bootstrap", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(12)
  all <- transition_effects(fit, iter = 4, sort = FALSE)
  expect_identical(unique(all$term), c("grp", "x"))
  set.seed(12)
  one <- transition_effects(fit, term = "x", iter = 4, sort = FALSE)
  # one refit per resample, so the same seed gives the same draws for x
  in_x <- all$term == "x"
  expect_equal(all$difference[in_x], one$difference)
  expect_equal(all$lower[in_x], one$lower)
  expect_output(print(all), "Transition effects of grp")
  expect_output(print(all), "Transition effects of x")
  expect_output(print(summary(all)), "Transition effects of x")
  expect_error(transition_effects(fit, values = c(0, 1), iter = 2), class = "nestimate_bad_input")
})

test_that("predicted_network() with several values returns a group of networks", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  pair <- predicted_network(fit, term = "x")
  expect_true(inherits(pair, "netobject_group"))
  expect_identical(length(pair), 2L)
  expect_true(all(startsWith(names(pair), "x: p")))
  three <- predicted_network(fit, term = "x", value = c(0, 0.5, 1))
  expect_identical(names(three), c("x = 0", "x = 0.5", "x = 1"))
  expect_equal(three[["x = 1"]]$weights, predicted_network(fit, term = "x", value = 1)$weights)
  levels_pair <- predicted_network(fit, term = "grp")
  expect_identical(names(levels_pair), c("grp = a", "grp = b"))
})

test_that("print() of head() reports the whole table's totals", {
  fit <- transition_regression(.tr_net(), covariates = "grp")
  set.seed(6)
  e <- transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4)
  expect_output(print(utils::head(e, 2)),
                sprintf("%d transitions tested, %d with an interval that excludes zero; 2 shown",
                        nrow(e), sum(e$excludes_zero)))
  expect_output(print(e), sprintf("%d transitions tested", nrow(e)))
})

test_that("adjust decides which p-value columns are reported", {
  fit <- transition_regression(.tr_net(), covariates = "grp")
  run <- function(a) {
    set.seed(2)
    names(transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4, adjust = a))
  }
  expect_false(any(c("p", "p_adjusted") %in% run("interval")))
  expect_true("p" %in% run("none"))
  expect_false("p_adjusted" %in% run("none"))
  expect_true(all(c("p", "p_adjusted") %in% run("storey")))
})

test_that("the bootstrap p-value and Storey's adjustment match hand values", {
  expect_equal(.tr_boot_p(c(-1, 1, 2, 3)), 0.8)
  expect_equal(.tr_boot_p(c(0, 0)), 1)
  expect_equal(.tr_storey(c(0.01, 0.04, 0.20, 0.80)), c(0.02, 0.04, 0.2 / 1.5, 0.40))
  q <- .tr_storey(c(0.01, 0.04, NA, 0.20, 0.80))
  expect_true(is.na(q[3]))
  expect_equal(q[-3], .tr_storey(c(0.01, 0.04, 0.20, 0.80)))
  p <- c(0.001, 0.2, 0.6, 0.9)
  expect_true(all(.tr_storey(p) <= stats::p.adjust(p, "BH") + 1e-12))
})

test_that("a grouped network restores the group column and matches the metadata fit", {
  d <- .tr_toy()
  g <- build_ftna(d, action = "state", actor = "id", order = "step", group = "grp")
  tr <- transition_data(g)
  expect_true("grp" %in% names(tr))
  expect_equal(nrow(tr), nrow(transition_data(.tr_net(d))))
  expect_false(anyDuplicated(unique(tr[c("sequence", "id")])$sequence) > 0)
  fg <- transition_regression(g, covariates = "grp")
  fm <- transition_regression(.tr_net(d), covariates = "grp")
  expect_equal(predicted_network(fg, term = "grp", value = "a")$weights,
               predicted_network(fm, term = "grp", value = "a")$weights, tolerance = 1e-8)
})

test_that("a relative network is read like its frequency network", {
  d <- .tr_toy()
  r <- build_tna(d, action = "state", actor = "id", order = "step")
  expect_equal(transition_data(r)[c("from", "to")], transition_data(.tr_net(d))[c("from", "to")])
})

test_that("covariate_data is joined by key, and bad keys are refused", {
  d <- .tr_toy()
  net <- build_ftna(subset(d, select = c(id, step, state, student)), action = "state", actor = "id",
                    order = "step")
  people <- data.frame(student = 1:20, score = (1:20) / 20)
  duplicated_key <- data.frame(student = c(1:20, 1), score = c(1:20, 1) / 20)   # student 1 twice
  clashing <- data.frame(student = 1:20, score = (1:20) / 20, id = 1)            # has an id column, like the network
  partial <- data.frame(student = 2:20, score = (2:20) / 20)                     # student 1 missing
  tr <- transition_data(net, covariate_data = people, by = "student")
  expect_equal(tr$score, tr$student / 20)
  expect_error(transition_data(net, covariate_data = duplicated_key, by = "student"),
               class = "nestimate_duplicate_key")
  expect_error(transition_data(net, covariate_data = people, by = "pupil"), class = "nestimate_bad_key")
  expect_error(transition_data(net, covariate_data = clashing, by = "student"),
               class = "nestimate_column_clash")
  expect_message(transition_data(net, covariate_data = partial, by = "student"), "no row")
})

test_that("missing covariates stop the fit unless drop_missing = TRUE", {
  tr <- transition_data(.tr_net())
  tr$x[1:3] <- NA
  expect_error(transition_regression(tr, covariates = "x"), class = "nestimate_missing_covariate")
  expect_message(fit <- transition_regression(tr, covariates = "x", drop_missing = TRUE), "Left out 3")
  expect_equal(nrow(fit$transitions), nrow(tr) - 3)
})

test_that("networks whose weights are not transition counts are refused", {
  att <- build_network(.tr_toy(), method = "attention", action = "state", actor = "id", order = "step")
  expect_error(transition_data(att), class = "nestimate_not_transition_counts")
  expect_error(transition_regression(transition_data(.tr_net()), covariates = "nope"),
               class = "nestimate_bad_input")
})

test_that("a parallel bootstrap is reproducible from set.seed() and restores the generator", {
  testthat::skip_on_os("windows")
  fit <- transition_regression(.tr_net(), covariates = "grp")
  old <- RNGkind()
  on.exit(RNGkind(old[1], old[2], old[3]), add = TRUE)
  RNGkind("Mersenne-Twister")
  run <- function() {
    set.seed(9)
    transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4, cores = 2)
  }
  first <- run()
  expect_identical(RNGkind()[1], "Mersenne-Twister")
  expect_identical(run(), first)
  set.seed(9)
  invisible(transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4, cores = 2))
  after_run <- stats::runif(1)
  set.seed(9)
  invisible(sample.int(.Machine$integer.max, 1L))
  expect_identical(after_run, stats::runif(1))
})

test_that("transition_scope counts transitions inside and across units", {
  events <- data.frame(chat = c(1, 1, 1, 1, 2, 2, 2), message = c(1, 1, 2, 3, 4, 5, 5),
                       code = c("ask", "code", "explain", "ask", "ask", "explain", "example"))
  all <- transition_scope(events, action = "code", actor = "chat", unit = "message", by_edge = FALSE)
  expect_equal(all$transitions, 5L)
  expect_equal(all$within, 2L)
  per <- transition_scope(events, action = "code", actor = "chat", unit = "message")
  expect_equal(sum(per$transitions), 5L)
  pick <- transition_scope(events, action = "code", actor = "chat", unit = "message",
                           edges = data.frame(from = c("explain", "ask"), to = c("example", "nope")))
  expect_equal(pick$within, c(1L, 0L))
  expect_equal(pick$transitions, c(1L, 0L))
})

test_that("session_progress orders sessions within their unit", {
  d <- .tr_toy()
  d$session <- paste0("s", d$id)
  net <- build_ftna(d, action = "state", actor = "id", order = "step")
  tr <- transition_data(net, session_progress = c(session = "session", within = "student"))
  expect_true(all(tr$session_progress %in% c(0.5, 1)))
})

test_that("update() refits with one argument changed", {
  fit <- transition_regression(.tr_net(), covariates = "grp", actor = "student")
  both <- update(fit, covariates = c("grp", "x"))
  expect_identical(both$covariates, c("grp", "x"))
  expect_identical(both$actor, "student")
  expect_equal(predicted_network(both, term = "x", value = 0.5)$weights,
               predicted_network(transition_regression(.tr_net(), covariates = c("grp", "x"), actor = "student"),
                                 term = "x", value = 0.5)$weights)
})

test_that("effects_agreement of a table with itself is perfect", {
  fit <- transition_regression(.tr_net(), covariates = "grp")
  set.seed(3)
  e <- transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4)
  a <- effects_agreement(e, e)
  expect_output(print(a), "correlation of the differences")
  expect_equal(a$correlation, 1)
  expect_equal(a$same_verdict, 1)
  expect_equal(a$max_limit_diff, 0)
})

test_that("curves are summarised by their change and drawn", {
  testthat::skip_on_cran()
  fit <- transition_regression(.tr_net(), covariates = "x")
  set.seed(4)
  cv <- transition_curve(fit, term = "x", at = c(0, 0.5, 1), iter = 4)
  s <- summary(cv)
  expect_equal(s$change, s$end - s$start)
  expect_true(all(c("term", "lower", "upper", "excludes_zero") %in% names(s)))
  expect_true(all(s$term == "x"))
  # A -> A and B -> B never occur in the toy data, so the curve leaves them out
  expect_false(any(paste(cv$from, cv$to) %in% c("A A", "B B")))
  expect_output(print(utils::head(cv, 2)), "at 3 values")
  expect_output(print(s), "Change along x from 0 to 1")
  expect_output(print(utils::head(s, 1)), "1 shown")
  set.seed(4)
  default_at <- transition_curve(fit, term = "x", iter = 2)
  expect_equal(sort(unique(default_at$value)), pretty(c(0, 1), n = 6))
  expect_true(inherits(plot(cv, top_n = 2), "ggplot"))
})

test_that("effects plots draw", {
  testthat::skip_on_cran()
  fit <- transition_regression(.tr_net(), covariates = "grp")
  set.seed(5)
  e <- transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4)
  expect_true(inherits(plot(e, type = "bars"), "ggplot"))
  testthat::skip_if_not_installed("cograph")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- plot(e, width = "probability")
  expect_true(is.data.frame(drawn))
  expect_true(all(c("prob_reference", "prob_comparison", "difference", "direction") %in% names(drawn)))
  set.seed(13)
  both <- transition_effects(transition_regression(.tr_net(), covariates = c("grp", "x")), iter = 4)
  expect_true(inherits(plot(both, type = "bars"), "ggplot"))
  before <- graphics::par("mfrow")
  plot(both, width = "probability")
  expect_identical(graphics::par("mfrow"), before)
})

test_that("term = keeps one covariate of a table computed for several", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(13)
  both <- transition_effects(fit, iter = 4, sort = FALSE)
  s_all <- summary(both)
  s_x <- summary(both, term = "x")
  # invariant: one covariate's summary is that covariate's part of the full summary
  in_x <- s_all$term == "x"
  expect_true(all(s_x$term == "x"))
  expect_identical(s_x$from, s_all$from[in_x])
  expect_identical(s_x$to, s_all$to[in_x])
  expect_equal(s_x$difference, s_all$difference[in_x])
  expect_identical(attr(s_x, "contrasts")$term, "x")
  printed <- capture.output(print(s_x))
  expect_true(any(grepl("Transition effects of x", printed)))
  expect_false(any(grepl("Transition effects of grp", printed)))
  expect_identical(nrow(summary(both, term = c("grp", "x"))), nrow(s_all))
  expect_error(summary(both, term = "nope"), class = "nestimate_bad_input")
  expect_error(summary(both, term = 1), class = "nestimate_bad_input")
})

test_that("plot(term = ) draws one covariate's change network and bars", {
  testthat::skip_on_cran()
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(13)
  both <- transition_effects(fit, iter = 4, sort = FALSE)
  # one refit per resample: the same seed gives the x contrast alone
  set.seed(13)
  one <- transition_effects(fit, term = "x", iter = 4, sort = FALSE)
  bars <- plot(both, type = "bars", term = "x")
  expect_true(inherits(bars, "ggplot"))
  expect_identical(unique(bars$data$term), "x")
  expect_true(inherits(bars$facet, "FacetNull"))
  expect_error(plot(both, term = "nope"), class = "nestimate_bad_input")
  testthat::skip_if_not_installed("cograph")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  before <- graphics::par("mfrow")
  drawn <- plot(both, term = "x", width = "probability")
  expect_identical(graphics::par("mfrow"), before)
  expect_equal(drawn, plot(one, width = "probability"))
})

test_that("unsupported group predictions and contrasts remain distinguishable from zero", {
  transitions <- data.frame(sequence = 1:12, from = rep(c("A", "B"), each = 6),
                            to = rep(c("A", "B"), 6), group = rep(c("g1", "g2"), each = 6))
  fit <- transition_regression(transitions, "group")
  expect_equal(sum(summary(fit)$transitions), nrow(transitions))
  expect_identical(predicted_network(fit, "group", "g2")$params$unavailable_rows, "A")
  effects <- transition_effects(fit, "group", iter = 2)
  expect_true(all(is.na(effects$excludes_zero)))
  expect_equal(nrow(summary(effects)), 0L)
  agreement <- effects_agreement(effects, effects)
  expect_equal(agreement$compared, 0L)
  expect_true(is.na(agreement$same_verdict))
  expect_true(is.na(agreement$max_limit_diff))
})

test_that("bootstrap settings and curve output describe the intervals computed", {
  fit <- transition_regression(.tr_net(), covariates = "x")
  expect_error(transition_effects(fit, iter = 1), "at least 2")
  expect_error(transition_effects(fit, iter = 2.5), "integer")
  p <- c(0.01, 0.02, 0.03)
  expect_equal(.tr_storey(p), stats::p.adjust(p, "BH"))
  curve <- transition_curve(fit, "x", at = c(0, 0.5, 1), level = 0.8, iter = 2)
  expect_output(print(summary(curve)), "80% interval")
  expect_true(all(is.na(summary(subset(curve, value <= 0.5))$lower)))
})
