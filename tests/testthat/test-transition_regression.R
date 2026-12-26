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
  # a star marks exactly the intervals that exclude zero, and the fill names the two values
  expect_identical(bars$data$star == "*", bars$data$excludes_zero %in% TRUE)
  expect_identical(levels(bars$data$direction),
                   sprintf("higher at %s", c(bars$data$comparison[1], bars$data$reference[1])))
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

test_that("as.data.frame() of an effects table is plain, complete and says the direction", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(13)
  both <- transition_effects(fit, iter = 4, sort = FALSE)
  d <- as.data.frame(both)
  expect_identical(class(d), "data.frame")
  expect_identical(nrow(d), nrow(both))
  expect_identical(names(d)[match("excludes_zero", names(d)) + 1L], "direction")
  expect_identical(setdiff(names(d), names(both)), "direction")
  expect_null(attr(d, "contrasts"))
  # invariant: the direction agrees with the interval it is read from
  expect_true(all(d$lower[d$direction == "rises"] > 0))
  expect_true(all(d$upper[d$direction == "falls"] < 0))
  expect_true(all(d$lower[d$direction == "unclear"] <= 0 & d$upper[d$direction == "unclear"] >= 0))
  # invariant: one covariate's table is that covariate's part of the whole table
  d_x <- as.data.frame(both, term = "x")
  expect_equal(d_x, d[d$term == "x", ], ignore_attr = TRUE)
  expect_error(as.data.frame(both, term = "nope"), class = "nestimate_bad_input")
})

test_that("the direction of an effect is read from its interval", {
  d <- data.frame(excludes_zero = c(TRUE, TRUE, FALSE, NA), lower = c(0.1, -0.3, -0.1, NA),
                  upper = c(0.2, -0.1, 0.1, NA))
  expect_identical(.tr_direction(d), c("rises", "falls", "unclear", "unavailable"))
})

test_that("change network labels are signed differences or reference-first probabilities", {
  e <- data.frame(prob_reference = c(0.24, 0.21), prob_comparison = c(0.12, 0.29), difference = c(-0.12, 0.08))
  expect_identical(.tr_change_labels(e, "difference"), c("-0.12", "+0.08"))
  expect_identical(.tr_change_labels(e, "probabilities"), c("0.24 \u2192 0.12", "0.21 \u2192 0.29"))
  # invariant: the sign of the label is the sign of the difference
  expect_identical(substr(.tr_change_labels(e, "difference"), 1, 1), ifelse(e$difference < 0, "-", "+"))
})

test_that("the change network draws with either label, with and without its key", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("cograph")
  fit <- transition_regression(.tr_net(), covariates = "grp")
  set.seed(5)
  e <- transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- plot(e, width = "probability")
  # the labels and the key change what is drawn, never which edges are returned
  expect_equal(plot(e, width = "probability", label_with = "probabilities"), drawn)
  expect_equal(plot(e, width = "probability", key = FALSE), drawn)
  expect_equal(plot(e, width = "probability", label_top = 1), drawn)
  expect_error(plot(e, key = "yes"), class = "nestimate_bad_input")
  expect_error(plot(e, label_with = "arrows"))
})

test_that("the dumbbell draws the supported transitions from reference to comparison", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(13)
  both <- transition_effects(fit, iter = 30, sort = FALSE)
  d <- as.data.frame(both)
  skip_if(!any(d$direction != "unclear"), "no interval excludes zero in the toy data")
  g <- plot(both, type = "dumbbell")
  expect_true(inherits(g, "ggplot"))
  # invariant: only transitions whose interval excludes zero, at their two probabilities
  expect_true(all(g$data$direction %in% c("rises", "falls")))
  expect_identical(nrow(g$data), sum(d$direction != "unclear"))
  drawn <- merge(g$data[c("term", "from", "to", "prob_reference", "prob_comparison")], d,
                 by = c("term", "from", "to"), suffixes = c("_drawn", ""))
  expect_equal(drawn$prob_reference_drawn, drawn$prob_reference)
  expect_equal(drawn$prob_comparison_drawn, drawn$prob_comparison)
  # the caption names the two values when every contrast drawn compares the same two
  one <- plot(both, type = "dumbbell", term = "x")
  expect_true(grepl(sprintf("Open circle: %s. Filled circle: %s.", one$data$reference[1],
                            one$data$comparison[1]), one$labels$caption, fixed = TRUE))
  # every row carries its signed difference with its interval, at the end of the row further right
  expect_identical(one$data$label, sprintf("%+.2f [%.2f, %.2f]", one$data$difference, one$data$lower,
                                           one$data$upper))
  expect_true(grepl("with its 95% interval", one$labels$caption, fixed = TRUE))
  # the title gives the values compared beside their labels, and probabilities are read from zero
  expect_true(grepl("(p25)", one$labels$title, fixed = TRUE) && grepl("(p75)", one$labels$title, fixed = TRUE))
  expect_identical(ggplot2::layer_scales(one)$x$limits[1], 0)
  expect_equal(one$data$label_at, pmax(one$data$prob_reference, one$data$prob_comparison))
  expect_true(all((g$data$prob_comparison > g$data$prob_reference) == (g$data$direction == "rises")))
  one <- plot(both, type = "dumbbell", term = "x")
  expect_identical(unique(one$data$term), "x")
  expect_no_warning(ggplot2::ggplot_build(g))
})

test_that("the dumbbell says so when no interval excludes zero", {
  fit <- transition_regression(.tr_net(), covariates = "x")
  set.seed(13)
  e <- transition_effects(fit, iter = 4)
  e$excludes_zero <- FALSE
  expect_error(plot(e, type = "dumbbell"), class = "nestimate_bad_input")
})

test_that("type = \"terms\" compares the covariates on the same transitions", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(13)
  both <- transition_effects(fit, iter = 4, sort = FALSE)
  g <- plot(both, type = "terms", top_n = 3)
  expect_true(inherits(g, "ggplot"))
  expect_identical(nlevels(droplevels(g$data$edge)), 3L)
  # invariant: every drawn transition appears once per covariate
  expect_true(all(table(g$data$edge, g$data$contrast)[levels(droplevels(g$data$edge)), ] == 1L))
  expect_no_warning(ggplot2::ggplot_build(g))
  expect_error(plot(both, type = "terms", term = "x"), class = "nestimate_bad_input")
})

test_that("curves draw as lines beyond six, as panels and as compositions", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(4)
  cv <- transition_curve(fit, term = "x", at = c(0, 0.5, 1), iter = 4)
  n_edges <- nrow(summary(cv))
  lines <- plot(cv, top_n = n_edges)
  # more lines than ggplot's six default shapes: no shape may be dropped
  expect_no_warning(built <- ggplot2::ggplot_build(lines))
  expect_false(anyNA(built$data[[3]]$shape))
  panels <- plot(cv, type = "panels", top_n = 3)
  expect_true(inherits(panels, "ggplot"))
  expect_identical(nlevels(panels$data$edge), 3L)
  expect_true(all(panels$data$direction %in% c("rises", "falls", "unclear")))
  expect_no_warning(ggplot2::ggplot_build(panels))
  comp <- plot(cv, type = "composition", from = "A")
  expect_true(inherits(comp, "ggplot"))
  # invariant: the shares of one origin state at one value sum to one
  totals <- stats::aggregate(probability ~ from + value, data = comp$data, FUN = sum)
  expect_equal(totals$probability, rep(1, nrow(totals)), tolerance = 1e-6)
  expect_true(inherits(plot(cv, type = "composition"), "ggplot"))
  expect_error(plot(cv, type = "composition", from = "nope"), class = "nestimate_bad_input")
  expect_error(plot(cv, type = "composition", from = 1), class = "nestimate_bad_input")
})

test_that("up to four networks share one row", {
  expect_identical(.tr_grid(1L), c(1, 1))
  expect_identical(.tr_grid(3L), c(1, 3))
  expect_identical(.tr_grid(4L), c(1, 4))
  expect_identical(.tr_grid(5L), c(2, 3))
  # invariant: the grid always holds every network
  sizes <- seq_len(12)
  expect_true(all(vapply(sizes, function(n) prod(.tr_grid(n)) >= n, logical(1))))
})


test_that("the support table says what each origin state's intervals rest on", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  set.seed(13)
  both <- transition_effects(fit, iter = 12, sort = FALSE)
  support <- as.data.frame(both, what = "support")
  expect_s3_class(support, "data.frame")
  expect_identical(names(support), c("from", "transitions", "actors", "estimator", "converged",
                                     "nonconverged_refits", "tested", "min_resamples"))
  expect_identical(support$from, attr(both, "states"))
  # invariants: no more usable draws than draws, no more failures than draws, and the
  # fewest usable draws of a state is the smallest `resamples` among its transitions
  d <- as.data.frame(both)
  expect_true(all(support$min_resamples <= 12L, na.rm = TRUE))
  expect_true(all(support$nonconverged_refits >= 0L & support$nonconverged_refits <= 12L))
  expect_true(all(support$actors >= 1L & support$actors <= length(unique(fit$transitions[[fit$actor]]))))
  fewest <- tapply(d$resamples, factor(d$from, levels = support$from), min)
  expect_equal(unname(as.integer(fewest)), support$min_resamples)
  expect_identical(sum(support$tested) * length(unique(paste(d$term, d$comparison))), nrow(d))
  expect_error(transition_effects(fit, iter = 4, min_resamples = 5), class = "nestimate_bad_input")
  expect_error(transition_effects(fit, iter = 4, min_resamples = 0), class = "nestimate_bad_input")
  expect_error(as.data.frame(subset(both, term == "x"), what = "support"), class = "nestimate_bad_input")
})

test_that("rows of non-converged refits are left out of a draw, and thin intervals are withheld", {
  m <- matrix(0.25, 2, 2, dimnames = list(c("A", "B"), c("A", "B")))
  blanked <- Nestimate:::.tr_blank_rows(m, c(A = FALSE, B = TRUE))
  expect_true(all(is.na(blanked["B", ])))
  expect_identical(blanked["A", ], m["A", ])
  expect_identical(Nestimate:::.tr_blank_rows(m, c(A = FALSE, B = FALSE)), m)
  # three draws, the second unusable for origin B: its transitions rest on two draws
  boot <- array(c(0.1, 0.2, 0.1, 0.2,  0.3, NA, 0.3, NA,  0.2, 0.4, 0.2, 0.4), dim = c(2, 2, 3))
  spec <- list(term = "x", reference = "lo", comparison = "hi")
  point <- list(a = m, b = m + 0.1)
  pooled <- m * 2
  rows <- function(min_resamples) Nestimate:::.tr_contrast_rows(spec, point, boot, boot + 1, 0.95, c("A", "B"),
                                                                pooled, 0.05, 1L, "interval", min_resamples)
  kept <- rows(2)
  expect_identical(kept$resamples, c(3L, 2L, 3L, 2L))
  expect_false(anyNA(kept$lower))
  withheld <- rows(3)
  expect_identical(is.na(withheld$lower), withheld$from == "B")
  expect_identical(is.na(withheld$excludes_zero), withheld$from == "B")
})

test_that("logLik is the unpenalised multinomial log-likelihood under every estimator", {
  net <- .tr_net()
  ml <- transition_regression(net, covariates = c("grp", "x"), estimator = "multinom")
  fit_table <- summary(ml)
  ll <- logLik(ml)
  expect_s3_class(ll, "logLik")
  # maximum likelihood: nnet's deviance is -2 log-likelihood
  expect_equal(as.numeric(ll), -sum(fit_table$deviance) / 2, tolerance = 1e-8)
  expect_identical(attr(ll, "df"), sum(fit_table$parameters))
  expect_identical(attr(ll, "nobs"), nrow(ml$transitions))
  expect_identical(nobs(ml), nrow(ml$transitions))
  expect_equal(AIC(ml), sum(fit_table$deviance) + 2 * sum(fit_table$parameters), tolerance = 1e-8)
  expect_equal(BIC(ml), sum(fit_table$deviance) + log(nobs(ml)) * sum(fit_table$parameters), tolerance = 1e-8)
  # invariant: adding covariates cannot lower a maximised likelihood
  null <- transition_regression(net, estimator = "multinom")
  expect_gte(as.numeric(ll), as.numeric(logLik(null)) - 1e-6)
  # penalised: nnet's deviance carries the penalty, 2 * decay * sum(beta^2); logLik does not
  pen <- transition_regression(net, covariates = c("grp", "x"), estimator = "penalized")
  expect_warning(ll_pen <- logLik(pen), class = "nestimate_penalized_df")
  # the penalty is on the coefficients of the covariates standardized within each row
  b <- coef(pen)
  x_by_row <- split(pen$transitions$x, pen$transitions$from)
  slope_x <- stats::setNames(ifelse(b$term == "x", b$estimate, 0), paste(b$from, b$to))
  slope_x <- tapply(slope_x, names(slope_x), sum)[paste(b$from, b$to)]
  at_mean <- vapply(x_by_row, mean, numeric(1))[b$from]
  per_sd <- vapply(x_by_row, stats::sd, numeric(1))[b$from]
  standardized <- ifelse(b$term == "x", b$estimate * per_sd,
                         ifelse(b$term == "(Intercept)", b$estimate + slope_x * at_mean, b$estimate))
  penalty <- 2 * Nestimate:::.tr_penalty_decay * sum(standardized^2)
  expect_equal(-2 * as.numeric(ll_pen) + penalty, sum(summary(pen)$deviance), tolerance = 1e-6)
  expect_lte(as.numeric(ll_pen), as.numeric(ll) + 1e-6)
})

test_that("coef() is one tidy row per coefficient", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"), estimator = "multinom")
  cf <- coef(fit)
  expect_identical(names(cf), c("from", "to", "baseline", "term", "estimate"))
  expect_identical(nrow(cf), sum(summary(fit)$parameters))
  expect_false(anyNA(cf$estimate))
  expect_false(any(cf$to == cf$baseline))
  expect_false(anyDuplicated(cf[c("from", "to", "term")]) > 0L)
  expect_error(Nestimate:::coef.net_transition_regression(list()), class = "nestimate_bad_input")
})

test_that("transition_cv scores models on actors left out of the fit", {
  net <- .tr_net()
  plain <- transition_regression(net, estimator = "multinom")
  rich <- transition_regression(net, covariates = c("grp", "x"), estimator = "multinom")
  tr <- plain$transitions
  actor <- as.character(tr[[plain$actor]])
  n_actors <- length(unique(actor))
  # leave one actor out: the split is fixed whatever the seed, so the log loss of the model
  # without covariates is a hand value, the proportion among the other actors' departures
  set.seed(3)
  loo <- transition_cv(plain, rich, folds = n_actors, iter = 50)
  expect_identical(names(loo), c("model", "parameters", "transitions", "actors", "log_loss", "floored",
                                 "difference", "lower", "upper", "excludes_zero"))
  expect_identical(loo$model, c("plain", "rich"))
  pair <- paste(tr$from, tr$to)
  all_pair <- table(pair)
  all_from <- table(as.character(tr$from))
  own_pair <- table(paste(actor, pair))
  own_from <- table(paste(actor, tr$from))
  numerator <- as.vector(all_pair[pair]) - as.vector(own_pair[paste(actor, pair)])
  denominator <- as.vector(all_from[as.character(tr$from)]) - as.vector(own_from[paste(actor, tr$from)])
  by_hand <- ifelse(denominator > 0, numerator / denominator, 0)
  expect_equal(loo$log_loss[1], mean(-log(pmax(by_hand, 1e-6))), tolerance = 1e-6)
  expect_identical(loo$floored[1], sum(by_hand < 1e-6))
  expect_identical(loo$transitions, rep(nrow(tr), 2L))
  expect_identical(loo$actors, rep(n_actors, 2L))
  # the reference has no interval; the difference is the gap between the two log losses
  expect_true(is.na(loo$lower[1]) && is.na(loo$excludes_zero[1]))
  expect_equal(loo$difference, loo$log_loss - loo$log_loss[1])
  expect_lte(loo$lower[2], loo$upper[2])
  # invariant: a model compared with itself differs by nothing in every resample
  set.seed(3)
  same <- transition_cv(a = plain, b = plain, folds = 3, iter = 50)
  expect_identical(same$model, c("a", "b"))
  expect_equal(same$difference, c(0, 0))
  expect_equal(c(same$lower[2], same$upper[2]), c(0, 0))
  expect_false(same$excludes_zero[2])
  expect_error(transition_cv(plain), class = "nestimate_bad_input")
  expect_error(transition_cv(plain, list()), class = "nestimate_bad_input")
  other <- transition_regression(build_ftna(.tr_toy()[-seq_len(40), ], action = "state", actor = "id",
                                            order = "step"))
  expect_error(transition_cv(plain, other), class = "nestimate_bad_input")
  expect_error(transition_cv(plain, rich, folds = 1))
})

test_that("simulate() draws chained sequences from the fitted probabilities", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"), estimator = "multinom")
  tr <- fit$transitions
  set.seed(99)
  before <- stats::runif(1)
  set.seed(99)
  drawn <- simulate(fit, nsim = 3, seed = 5)
  # the session's random state is restored: the next draw is the one it would have been
  expect_identical(stats::runif(1), before)
  expect_identical(names(drawn), c("sim", "sequence", "position", "from", "to", "grp", "x"))
  expect_identical(nrow(drawn), 3L * nrow(tr))
  expect_identical(drawn, simulate(fit, nsim = 3, seed = 5))
  one <- drawn[drawn$sim == 1L, ]
  # every sequence starts where the observed one started and each state is the next origin
  sorted <- tr[order(tr$sequence, tr$position), ]
  expect_identical(as.character(one$from[!duplicated(one$sequence)]),
                   as.character(sorted$from[!duplicated(sorted$sequence)]))
  inside <- one$sequence[-1L] == one$sequence[-nrow(one)]
  expect_identical(as.character(one$to[-nrow(one)][inside]), as.character(one$from[-1L][inside]))
  # calibration: without covariates the simulated proportions approach the TNA weights
  plain <- transition_regression(.tr_net(), estimator = "multinom")
  many <- simulate(plain, nsim = 300, seed = 1)
  simulated <- prop.table(table(many$from, many$to), 1)
  fitted <- unclass(predicted_network(plain)$weights)
  expect_lt(max(abs(simulated[rownames(fitted), colnames(fitted)] - fitted)), 0.02)
  expect_error(simulate(fit, nsim = 0))
  expect_error(Nestimate:::simulate.net_transition_regression(list()), class = "nestimate_bad_input")
})

test_that("mixed = TRUE fits random intercepts and is read by transition_effects", {
  testthat::skip_if_not_installed("glmmTMB", "1.1.9")
  testthat::skip_on_cran()
  net <- .tr_net()
  fit <- transition_regression(net, covariates = c("grp", "x"), actor = "student", mixed = TRUE)
  expect_s3_class(fit, "net_transition_mixed")
  expect_output(print(fit), "Mixed transition regression")
  fit_table <- summary(fit)
  expect_identical(names(fit_table), c("from", "transitions", "units", "converged", "warnings", "sd_actor",
                                       "sd_unit", "share_actor", "share_unit"))
  expect_identical(sum(fit_table$transitions), nrow(fit$transitions))
  # every origin state of the toy data has several next states, so every one is fitted
  expect_true(all(is.finite(fit_table$sd_actor) & is.finite(fit_table$sd_unit)))
  expect_true(all(fit_table$sd_actor >= 0 & fit_table$sd_unit >= 0))
  expect_true(all(fit_table$share_actor + fit_table$share_unit < 1))
  # the sequence is the default unit
  expect_equal(summary(update(fit, unit = "sequence")), fit_table)
  set.seed(4)
  effects <- transition_effects(fit, iter = 300, sort = FALSE, min_probability = 0)
  expect_s3_class(effects, "net_transition_effects")
  d <- as.data.frame(effects)
  expect_true(all(c("prob_reference", "prob_comparison", "difference", "lower", "upper", "direction",
                    "resamples") %in% names(d)))
  expect_true(all(d$resamples == 300L))
  expect_true(all(d$lower <= d$upper))
  # invariant: the standardised probabilities of an origin state sum to one at either value
  x_rows <- d[d$term == "x", ]
  expect_equal(as.vector(tapply(x_rows$prob_reference, x_rows$from, sum)), rep(1, length(unique(x_rows$from))),
               tolerance = 1e-8)
  expect_equal(as.vector(tapply(x_rows$prob_comparison, x_rows$from, sum)), rep(1, length(unique(x_rows$from))),
               tolerance = 1e-8)
  # invariant: swapping the two values changes the sign of every difference
  set.seed(4)
  forward <- transition_effects(fit, term = "x", values = c(0.2, 0.8), iter = 50, sort = FALSE)
  set.seed(4)
  backward <- transition_effects(fit, term = "x", values = c(0.8, 0.2), iter = 50, sort = FALSE)
  expect_equal(forward$difference, -backward$difference)
  # calibration: the toy data have no actor effect, so the mixed contrasts stay near the
  # contrasts of the regression without random effects
  pooled <- transition_regression(net, covariates = c("grp", "x"), estimator = "multinom")
  set.seed(4)
  reference <- as.data.frame(transition_effects(pooled, term = "x", values = c(0.2, 0.8), iter = 4, sort = FALSE))
  both <- merge(as.data.frame(forward), reference, by = c("from", "to"), suffixes = c("_mixed", "_pooled"))
  expect_gt(nrow(both), 0L)
  expect_lt(max(abs(both$difference_mixed - both$difference_pooled)), 0.1)
  expect_true(inherits(plot(effects, type = "bars", term = "x"), "ggplot"))
  mixed <- function(...) transition_regression(net, ..., mixed = TRUE)
  expect_error(mixed(covariates = "position", actor = "student"), class = "nestimate_bad_input")
  expect_error(mixed(covariates = "x", actor = "nobody"), class = "nestimate_bad_input")
  expect_error(mixed(covariates = "x"), class = "nestimate_bad_input")
  expect_error(mixed(actor = "student"), class = "nestimate_bad_input")
  expect_error(transition_effects(fit, term = "nope"), class = "nestimate_bad_input")
  # a mixed fit has no multinomial log-likelihood
  expect_error(logLik(fit), class = "nestimate_bad_input")
  expect_identical(nobs(fit), nrow(fit$transitions))
})

test_that("the readers of a transition regression read a mixed fit", {
  testthat::skip_if_not_installed("glmmTMB", "1.1.9")
  testthat::skip_on_cran()
  net <- .tr_net()
  fit <- transition_regression(net, covariates = c("grp", "x"), actor = "student", mixed = TRUE)
  # the predicted network is the point estimate of transition_effects(), typical actor
  set.seed(4)
  effects <- as.data.frame(transition_effects(fit, term = "grp", iter = 20, sort = FALSE, min_probability = 0))
  at_b <- unclass(predicted_network(fit, term = "grp", value = "b")$weights)
  expect_equal(effects$prob_comparison, at_b[cbind(effects$from, effects$to)], tolerance = 1e-12)
  expect_equal(unname(rowSums(predicted_network(fit)$weights)), rep(1, 3), tolerance = 1e-12)
  both <- predicted_network(fit, term = "grp")
  expect_true(inherits(both, "netobject_group"))
  expect_identical(names(both), c("grp = a", "grp = b"))
  # coef() holds every fixed effect once, and the probabilities follow from it by hand
  one <- transition_regression(net, covariates = "grp", actor = "student", mixed = TRUE)
  cf <- coef(one)
  expect_identical(names(cf), c("from", "to", "baseline", "term", "estimate"))
  expect_identical(nrow(cf), sum(vapply(one$fits, function(f) length(f$beta), integer(1))))
  a <- cf[cf$from == "A", ]
  eta <- c(0, sum(a$estimate[a$to == "C"]))
  by_hand <- exp(eta) / sum(exp(eta))
  expect_equal(unname(unclass(predicted_network(one, term = "grp", value = "b")$weights)["A", c("B", "C")]),
               by_hand, tolerance = 1e-12)
  # curves: one estimate per transition and value, intervals from the draws around it
  set.seed(1)
  curve <- transition_curve(fit, term = "x", at = c(0, 0.5, 1), iter = 40)
  expect_s3_class(curve, "net_transition_curve")
  expect_true(all(curve$lower <= curve$probability + 1e-12 & curve$probability <= curve$upper + 1e-12))
  at_zero <- unclass(predicted_network(fit, term = "x", value = 0)$weights)
  zero <- curve[curve$value == 0, ]
  expect_equal(zero$probability, at_zero[cbind(zero$from, zero$to)], tolerance = 1e-12)
  expect_error(transition_curve(fit, term = "grp"), class = "nestimate_bad_input")
  # averaging over random effects of size zero gives the typical-actor probabilities
  f <- fit$fits[["B"]]
  f$sd[] <- 0
  d <- fit$transitions[fit$transitions$from == "B", ]
  states <- levels(d$from)
  typical <- Nestimate:::.tm_probabilities(f, matrix(f$beta, 1L, dimnames = list(NULL, names(f$beta))),
                                           d[1, ], states)
  new_actor <- Nestimate:::.tm_predict_new(f, d[1, ], states, matrix(stats::rnorm(30), 10))
  expect_equal(as.vector(new_actor), as.vector(typical), tolerance = 1e-12)
  # averaging over a positive spread pulls the probabilities towards each other
  f$sd[] <- c(2, NA)
  spread <- Nestimate:::.tm_predict_new(f, d[1, ], states, matrix(stats::rnorm(3000), 1000))
  expect_lt(max(spread[spread > 0]) - min(spread[spread > 0]), max(typical[typical > 0]) - min(typical[typical > 0]))
  # held-out actors: a mixed fit is compared with a fit without random effects
  plain <- transition_regression(net, covariates = c("grp", "x"), actor = "student")
  set.seed(2)
  cv <- transition_cv(plain, fit, folds = 4, iter = 100)
  expect_identical(cv$parameters[2], sum(vapply(fit$fits, function(f) length(f$beta) + sum(!is.na(f$sd)), integer(1))))
  expect_true(all(is.finite(cv$log_loss)))
  expect_identical(cv$floored, c(0L, 0L))
  # simulation: new random intercepts per copy, the sequences keep their actors and covariates
  drawn <- simulate(fit, nsim = 2, seed = 3)
  expect_identical(simulate(fit, nsim = 2, seed = 3), drawn)
  expect_identical(names(drawn), c("sim", "sequence", "position", "student", "from", "to", "grp", "x"))
  expect_identical(sum(drawn$sim == 1L), nrow(fit$transitions))
  expect_false(identical(drawn$to[drawn$sim == 1L], drawn$to[drawn$sim == 2L]))
  many <- simulate(fit, nsim = 30, seed = 5)
  simulated <- prop.table(table(many$from, many$to), 1)
  expect_lt(max(abs(simulated[rownames(at_zero), colnames(at_zero)] -
                      unclass(predicted_network(fit)$weights))), 0.06)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  if (requireNamespace("cograph", quietly = TRUE)) expect_invisible(plot(fit, term = "grp"))
})

test_that("the mixed readers hold up on split covariates, unusual names and unseen values", {
  testthat::skip_if_not_installed("glmmTMB", "1.1.9")
  testthat::skip_on_cran()
  tr <- transition_data(.tr_net())
  base <- transition_regression(tr, covariates = c("grp", "x"), actor = "student", mixed = TRUE)
  # coefficients do not depend on the session's contrasts, nor on a name that starts like
  # the internal next-state columns
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  summed <- transition_regression(tr, covariates = c("grp", "x"), actor = "student", mixed = TRUE)
  options(old)
  expect_equal(coef(summed), coef(base))
  expect_false(anyNA(coef(base)$estimate))
  renamed <- tr
  renamed$.next <- renamed$x
  renamed$`grp label` <- renamed$grp
  odd <- transition_regression(renamed, covariates = c("grp label", ".next"), actor = "student", mixed = TRUE)
  expect_equal(coef(odd)$estimate, coef(base)$estimate, tolerance = 1e-6)
  expect_identical(unique(coef(odd)$term), c("(Intercept)", "grp labelb", ".next"))
  expect_identical(names(simulate(odd, seed = 1))[7:8], c("grp label", ".next"))
  # factor sequence ids, and two equal models differ by exactly zero
  as_factor <- tr
  as_factor$sequence <- factor(as_factor$sequence)
  by_factor <- transition_regression(as_factor, covariates = "grp", actor = "student", mixed = TRUE)
  set.seed(3)
  same <- transition_cv(by_factor, by_factor, folds = 2, iter = 50)
  expect_identical(same$difference, c(0, 0))
  expect_false(same$excludes_zero[2])
  # a group no training actor belongs to is predicted nothing, not the other group's model
  fold <- ifelse(tr$grp == "a", 1L, 2L)
  set.seed(3)
  held <- Nestimate:::.tm_cv_log_probability(base, fold, 2L, matrix(stats::rnorm(3000), 1000))
  expect_true(all(held == 0))
  # a slope the training actors cannot separate from another is set to zero, with a warning
  aliased <- tr
  aliased$x2 <- ifelse(as.integer(aliased$student) <= 10L, aliased$x, aliased$x^2 + 0.3)
  both <- transition_regression(aliased, covariates = c("x", "x2"), actor = "student", mixed = TRUE)
  # glmmTMB reports the columns it drops, and the refit with a dropped column is not converged
  expect_warning(expect_warning(suppressMessages(
    left <- Nestimate:::.tm_cv_log_probability(both, ifelse(as.integer(aliased$student) <= 10L, 2L, 1L), 2L,
                                               matrix(stats::rnorm(3000), 1000))),
    class = "nestimate_no_converge"), class = "nestimate_rank_deficient")
  expect_true(all(left > 0))
  # a table without positions cannot be simulated in order
  unordered <- tr
  unordered$position <- NULL
  no_position <- transition_regression(unordered, covariates = "grp", actor = "student", mixed = TRUE)
  expect_error(simulate(no_position), class = "nestimate_bad_input")
})

test_that("a mixed fit with within_between is cross-validated and simulated per origin state", {
  testthat::skip_if_not_installed("glmmTMB", "1.1.9")
  testthat::skip_on_cran()
  d <- .tr_toy()
  d$z <- d$x + 0.5 * (d$grp == "b") + stats::runif(nrow(d), 0, 0.1)
  fit <- transition_regression(.tr_net(d), covariates = "z", actor = "student",
                               within_between = "z", mixed = TRUE)
  set.seed(5)
  expect_true(all(is.finite(transition_cv(fit, fit, folds = 2, iter = 50)$log_loss)))
  # simulated from origin A, a row uses the actor's mean of z over its departures from A,
  # whichever state the observed sequence was in
  trans <- fit$transitions
  trans <- trans[order(trans$sequence, trans$position), ]
  f <- fit$fits[["A"]]
  f$sd[] <- 0
  ids <- match(as.character(trans$student), unique(as.character(trans$student)))
  cumulative <- Nestimate:::.tm_cumulative(f, trans, "A", levels(trans$from), ids, ids, fit,
                                            Nestimate:::.tm_split_means(fit))
  from_a <- trans[trans$from == "A", ]
  mean_a <- tapply(from_a$z, as.character(from_a$student), mean)
  row <- which(trans$from != "A")[1]
  by_hand <- trans[row, ]
  by_hand$z_between <- unname(mean_a[as.character(by_hand$student)])
  by_hand$z_within <- by_hand$z - by_hand$z_between
  expected <- Nestimate:::.tm_probabilities(f, matrix(f$beta, 1L, dimnames = list(NULL, names(f$beta))),
                                            by_hand, levels(trans$from))
  expect_equal(diff(c(0, cumulative[row, ])), as.vector(expected), tolerance = 1e-10)
  drawn <- simulate(fit, nsim = 2, seed = 1)
  expect_gt(nrow(drawn), 0L)
})

test_that("a mixed fit handles levels an origin state never sees, one unit per actor and one state", {
  testthat::skip_if_not_installed("glmmTMB", "1.1.9")
  testthat::skip_on_cran()
  set.seed(21)
  # three groups; state C is never left by group g3, so g3 has no estimate from C
  one <- function(i) {
    g <- c("g1", "g2", "g3")[(i %% 3L) + 1L]
    s <- character(10)
    s[1] <- "A"
    for (t in 2:10) {   # sequential by construction: each state depends on the previous one
      s[t] <- switch(s[t - 1], A = sample(c("B", "C"), 1), B = sample(c("A", "C"), 1),
                     C = if (g == "g3") "C" else sample(c("A", "B"), 1))
    }
    if (g == "g3") s <- s[seq_len(match("C", s, nomatch = 10L))]
    data.frame(id = i, step = seq_along(s), state = s, grp = g, total = i %% 4, student = (i %% 20L) + 1L)
  }
  d <- do.call(rbind, lapply(seq_len(60), one))
  net <- build_ftna(d, action = "state", actor = "id", order = "step")
  fit <- transition_regression(net, covariates = "grp", actor = "student", mixed = TRUE)
  set.seed(2)
  effects <- as.data.frame(transition_effects(fit, iter = 30, sort = FALSE))
  from_c <- effects[effects$from == "C", ]
  expect_true(all(from_c$direction[from_c$comparison == "g3"] == "unavailable"))
  expect_true(all(is.na(from_c$difference[from_c$comparison == "g3"])))
  expect_false(anyNA(effects$difference[effects$comparison == "g2"]))
  # a covariate whose name starts like the internal next-state column is still a covariate
  named <- transition_regression(net, covariates = "total", actor = "student", mixed = TRUE)
  set.seed(2)
  expect_false(anyNA(transition_effects(named, iter = 20)$lower))
  # one unit per actor: one grouping, so only the actor's intercept is fitted
  single <- transition_regression(net, covariates = "grp", actor = "id", mixed = TRUE)
  expect_true(all(is.na(summary(single)$sd_unit)))
  expect_true(all(is.finite(summary(single)$sd_actor)))
  # a sequence must belong to one unit
  expect_error(transition_regression(net, covariates = "grp", actor = "student", unit = "position", mixed = TRUE),
               class = "nestimate_bad_input")
  # one state only: nothing to fit, and the table is still returned
  alone <- data.frame(sequence = rep(1:6, each = 3), from = "A", to = "A", x = rep(1:6, each = 3),
                      who = rep(1:3, each = 6))
  lonely <- transition_regression(alone, covariates = "x", actor = "who", mixed = TRUE)
  set.seed(2)
  alone_effects <- transition_effects(lonely, iter = 10)
  expect_identical(nrow(alone_effects), 1L)
  expect_equal(alone_effects$difference, 0)
})

test_that("mixed = TRUE asks for glmmTMB when it is missing, and its arguments are checked", {
  net <- .tr_net()
  testthat::local_mocked_bindings(.tr_has_package = function(package, version = "0") FALSE)
  expect_error(transition_regression(net, covariates = "x", actor = "student", mixed = TRUE),
               class = "nestimate_missing_package")
  expect_error(transition_regression(net, covariates = "x", actor = "student", mixed = TRUE), "install.packages")
  expect_error(transition_regression(net, covariates = "x", mixed = "yes"), class = "nestimate_bad_input")
  expect_error(transition_regression(net, covariates = "x", unit = "sequence"), class = "nestimate_bad_input")
})

test_that("adjust takes TRUE, FALSE or a type", {
  fit <- transition_regression(.tr_net(), covariates = c("grp", "x"))
  run <- function(a) {
    set.seed(3)
    transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4, adjust = a)
  }
  expect_identical(names(run(FALSE)), names(run("interval")))
  expect_false(any(c("p", "p_adjusted") %in% names(run(FALSE))))
  expect_identical(run(TRUE), run("storey"))
  expect_true(all(c("p", "p_adjusted") %in% names(run(TRUE))))
  # the default is the interval only
  set.seed(3)
  expect_identical(transition_effects(fit, term = "grp", values = c("a", "b"), iter = 4), run(FALSE))
  expect_error(run("BH"), class = "nestimate_bad_input")
  expect_error(run(NA), class = "nestimate_bad_input")
  expect_error(run(c("storey", "none")), class = "nestimate_bad_input")
  # as when the argument was matched by match.arg(): NULL is the default, a type may be abbreviated
  expect_identical(run(NULL), run(FALSE))
  expect_identical(run("s"), run(TRUE))
})

test_that("within_between splits a covariate into the actor's mean over each origin's departures", {
  # student s1 leaves A at z = 1 (sequence 1) and z = 6 (sequence 2): mean 3.5; leaves B at z = 3
  # student s2 leaves A and B at z = 5
  tr <- data.frame(sequence = c(1, 1, 2, 3, 3), from = c("A", "B", "A", "A", "B"),
                   to = c("B", "A", "B", "B", "A"), student = c("s1", "s1", "s1", "s2", "s2"),
                   z = c(1, 3, 6, 5, 5))
  wb <- Nestimate:::.tr_within_between(tr, c("g", "z"), "z", "student")
  expect_identical(wb$covariates, c("g", "z_between", "z_within"))
  expect_equal(wb$transitions$z_between, c(3.5, 3, 3.5, 5, 5))
  expect_equal(wb$transitions$z_within, c(-2.5, 0, 2.5, 0, 0))
  # invariant: the parts add up to the covariate, and the within part averages 0 per actor and origin
  expect_equal(wb$transitions$z_between + wb$transitions$z_within, tr$z)
  expect_equal(as.vector(tapply(wb$transitions$z_within, paste(tr$student, tr$from), sum)), c(0, 0, 0, 0))
  # with the sequence as the actor, each sequence's own departures
  ws <- Nestimate:::.tr_within_between(tr, "z", "z", "sequence")
  expect_equal(ws$transitions$z_between, c(1, 3, 6, 5, 5))
})

test_that("within_between keeps a between-actor difference out of the within slope", {
  # two actors, z = 0 or 1 within each; each actor goes to C at its own fixed rate
  # (a1 10%, a2 90%) whatever z is, but its number of departures moves with z
  one <- function(sequence, actor, z, to_b, to_c) {
    data.frame(sequence = sequence, from = "A", to = rep(c("B", "C"), c(to_b, to_c)),
               actor = actor, z = z)
  }
  tr <- rbind(one(1, "a1", 0, 81, 9), one(2, "a1", 1, 9, 1),
              one(3, "a2", 0, 1, 9), one(4, "a2", 1, 9, 81))
  fit <- transition_regression(tr, covariates = "z", actor = "actor", within_between = "z")
  slope <- subset(coef(fit), term == "z_within")
  expect_equal(slope$estimate, 0, tolerance = 1e-3)
  # centring over sequences instead would give a within slope of about -3
})

test_that("within_between fits the same model as the two columns built by hand", {
  d <- .tr_toy()
  d$z <- d$x + 0.5 * (d$grp == "b") + 0.1 * d$id
  net <- .tr_net(d)
  fit <- transition_regression(net, covariates = c("grp", "z"), actor = "student",
                               within_between = "z")
  expect_identical(fit$covariates, c("grp", "z_between", "z_within"))
  tr <- transition_data(net)
  tr$zb <- ave(tr$z, as.character(tr$student), as.character(tr$from))
  tr$zw <- tr$z - tr$zb
  by_hand <- transition_regression(tr, covariates = c("grp", "zb", "zw"), actor = "student")
  expect_equal(unname(as.numeric(logLik(fit))), unname(as.numeric(logLik(by_hand))))
  co <- coef(fit); ch <- coef(by_hand)
  expect_equal(co$estimate, ch$estimate)
  # the parts are read by the effect verbs like any covariate
  e <- transition_effects(fit, term = "z_within", iter = 2, min_resamples = 1)
  expect_true(all(as.data.frame(e)$term == "z_within"))
})

test_that("within_between refuses what it cannot split", {
  d <- .tr_toy()
  d$z <- d$x
  net <- .tr_net(d)
  expect_error(transition_regression(net, covariates = "grp", actor = "student",
                                     within_between = "grp"),
               class = "nestimate_bad_input")
  expect_error(transition_regression(net, covariates = "z", actor = "student",
                                     within_between = "x"),
               class = "nestimate_bad_input")
  d$z_within <- 1
  expect_error(transition_regression(.tr_net(d), covariates = "z", actor = "student",
                                     within_between = "z"),
               class = "nestimate_bad_input")
})

test_that("within_between centres only the rows that are fitted", {
  d <- .tr_toy()
  d$z <- d$x
  tr <- transition_data(.tr_net(d))
  tr$sequence <- factor(tr$sequence)
  drop_seq <- levels(tr$sequence)[1]
  tr$z[tr$sequence == drop_seq] <- NA      # one sequence left out: an unused factor level
  expect_message(fit <- transition_regression(tr, covariates = "z", actor = "student",
                                              within_between = "z", drop_missing = TRUE),
                 "Left out")
  kept <- fit$transitions
  expect_false(anyNA(kept$z_between))
  expect_equal(kept$z_between, ave(kept$z, as.character(kept$student), as.character(kept$from)))
})

test_that("within_between reaches the mixed model", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("glmmTMB", "1.1.9")
  d <- .tr_toy()
  d$z <- d$x + 0.5 * (d$grp == "b")
  fit <- transition_regression(.tr_net(d), covariates = "z", actor = "student",
                               within_between = "z", mixed = TRUE)
  expect_true(inherits(fit, "net_transition_mixed"))
  expect_identical(fit$covariates, c("z_between", "z_within"))
})

# the same fit after x is multiplied by u[1] and moved by u[2], compared in x's own units
.tr_expect_units <- function(trans, u, tolerance, ...) {
  fit <- transition_regression(trans, covariates = c("grp", "x"), ...)
  other <- trans
  other$x <- trans$x * u[1] + u[2]
  refit <- transition_regression(other, covariates = c("grp", "x"), ...)
  table <- as.data.frame(coef_table(fit))
  retable <- as.data.frame(coef_table(refit))
  back <- ifelse(retable$term == "x", u[1], 1)
  expect_equal(retable$estimate * back, table$estimate, tolerance = tolerance)
  expect_equal(retable$std_error * back, table$std_error, tolerance = tolerance)
  expect_equal(predicted_network(refit, term = "x", value = 0.5 * u[1] + u[2])$weights,
               predicted_network(fit, term = "x", value = 0.5)$weights, tolerance = tolerance)
}

test_that("the fit does not depend on a covariate's units or origin", {
  trans <- transition_data(.tr_net())
  units <- list(c(0.01, 0), c(100, 0), c(1, 2025))
  invisible(lapply(c("auto", "penalized", "firth"), function(estimator) {
    lapply(units, function(u) .tr_expect_units(trans, u, 1e-4, estimator = estimator))
  }))
})

test_that("a mixed fit does not depend on a covariate's units or origin", {
  testthat::skip_on_cran()
  skip_if_not_installed("glmmTMB")
  trans <- transition_data(.tr_net())
  trans$student <- (trans$sequence + 1L) %/% 2L
  .tr_expect_units(trans, c(0.01, 2025), 1e-3, actor = "student", mixed = TRUE)
})

test_that("standardize = FALSE fits the raw units, and refits follow it", {
  trans <- transition_data(.tr_net())
  raw <- transition_regression(trans, covariates = "x", estimator = "penalized", standardize = FALSE)
  s <- levels(trans$from)[1]
  d <- trans[trans$from == s, ]
  d$to <- droplevels(d$to)
  direct <- nnet::multinom(to ~ x, data = d, decay = 1 / 50, trace = FALSE, maxit = 5000, reltol = 1e-12)
  b <- coef(raw)
  expect_equal(b$estimate[b$from == s & b$term == "x"], unname(rbind(coef(direct))[, "x"]), tolerance = 1e-5)
  # the raw penalty shrinks a covariate in large units less and in small units more
  small <- transform(trans, x = x / 100)
  shrunk <- transition_regression(small, covariates = "x", estimator = "penalized", standardize = FALSE)
  expect_lt(max(abs(coef(shrunk)$estimate[coef(shrunk)$term == "x"] / 100)), max(abs(b$estimate[b$term == "x"])))
  expect_false(update(raw, covariates = "grp")$standardize)
  expect_error(transition_regression(trans, covariates = "x", standardize = NA), class = "nestimate_bad_input")
})

test_that("percentile limits leave the stated share in each tail", {
  # B exchangeable values: a further one falls below the value of rank r with probability r / (B + 1)
  B <- 200
  limits <- .tr_quantile(seq_len(B), c(0.025, 0.975))
  expect_equal(limits, c(0.025, 0.975) * (B + 1))
  expect_equal(diff(limits) / (B + 1), 0.95)
  expect_identical(.tr_quantile(c(NA, NA), 0.5), NA_real_)
})

test_that("a tna model is read as the network it describes", {
  testthat::skip_if_not_installed("tna")
  prepared <- suppressMessages(tna::prepare_data(group_regulation_long, action = "Action", actor = "Actor", time = "Time"))
  counts <- tna::ftna(prepared)
  relative <- tna::tna(prepared)
  net <- as_netobject(counts)
  fit <- transition_regression(counts, covariates = "Achiever", actor = "Group")
  expect_equal(coef(fit), coef(transition_regression(net, covariates = "Achiever", actor = "Group")))
  expect_equal(coef(transition_regression(relative, covariates = "Achiever")), coef(fit))
  expect_equal(transition_data(counts), transition_data(net))
  # without covariates the predicted network is the network of the model
  expect_equal(predicted_network(transition_regression(relative))$weights, as_netobject(relative)$weights,
               tolerance = 1e-4, ignore_attr = TRUE)
  # the groups of a group model are a covariate
  grouped <- tna::group_model(prepared, group = "Achiever")
  expect_equal(coef(transition_regression(grouped, covariates = "Achiever")), coef(fit), tolerance = 1e-5)
  # models that cannot serve: no metadata for `actor`, other weights, no sequences
  expect_error(transition_regression(tna::tna(tna::group_regulation), actor = "Group"), class = "nestimate_actor_missing")
  expect_error(transition_regression(tna::atna(prepared), covariates = "Achiever"), class = "nestimate_not_transition_counts")
  expect_error(transition_regression(tna::tna(relative$weights)), class = "nestimate_tna_unrebuilt")
})

test_that("the mixed fit reads a tna model", {
  testthat::skip_if_not_installed("tna")
  testthat::skip_if_not_installed("glmmTMB")
  d <- subset(group_regulation_long, Group <= 60)
  prepared <- suppressMessages(tna::prepare_data(d, action = "Action", actor = "Actor", time = "Time"))
  counts <- tna::ftna(prepared)
  fit <- \(x) suppressWarnings(transition_regression(x, covariates = "Achiever", actor = "Group", mixed = TRUE))
  expect_equal(coef(fit(counts)), coef(fit(as_netobject(counts))))
})

# ---------------------------------------------------------------------------
# Small tables whose answers are known by hand: twelve departures from A, the share of B
# being 1/4, 1/2 and 3/4 at x = 1, 2, 3, so the slope is log(3)
# ---------------------------------------------------------------------------

hand <- data.frame(sequence = 1:12, position = 1, from = "A", to = strsplit("AAABAABBABBB", "")[[1]],
                   x = rep(1:3, each = 4))
slope <- function(fit) coef(fit)$estimate[2]

test_that("the name of a covariate does not change its coefficient", {
  named <- function(v) transition_regression(stats::setNames(hand, c("sequence", "position", "from", "to", v)), v)
  slopes <- vapply(c("x", "n", ".n", "counts", "X", "a b"), function(v) slope(named(v)), numeric(1))
  expect_equal(unname(slopes), rep(log(3), 6), tolerance = 1e-5)
  expect_identical(coef(named("a b"))$term, c("(Intercept)", "a b"))
  expect_error(transition_regression(hand, "to"), class = "nestimate_bad_input")
  skip_if_not_installed("glmmTMB")
  mixed <- function(v) transition_regression(
    transform(stats::setNames(hand, c("sequence", "position", "from", "to", v)), id = 1:12, check.names = FALSE),
    v, "id", mixed = TRUE)
  expect_equal(slope(mixed("n")), slope(mixed("x")))
  expect_equal(slope(mixed("X")), slope(mixed("x")))
})

test_that("only the coefficients the data determine count, and only they have standard errors", {
  unused <- transition_regression(transform(hand, x = factor(x, levels = 1:4)), "x")
  used <- transition_regression(transform(hand, x = factor(x)), "x")
  expect_equal(AIC(unused), AIC(used))
  expect_equal(coef_table(unused)$std_error, coef_table(used)$std_error)
  one <- transition_regression(hand, "x")
  expect_warning(two <- transition_regression(transform(hand, y = x, z = rep(0:1, 6)), c("x", "y", "z")),
                 class = "nestimate_rank_deficient")
  expect_equal(attr(logLik(two), "df"), 3)
  se <- coef_table(two)
  expect_identical(is.na(se$std_error), se$term != "z")
  expect_equal(attr(logLik(one), "df"), 2)
})

test_that("separated data are penalized under auto, collinear data are not", {
  rare <- data.frame(sequence = 1:9, from = "A", to = c(rep("A", 8), "B"), x = c(rep(0, 8), 1))
  expect_identical(summary(transition_regression(rare, "x"))$estimator[1], "penalized")
  set.seed(1)
  close <- data.frame(sequence = 1:400, from = "A", x = stats::rnorm(400))
  close$y <- close$x + stats::rnorm(400, sd = 0.002)
  close$to <- ifelse(stats::runif(400) < stats::plogis(close$x), "B", "A")
  fit <- .tr_fit_rows(transform(close, from = factor(from), to = factor(to)), c("x", "y"), "multinom")$A
  expect_false(.tr_separated(fit))
})

test_that("a single actor gives no interval and no clustered standard error", {
  fit <- transition_regression(transform(hand, id = 1), "x", "id")
  expect_warning(effects <- transition_effects(fit, iter = 20), class = "nestimate_few_resamples")
  expect_true(all(is.na(effects$lower)) && all(is.na(effects$excludes_zero)))
  expect_equal(effects$difference[effects$to == "B"], 0.5, tolerance = 1e-5)
  expect_true(all(is.na(transition_curve(fit, "x", iter = 5)$lower)))
  expect_warning(table <- coef_table(fit), class = "nestimate_few_actors")
  expect_true(is.na(table$std_error))
})

test_that("a clustered standard error is not reported below the model's own where a cell is empty", {
  # B never follows A at level q
  cell <- data.frame(from = "A", to = c(rep(c("A", "B"), 40), rep("A", 40)), g = rep(c("p", "q"), c(80, 40)),
                     id = rep(1:30, each = 4))
  cell$sequence <- cell$id
  clustered <- coef_table(transition_regression(cell, "g", "id"))
  model <- coef_table(transition_regression(transform(cell, sequence = seq_len(120)), "g"))
  expect_gte(clustered$std_error, model$std_error - 1e-10)
  expect_gt(clustered$p, 1e-3)
})

test_that("transition_cv() chooses the estimator without the left-out actors", {
  # rows 1-4 are the same in both tables and separate perfectly; only rows 5-6 differ
  held <- lapply(c("ABAB", "BAAB"), function(tail) {
    d <- data.frame(sequence = 1:8, from = "A", to = strsplit(paste0("ABAB", tail), "")[[1]], x = 0:1,
                    id = rep(1:2, each = 4))
    .tr_cv_log_probability(transition_regression(d, "x", "id"), d$id, 2)[7:8]
  })
  expect_equal(held[[1]], held[[2]])
  character_level <- transition_regression(transform(hand, x = as.character(x), id = x), "x", "id")
  factor_level <- transition_regression(transform(hand, x = factor(x), id = x), "x", "id")
  set.seed(1)
  cv <- transition_cv(character_level, factor_level, folds = 3, iter = 10)
  expect_identical(cv$floored, c(12L, 12L))
})

test_that("simulate() splits covariates for the simulated state and restarts after a gap", {
  d <- data.frame(sequence = rep(1:12, each = 2), position = 1:2, from = c("A", "A", "A", "B"),
                  to = c("A", "B", "B", "A"), x = rep((1:12)^2, each = 2), id = rep(1:4, each = 6))
  fit <- transition_regression(d, "x", "id", within_between = "x")
  drawn <- simulate(fit, nsim = 20, seed = 1)
  means <- tapply(d$x, list(d$id, d$from), mean)
  expect_equal(drawn$x_between, unname(means[cbind(as.character(drawn$id), as.character(drawn$from))]))
  expect_equal(drawn$x_between + drawn$x_within, d$x[match(drawn$sequence, d$sequence)])
  gap <- data.frame(sequence = rep(1:12, each = 2), position = c(1, 3), from = c("A", "B"), to = c("B", "A"),
                    x = rep(1:3, 8))
  expect_identical(as.character(simulate(transition_regression(gap, "x"), seed = 1)$from), rep(c("A", "B"), 12))
})

test_that("states and actors whose names run together stay apart", {
  d <- rbind(transform(hand, from = "a b", to = ifelse(to == "A", "c", "d")),
             transform(hand, sequence = sequence + 12, from = "a", to = ifelse(to == "A", "b c", "d"), x = 4 - x))
  s <- summary(transition_curve(transition_regression(d, "x"), "x", at = c(1, 3, 3), iter = 5))
  expect_equal(s$change[s$to == "b c"], 0.5, tolerance = 1e-5)
  actors <- transform(hand, id = rep(c("A.B", "A"), each = 6), from = rep(c("C", "B.C"), each = 6))
  split <- transition_regression(actors, "x", "id", within_between = "x")$transitions
  expect_equal(unique(split$x_between), c(4 / 3, 8 / 3))
})

test_that("ratios have their own support and a constant covariate has no interval", {
  rare <- transition_regression(transform(hand, to = c(rep("A", 11), "B")), "x", estimator = "penalized")
  set.seed(4)
  effects <- transition_effects(rare, iter = 20, min_probability = 0, min_resamples = 20)
  b <- effects[effects$to == "B", ]
  expect_false(is.na(b$lower))
  expect_true(is.na(b$ratio_lower))
  constant <- transition_regression(rbind(hand, transform(hand, sequence = sequence + 12, from = "B", x = 2)), "x")
  effects <- suppressWarnings(transition_effects(constant, iter = 20))
  expect_true(all(is.na(effects$lower[effects$from == "B"])))
  expect_false(anyNA(effects$lower[effects$from == "A"]))
})

test_that("logical covariates, one next state and a lone Firth intercept are read", {
  flag <- transition_regression(transform(hand, x = x > 1), "x")
  expect_equal(unname(predicted_network(flag, "x")[["x = TRUE"]]$weights["A", "B"]), 5 / 8, tolerance = 1e-5)
  only <- transition_regression(transform(hand, to = "A"), "x")
  expect_identical(nrow(coef_table(only)), 0L)
  expect_equal(transition_effects(only, iter = 5)$difference, 0)
  expect_equal(unique(transition_curve(only, "x", iter = 5)$probability), 1)
  skip_if_not_installed("brglm2")
  firth <- coef_table(transition_regression(hand, estimator = "firth"), intercept = TRUE)
  expect_equal(firth$std_error, sqrt(1 / 3), tolerance = 1e-5)
})

test_that("years keep their digits and metadata does not vanish silently", {
  expect_identical(.tr_shown_values(c(2024, 2025)), c("2024", "2025"))
  expect_identical(.tr_shown_values(c(0.36428, 50.63)), c("0.364", "50.6"))
  wide <- data.frame(t1 = c("A", "B"), t2 = "A", t3 = "B", progress = c(10, 20))
  expect_warning(out <- transition_data(build_ftna(wide, metadata_cols = "progress")), class = "nestimate_column_clash")
  expect_equal(out$progress, c(0.5, 1, 0.5, 1))
})

test_that("the mixed model reads references, groupings and ids as declared", {
  skip_if_not_installed("glmmTMB")
  d <- transform(hand, id = sequence)
  mixed <- function(d, ...) transition_regression(d, "x", "id", mixed = TRUE, ...)
  declared <- transform(d, x = factor(x, levels = 3:1))
  expect_identical(coef(mixed(declared))$term, coef(transition_regression(declared, "x"))$term)
  both <- rbind(d, transform(d, from = "B", sequence = sequence + 12))
  expect_equal(summary(mixed(both))[1, ], summary(mixed(d))[1, ])
  expect_error(mixed(transform(d, sequence = replace(sequence, 1, NA)), unit = "id"), class = "nestimate_bad_input")
  expect_message(fit <- mixed(transform(d, sequence = factor(sequence), x = replace(x, 1, NA)), drop_missing = TRUE),
                 "Left out 1")
  expect_identical(nobs(fit), 11L)
  flat <- transition_curve(mixed(transform(d, x = 1)), "x", at = 1, iter = 5)
  expect_true(all(is.na(flat$lower)))
})

test_that("a change network keeps both directions of equal changes", {
  skip_on_cran()
  skip_if_not_installed("cograph")
  d <- rbind(hand, transform(hand, sequence = sequence + 12, from = "B"))
  set.seed(1)
  effects <- transition_effects(transition_regression(d, "x"), iter = 5)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  drawn <- suppressWarnings(plot(effects, width = "probability", key = FALSE))
  expect_identical(nrow(drawn), 4L)
})

test_that("transition_scope() reads ISO times and leaves out events without an actor", {
  log <- data.frame(id = c(1, 1, 1, NA), code = c("a", "b", "c", "d"), unit = 1:4,
                    time = c("2024-01-01T12:00:00Z", "2024-01-01T11:00:00Z", "2024-01-01T10:00:00Z",
                             "2024-01-01T13:00:00Z"))
  s <- transition_scope(log, "code", "id", "unit", time = "time")
  expect_setequal(paste(s$from, s$to), c("c b", "b a"))
})

test_that("a saved fit has a summary in a new session", {
  testthat::skip_on_cran()
  net <- build_tna(group_regulation_long, action = "Action", actor = "Actor", time = "Time")
  fit <- transition_regression(net, covariates = "Achiever")
  # the method runs outside the package, in a session where nothing has loaded nnet
  method <- getS3method("summary", "net_transition_regression")
  environment(method) <- globalenv()
  files <- tempfile(c("fit", "script", "result"), fileext = c(".rds", ".R", ".rds"))
  on.exit(unlink(files))
  saveRDS(list(fit = fit, method = method), files[1])
  writeLines(c("a <- commandArgs(TRUE)", "x <- readRDS(a[1])", "stopifnot(!isNamespaceLoaded('nnet'))",
               "saveRDS(x$method(x$fit), a[2])"), files[2])
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(files[c(2, 1, 3)]), stdout = FALSE, stderr = FALSE)
  expect_identical(status, 0L)
  expect_equal(readRDS(files[3]), summary(fit))
})

test_that("the networks of a model fitted on an htna network are htna networks", {
  set.seed(1)
  d <- as.data.frame(matrix(sample(c("ask", "tell", "do"), 40 * 12, TRUE), 40, dimnames = list(NULL, paste0("T", 1:12))))
  net <- build_network(cbind(d, half = rep(c("a", "b"), 20)), method = "relative")
  as_party <- function(n) {
    n$node_groups <- data.frame(node = n$nodes$label, group = ifelse(n$nodes$label == "ask", "Human", "AI"))
    n$actor_levels <- c("Human", "AI")
    class(n) <- c("htna", class(n))
    n
  }
  fit <- transition_regression(as_party(net), "half")
  one <- predicted_network(fit)
  expect_s3_class(one, c("htna", "netobject", "cograph_network"), exact = TRUE)
  expect_identical(one$node_groups$group[match(c("ask", "do", "tell"), one$node_groups$node)], c("Human", "AI", "AI"))
  expect_identical(levels(one$nodes$groups), c("Human", "AI"))
  both <- predicted_network(fit, "half")
  expect_s3_class(both, c("htna_group", "netobject_group"))
  expect_true(all(vapply(both, inherits, logical(1), "htna")))
  # nothing else changes, and another network's model is untouched
  plain <- transition_regression(net, "half")
  expect_null(plain$partition)
  expect_identical(coef(fit), coef(plain))
  expect_identical(one$weights, predicted_network(plain)$weights)
  expect_s3_class(predicted_network(plain), c("netobject", "cograph_network"), exact = TRUE)
})

test_that("the counted patterns are those of the data, first column fastest", {
  cols <- list(to = factor(c("b", "a", "b", "a", "b", "a")), x = c(2, 1, 2, 1, 1, NA))
  # by hand: x = 1 holds (a: rows 2 and 4) then (b: row 5); x = 2 holds (b: rows 1 and 3); row 6 is incomplete
  expect_identical(.tr_pattern_counts(cols), list(rows = c(2L, 5L, 1L), n = c(2L, 1L, 2L)))
  # two numbers written alike are one value, as as.factor() reads them
  expect_identical(.tr_pattern_counts(list(x = c(0.1 + 0.2, 0.3, 0.5)))$n, c(2L, 1L))
  expect_identical(.tr_pattern_counts(list(x = NA_real_)), list(rows = integer(0), n = integer(0)))
  # the order of the rows does not change the counts
  set.seed(4)
  big <- list(to = factor(sample(letters[1:3], 200, TRUE)), g = sample(c("p", "q"), 200, TRUE), x = sample(5, 200, TRUE))
  shuffled <- sample(200)
  expect_identical(.tr_pattern_counts(lapply(big, function(v) v[shuffled]))$n, .tr_pattern_counts(big)$n)
  expect_identical(sum(.tr_pattern_counts(big)$n), 200L)
})

test_that("distinct rows are compared exactly and every row is assigned to one", {
  cols <- list(g = factor(c("p", "q", "p", "q")), x = c(0.3, 0.3, 0.1 + 0.2, 0.3))
  expect_identical(.tr_distinct_rows(cols, 4L), list(rows = c(1L, 2L, 3L), id = c(1L, 2L, 3L, 2L)))
  expect_identical(.tr_distinct_rows(list(), 3L), list(rows = 1L, id = c(1L, 1L, 1L)))
})

test_that("a draw resamples whole units and keeps their rows within each origin state", {
  trans <- data.frame(sequence = rep(1:4, each = 3), from = factor(rep(c("A", "B", "A"), 4)),
                      to = factor(rep(c("B", "A", "A"), 4)))
  units <- .tr_unit_rows(trans, "sequence")
  expect_identical(units$A[[2]], c(4L, 6L))
  expect_identical(units$B[[4]], 11L)
  set.seed(3)
  rows <- .tr_resample_rows(units)
  # two departures from A and one from B for each unit drawn, and the same units in both states
  expect_identical(lengths(rows), c(A = 8L, B = 4L))
  expect_identical(trans$sequence[rows$A][c(TRUE, FALSE)], trans$sequence[rows$B])
  expect_true(all(trans$from[rows$A] == "A") && all(trans$from[rows$B] == "B"))
})

test_that("repeating every sequence leaves the predicted transitions unchanged", {
  d <- .tr_toy()
  fit <- transition_regression(.tr_net(d), covariates = c("grp", "x"))
  twice <- transition_regression(.tr_net(rbind(d, transform(d, id = id + 100))), covariates = c("grp", "x"))
  expect_equal(predicted_network(twice, term = "grp", value = "b")$weights,
               predicted_network(fit, term = "grp", value = "b")$weights, tolerance = 1e-6)
  expect_equal(rowSums(predicted_network(fit, term = "x", value = 0.3)$weights), c(A = 1, B = 1, C = 1), tolerance = 1e-10)
})

test_that("a Firth fit reports minus twice its log-likelihood and does not depend on the row order", {
  d <- .tr_toy()
  fit <- transition_regression(.tr_net(d), covariates = c("grp", "x"), estimator = "firth")
  expect_warning(loglik <- as.numeric(logLik(fit)), class = "nestimate_penalized_df")
  expect_equal(sum(summary(fit)$deviance), -2 * loglik, tolerance = 1e-8)
  # sequences entered in another order give the same coefficients
  renumbered <- transform(d, id = 41 - id)
  expect_equal(coef(transition_regression(.tr_net(renumbered), covariates = c("grp", "x"), estimator = "firth")),
               coef(fit), tolerance = 1e-6)
})
