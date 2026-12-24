# An event log whose sequence lengths (`valid_n`) are set by hand.
.cm_log <- function(lengths, person, period = NULL, group = NULL) {
  n <- length(lengths)
  row <- rep(seq_len(n), lengths)
  out <- data.frame(id = person[row], step = seq_along(row),
                    act = c("a", "b")[1L + seq_along(row) %% 2L])
  if (!is.null(period)) out$week <- period[row]
  if (!is.null(group)) out$arm <- group[row]
  out
}
.cm <- function(d, ...) {
  compare_metrics(d, actor = "id", action = "act", time = "step",
                  indices = "valid_n", ...)
}

test_that("groups: Welch's F, by hand", {
  # lengths 1, 2, 3 against 3, 4, 5: difference 2, both variances 1,
  # t = 2 / sqrt(2 / 3), F = t^2 = 6 on 1 and 4; eta squared = 6 / 10
  d <- .cm_log(c(1, 2, 3, 3, 4, 5), letters[1:6],
               group = rep(c("x", "y"), each = 3))
  res <- .cm(d, group = "arm")
  tests <- summary(res)
  expect_identical(tests$effect, "group")
  expect_equal(c(tests$statistic, tests$df1, tests$df2), c(6, 1, 4))
  expect_equal(tests$eta_squared, 0.6)
  expect_equal(tests$p_value, stats::pf(6, 1, 4, lower.tail = FALSE))
  means <- summary(res, table = "means")
  expect_equal(means$mean, c(2, 4))
  expect_equal(means$ci_upper[1L], 2 + stats::qt(0.975, 2) / sqrt(3))
  pairs <- summary(res, table = "pairs")
  expect_equal(pairs$difference, 2)
  expect_equal(pairs$statistic^2, 6)
})

test_that("periods: the same people are compared with themselves, by hand", {
  # changes 1, 2, 3: t = 2 / (1 / sqrt(3)), F = 12 on 1 and 2
  d <- .cm_log(c(2, 2, 3, 3, 4, 6), rep(letters[1:3], 2),
               period = rep(1:2, each = 3))
  res <- .cm(d, period = "week")
  tests <- summary(res)
  expect_equal(c(tests$statistic, tests$df1, tests$df2, tests$epsilon),
               c(12, 1, 2, 1))
  expect_equal(tests$eta_squared, 12 / 14)
  expect_equal(summary(res, table = "pairs")$statistic^2, 12)
})

test_that("both: the interaction compares the changes, by hand", {
  # changes 1, 2, 3 in x and 3, 4, 5 in y. Interaction: F = 6 on 1 and 4;
  # period: mean change 3, pooled variance 1, F = 9 / (1 / 6) = 54
  d <- .cm_log(c(2, 2, 3, 2, 2, 3, 3, 4, 6, 5, 6, 8), rep(letters[1:6], 2),
               period = rep(1:2, each = 6),
               group = rep(rep(c("x", "y"), each = 3), 2))
  res <- .cm(d, group = "arm", period = "week")
  tests <- summary(res)
  expect_identical(tests$effect, c("group", "period", "group:period"))
  expect_equal(tests$statistic[2:3], c(54, 6))
  expect_equal(tests$df2[2:3], c(4, 4))
  # groups within each period, then periods within each group
  pairs <- summary(res, table = "pairs")
  expect_identical(pairs$within, c("1", "2", "x", "y"))
  expect_identical(pairs$comparison, rep(c("group", "period"), each = 2))
  expect_equal(pairs$difference, c(0, 2, 2, 4))
})

test_that("people missing from a period do not distort the group test", {
  wide <- \(Y, arm) {
    at <- which(!is.na(Y), arr.ind = TRUE)
    .cm_log(Y[at], letters[at[, 1L]], period = at[, 2L], group = arm[at[, 1L]])
  }
  arm <- rep(c("x", "y"), each = 6)
  # the groups change in opposite ways and both average 15; the people seen
  # only in week 1 would pull their group to its value of that week
  Y <- cbind(c(9, 11, 9, 10, 10, 11, 19, 21, 19, 20, 20, 21),
             c(20, 20, NA, NA, NA, NA, 10, 10, NA, NA, NA, NA))
  tests <- summary(.cm(wide(Y, arm), group = "arm", period = "week"))
  # on the two complete people of each group: 14.5, 15.5 against 14.5, 15.5
  expect_equal(tests$statistic[1L], 0)
  expect_equal(tests$df2[1L], 2)
  # everybody enters the within-person tests: 16 values, 12 people, 2 terms
  expect_equal(tests$df2[3L], 2)
})

test_that("epsilon is estimated from fewer people than periods", {
  # contrast cross-products with eigenvalues 3, 3, 0: 36 / (3 * 18) = 2 / 3
  d <- .cm_log(c(3, 2, 1, 1, 3, 2, 2, 1, 3, 3, 3, 3), rep(letters[1:3], 4),
               period = rep(1:4, each = 3))
  tests <- summary(.cm(d, period = "week"))
  expect_equal(c(tests$epsilon, tests$df1, tests$df2), c(2 / 3, 2, 4))
})

test_that("a period without repeated people has no within-person interval", {
  d <- .cm_log(c(2, 3, 4, 6, 2, 20), c("a", "b", "a", "b", "c", "d"),
               period = c(1, 1, 2, 2, 3, 3))
  means <- summary(.cm(d, period = "week"), table = "means")
  expect_true(all(is.na(means$ci_lower)))
  expect_equal(means$mean, c(2.5, 5, 11))
})

test_that("sessions inside a period are averaged, not merged over periods", {
  d <- .cm_log(c(2, 4, 5, 7, 3, 3, 4, 8), rep(c("a", "b"), each = 4),
               period = rep(c(1, 1, 2, 2), 2))
  d$part <- rep(rep(1:2, 4), c(2, 4, 5, 7, 3, 3, 4, 8))
  cells <- .cm(d, period = "week", session = "part")$data
  expect_equal(cells$valid_n, c(3, 3, 6, 6))
})

test_that("odd names and missing values do not change what is compared", {
  # two people whose site and number paste to the same text
  d <- data.frame(site = c("a | b", "a", "c", "d"),
                  person = c("c", "b | c", "e", "f"),
                  arm = c("x", "x", "y", "y"),
                  T1 = "a", T2 = c(NA, "b", "a", "b"))
  res <- compare_metrics(d, actor = c("site", "person"), group = "arm",
                         cols = c("T1", "T2"), indices = "valid_n")
  expect_identical(nrow(res$data), 4L)
  # a covariate named like a metric
  d$valid_n <- c(10, 20, 30, 40)
  res <- compare_metrics(d, group = "arm", cols = c("T1", "T2"),
                         indices = "valid_n")
  expect_equal(res$data$valid_n, c(1, 2, 2, 2))
  expect_error(compare_metrics(d, group = "arm", cols = c("T1", "T2"),
                               indices = "person"), "unknown metric",
               class = "nestimate_bad_input")
  # groups called like the columns of the report
  f <- .cm_log(1:6, letters[1:6], group = rep(c("F", "p"), each = 3))
  report <- summary(.cm(f, group = "arm"), table = "report")
  expect_true(all(c("arm = F", "arm = p", "F", "p") %in% names(report)))
  # one person in a group: a difference without a test
  one <- .cm_log(c(2, 3, 4), letters[1:3], group = c("x", "y", "y"))
  pairs <- summary(.cm(one, group = "arm"), table = "pairs")
  expect_equal(pairs$difference, 1.5)
  expect_true(is.na(pairs$p_value))
})

test_that("a group without values of one metric leaves the others tested", {
  # a, b have one step in each week, so no transition rate
  d <- .cm_log(c(1, 1, 3, 4, 1, 1, 5, 4), rep(letters[1:4], 2),
               period = rep(1:2, each = 4),
               group = rep(c("x", "x", "y", "y"), 2))
  res <- compare_metrics(d, group = "arm", period = "week", actor = "id",
                         action = "act", time = "step",
                         indices = c("valid_n", "transition_rate"))
  tests <- summary(res)
  expect_false(is.na(tests$statistic[tests$metric == "valid_n" &
                                       tests$effect == "period"]))
  expect_true(all(is.na(tests$statistic[tests$metric == "transition_rate"])))
})

test_that("a grouped network is compared by its own groups", {
  phased <- mark_phases(group_regulation_long, actor = "Actor",
                        time = "Time", n = 2)
  net <- build_network(phased, actor = "Actor", action = "Action",
                       time = "Time", group = "phase", method = "relative")
  from_net <- compare_metrics(net, indices = "transition_rate")
  from_log <- compare_metrics(phased, period = "phase", actor = "Actor",
                              action = "Action", time = "Time",
                              indices = "transition_rate")
  expect_identical(from_net$period, "phase")
  expect_null(from_net$group)
  expect_equal(summary(from_net), summary(from_log))
  # people in one group each: compared as groups
  courses <- build_network(group_regulation_long, actor = "Actor",
                           action = "Action", time = "Time",
                           group = "Course", method = "relative")
  by_course <- compare_metrics(courses)
  expect_identical(by_course$group, "Course")
  expect_null(by_course$period)
  expect_equal(unique(summary(by_course)$df1), 2)
})

test_that("a design that cannot be compared is refused", {
  d <- .cm_log(c(2, 2, 3, 3, 4, 6), rep(letters[1:3], 2),
               period = rep(1:2, each = 3))
  expect_error(.cm(d, group = "week"), "same people",
               class = "nestimate_bad_input")
  expect_error(.cm(d), "give `group`, `period` or both",
               class = "nestimate_bad_input")
  expect_error(.cm(d, group = "nope"), "not found",
               class = "nestimate_bad_input")
  expect_error(compare_metrics(d, period = "week", actor = "id",
                               action = "act", time = "step",
                               indices = "wrong"), "unknown metric",
               class = "nestimate_bad_input")
  alone <- .cm_log(c(2, 3, 4, 5), letters[1:4], period = c(1, 1, 2, 2))
  expect_error(.cm(alone, period = "week"), "nobody is in more than one",
               class = "nestimate_bad_input")
})

test_that("a metric that does not vary has no test", {
  d <- .cm_log(rep(3, 6), letters[1:6], group = rep(c("x", "y"), each = 3))
  res <- .cm(d, group = "arm")
  expect_true(is.na(summary(res)$statistic))
  expect_output(print(res), "valid n")
})

test_that("print, report and both plots draw every design", {
  testthat::skip_on_cran()
  phased <- mark_phases(group_regulation_long, actor = "Actor",
                        time = "Time", n = 3)
  res <- compare_metrics(phased, group = "Achiever", period = "phase",
                         actor = "Actor", action = "Action", time = "Time")
  expect_output(print(res), "Achiever x phase")
  report <- summary(res, table = "report")
  expect_identical(nrow(report), nrow(summary(res)))
  for (type in c("box", "anova", "bar")) {
    p <- plot(res, type = type)
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
  }
  expect_identical(plot(res)$labels$y, plot(res, type = "anova")$labels$y)
  # the length is not compared across periods unless it is asked for
  expect_false("valid_n" %in% res$metrics)
})

test_that("a network grouped by a group and a period is compared by both", {
  phased <- mark_phases(group_regulation_long, actor = "Actor",
                        time = "Time", n = 2, burn_in = 3)
  run <- \(...) compare_metrics(..., indices = "transition_rate")
  from_log <- run(phased, group = "Achiever", period = "phase",
                  actor = "Actor", action = "Action", time = "Time")
  # "High-burn-in": the period holds the separator itself
  invisible(lapply(list(c("Achiever", "phase"), c("phase", "Achiever")),
                   \(by) {
    net <- build_network(phased, actor = "Actor", action = "Action",
                         time = "Time", group = by, method = "relative")
    from_net <- run(net)
    expect_identical(c(from_net$group, from_net$period),
                     c("Achiever", "phase"))
    expect_equal(summary(from_net), summary(from_log))
  }))
  # two groups of people: which one is the question is not guessed
  net <- build_network(group_regulation_long, actor = "Actor",
                       action = "Action", time = "Time",
                       group = c("Achiever", "Course"), method = "relative")
  expect_error(run(net), "both groups of people",
               class = "nestimate_bad_input")
  expect_identical(summary(run(net, group = "Course"))$df1, 2)
})

test_that("a group_tna is compared by its groups", {
  skip_if_not_installed("tna")
  arm <- rep(c("a", "b"), length.out = nrow(tna::engagement))
  res <- compare_metrics(tna::group_tna(tna::engagement, group = arm))
  expect_identical(levels(res$data$group), c("a", "b"))
  expect_identical(nrow(res$data), nrow(tna::engagement))
})

test_that("the anova plot brackets the pairs that differ, and only those", {
  testthat::skip_on_cran()
  d <- .cm_log(c(1, 2, 3, 2, 1, 3, 11, 12, 13, 12), letters[1:10],
               group = rep(c("x", "y", "z"), c(3, 3, 4)))
  res <- .cm(d, group = "arm")
  pairs <- summary(res, table = "pairs")
  differ <- pairs[pairs$p_adj < 0.05, ]
  expect_identical(paste(differ$a, differ$b), c("x z", "y z"))
  built <- ggplot2::ggplot_build(plot(res, type = "anova"))$data
  spans <- Filter(\(l) all(c("xend", "yend") %in% names(l)) &&
                    all(l$y == l$yend), built)[[1L]]
  expect_setequal(paste(spans$x, spans$xend), c("1 3", "2 3"))
  # no bracket where nothing differs
  flat <- .cm_log(c(1, 2, 3, 1, 2, 3), letters[1:6],
                  group = rep(c("x", "y"), each = 3))
  layers <- ggplot2::ggplot_build(plot(.cm(flat, group = "arm"),
                                       type = "anova"))$data
  expect_false(any(vapply(layers, \(l) "xend" %in% names(l), logical(1))))
})

test_that("a group without variance keeps Welch's test", {
  # x is always 2; y is 3, 4, 5: t = (4 - 2) / (1 / sqrt(3)), F = 12 on 1 and 2
  two <- .mc_between(c(2, 2, 2, 3, 4, 5), factor(rep(c("x", "y"), each = 3)))
  expect_equal(c(two$f, two$df1, two$df2), c(12, 1, 2))
  # three groups: z is 1, 2, 3 and equals x in mean. Weights 3 and 3:
  # F = (3 * 4 + 0) / 2 / (1 + 2 / 8 * (1 / 2 + 1 / 2)) = 6 / 1.25 on 2 and 8 / 3
  three <- .mc_between(c(2, 2, 2, 3, 4, 5, 1, 2, 3),
                       factor(rep(c("x", "y", "z"), each = 3)))
  expect_equal(c(three$f, three$df1, three$df2), c(6 / 1.25, 2, 8 / 3))
  # two groups without variance: no test
  expect_identical(.mc_between(c(1, 1, 2, 2, 3, 4),
                               factor(rep(c("x", "y", "z"), each = 2))),
                   list())
})

test_that("names of two crossed columns are split only when that is certain", {
  one <- \(label) as.list(.mc_split_groups(data.frame(`g-p` = label,
    check.names = FALSE), c("g", "p"))[c("g", "p")])
  expect_identical(one("High-burn-in"), list(g = "High", p = "burn-in"))
  expect_identical(one("High-2026-03-02"), list(g = "High", p = "2026-03-02"))
  expect_identical(one("burn-in-High"), list(g = "burn-in", p = "High"))
  expect_error(one("A-u-pre"), "cannot be taken apart",
               class = "nestimate_bad_input")
})

test_that("brackets and n follow the groups when one has no values", {
  testthat::skip_on_cran()
  d <- data.frame(arm = rep(c("A", "B", "C"), each = 8), T1 = "a",
                  T2 = c(rep(NA, 8), rep("a", 7), "b", rep("b", 7), "a"))
  res <- compare_metrics(d, group = "arm", cols = c("T1", "T2"),
                         indices = "transition_rate")
  built <- ggplot2::ggplot_build(plot(res))
  expect_identical(as.character(
    built$layout$panel_params[[1L]]$x$get_labels()),
    c("A\nn = 0", "B\nn = 8", "C\nn = 8"))
})

# Two positions per person, so the transition rate is 0 or 1.
.cm_wide <- function(...) {
  d <- data.frame(id = 1:8, arm = rep(c("a", "b"), each = 4), T1 = "a",
                  T2 = c("a", "a", "a", "b", "a", "b", "b", "b"))
  transform(d, ...)
}
.cm2 <- function(d, indices = "transition_rate", group = "arm", ...) {
  compare_metrics(d, actor = "id", group = group, indices = indices,
                  cols = c("T1", "T2"), ...)
}

test_that("a period without any value leaves nobody complete", {
  d <- rbind(.cm_wide(p = 1), .cm_wide(p = 2, T2 = rev(T2)),
             .cm_wide(p = 3, T2 = NA))
  res <- .cm2(d, period = "p")
  tests <- summary(res)
  expect_true(is.na(tests$p_value[tests$effect == "group"]))
  expect_false(is.na(tests$statistic[tests$effect == "group:period"]))
  means <- summary(res, table = "means")
  expect_equal(means$mean, c(0.25, 0.75, 0.75, 0.25))
  expect_true(all(is.na(means$ci_lower)))
})

test_that("only computed metrics are tested, only covariates group", {
  d <- .cm_wide(integrative_potential = 1:8, initial_state = 1:8)
  expect_error(.cm2(d, "integrative_potential"), "unknown metric",
               class = "nestimate_bad_input")
  expect_error(.cm2(d, "initial_state"), class = "nestimate_bad_input")
  expect_false(any(c("integrative_potential", "initial_state") %in%
                     .cm2(d, "all")$metrics))
  expect_error(.cm2(.cm_wide(), group = "valid_n"), "not found",
               class = "nestimate_bad_input")
})

test_that("the tests do not depend on the unit of the metric", {
  set.seed(1)
  y <- stats::rnorm(30)
  id <- rep(1:10, 3)
  period <- factor(rep(1:3, each = 10))
  arm <- factor(rep(rep(c("x", "y"), each = 5), 3))
  expect_equal(.mc_within(y * 1e-12, id, period, arm),
               .mc_within(y, id, period, arm))
  expect_equal(.mc_between(y * 1e-12, arm), .mc_between(y, arm))
  expect_equal(.mc_t(y[1:10] * 1e-12, y[11:20] * 1e-12, TRUE)$p_value,
               stats::t.test(y[1:10], y[11:20], paired = TRUE)$p.value)
})

test_that("cells whose names join to the same text stay apart", {
  d <- .cm_wide(arm = ifelse(arm == "a", "b.c", "c"))
  d <- rbind(transform(d, p = "a"), transform(d, p = "a.b", T2 = NA))
  means <- summary(.cm2(d, "valid_n", period = "p"), table = "means")
  expect_identical(means$n, rep(4L, 4L))
  expect_equal(means$mean, c(2, 1, 2, 1))
})

test_that("a period seen only on rows left out is not in the design", {
  d <- rbind(.cm_wide(p = 1), .cm_wide(p = 2, T2 = c(NA, T2[-1L])),
             data.frame(id = 9, arm = NA, T1 = "a", T2 = "b", p = 3))
  res <- .cm2(d, "valid_n", period = "p")
  expect_identical(names(res$steps), c("1", "2"))
  expect_output(print(res), "2 periods; 8 cases in all of them")
})

test_that("comparisons without pairs or values still print and draw", {
  res <- .cm2(.cm_wide(T2 = ifelse(arm == "a", NA, T2)))
  pairs <- summary(res, table = "pairs")
  expect_identical(nrow(pairs), 0L)
  expect_true(all(c("a", "b", "difference", "p_adj") %in% names(pairs)))
  expect_s3_class(plot(res), "ggplot")
  expect_error(.cm2(.cm_wide(T2 = NA)), "no sequence has a value",
               class = "nestimate_bad_input")
  # nobody in both periods with a value: means without intervals, one panel
  d <- data.frame(id = c(1, 2, 1, 2, 3, 4), p = c(1, 1, 2, 2, 3, 3),
                  arm = c("a", "b"), T1 = "a",
                  T2 = c("b", NA, NA, "b", "b", "b"))
  res <- .cm2(d, "valid_n", period = "p")
  expect_silent(built <- ggplot2::ggplot_build(plot(res, type = "bar")))
  expect_identical(nrow(built$layout$layout), 1L)
})

test_that("an empty group name and columns named like arguments work", {
  report <- summary(.cm2(.cm_wide(arm = ifelse(arm == "a", "", arm))),
                    table = "report")
  expect_true("arm = b" %in% names(report))
  d <- data.frame(id = rep(1:2, each = 4), decreasing = rep(c("a", "b"), 4),
                  arm = rep(1:2, each = 4), T1 = "a", T2 = "a")
  res <- compare_metrics(d, group = "arm", actor = c("id", "decreasing"),
                         cols = c("T1", "T2"), indices = "valid_n")
  expect_identical(nrow(res$data), 4L)
})

test_that("members of a team keep their own sequence through `session`", {
  d <- data.frame(team = rep(1:4, each = 4), member = rep(1:8, each = 2),
                  act = rep(c("a", "b"), 8), arm = rep(1:2, each = 8))
  res <- compare_metrics(d, actor = "team", action = "act",
                         session = "member", group = "arm",
                         indices = "valid_n")
  expect_equal(res$data$valid_n, rep(2, 4))
})

test_that("summary(table = \"data\") returns the values tested", {
  log <- mark_phases(group_regulation_long, actor = "Actor", time = "Time")
  run <- function(...) {
    summary(compare_metrics(log, actor = "Actor", action = "Action",
                            time = "Time", indices = "transition_rate", ...),
            table = "data")
  }
  by_group <- run(group = "Achiever")
  expect_identical(names(by_group), c("id", "group", "transition_rate"))
  raw <- sequence_metrics(prepare(group_regulation_long, actor = "Actor",
                                  action = "Action", time = "Time"))
  at <- match(by_group$id, raw$Actor)
  expect_identical(nrow(by_group), nrow(raw))
  expect_equal(by_group$transition_rate, raw$transition_rate[at])
  expect_identical(as.character(by_group$group), as.character(raw$Achiever[at]))
  expect_identical(names(run(period = "phase")),
                   c("id", "period", "transition_rate"))
  expect_identical(names(run(group = "Achiever", period = "phase")),
                   c("id", "group", "period", "transition_rate"))
})

test_that("the object keeps every table summary() returns", {
  x <- compare_metrics(group_regulation_long, group = "Achiever",
                       actor = "Actor", action = "Action", time = "Time")
  tables <- eval(formals(summary.net_metric_comparison)$table)
  expect_identical(setdiff(tables, names(x)), character(0))
  same <- setdiff(tables, "data")
  expect_identical(lapply(same, \(t) summary(x, table = t)), unname(unclass(x)[same]))
  raw <- sequence_metrics(prepare(group_regulation_long, actor = "Actor",
                                  action = "Action", time = "Time"))
  expect_identical(x$raw, raw)
  expect_identical(x$raw[names(x$meta)], x$meta)
  expect_true(all(c("Actor", "Achiever", "Course") %in% names(x$meta)))
})
