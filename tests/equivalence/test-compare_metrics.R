# compare_metrics(): analysis of variance of the sequence metrics between groups, across periods, and both.
# Reference: stats (oneway.test, aov with an Error stratum, nested lm fits for people missing from some periods,
# anova.mlm for the Greenhouse-Geisser epsilon, t.test). The values analysed are sequence_metrics()' own, which
# test-sequence_metrics.R compares; here only the statistics on them are compared.

cm_log <- mark_phases(group_regulation_long, actor = "Actor", time = "Time", n = 3)
cm_run <- function(data, ...) {
  compare_metrics(data, actor = "Actor", action = "Action", time = "Time",
                  indices = c("transition_rate", "complexity_index"), ...)
}
# One row per person and period, from sequence_metrics() itself.
cm_values <- function(data, session = NULL) {
  out <- sequence_metrics(data, actor = "Actor", action = "Action", time = "Time", session = session, meta = TRUE,
                          indices = c("transition_rate", "complexity_index"))
  out$id <- factor(out$Actor)
  if (!is.null(session)) out$period <- factor(out[[session]])
  out
}
cm_metrics <- c("transition_rate", "complexity_index")

test_that("the group test is stats::oneway.test", {
  skip_without_reference("stats")
  mine <- summary(cm_run(group_regulation_long, group = "Course"))
  values <- cm_values(group_regulation_long)
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    fit <- stats::oneway.test(values[[m]] ~ values$Course)
    data.frame(metric = m, statistic = unname(fit$statistic), df2 = unname(fit$parameter[2L]), p_value = fit$p.value)
  }))
  expect_reference(mine[c("metric", "statistic", "df2", "p_value")], theirs, reference = "stats",
                   covers = "compare_metrics()", quantity = "Welch's F, df and p between three courses",
                   tolerance = 1e-9, key = "metric")
})

test_that("the period and interaction tests are the nested linear models", {
  skip_without_reference("stats")
  # people missing from some periods are kept; a smaller sample keeps lm() with one term per person feasible
  few <- cm_log[cm_log$Actor %in% unique(cm_log$Actor)[seq(1L, 2000L, by = 10L)], ]
  mine <- summary(cm_run(few, group = "Achiever", period = "phase"))
  mine <- mine[mine$effect != "group", ]
  mine$row <- paste(mine$metric, mine$effect)
  mine$df_error <- mine$df2 / mine$epsilon
  values <- cm_values(few, "phase")
  values$group <- factor(values$Achiever)
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    fit <- stats::anova(stats::lm(values[[m]] ~ id + period + period:group, values))
    data.frame(row = paste(m, c("period", "group:period")),
               statistic = fit[c("period", "period:group"), "F value"], df_error = fit["Residuals", "Df"])
  }))
  expect_reference(mine[c("row", "statistic", "df_error")], theirs, reference = "stats",
                   covers = "compare_metrics()", quantity = "F of period and interaction, people missing from periods",
                   tolerance = 1e-8, key = "row")
})

test_that("with both factors the group test is oneway.test on the people of every period", {
  skip_without_reference("stats")
  mine <- summary(cm_run(cm_log, group = "Achiever", period = "phase"))
  mine <- mine[mine$effect == "group", ]
  values <- cm_values(cm_log, "phase")
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    wide <- tapply(values[[m]], list(values$id, values$period), mean)
    level <- rowMeans(wide[stats::complete.cases(wide), ])
    group <- values$Achiever[match(names(level), values$id)]
    fit <- stats::oneway.test(level ~ group)
    data.frame(metric = m, statistic = unname(fit$statistic), df2 = unname(fit$parameter[2L]), p_value = fit$p.value)
  }))
  expect_reference(mine[c("metric", "statistic", "df2", "p_value")], theirs, reference = "stats",
                   covers = "compare_metrics()", quantity = "group effect of the mixed design", tolerance = 1e-9,
                   key = "metric")
})

test_that("pairs of periods are stats::t.test, paired", {
  skip_without_reference("stats")
  mine <- summary(cm_run(cm_log, period = "phase"), table = "pairs")
  mine$row <- paste(mine$metric, mine$a, mine$b)
  values <- cm_values(cm_log, "phase")
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    wide <- tapply(values[[m]], list(values$id, values$period), mean)
    do.call(rbind, utils::combn(3L, 2L, \(two) {
      fit <- stats::t.test(wide[, two[2L]], wide[, two[1L]], paired = TRUE)
      data.frame(row = paste(m, two[1L], two[2L]), statistic = unname(fit$statistic), ci_lower = fit$conf.int[1L],
                 p_value = fit$p.value)
    }, simplify = FALSE))
  }))
  expect_reference(mine[c("row", "statistic", "ci_lower", "p_value")], theirs, reference = "stats",
                   covers = "compare_metrics()", quantity = "paired t tests between phases", tolerance = 1e-9, key = "row")
})

test_that("epsilon is anova.mlm's Greenhouse-Geisser epsilon", {
  skip_without_reference("stats")
  mine <- summary(cm_run(cm_log, group = "Achiever", period = "phase"))
  mine <- mine[mine$effect == "period", c("metric", "epsilon")]
  values <- cm_values(cm_log, "phase")
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    wide <- tapply(values[[m]], list(values$id, values$period), mean)
    wide <- wide[stats::complete.cases(wide), ]
    group <- factor(values$Achiever[match(rownames(wide), values$id)])
    heading <- attr(stats::anova(stats::lm(wide ~ group), X = ~1, test = "Spherical"), "heading")
    data.frame(metric = m, epsilon = as.numeric(sub(".*: *", "", grep("Greenhouse", heading, value = TRUE))))
  }))
  # the reference prints four significant digits
  expect_reference(mine, theirs, reference = "stats", covers = "compare_metrics()",
                   quantity = "Greenhouse-Geisser epsilon", tolerance = 1e-4, key = "metric")
})
