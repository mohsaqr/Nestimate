# compare_metrics(): analysis of variance of the sequence metrics between groups, across periods, and both.
# Reference: stats (oneway.test, aov with an Error stratum, nested lm fits for people missing from some periods,
# anova.mlm for the Greenhouse-Geisser epsilon, t.test, p.adjust), afex for the mixed design with its corrected p and
# partial eta squared, effectsize and effsize for the effect sizes, and Morey (2008) for the intervals. The values analysed are sequence_metrics()' own, which
# test-sequence_metrics.R compares; here only the statistics on them are compared.

cm_log <- mark_phases(group_regulation_long, actor = "Actor", time = "Time", n = 3)
cm_run <- function(data, ...) {
  compare_metrics(data, actor = "Actor", action = "Action", time = "Time",
                  indices = c("transition_rate", "complexity_index"), ...)
}
# One row per person and period, from sequence_metrics() itself.
cm_values <- function(data, session = NULL) {
  out <- sequence_metrics(prepare(data, actor = "Actor", action = "Action", time = "Time", session = session), meta = TRUE,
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

# One row per person present in every period, one column per period.
cm_complete <- function(values, metric) {
  wide <- tapply(values[[metric]], list(values$id, values$period), mean)
  wide[stats::complete.cases(wide), ]
}

test_that("the mixed design is afex::aov_ez() with its Greenhouse-Geisser p and partial eta squared", {
  skip_without_reference("afex")
  values <- cm_values(cm_log, "phase")
  # aov_ez() needs everybody in every period
  present <- Reduce(intersect, lapply(cm_metrics, \(m) rownames(cm_complete(values, m))))
  log <- cm_log[as.character(cm_log$Actor) %in% present, ]
  values <- droplevels(values[as.character(values$id) %in% present, ])
  run <- function(between) {
    do.call(rbind, lapply(cm_metrics, \(m) {
      # type 2: the period before the interaction enters, as compare_metrics() tests it
      fit <- suppressWarnings(suppressMessages(afex::aov_ez("id", m, values, between = between, within = "period",
                                                            type = 2, anova_table = list(correction = "GG", es = "pes"))))
      terms <- c("period", if (!is.null(between)) paste0(between, ":period"))
      out <- as.data.frame(fit$anova_table)[terms, ]
      data.frame(row = paste(m, c("period", if (!is.null(between)) "group:period")), statistic = out[["F"]],
                 df1 = out[["num Df"]], df2 = out[["den Df"]], eta_squared = out[["pes"]], p_value = out[["Pr(>F)"]])
    }))
  }
  mine_of <- function(...) {
    out <- summary(cm_run(log, period = "phase", ...))
    out <- out[out$effect != "group", ]
    out$row <- paste(out$metric, out$effect)
    out[c("row", "statistic", "df1", "df2", "eta_squared", "p_value")]
  }
  expect_reference(mine_of(), run(NULL), reference = "afex", covers = "compare_metrics()",
                   quantity = "three phases", tolerance = 1e-8, measure = "relative", key = "row")
  expect_reference(mine_of(group = "Achiever"), run("Achiever"), reference = "afex", covers = "compare_metrics()",
                   quantity = "two groups by three phases", tolerance = 1e-8, measure = "relative", key = "row")
  expect_reference(mine_of(group = "Course"), run("Course"), reference = "afex", covers = "compare_metrics()",
                   quantity = "three groups of unequal size by three phases", tolerance = 1e-8, measure = "relative",
                   key = "row")
})

test_that("eta squared of the groups is effectsize's", {
  skip_without_reference("effectsize")
  mine <- summary(cm_run(group_regulation_long, group = "Course"))
  values <- cm_values(group_regulation_long)
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    fit <- stats::aov(values[[m]] ~ factor(values$Course))
    data.frame(metric = m, eta_squared = effectsize::eta_squared(fit, partial = FALSE, verbose = FALSE)$Eta2)
  }))
  expect_reference(mine[c("metric", "eta_squared")], theirs, reference = "effectsize", covers = "compare_metrics()",
                   quantity = "eta squared between three courses", tolerance = 1e-10, key = "metric")
})

test_that("pairs of groups are Welch's t.test with Holm's correction, and Hedges' g is effsize's", {
  skip_without_reference("effsize")
  compared <- function(a, b, paired = FALSE) {
    fit <- stats::t.test(b, a, paired = paired)
    data.frame(difference = mean(b) - mean(a), ci_lower = fit$conf.int[1L], ci_upper = fit$conf.int[2L],
               statistic = unname(fit$statistic), df = unname(fit$parameter), p_value = fit$p.value,
               hedges_g = unname(effsize::cohen.d(b, a, hedges.correction = TRUE)$estimate))
  }
  statistics <- c("difference", "ci_lower", "ci_upper", "statistic", "df", "p_value", "p_adj")
  judge <- function(mine, theirs, quantity) {
    expect_reference(mine[c("row", statistics)], theirs[c("row", statistics)], reference = "stats",
                     covers = "compare_metrics()", quantity = quantity, tolerance = 1e-9, key = "row")
    expect_reference(mine[c("row", "hedges_g")], theirs[c("row", "hedges_g")], reference = "effsize",
                     covers = "compare_metrics()", quantity = paste(quantity, "Hedges' g", sep = ", "),
                     tolerance = 1e-9, key = "row")
  }
  mine <- summary(cm_run(group_regulation_long, group = "Course"), table = "pairs")
  mine$row <- paste(mine$metric, mine$a, mine$b)
  values <- cm_values(group_regulation_long)
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    y <- split(values[[m]], values$Course)
    y <- lapply(y, \(v) v[!is.na(v)])
    out <- do.call(rbind, utils::combn(names(y), 2L, \(two) {
      cbind(row = paste(m, two[1L], two[2L]), compared(y[[two[1L]]], y[[two[2L]]]))
    }, simplify = FALSE))
    cbind(out, p_adj = stats::p.adjust(out$p_value, "holm"))
  }))
  judge(mine, theirs, "pairs of courses")

  # both factors: groups within each phase, phases within each group, one correction for all pairs of a metric
  mine <- summary(cm_run(cm_log, group = "Achiever", period = "phase"), table = "pairs")
  mine$row <- paste(mine$metric, mine$within, mine$a, mine$b)
  values <- cm_values(cm_log, "phase")
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) {
    by_group <- do.call(rbind, lapply(levels(values$period), \(p) {
      y <- split(values[[m]], list(values$Achiever, values$period))
      y <- lapply(y, \(v) v[!is.na(v)])
      cbind(row = paste(m, p, "High Low"), compared(y[[paste0("High.", p)]], y[[paste0("Low.", p)]]))
    }))
    by_period <- do.call(rbind, lapply(c("High", "Low"), \(g) {
      part <- values[values$Achiever == g, ]
      wide <- tapply(part[[m]], list(droplevels(part$id), part$period), mean)
      do.call(rbind, utils::combn(colnames(wide), 2L, \(two) {
        both <- wide[stats::complete.cases(wide[, two]), two]
        cbind(row = paste(m, g, two[1L], two[2L]), compared(both[, 1L], both[, 2L], paired = TRUE))
      }, simplify = FALSE))
    }))
    out <- rbind(by_group, by_period)
    cbind(out, p_adj = stats::p.adjust(out$p_value, "holm"))
  }))
  judge(mine, theirs, "groups within phases and phases within groups")
})

test_that("p_adj corrects each effect over the metrics as p.adjust() does", {
  skip_without_reference("stats")
  invisible(lapply(c("BH", "holm", "bonferroni"), \(method) {
    mine <- summary(cm_run(cm_log, group = "Course", period = "phase", adjust = method))
    mine$row <- paste(mine$metric, mine$effect)
    theirs <- do.call(rbind, lapply(split(mine, mine$effect), \(part) {
      data.frame(row = part$row, p_adj = stats::p.adjust(part$p_value, method))
    }))
    expect_reference(mine[c("row", "p_adj")], theirs, reference = "stats", covers = "compare_metrics()",
                     quantity = paste("adjusted p,", method), tolerance = 1e-12, key = "row")
  }))
})

test_that("means and intervals of groups are t.test's, those of periods Morey's within-person intervals", {
  skip_without_reference("stats")
  columns <- c("row", "n", "mean", "sd", "median", "ci_lower", "ci_upper")
  mine <- summary(cm_run(group_regulation_long, group = "Course"), table = "means")
  mine$row <- paste(mine$metric, mine$group)
  describe <- \(y) data.frame(n = length(y), mean = mean(y), sd = stats::sd(y), median = stats::median(y))
  values <- cm_values(group_regulation_long)
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) do.call(rbind, lapply(c("A", "B", "C"), \(g) {
    y <- values[[m]][values$Course == g]
    y <- y[!is.na(y)]
    interval <- stats::t.test(y)$conf.int
    cbind(row = paste(m, g), describe(y), ci_lower = interval[1L], ci_upper = interval[2L])
  }))))
  expect_reference(mine[columns], theirs, reference = "stats", covers = "compare_metrics()",
                   quantity = "means by course", tolerance = 1e-10, key = "row")

  mine <- summary(cm_run(cm_log, group = "Achiever", period = "phase"), table = "means")
  mine$row <- paste(mine$metric, mine$group, mine$period)
  values <- cm_values(cm_log, "phase")
  theirs <- do.call(rbind, lapply(cm_metrics, \(m) do.call(rbind, lapply(c("High", "Low"), \(g) {
    part <- droplevels(values[values$Achiever == g, ])
    wide <- cm_complete(part, m)
    # Cousineau: each person's scores moved to the grand mean; Morey: the variance times k / (k - 1)
    normed <- wide - rowMeans(wide) + mean(wide)
    half <- stats::qt(0.975, nrow(wide) - 1) *
      sqrt(diag(stats::var(normed)) * ncol(wide) / (ncol(wide) - 1) / nrow(wide))
    do.call(rbind, lapply(colnames(wide), \(p) {
      y <- part[[m]][part$period == p]
      y <- y[!is.na(y)]
      cbind(row = paste(m, g, p), describe(y), ci_lower = mean(y) - half[[p]], ci_upper = mean(y) + half[[p]])
    }))
  }))))
  expect_reference(mine[columns], theirs, reference = "published: Morey (2008), TQMP 4(2), 61-64",
                   covers = "compare_metrics()", quantity = "means by group and phase, within-person intervals",
                   tolerance = 1e-10, key = "row")
})
