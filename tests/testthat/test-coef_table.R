# coef_table(): standard errors against their sources, columns, stars, renderers.

.ct_toy_net <- function() {
  set.seed(11)
  rows <- lapply(seq_len(40), function(i) {
    grp <- if (i <= 20) "a" else "b"
    x <- ((i - 1) %% 20) / 19
    s <- character(12)
    s[1] <- "A"
    for (t in 2:12) {   # sequential by construction: each state depends on the previous one
      s[t] <- switch(s[t - 1],
                     A = sample(c("B", "C"), 1, prob = if (grp == "a") c(0.3, 0.7) else c(0.7, 0.3)),
                     B = sample(c("A", "C"), 1, prob = c(0.7 - 0.4 * x, 0.3 + 0.4 * x)),
                     C = sample(c("A", "B", "C"), 1, prob = c(0.4, 0.3, 0.3)))
    }
    data.frame(id = i, step = seq_len(12), state = s, grp = grp, x = x, student = ((i - 1) %% 20) + 1)
  })
  build_ftna(do.call(rbind, rows), action = "state", actor = "id", order = "step")
}

test_that("standard errors equal those of the fitting functions", {
  net <- .ct_toy_net()
  fit <- transition_regression(net, covariates = c("grp", "x"), estimator = "multinom")
  table <- coef_table(fit, intercept = TRUE)
  expect_s3_class(table, "net_coef_table")
  expect_identical(names(table), c("from", "to", "baseline", "term", "estimate", "std_error", "statistic", "lower",
                                   "upper", "odds_ratio", "p", "stars"))
  expect_identical(nrow(table), nrow(coef(fit)))
  # nnet's vcov() names a coefficient "to:term" when an origin state has three next states
  from_c <- sqrt(diag(stats::vcov(fit$fits[["C"]])))
  rows <- table[table$from == "C", ]
  expect_equal(rows$std_error, unname(from_c[paste(rows$to, rows$term, sep = ":")]), tolerance = 1e-8)
  from_a <- sqrt(diag(stats::vcov(fit$fits[["A"]])))
  expect_equal(table$std_error[table$from == "A"], unname(from_a[table$term[table$from == "A"]]), tolerance = 1e-8)
  # the Wald quantities follow from the estimate and its standard error
  expect_equal(table$statistic, table$estimate / table$std_error)
  expect_equal(table$p, 2 * stats::pnorm(-abs(table$statistic)))
  expect_equal(table$upper - table$lower, 2 * stats::qnorm(0.975) * table$std_error)
  expect_equal(table$odds_ratio, exp(table$estimate))
  expect_identical(table$stars, ifelse(table$p < 0.001, "***", ifelse(table$p < 0.01, "**",
                                                                       ifelse(table$p < 0.05, "*", ""))))
  # intercepts are left out by default; level widens the interval
  expect_false("(Intercept)" %in% coef_table(fit)$term)
  wide <- coef_table(fit, level = 0.99)
  expect_true(all(wide$upper - wide$lower > coef_table(fit)$upper - coef_table(fit)$lower))
  # an adjustment adds the adjusted p-values, and the stars follow them
  adjusted <- coef_table(fit, adjust = "bonferroni")
  expect_equal(adjusted$p_adjusted, pmin(1, adjusted$p * nrow(adjusted)))
  expect_identical(adjusted$stars == "", adjusted$p_adjusted >= 0.05)
})

test_that("penalized and bias-reduced rows have standard errors of their own estimator", {
  net <- .ct_toy_net()
  penalized <- coef_table(transition_regression(net, covariates = "grp", estimator = "penalized"), intercept = TRUE)
  plain <- coef_table(transition_regression(net, covariates = "grp", estimator = "multinom"), intercept = TRUE)
  # the prior's curvature makes the standard errors smaller, never larger
  expect_true(all(penalized$std_error < plain$std_error))
  testthat::skip_if_not_installed("brglm2")
  firth_fit <- transition_regression(net, covariates = "grp", estimator = "firth")
  firth <- coef_table(firth_fit, intercept = TRUE)
  from_c <- sqrt(diag(stats::vcov(firth_fit$fits[["C"]])))
  rows <- firth[firth$from == "C", ]
  expect_equal(rows$std_error, unname(from_c[paste(rows$to, rows$term, sep = ":")]), tolerance = 1e-8)
})

test_that("a mixed fit and a cluster covariate model have tables", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("glmmTMB", "1.1.9")
  net <- .ct_toy_net()
  mixed <- transition_regression(net, covariates = c("grp", "x"), actor = "student", mixed = TRUE)
  table <- coef_table(mixed, intercept = TRUE)
  f <- mixed$fits[["C"]]
  rows <- table[table$from == "C", ]
  expect_equal(rows$estimate, coef(mixed)$estimate[coef(mixed)$from == "C"])
  expect_true(all(abs(rows$std_error^2 - diag(f$vcov)[paste0("X.next", rows$to,
                                                               ifelse(rows$term == "(Intercept)", "", paste0(":", rows$term)))]) < 1e-12))
  expect_match(attr(table, "blocks")$note[1], "SD actor")
})

test_that("a cluster covariate model has a table, and one without coefficients is refused", {
  testthat::skip_on_cran()
  net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor", time = "Time")
  clusters <- build_clusters(net, k = 3, covariates = "Achiever")
  table <- coef_table(clusters, intercept = TRUE)
  stored <- clusters$covariates$coefficients
  expect_identical(names(table)[1:3], c("cluster", "reference", "term"))
  expect_equal(table$estimate, stored$estimate)
  expect_equal(table$std_error, stored$std_error)
  expect_true(all(abs(table$p - stored$p) < 1e-12))
  expect_identical(unique(table$reference), "1")
  tested <- build_clusters(net, k = 3, covariates = "Achiever", estimator = "chisq")
  expect_error(coef_table(tested), class = "nestimate_bad_input")
  expect_error(coef_table(build_clusters(net, k = 3)), class = "nestimate_bad_input")
  expect_error(coef_table(net), class = "nestimate_bad_input")
})

test_that("print, HTML, document and plot render the table", {
  net <- .ct_toy_net()
  fit <- transition_regression(net, covariates = c("grp", "x"), estimator = "multinom")
  table <- coef_table(fit)
  expect_output(print(table), "From A")
  expect_output(print(table), "baseline B")
  file <- tempfile(fileext = ".html")
  expect_message(print(table, html = TRUE, file = file), "Table written")
  page <- paste(readLines(file, encoding = "UTF-8"), collapse = "")
  expect_match(page, "<table class=\"latents-table\">", fixed = TRUE)
  # one body row per coefficient, the stars in the last cell
  expect_identical(lengths(regmatches(page, gregexpr("<td style", page, fixed = TRUE))),
                   nrow(table) * 9L)
  expect_identical(lengths(regmatches(page, gregexpr(">\\*+</td>", page))), sum(table$stars != ""))
  # HTML special characters in state names are escaped
  expect_match(Nestimate:::.ct_escape("a<b&c"), "a&lt;b&amp;c", fixed = TRUE)
  # a rounded zero has no sign
  expect_identical(Nestimate:::.ct_number(c(-0.004, -1.5)), c("0.00", "−1.50"))
  testthat::skip_if_not_installed("knitr")
  markdown <- knitr::knit_print(table)
  expect_match(as.character(markdown), "|From |Next state |Term |", fixed = TRUE)
  expect_match(as.character(markdown), "|A    |C          |grpb |", fixed = TRUE)
  p <- plot(table)
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("an outcome model and an mlVAR fit have tables, and their own results are unchanged", {
  set.seed(1)
  d <- data.frame(hint = rbinom(200, 1, 0.5), effort = rnorm(200))
  d$success <- rbinom(200, 1, plogis(-0.3 + 0.9 * d$hint))
  d$score <- 1 + 0.5 * d$effort + rnorm(200)
  binomial <- outcome_model(d, outcome = "success", predictors = c("hint", "effort"))
  before <- effects_table(binomial)
  table <- coef_table(binomial, intercept = TRUE)
  expect_identical(effects_table(binomial), before)
  expect_equal(table$estimate, binomial$effects$estimate)
  expect_equal(table$lower, binomial$effects$ci_lower)
  expect_equal(table$p, binomial$effects$p_value)
  expect_equal(table$odds_ratio, exp(table$estimate))
  # a Gaussian outcome: t on the residual degrees of freedom, no odds ratio
  gaussian <- outcome_model(d, outcome = "score", predictors = c("hint", "effort"))
  table <- coef_table(gaussian, intercept = TRUE)
  expect_equal(table$p, gaussian$effects$p_value)
  expect_equal(table$upper, gaussian$effects$ci_upper)
  expect_null(table$odds_ratio)
  expect_output(print(table), "95% t intervals")
  expect_false(grepl("Odds", paste(knitr::knit_print(table), collapse = "")))

  testthat::skip_on_cran()
  testthat::skip_if_not_installed("lme4")
  d <- simulate_data("mlvar", seed = 1)
  vars <- attr(d, "vars")
  fit <- build_mlvar(d, vars = vars, id = "id", day = "day", beep = "beep")
  stored <- coefs(fit)
  table <- coef_table(fit)
  expect_identical(coefs(fit), stored)
  expect_identical(table$outcome, as.character(stored$outcome))
  expect_equal(table$estimate, stored$beta)
  expect_equal(table$p, stored$p)
  expect_equal(table$lower, stored$ci_lower)
  expect_null(table$odds_ratio)
})

test_that("with actor, a plain regression's standard errors are clustered by actor", {
  # one origin state and two next states: a logistic regression, clustered by hand
  set.seed(4)
  actor <- rep(seq_len(30), each = 8)
  x <- stats::rnorm(60)[rep(seq_len(60), each = 4)]
  up <- stats::runif(240) < stats::plogis(-0.2 + 0.6 * x + stats::rnorm(30)[actor])
  states <- c("s", "a", "b")
  trans <- data.frame(sequence = rep(seq_len(60), each = 4), from = factor("s", states),
                      to = factor(ifelse(up, "b", "a"), states), x = x, id = actor)
  clustered <- coef_table(transition_regression(trans, covariates = "x", actor = "id", estimator = "multinom"),
                          intercept = TRUE)
  plain <- coef_table(transition_regression(trans, covariates = "x", estimator = "multinom"), intercept = TRUE)
  b <- plain$estimate[match(c("(Intercept)", "x"), plain$term)]
  z <- cbind(1, x)
  p <- as.vector(stats::plogis(z %*% b))
  bread <- solve(crossprod(z * p * (1 - p), z))
  scores <- rowsum(z * (up - p), actor)
  by_hand <- sqrt(diag(bread %*% crossprod(scores) %*% bread * 30 / 29))
  expect_equal(clustered$estimate, plain$estimate)
  expect_equal(clustered$std_error[match(c("(Intercept)", "x"), clustered$term)], unname(by_hand), tolerance = 1e-6)
  expect_gt(clustered$std_error[clustered$term == "x"], plain$std_error[plain$term == "x"])
  # one sequence per actor: its transitions still belong together, so the numbering of the
  # sequences does not matter
  single <- coef_table(transition_regression(transform(trans, id = sequence), covariates = "x", actor = "id",
                                             estimator = "multinom"), intercept = TRUE)
  split <- coef_table(transition_regression(transform(trans, id = sequence, sequence = seq_len(240)), covariates = "x",
                                            actor = "id", estimator = "multinom"), intercept = TRUE)
  expect_equal(single$std_error, split$std_error)
  expect_gt(max(abs(single$std_error - plain$std_error)), 0.01)
})

test_that("baseline = \"common\" gives what a fit with that baseline gives, and the default is unchanged", {
  net <- .ct_toy_net()
  fits <- list(transition_regression(net, covariates = c("grp", "x"), estimator = "multinom"),
               transition_regression(net, covariates = c("grp", "x"), actor = "student", estimator = "multinom"))
  lapply(fits, function(fit) {
    plain <- coef_table(fit, intercept = TRUE)
    common <- coef_table(fit, intercept = TRUE, baseline = "common")
    expect_identical(nrow(common), nrow(plain))
    n <- table(as.character(fit$transitions$from), as.character(fit$transitions$to))
    base <- vapply(unique(common$from), function(s) common$baseline[common$from == s][1L], "")
    expect_true(all(vapply(names(base), function(s) n[s, base[[s]]] == max(n[s, ]), NA)))
    expect_true(any(base != vapply(names(base), function(s) plain$baseline[plain$from == s][1L], "")))
    # the coefficient between the two baselines only changes its sign, and keeps its error
    lapply(names(base), function(s) {
      old <- plain[plain$from == s & plain$to == base[[s]], ]
      if (!nrow(old)) return(NULL)
      new <- common[common$from == s & common$to == old$baseline[1L], ]
      expect_equal(new$estimate, -old$estimate[match(new$term, old$term)], tolerance = 1e-10)
      expect_equal(new$std_error, old$std_error[match(new$term, old$term)], tolerance = 1e-8)
    })
  })
})

test_that("a changed baseline agrees with a refit whose states are in that order", {
  net <- .ct_toy_net()
  fit <- transition_regression(net, covariates = c("grp", "x"), actor = "student", estimator = "multinom")
  common <- coef_table(fit, baseline = "common")
  s <- "C"
  base <- common$baseline[common$from == s][1L]
  d <- fit$transitions[fit$transitions$from == s, ]
  d$to <- stats::relevel(factor(as.character(d$to)), ref = base)
  other <- nnet::multinom(to ~ grp + x, data = d, trace = FALSE, reltol = 1e-14, maxit = 1000)
  k <- common[common$from == s, ]
  expect_equal(k$estimate, unname(coef(other)[cbind(k$to, k$term)]), tolerance = 1e-3)
  independent <- coef_table(transition_regression(net, covariates = c("grp", "x"), estimator = "multinom"), baseline = "common")
  k <- independent[independent$from == s, ]
  expect_equal(k$std_error, unname(sqrt(diag(stats::vcov(other)))[paste(k$to, k$term, sep = ":")]), tolerance = 1e-3)
})

test_that("min_count and significant only leave rows out", {
  fit <- transition_regression(.ct_toy_net(), covariates = c("grp", "x"), estimator = "multinom")
  all <- coef_table(fit)
  n <- table(as.character(fit$transitions$from), as.character(fit$transitions$to))
  least <- max(pmin(n[cbind(all$from, all$to)], n[cbind(all$from, all$baseline)]))
  kept <- coef_table(fit, min_count = least)
  enough <- pmin(n[cbind(all$from, all$to)], n[cbind(all$from, all$baseline)]) >= least
  expect_true(any(!enough))
  expect_equal(as.data.frame(unclass(kept)), `rownames<-`(as.data.frame(unclass(all))[enough, ], NULL), ignore_attr = TRUE)
  none <- coef_table(fit, min_count = 1e6, significant = TRUE, style = "bars")
  expect_identical(nrow(none), 0L)
  expect_type(none$stars, "character")
  expect_match(.ct_html(none), "no coefficients to show")
  stars <- coef_table(fit, significant = TRUE)
  expect_equal(stars$p, all$p[all$stars != ""])
  # a correction covers every row that was tested, not only those shown
  expect_equal(coef_table(fit, adjust = "holm", significant = TRUE)$p_adjusted,
               with(coef_table(fit, adjust = "holm"), p_adjusted[p_adjusted < 0.05]))
  outcome <- outcome_model(data.frame(y = rep(0:1, 20), z = seq_len(40) %% 7), outcome = "y", predictors = "z")
  expect_error(coef_table(outcome, min_count = 5), class = "nestimate_bad_input")
  expect_error(coef_table(outcome, baseline = "common"), class = "nestimate_bad_input")
})

test_that("style = \"bars\" sets one table per term", {
  fit <- transition_regression(.ct_toy_net(), covariates = c("grp", "x"), estimator = "multinom")
  table <- coef_table(fit, style = "bars")
  html <- .ct_html(table)
  expect_identical(lengths(regmatches(html, gregexpr("<table>", html))), 2L)
  expect_identical(lengths(regmatches(html, gregexpr("class=\"to\"", html))), nrow(table))
  some <- coef_table(fit, style = "bars", significant = TRUE)
  expect_match(.ct_html(some), sprintf("%d of %d coefficients", sum(some$term == "grpb"), sum(table$term == "grpb")), fixed = TRUE)
  # the default look is the ruled table
  expect_match(.ct_html(coef_table(fit)), "latents-table", fixed = TRUE)
})

test_that("a mixed fit changes its baseline", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  mixed <- suppressWarnings(transition_regression(.ct_toy_net(), covariates = "x", actor = "student", mixed = TRUE))
  plain <- coef_table(mixed, intercept = TRUE)
  common <- coef_table(mixed, intercept = TRUE, baseline = "common")
  back <- merge(as.data.frame(unclass(plain)), as.data.frame(unclass(common)),
                by.x = c("from", "to", "baseline", "term"), by.y = c("from", "baseline", "to", "term"))
  expect_gt(nrow(back), 0L)
  expect_equal(back$estimate.x, -back$estimate.y, tolerance = 1e-10)
  expect_equal(back$std_error.x, back$std_error.y, tolerance = 1e-8)
})

test_that("the heading of a categorical covariate names the level it is compared with", {
  row <- function(...) list(xlevels = list(group = c(...)))
  terms <- c("grouplow", "progress")
  expect_identical(.ct_headings(list(row("high", "low"), row("high", "low")), terms),
                   c(grouplow = "group: low (against high)", progress = "progress"))
  # states that compare the same level with different ones keep the name of the term
  expect_identical(.ct_headings(list(row("high", "low"), row("a", "low")), "grouplow"), c(grouplow = "grouplow"))
})
