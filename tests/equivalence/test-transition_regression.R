# transition_data(), transition_regression(), summary.net_transition_regression(), predicted_network(),
# transition_effects(), summary.net_transition_effects(), transition_curve(), summary.net_transition_curve(),
# effects_agreement(), transition_scope(): the transition regression, one multinomial logit of the next state
# per current state. The references refit every row on the raw transitions, one row per transition, where the
# package fits the counts of each covariate pattern: nnet::multinom() (maximum likelihood, and the penalized fit
# through the same `decay`), brglm2::brmultinom() (Firth) and stats::optim() on the penalized log-likelihood
# written out. The g-computation (set one covariate, keep the others, average over the state's departures) is
# recomputed from the reference fits, and by marginaleffects' avg_predictions() / avg_comparisons(). With no
# covariates the fit is the relative TNA network of tna. The bootstrap intervals have no outside reference here:
# only their point estimates, the p-value correction and the summaries are checked.

tr_net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor", time = "Time")
tr_trans <- transition_data(tr_net)
tr_states <- levels(tr_trans$from)

# One reference fit per current state on its raw departures; `penalized` rows get nnet's decay of a
# normal(0, 5) prior, the estimator the package chose for that row (read from summary()).
tr_ref_fits <- function(trans, covariates, estimators) {
  stats::setNames(lapply(levels(trans$from), function(s) {
    d <- trans[trans$from == s, , drop = FALSE]
    d$to <- droplevels(d$to)
    f <- stats::as.formula(paste("to ~", paste(covariates, collapse = " + ")))
    decay <- if (identical(estimators[[s]], "penalized")) 1 / (2 * 5^2) else 0
    list(model = nnet::multinom(f, data = d, decay = decay, trace = FALSE, maxit = 5000, reltol = 1e-12),
         data = d)
  }), levels(trans$from))
}

# g-computation from a reference fit: `term` set to `value` in every departure, predictions averaged
tr_ref_row <- function(ref, term, value, states) {
  d <- ref$data
  d[[term]] <- if (is.factor(d[[term]]) || is.character(d[[term]])) {
    factor(rep(value, nrow(d)), levels = sort(unique(as.character(tr_trans[[term]]))))
  } else rep(value, nrow(d))
  p <- stats::predict(ref$model, newdata = d, type = "probs")
  out <- stats::setNames(numeric(length(states)), states)
  out[ref$model$lev] <- colMeans(p)
  out
}

tr_fit <- transition_regression(tr_net, covariates = c("Achiever", "progress"), actor = "Group")
tr_est <- stats::setNames(summary(tr_fit)$estimator, summary(tr_fit)$from)
tr_ref <- tr_ref_fits(tr_trans, c("Achiever", "progress"), tr_est)

test_that("with no covariates the regression is the relative TNA network of tna", {
  skip_without_reference("tna")
  model <- tna::tna(tna::prepare_data(group_regulation_long, actor = "Actor", time = "Time", action = "Action"))
  # nnet stops at a relative change of 1e-12 in the deviance: the probabilities agree to about 1e-6.
  expect_reference(unclass(predicted_network(transition_regression(tr_net))$weights), unclass(model$weights),
                   reference = "tna", covers = c("transition_regression()", "predicted_network()"),
                   quantity = "transition probability without covariates", tolerance = 1e-5)
  frequency <- tna::ftna(tna::prepare_data(group_regulation_long, actor = "Actor", time = "Time", action = "Action"))
  expect_reference(unclass(table(tr_trans$from, tr_trans$to)), unclass(frequency$weights), reference = "tna",
                   covers = "transition_data()", quantity = "transitions counted from the table", tolerance = 0)
})

test_that("the deviance and parameters of every row equal nnet::multinom() on the raw transitions", {
  s <- summary(tr_fit)
  ref <- data.frame(from = names(tr_ref), deviance = vapply(tr_ref, function(r) r$model$deviance, numeric(1)),
                    parameters = vapply(tr_ref, function(r) length(stats::coef(r$model)), numeric(1)))
  # The penalized rows' deviance is the likelihood part only, as nnet reports it; both fits stop at a relative
  # change of 1e-12, so the deviances agree to about 1e-8 relative.
  expect_reference(s[c("from", "deviance", "parameters")], ref, reference = "nnet",
                   covers = c("transition_regression()", "summary.net_transition_regression()"),
                   quantity = "row fit", tolerance = 1e-7, measure = "relative", key = "from")
})

test_that("predicted networks equal the g-computation of nnet fits on the raw transitions", {
  check <- function(term, value) {
    ref <- t(vapply(tr_ref, tr_ref_row, numeric(length(tr_states)), term = term, value = value, states = tr_states))
    expect_reference(unclass(predicted_network(tr_fit, term = term, value = value)$weights), ref,
                     reference = "nnet", covers = "predicted_network()",
                     quantity = sprintf("predicted probability, %s = %s", term, value), tolerance = 1e-5)
  }
  check("Achiever", "High")
  check("Achiever", "Low")
  check("progress", 0.25)
})

test_that("predicted probabilities and contrasts equal marginaleffects", {
  skip_without_reference("marginaleffects")
  rows <- lapply(tr_states, function(s) {
    ref <- tr_ref[[s]]
    high <- marginaleffects::avg_predictions(ref$model, newdata = ref$data,
                                             variables = list(Achiever = "High"), type = "probs")
    diff <- marginaleffects::avg_comparisons(ref$model, newdata = ref$data,
                                             variables = list(Achiever = c("Low", "High")), type = "probs")
    data.frame(from = s, to = as.character(high$group), high = high$estimate,
               difference = diff$estimate[match(as.character(high$group), as.character(diff$group))])
  })
  ref <- do.call(rbind, rows)
  pn <- unclass(predicted_network(tr_fit, term = "Achiever", value = "High")$weights)
  expect_reference(data.frame(from = ref$from, to = ref$to, high = pn[cbind(ref$from, ref$to)]),
                   ref[c("from", "to", "high")], reference = "marginaleffects", covers = "predicted_network()",
                   quantity = "average predicted probability, Achiever = High", tolerance = 1e-5,
                   key = c("from", "to"))
  set.seed(1)
  eff <- transition_effects(tr_fit, term = "Achiever", values = c("Low", "High"), iter = 2, min_probability = 0)
  ref_tested <- merge(ref, data.frame(from = eff$from, to = eff$to), by = c("from", "to"))
  expect_reference(structure(eff, class = "data.frame")[c("from", "to", "difference")],
                   ref_tested[c("from", "to", "difference")], reference = "marginaleffects",
                   covers = "transition_effects()", quantity = "average comparison High - Low", tolerance = 1e-5,
                   key = c("from", "to"))
})

test_that("contrasts and curves equal the g-computation of the raw nnet fits", {
  set.seed(2)
  eff <- transition_effects(tr_fit, term = "progress", values = c(0.1, 0.9), iter = 2, sort = FALSE)
  lo <- t(vapply(tr_ref, tr_ref_row, numeric(length(tr_states)), term = "progress", value = 0.1, states = tr_states))
  hi <- t(vapply(tr_ref, tr_ref_row, numeric(length(tr_states)), term = "progress", value = 0.9, states = tr_states))
  ref <- data.frame(from = eff$from, to = eff$to, difference = (hi - lo)[cbind(eff$from, eff$to)])
  expect_reference(structure(eff, class = "data.frame")[c("from", "to", "difference")], ref, reference = "nnet",
                   covers = "transition_effects()", quantity = "contrast progress 0.9 - 0.1", tolerance = 1e-5,
                   key = c("from", "to"))
  ref_ratio <- data.frame(from = eff$from, to = eff$to, ratio = (hi / lo)[cbind(eff$from, eff$to)])
  expect_reference(structure(eff, class = "data.frame")[c("from", "to", "ratio")], ref_ratio, reference = "nnet",
                   covers = "transition_effects()", quantity = "probability ratio progress 0.9 / 0.1",
                   tolerance = 1e-5, key = c("from", "to"))
  set.seed(3)
  curve <- transition_curve(tr_fit, term = "progress", at = c(0.1, 0.9), iter = 2)
  mats <- list(`0.1` = lo, `0.9` = hi)
  ref_curve <- data.frame(from = curve$from, to = curve$to, value = curve$value,
                          probability = vapply(seq_len(nrow(curve)), function(i)
                            mats[[format(curve$value[i])]][curve$from[i], curve$to[i]], numeric(1)))
  expect_reference(structure(curve, class = "data.frame")[c("from", "to", "value", "probability")], ref_curve,
                   reference = "nnet", covers = "transition_curve()", quantity = "probability along progress",
                   tolerance = 1e-5, key = c("from", "to", "value"))
})

test_that("the penalized fit is the maximum a posteriori estimate under normal(0, 5) priors", {
  d <- tr_trans[tr_trans$from == "adapt", , drop = FALSE]
  d$to <- droplevels(d$to)
  x <- stats::model.matrix(~ Achiever + progress, data = d)
  y <- stats::model.matrix(~ to - 1, data = d)
  k <- ncol(y)
  # baseline-category logit, first next state the reference; every coefficient (intercepts too) gets the
  # penalty 1 / (2 * 5^2) * beta^2, the negative log-prior of normal(0, 5)
  objective <- function(b) {
    eta <- cbind(0, x %*% matrix(b, ncol(x), k - 1))
    m <- apply(eta, 1, max)
    -sum(y * (eta - m - log(rowSums(exp(eta - m))))) + sum(b^2) / (2 * 5^2)
  }
  opt <- stats::optim(rep(0, ncol(x) * (k - 1)), objective, method = "BFGS",
                      control = list(maxit = 10000, reltol = 1e-14))
  beta <- matrix(opt$par, ncol(x), k - 1)
  x_high <- stats::model.matrix(~ Achiever + progress,
                                data = transform(d, Achiever = factor("High", levels = c("High", "Low"))))
  eta <- cbind(0, x_high %*% beta)
  p <- exp(eta) / rowSums(exp(eta))
  ref <- stats::setNames(numeric(length(tr_states)), tr_states)
  ref[levels(d$to)] <- colMeans(p)
  fit <- transition_regression(tr_trans, covariates = c("Achiever", "progress"), estimator = "penalized")
  # two optimisers of one smooth objective, each stopping at its own tolerance: agreement to about 1e-6
  expect_reference(unclass(predicted_network(fit, term = "Achiever", value = "High")$weights)["adapt", ], ref,
                   reference = "independent: penalized multinomial log-likelihood maximised with stats::optim()",
                   covers = "transition_regression()", quantity = "penalized predicted probability, adapt row",
                   tolerance = 1e-5)
})

test_that("the Firth fit equals brglm2::brmultinom() on the raw transitions", {
  skip_without_reference("brglm2")
  set.seed(7)
  small <- do.call(rbind, lapply(seq_len(30), function(i) {
    g <- if (i <= 15) "a" else "b"
    data.frame(id = i, step = seq_len(10), state = sample(c("A", "B", "C"), 10, replace = TRUE,
                                                          prob = if (g == "a") c(0.5, 0.3, 0.2) else c(0.2, 0.3, 0.5)),
               g = g)
  }))
  trans <- transition_data(build_ftna(small, action = "state", actor = "id", order = "step"))
  fit <- transition_regression(trans, covariates = "g", estimator = "firth")
  ref <- t(vapply(levels(trans$from), function(s) {
    d <- trans[trans$from == s, , drop = FALSE]
    d$to <- droplevels(d$to)
    m <- brglm2::brmultinom(to ~ g, data = d, type = "AS_mean")
    nd <- transform(d, g = factor("b", levels = c("a", "b")))
    out <- stats::setNames(numeric(3), levels(trans$from))
    out[m$lev] <- colMeans(stats::predict(m, newdata = nd, type = "probs"))
    out
  }, numeric(3)))
  expect_reference(unclass(predicted_network(fit, term = "g", value = "b")$weights), ref, reference = "brglm2",
                   covers = "transition_regression()", quantity = "Firth predicted probability, g = b",
                   tolerance = 1e-6)
})

test_that("p_adjusted is Storey's q-value and the summary counts the table", {
  set.seed(4)
  eff <- transition_effects(tr_fit, term = "Achiever", values = c("Low", "High"), iter = 20, adjust = "storey")
  p <- eff$p
  pi0 <- min(1, sum(p > 0.5) / (0.5 * length(p)))
  expect_reference(eff$p_adjusted, pmin(1, pi0 * stats::p.adjust(p, method = "BH")),
                   reference = "independent: Storey (2002) q-value with lambda = 0.5, from stats::p.adjust()",
                   covers = "transition_effects()", quantity = "Storey adjusted p-value", tolerance = 1e-12)
  s <- structure(summary(eff), class = "data.frame")
  d <- structure(eff, class = "data.frame")
  outside <- d$lower > 0 | d$upper < 0
  ref <- data.frame(from = d$from[outside], to = d$to[outside], difference = d$difference[outside])
  expect_reference(s[c("from", "to", "difference")], ref,
                   reference = "independent: the rows of the effects table whose interval excludes zero",
                   covers = "summary.net_transition_effects()", quantity = "effects summary", tolerance = 1e-12,
                   key = c("from", "to"))
})

test_that("curve summaries and effects agreement follow their definitions", {
  set.seed(5)
  curve <- transition_curve(tr_fit, term = "progress", at = c(0.2, 0.5, 0.8), iter = 2)
  s <- summary(curve)
  d <- structure(curve, class = "data.frame")
  start <- d$probability[d$value == 0.2][match(paste(s$from, s$to), paste(d$from, d$to)[d$value == 0.2])]
  end <- d$probability[d$value == 0.8][match(paste(s$from, s$to), paste(d$from, d$to)[d$value == 0.8])]
  expect_reference(s$change, end - start, reference = "independent: last minus first value of the curve",
                   covers = "summary.net_transition_curve()", quantity = "change along progress", tolerance = 1e-12)
  set.seed(6)
  a <- transition_effects(tr_fit, term = "Achiever", values = c("Low", "High"), iter = 10)
  set.seed(8)
  b <- transition_effects(tr_fit, term = "Achiever", values = c("Low", "High"), iter = 10)
  bb <- b[match(paste(a$from, a$to), paste(b$from, b$to)), ]
  ref <- data.frame(compared = nrow(a), correlation = stats::cor(a$difference, bb$difference),
                    same_verdict = mean(a$excludes_zero == bb$excludes_zero),
                    max_limit_diff = max(abs(c(a$lower - bb$lower, a$upper - bb$upper))))
  expect_reference(unlist(effects_agreement(a, b)[names(ref)]), unlist(ref),
                   reference = "independent: correlation and limit differences of two effects tables",
                   covers = "effects_agreement()", quantity = "agreement of two seeds", tolerance = 1e-12)
})

test_that("transition_scope counts transitions inside and across units as written from the definition", {
  set.seed(9)
  events <- data.frame(chat = rep(1:20, each = 15), message = rep(seq_len(100), each = 3),
                       code = sample(c("ask", "code", "explain", "example"), 300, replace = TRUE),
                       stamp = rep(seq_len(100), each = 3))
  events <- events[sample(nrow(events)), ]   # file order scrambled; time and the row id restore it
  events$row <- seq_len(nrow(events))
  scope <- transition_scope(events, action = "code", actor = "chat", unit = "message", time = "stamp", order = "row")
  # the definition: within each chat, events in time order (ties by row); consecutive pairs; a pair is inside a
  # unit when both events carry the same message
  pairs <- do.call(rbind, lapply(split(events, events$chat), function(e) {
    e <- e[order(e$stamp, e$row), ]
    data.frame(from = utils::head(e$code, -1), to = utils::tail(e$code, -1),
               within = utils::head(e$message, -1) == utils::tail(e$message, -1))
  }))
  ref <- stats::aggregate(within ~ from + to, data = pairs, FUN = function(v) c(n = length(v), w = sum(v)))
  ref <- data.frame(from = ref$from, to = ref$to, transitions = ref$within[, "n"], within = ref$within[, "w"])
  expect_reference(scope[c("from", "to", "transitions", "within")], ref,
                   reference = "independent: consecutive events per chat, compared by message",
                   covers = "transition_scope()", quantity = "transitions inside a unit", tolerance = 0,
                   key = c("from", "to"))
})

# Several configurations: 3 to 6 states, 30 to 120 sequences, a factor of 2 or 3 levels and a numeric
# covariate that both move the transitions, and the three estimators. Each row is refitted on its raw
# transitions with the estimator the package chose for it, and the g-computation is done from the refit.
tr_simulate <- function(seed) {
  set.seed(seed)
  k <- sample(3:6, 1); n <- sample(30:120, 1); len <- sample(8:20, 1); st <- LETTERS[seq_len(k)]
  levs <- c("g1", "g2", "g3")[seq_len(sample(2:3, 1))]
  g <- sample(levs, n, TRUE); x <- stats::runif(n)
  base <- matrix(stats::rexp(k * k), k, k)
  shift <- matrix(stats::rnorm(k * k, 0, 0.8), k, k)
  slope <- matrix(stats::rnorm(k * k, 0, 1.2), k, k)
  rows <- lapply(seq_len(n), function(i) {
    s <- character(len); s[1] <- sample(st, 1)
    for (t in 2:len) {   # each state depends on the previous one: sequential by construction
      a <- match(s[t - 1], st)
      s[t] <- sample(st, 1, prob = base[a, ] * exp(shift[a, ] * (match(g[i], levs) - 1) + slope[a, ] * x[i]))
    }
    data.frame(id = i, step = seq_len(len), state = s, g = g[i], x = x[i])
  })
  transition_data(build_ftna(do.call(rbind, rows), action = "state", actor = "id", order = "step"))
}

tr_reference_network <- function(trans, covariates, term, value, estimators, firth) {
  states <- levels(trans$from)
  t(vapply(states, function(s) {
    out <- stats::setNames(numeric(length(states)), states)
    d <- trans[trans$from == s, , drop = FALSE]
    if (!nrow(d)) return(out)
    d$to <- droplevels(d$to)
    if (nlevels(d$to) < 2L) {
      out[levels(d$to)] <- 1
      return(out)
    }
    used <- covariates[vapply(covariates, function(v) length(unique(d[[v]])) > 1L, logical(1))]
    f <- stats::as.formula(paste("to ~", if (length(used)) paste(used, collapse = " + ") else "1"))
    m <- if (firth) brglm2::brmultinom(f, data = d, type = "AS_mean") else
      nnet::multinom(f, data = d, decay = if (identical(estimators[[s]], "penalized")) 1 / (2 * 5^2) else 0,
                     trace = FALSE, maxit = 5000, reltol = 1e-12)
    nd <- d
    nd[[term]] <- if (is.numeric(trans[[term]])) value else
      factor(rep(value, nrow(d)), levels = sort(unique(as.character(trans[[term]]))))
    if (!is.numeric(trans[[term]]) && !value %in% as.character(d[[term]])) return(out * NA)
    p <- stats::predict(m, newdata = nd, type = "probs")
    if (is.null(dim(p))) p <- cbind(1 - p, p)
    out[m$lev] <- colMeans(matrix(p, nrow = nrow(d)))
    out
  }, numeric(length(states))))
}

test_that("predicted networks and contrasts equal raw refits over several configurations", {
  skip_without_reference("brglm2")
  invisible(lapply(seq_len(12), function(i) {
    trans <- tr_simulate(100 + i)
    estimator <- c("auto", "penalized", "firth")[1 + (i %% 3)]
    term <- if (i %% 2) "g" else "x"
    values <- if (term == "g") sort(unique(trans$g))[1:2] else c(0.2, 0.8)
    fit <- transition_regression(trans, covariates = c("g", "x"), estimator = estimator)
    est <- stats::setNames(summary(fit)$estimator, summary(fit)$from)
    reference <- if (estimator == "firth") "brglm2" else "nnet"
    refs <- lapply(values, function(v) tr_reference_network(trans, c("g", "x"), term, v, est, estimator == "firth"))
    # two fits of one likelihood (aggregated counts against raw transitions), each stopping at its own
    # tolerance: probabilities agree to about 1e-7 (largest seen over 36 cases: 2e-7)
    expect_reference(unclass(predicted_network(fit, term = term, value = values[2])$weights), refs[[2]],
                     reference = reference, covers = c("transition_regression()", "predicted_network()"),
                     quantity = sprintf("predicted probability, configuration %d (%s, %s)", i, estimator, term),
                     tolerance = 1e-5)
    set.seed(i)
    eff <- transition_effects(fit, term = term, values = values, iter = 2, min_probability = 0, sort = FALSE)
    diff <- refs[[2]] - refs[[1]]
    expect_reference(structure(eff, class = "data.frame")[c("from", "to", "difference")],
                     data.frame(from = eff$from, to = eff$to, difference = diff[cbind(eff$from, eff$to)]),
                     reference = reference, covers = "transition_effects()",
                     quantity = sprintf("contrast, configuration %d (%s, %s)", i, estimator, term),
                     tolerance = 1e-5, key = c("from", "to"))
  }))
})
