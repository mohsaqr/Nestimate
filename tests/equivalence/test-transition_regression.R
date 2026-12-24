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

# Right-hand side of a reference: each numeric covariate standardized over the departures `d`, written into the formula
# with its constants, so predict() applies them to new data. The package's prior is on these coefficients; the
# predictions of a fit without a prior do not depend on them.
tr_rhs <- function(d, covariates) {
  if (!length(covariates)) return("1")
  paste(vapply(covariates, function(v) {
    if (!is.numeric(d[[v]])) return(v)
    sprintf("I((%s - %.17g) / %.17g)", v, mean(d[[v]]), stats::sd(d[[v]]))
  }, character(1)), collapse = " + ")
}

# Coefficients of a tr_rhs() reference in the original units of its numeric covariates: slope / sd, and the intercept
# moved by slope * mean.
tr_raw_units <- function(cf, d) {
  for (v in names(d)[vapply(d, is.numeric, logical(1))]) {
    at <- which(startsWith(colnames(cf), sprintf("I((%s - ", v)))
    if (!length(at)) next
    colnames(cf)[at] <- v
    cf[, v] <- cf[, v] / stats::sd(d[[v]])
    cf[, "(Intercept)"] <- cf[, "(Intercept)"] - cf[, v] * mean(d[[v]])
  }
  cf
}

# One reference fit per current state on its raw departures; `penalized` rows get nnet's decay of a
# normal(0, 5) prior, the estimator the package chose for that row (read from summary()).
tr_ref_fits <- function(trans, covariates, estimators) {
  stats::setNames(lapply(levels(trans$from), function(s) {
    d <- trans[trans$from == s, , drop = FALSE]
    d$to <- droplevels(d$to)
    f <- stats::as.formula(paste("to ~", tr_rhs(d, covariates)))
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
  # A penalized row's deviance includes the decay penalty, as nnet reports it; both fits stop at a relative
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
  # the prior is on the coefficients of the standardized covariate
  d$progress <- (d$progress - mean(d$progress)) / stats::sd(d$progress)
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
    f <- stats::as.formula(paste("to ~", tr_rhs(d, used)))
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

# coef(), logLik(), nobs(): the coefficients, log-likelihood and counts of the per-row nnet fits on the raw
# transitions. The log-likelihood is unpenalized under every estimator: the sum of the log probability the reference
# fit gives each observed destination (nnet's deviance of a penalized row includes the decay penalty).
test_that("coefficients, log-likelihood and the number of transitions equal the raw nnet fits", {
  ref_coef <- do.call(rbind, lapply(names(tr_ref), function(s) {
    m <- tr_ref[[s]]$model
    cf <- stats::coef(m)
    if (is.null(dim(cf))) cf <- matrix(cf, nrow = 1L, dimnames = list(m$lev[2L], names(cf)))
    cf <- tr_raw_units(cf, tr_ref[[s]]$data)
    data.frame(from = s, to = rep(rownames(cf), times = ncol(cf)), term = rep(colnames(cf), each = nrow(cf)),
               estimate = as.vector(cf))
  }))
  # Both fits stop at a relative change of 1e-12 in the deviance; coefficients agree to about 1e-5.
  expect_reference(coef(tr_fit)[c("from", "to", "term", "estimate")], ref_coef, reference = "nnet",
                   covers = "coef.net_transition_regression()", quantity = "coefficient", tolerance = 1e-4,
                   key = c("from", "to", "term"))
  # with penalised rows logLik() warns that the degrees of freedom are approximate: expected, and checked
  warned <- FALSE
  ll <- withCallingHandlers(logLik(tr_fit), nestimate_penalized_df = function(w) {
    warned <<- TRUE
    invokeRestart("muffleWarning")
  })
  expect_identical(warned, any(tr_est == "penalized"))
  ref_ll <- sum(vapply(tr_ref, function(r) {
    m <- r$model
    p <- stats::predict(m, newdata = r$data, type = "probs")
    p <- if (is.null(dim(p))) cbind(1 - p, p) else p
    p <- matrix(p, ncol = length(m$lev), dimnames = list(NULL, m$lev))
    sum(log(p[cbind(seq_len(nrow(r$data)), match(as.character(r$data$to), m$lev))]))
  }, numeric(1)))
  ref_df <- sum(vapply(tr_ref, function(r) length(stats::coef(r$model)), numeric(1)))
  expect_reference(c(loglik = as.numeric(ll), df = attr(ll, "df")),
                   c(loglik = ref_ll, df = ref_df), reference = "nnet",
                   covers = "logLik.net_transition_regression()", quantity = "log-likelihood and parameters",
                   tolerance = 1e-7, measure = "relative")
  expect_reference(nobs(tr_fit), nrow(tr_trans), reference = "independent: rows of the raw transition table",
                   covers = "nobs.net_transition_regression()", quantity = "transitions", tolerance = 0)
})

# transition_cv(): actors split into folds by one sample() of the fold labels (the first draw after set.seed());
# each fold's transitions are predicted by nnet refits on the other folds' raw transitions, with each row's
# estimator as "auto" chooses it on those folds, and scored by minus the mean log probability of the observed destination.
tr_ref_cv <- function(trans, covariates, fold, folds, epsilon = 1e-6) {
  states <- levels(trans$from)
  parts <- lapply(seq_len(folds), function(k) {
    train <- trans[fold != k, , drop = FALSE]
    chosen <- summary(transition_regression(train, covariates = if (length(covariates)) covariates, actor = "Group"))
    estimators <- stats::setNames(chosen$estimator, chosen$from)
    do.call(rbind, lapply(states, function(s) {
      test <- which(fold == k & trans$from == s)
      if (!length(test)) return(NULL)
      d <- train[train$from == s, , drop = FALSE]
      d$to <- droplevels(d$to)
      observed <- as.character(trans$to[test])
      probability <- if (!nrow(d)) {
        rep(0, length(test))
      } else if (nlevels(d$to) == 1L) {
        as.numeric(observed == levels(d$to))
      } else {
        f <- stats::as.formula(paste("to ~", tr_rhs(d, covariates)))
        decay <- if (identical(estimators[[s]], "penalized")) 1 / (2 * 5^2) else 0
        m <- nnet::multinom(f, data = d, decay = decay, trace = FALSE, maxit = 5000, reltol = 1e-12)
        p <- stats::predict(m, newdata = trans[test, , drop = FALSE], type = "probs")
        p <- if (is.null(dim(p))) cbind(1 - p, p) else p
        p <- matrix(p, ncol = length(m$lev), dimnames = list(NULL, m$lev))
        col <- match(observed, m$lev)
        ifelse(is.na(col), 0, p[cbind(seq_along(test), col)])
      }
      data.frame(row = test, probability = probability)
    }))
  })
  scored <- do.call(rbind, parts)
  mean(-log(pmax(scored$probability, epsilon)))
}

test_that("held-out log loss equals nnet refits on the other folds", {
  plain <- transition_regression(tr_net, actor = "Group")
  trans <- tr_fit$transitions
  set.seed(11)
  cv <- transition_cv(plain = plain, full = tr_fit, folds = 3, iter = 50)
  set.seed(11)
  ids <- unique(as.character(trans$Group))
  fold_of <- stats::setNames(sample(rep_len(seq_len(3), length(ids))), ids)
  fold <- unname(fold_of[as.character(trans$Group)])
  ref <- c(plain = tr_ref_cv(trans, character(0), fold, 3),
           full = tr_ref_cv(trans, c("Achiever", "progress"), fold, 3))
  expect_reference(data.frame(model = cv$model, log_loss = cv$log_loss, difference = cv$difference),
                   data.frame(model = names(ref), log_loss = unname(ref), difference = unname(ref - ref[["plain"]])),
                   reference = "nnet", covers = "transition_cv()", quantity = "held-out log loss, 3 folds",
                   tolerance = 1e-5, key = "model")
})

# simulate(): every simulated sequence starts in the observed first state, so the first simulated step from each
# sequence is a draw from the fitted probabilities at that step's covariates. Pooled over copies, the share of each
# destination per origin is the mean of the raw nnet fits' predicted probabilities over those first steps. Monte
# Carlo: tolerance 4 standard errors of a share, sqrt(0.25 / n) for the origin with the fewest draws.
test_that("simulated first steps follow the predicted probabilities of the raw nnet fits", {
  trans <- tr_fit$transitions
  nsim <- 200L
  sims <- simulate(tr_fit, nsim = nsim, seed = 7)
  first_position <- tapply(trans$position, trans$sequence, min)
  first <- trans[trans$position == first_position[as.character(trans$sequence)], , drop = FALSE]
  drawn <- sims[sims$position == first_position[as.character(sims$sequence)], , drop = FALSE]
  found <- as.data.frame(prop.table(table(from = drawn$from, to = drawn$to), 1L), responseName = "share")
  expected <- do.call(rbind, lapply(names(tr_ref), function(s) {
    rows <- first[first$from == s, , drop = FALSE]
    if (!nrow(rows)) return(NULL)
    m <- tr_ref[[s]]$model
    p <- stats::predict(m, newdata = rows, type = "probs")
    p <- if (is.null(dim(p))) cbind(1 - p, p) else p
    p <- matrix(p, ncol = length(m$lev), dimnames = list(NULL, m$lev))
    share <- stats::setNames(numeric(length(tr_states)), tr_states)
    share[m$lev] <- colMeans(p)
    data.frame(from = s, to = tr_states, share = unname(share))
  }))
  found <- found[found$from %in% expected$from, ]
  smallest <- min(table(first$from)[unique(expected$from)]) * nsim
  expect_reference(found[c("from", "to", "share")], expected, reference = "nnet",
                   covers = "simulate.net_transition_regression()", quantity = "share of destinations, first step",
                   tolerance = 4 * sqrt(0.25 / smallest), key = c("from", "to"))
})

# within_between: the covariate split into its mean over the actor's departures from each origin state and the
# deviation (Curran & Bauer, 2011); the reference builds the two columns with stats::ave() and refits with nnet.
test_that("the within-between split equals nnet fits on the two columns built by hand", {
  fit <- transition_regression(tr_net, covariates = c("Achiever", "progress"), actor = "Group",
                               within_between = "progress")
  trans <- tr_trans
  trans$progress_between <- stats::ave(trans$progress, as.character(trans$Group), as.character(trans$from))
  trans$progress_within <- trans$progress - trans$progress_between
  est <- stats::setNames(summary(fit)$estimator, summary(fit)$from)
  ref <- tr_ref_fits(trans, c("Achiever", "progress_between", "progress_within"), est)
  ref_coef <- do.call(rbind, lapply(names(ref), function(s) {
    m <- ref[[s]]$model
    cf <- stats::coef(m)
    if (is.null(dim(cf))) cf <- matrix(cf, nrow = 1L, dimnames = list(m$lev[2L], names(cf)))
    cf <- tr_raw_units(cf, ref[[s]]$data)
    data.frame(from = s, to = rep(rownames(cf), times = ncol(cf)), term = rep(colnames(cf), each = nrow(cf)),
               estimate = as.vector(cf))
  }))
  expect_reference(coef(fit)[c("from", "to", "term", "estimate")], ref_coef, reference = "nnet",
                   covers = c("transition_regression()", "coef.net_transition_regression()"),
                   quantity = "coefficient, within-between split", tolerance = 1e-4, key = c("from", "to", "term"))
})

test_that("the effects table read with as.data.frame() carries the g-computed contrasts", {
  set.seed(4)
  eff <- transition_effects(tr_fit, term = "progress", values = c(0.2, 0.8), iter = 2, sort = FALSE)
  lo <- t(vapply(tr_ref, tr_ref_row, numeric(length(tr_states)), term = "progress", value = 0.2, states = tr_states))
  hi <- t(vapply(tr_ref, tr_ref_row, numeric(length(tr_states)), term = "progress", value = 0.8, states = tr_states))
  table <- as.data.frame(eff)
  expect_reference(table[c("from", "to", "difference")],
                   data.frame(from = table$from, to = table$to, difference = (hi - lo)[cbind(table$from, table$to)]),
                   reference = "nnet", covers = "as.data.frame.net_transition_effects()",
                   quantity = "contrast progress 0.8 - 0.2", tolerance = 1e-5, key = c("from", "to"))
})

# summary.net_transition_mixed(): per origin state, the spread of the actor and unit random intercepts of the
# Poisson form of the multinomial logit (counts per sequence and next state, sequence intercepts integrated out as
# random intercepts with a standard deviation held at 20, next-state
# intercepts and next-state by covariate slopes, random intercepts per actor and per unit within it for every next
# state; MAP under normal(0, 5) on the fixed effects and gamma(1, 2) on the SDs). The reference fits that model with
# glmmTMB directly from the raw transitions of twelve teams (six of each achievement level), and derives the shares of variance
# sd^2 / (sd_actor^2 + sd_unit^2 + pi^2 / 6) from the definition.
test_that("random-intercept spreads and variance shares equal glmmTMB fitted from the raw transitions", {
  skip_without_reference("glmmTMB")
  small <- build_ftna(subset(group_regulation_long, Group %in% c(95:100, 101:106)), action = "Action", actor = "Actor", time = "Time")
  fit <- transition_regression(small, covariates = "Achiever", actor = "Group", mixed = TRUE)
  trans <- transition_data(small)
  origins <- c("consensus", "plan")
  priors <- data.frame(prior = c("normal(0, 5)", "gamma(1, 2)"), class = c("fixef", "ranef_sd"))
  expected <- do.call(rbind, lapply(origins, function(s) {
    d <- trans[trans$from == s, , drop = FALSE]
    to_levels <- sort(unique(as.character(d$to)))
    units <- unique(d[c("sequence", "Group", "Achiever")])
    grid <- merge(units, data.frame(to = to_levels), by = NULL)
    counts <- table(factor(d$sequence, levels = units$sequence), factor(as.character(d$to), levels = to_levels))
    grid$n <- as.vector(counts[cbind(match(grid$sequence, rownames(counts)), match(grid$to, colnames(counts)))])
    design <- stats::model.matrix(~ to * Achiever, transform(grid, to = factor(to, levels = to_levels),
                                                            Achiever = factor(Achiever)))
    grid$X <- design[, grepl("^to", colnames(design)), drop = FALSE]
    grid$sequence <- factor(grid$sequence)
    grid$actor_to <- paste(grid$Group, grid$to)
    grid$unit_to <- paste(grid$Group, grid$sequence, grid$to)
    m <- glmmTMB::glmmTMB(n ~ 0 + X + (1 | sequence) + (1 | actor_to) + (1 | unit_to), family = stats::poisson,
                          data = grid, priors = priors, start = list(theta = c(log(20), 0, 0)),
                          map = list(theta = factor(c(NA, 1, 2))))
    sd <- sqrt(unlist(glmmTMB::VarCorr(m)$cond))
    total <- sd[["actor_to"]]^2 + sd[["unit_to"]]^2 + pi^2 / 6
    data.frame(from = s, transitions = nrow(d), sd_actor = sd[["actor_to"]], sd_unit = sd[["unit_to"]],
               share_actor = sd[["actor_to"]]^2 / total, share_unit = sd[["unit_to"]]^2 / total)
  }))
  found <- subset(summary(fit), from %in% origins,
                  select = c(from, transitions, sd_actor, sd_unit, share_actor, share_unit))
  # The same model and optimizer on the same data: agreement to the optimizer's tolerance.
  expect_reference(found, expected, reference = "glmmTMB",
                   covers = c("transition_regression()", "summary.net_transition_mixed()"),
                   quantity = "random-intercept spreads and variance shares", tolerance = 1e-6, key = "from")
})
