# The numerical core of transition regression: the model of each origin state on its counted
# covariate patterns, the predicted transition matrix, and the rows of a bootstrap draw.
#
# tna holds a copy of this file as R/transition_regression_core.R, written from this one by
# local_testing_and_equivalence/sync-rtna-core.R (private names without the leading dot). Change
# the code here and run that script: the copy is never edited by hand.

# normal(0, 5) prior: nnet's decay adds decay * sum(beta^2) to the negative log-likelihood
.tr_penalty_decay <- 1 / (2 * 5^2)

# Mean and standard deviation of each numeric covariate over one state's departures. A
# factor's 0/1 columns have no units and stay as they are.
.tr_standardizer <- function(d, standardize = TRUE) {
  if (!standardize) return(list(center = numeric(0), scale = numeric(0)))
  numeric_vars <- names(d)[vapply(d, is.numeric, logical(1))]
  list(center = vapply(d[numeric_vars], mean, numeric(1)),
       scale = vapply(d[numeric_vars], stats::sd, numeric(1)))
}

# The matrix taking coefficients in original units (intercept first) to those on the
# standardized covariates: a slope is multiplied by the standard deviation, and the
# intercept moves to the covariate means.
.tr_unit_matrix <- function(terms, map) {
  to <- diag(length(terms))
  dimnames(to) <- list(terms, terms)
  at <- match(names(map$center), gsub("`", "", terms, fixed = TRUE))
  to[cbind(at, at)] <- map$scale
  to[1L, at] <- map$center
  to
}

# A fit on standardized covariates, its coefficients written in original units. A multinom's weights written in original units.
# nnet stores one block per output: an unused bias, then the coefficients.
.tr_original_units <- function(m, map) {
  if (inherits(m, "brmultinom")) {
    if (length(map$center)) {   # one block per next state, the nuisance parameters aside
      back <- solve(.tr_unit_matrix(m$coefNames, map))
      m$coefficients[m$ofInterest] <- back %*% matrix(m$coefficients[m$ofInterest], nrow = length(m$coefNames))
    }
    m$standardizer <- map
    return(m)
  }
  if (length(map$center)) {
    back <- solve(.tr_unit_matrix(m$vcoefnames, map))
    blocks <- matrix(m$wts, nrow = length(m$vcoefnames) + 1L)
    blocks[-1L, ] <- back %*% blocks[-1L, , drop = FALSE]
    m$wts <- as.vector(blocks)
  }
  m$standardizer <- map
  m
}

# The rows of `trans` that leave each state, in the order of the data.
.tr_state_rows <- function(trans) split(seq_len(nrow(trans)), trans$from)

# Columns of `trans` at `rows`, as a list of vectors. Subsetting the data frame itself was a
# fifth of a bootstrap draw.
.tr_columns <- function(trans, rows, cols) lapply(unclass(trans)[cols], function(v) v[rows])

# One code per value, ordered and grouped as as.factor() does it: values written alike by
# as.character() share a code, and a missing value has none.
.tr_factor_codes <- function(v) {
  distinct <- unique(v)
  written <- as.character(distinct)
  codes <- match(written, unique(written[order(distinct)]))[match(v, distinct)]
  codes[is.na(v)] <- NA_integer_
  codes
}

# The distinct rows of `cols` (a list of equally long columns) and how often each occurs:
# `rows` is the first row of each, `n` its count. Order and grouping are those of
# stats::aggregate(list(.n = ones), cols, sum), which this replaces (it took a fifth to a
# third of a bootstrap draw): the first column varies fastest, values are grouped as
# as.factor() groups them, and a row with a missing value is left out.
.tr_pattern_counts <- function(cols) {
  codes <- lapply(unname(cols), .tr_factor_codes)
  complete <- which(Reduce(`&`, lapply(codes, function(k) !is.na(k))))
  if (!length(complete)) return(list(rows = integer(0), n = integer(0)))
  codes <- lapply(codes, function(k) k[complete])
  ord <- do.call(order, c(rev(codes), list(method = "radix")))   # stable: a pattern's first row leads it
  changes <- lapply(codes, function(k) k[ord[-1L]] != k[ord[-length(ord)]])
  starts <- which(c(TRUE, Reduce(`|`, changes)))
  list(rows = complete[ord[starts]], n = diff(c(starts, length(ord) + 1L)))
}

# The distinct rows of `cols` (a list of columns of `n` values, possibly no column), compared
# exactly: `rows` is the first row of each, `id` the distinct row that each row equals.
.tr_distinct_rows <- function(cols, n) {
  id <- Reduce(function(id, v) {
    k <- if (is.factor(v)) as.integer(v) else v
    k <- match(k, unique(k))
    key <- (id - 1) * max(k) + k     # a double: exact for any number of rows
    match(key, unique(key))
  }, cols, rep(1L, n))
  list(rows = which(!duplicated(id)), id = id)
}

# Firth's fit of one state's model (brglm2::brmultinom(), mean bias reduction) on one row for
# each distinct covariate row, with the counts of the next states as a matrix. It is the same
# model as one row for each covariate row and next state, but brglm2 gives every row a
# nuisance parameter, and with a continuous covariate those rows took 20 to 26 times as long
# (one state, 1,148 rows against 412: 121 s against 4.7 s).
.tr_firth_fit <- function(f, d, used, map, coding) {
  distinct <- .tr_distinct_rows(d[used], length(d$to))
  n <- length(distinct$rows)
  by_row <- list2DF(lapply(d[used], function(v) v[distinct$rows]), nrow = n)
  by_row[names(map$center)] <- Map(function(v, m, s) (v - m) / s, by_row[names(map$center)], map$center, map$scale)
  by_row$to <- matrix(tabulate(distinct$id + (as.integer(d$to) - 1L) * n, n * nlevels(d$to)), nrow = n,
                      dimnames = list(NULL, levels(d$to)))
  m <- brglm2::brmultinom(f, data = by_row, contrasts = coding, type = "AS_mean")
  # brglm2 measures its deviance from a model with a parameter for every row, so it depends on
  # how the rows are laid out: summary() reports minus twice the log-likelihood
  seen <- by_row$to > 0
  m$deviance <- -2 * sum(by_row$to[seen] * log(stats::fitted(m)[seen]))
  m
}

# `rows`: the rows of `trans` that each state's model is fitted on, a list named by state.
# A bootstrap draw passes the rows it drew, so that no resampled data frame is built.
.tr_fit_rows <- function(trans, covariates, estimator, standardize = TRUE, rows = .tr_state_rows(trans)) {
  states <- levels(trans$from)
  if (length(estimator) == 1L) estimator <- stats::setNames(rep(estimator, length(states)), states)
  fits <- lapply(states, function(s) {
    if (!length(rows[[s]])) return(list(empty = TRUE))     # state never left
    d <- .tr_columns(trans, rows[[s]], c("to", covariates))
    d$to <- droplevels(d$to)
    if (nlevels(d$to) < 2L) return(list(single = levels(d$to)))
    # a covariate with one value among this state's departures has no effect to estimate
    used <- covariates[vapply(covariates, function(v) length(unique(d[[v]])) > 1L, logical(1))]
    # a level that never occurs among these departures has no coefficient to estimate
    d[used] <- lapply(d[used], function(v) if (is.factor(v)) droplevels(v) else v)
    f <- stats::as.formula(paste("to ~", if (length(used)) paste(sprintf("`%s`", used), collapse = " + ") else "1"))
    environment(f) <- environment()
    # every level against the first one, whatever the session's contrasts option
    categorical <- used[!vapply(used, function(v) is.numeric(d[[v]]), logical(1))]
    coding <- if (length(categorical)) stats::setNames(rep(list("contr.treatment"), length(categorical)), categorical)
    # fitted on counts: one row per covariate pattern and next state, weighted by its count.
    # The counts are looked up in the data first, so their name must not be a covariate's.
    pattern <- .tr_pattern_counts(d[c("to", used)])
    .nestimate_counts <- pattern$n
    counts <- list2DF(lapply(d[c("to", used)], function(v) v[pattern$rows]))
    # fitted on the standardized covariates and reported in the original units: the prior, and
    # the optimiser's path, then do not depend on a covariate's units or origin (a year)
    map <- .tr_standardizer(d[used], standardize)
    standardized <- counts
    standardized[names(map$center)] <- Map(function(v, m, s) (v - m) / s, counts[names(map$center)], map$center, map$scale)
    ml <- function(decay = 0) {
      m <- nnet::multinom(f, data = standardized, weights = .nestimate_counts, contrasts = coding, decay = decay,
                          trace = FALSE, maxit = 5000, reltol = 1e-12)
      m$call$data <- quote(counts)
      .tr_original_units(m, map)
    }
    switch(estimator[[s]],
           firth = .tr_original_units(.tr_firth_fit(f, d, used, map, coding), map),
           penalized = ml(.tr_penalty_decay),
           multinom = ml(),
           auto = {
             m <- ml()
             if (!identical(as.integer(m$convergence), 0L)) ml(.tr_penalty_decay) else m
           })
  })
  names(fits) <- states
  fits
}

.tr_predict_row <- function(fit, newdata, targets) {
  out <- matrix(0, nrow(newdata), length(targets), dimnames = list(NULL, targets))
  if (isTRUE(fit$empty)) return(out * NA_real_)
  if (!is.null(fit$single)) {
    out[, fit$single] <- 1
    return(out)
  }
  # predict() dispatches to nnet's (or brglm2's) method, which is registered only once its
  # namespace is loaded: a fit restored with readRDS() or from a knitr cache in a new session
  # would otherwise find no method
  loadNamespace(if (inherits(fit, "brmultinom")) "brglm2" else "nnet")
  p <- stats::predict(fit, newdata = newdata, type = "probs")
  # two next states: nnet gives the probability of the second only; brglm2 gives both, also
  # for a single row
  one_each <- is.null(dim(p)) && length(fit$lev) == 2L && length(p) == nrow(newdata)
  p <- if (one_each) cbind(1 - p, p) else matrix(p, nrow = nrow(newdata))
  out[, fit$lev] <- p
  out
}

# Predicted transition matrix with the covariates in `values` (a named list) fixed, the
# others at their observed values, averaged over each state's departures (g-computation).
# A factor level absent among a state's departures cannot be predicted: that row is NA.
.tr_marginal_matrix <- function(fits, trans, covariates, values = list(), rows = .tr_state_rows(trans)) {
  states <- levels(trans$from)
  categorical <- vapply(names(values), function(v) is.factor(trans[[v]]) || is.character(trans[[v]]), logical(1))
  fixed <- lapply(stats::setNames(nm = names(values)), function(v) {
    if (!categorical[[v]]) return(values[[v]])
    factor(as.character(values[[v]]), levels = if (is.factor(trans[[v]])) levels(trans[[v]]) else sort(unique(trans[[v]])))
  })
  free <- setdiff(covariates, names(values))
  out <- lapply(states, function(s) {
    r <- rows[[s]]
    if (!length(r)) return(rep(NA_real_, length(states)))
    present <- vapply(names(values)[categorical], function(v)
      as.character(values[[v]]) %in% as.character(unique(trans[[v]][r])), logical(1))
    if (!all(present)) return(rep(NA_real_, length(states)))
    # departures with the same covariates have the same prediction: one prediction for each
    # distinct row, read back for every departure (predicting them all was a third of a draw)
    free_cols <- .tr_columns(trans, r, free)
    distinct <- .tr_distinct_rows(free_cols, length(r))
    newdata <- list2DF(c(lapply(free_cols, function(v) v[distinct$rows]),
                         lapply(fixed, rep, times = length(distinct$rows))), nrow = length(distinct$rows))
    colMeans(.tr_predict_row(fits[[s]], newdata, states)[distinct$id, , drop = FALSE])
  })
  matrix(unlist(out), length(states), byrow = TRUE, dimnames = list(states, states))
}

# The rows of each resampling unit among the departures from each state: a list named by
# origin state, each with one element per unit, the units in the order of split().
.tr_unit_rows <- function(trans, actor) {
  unit <- as.factor(trans[[actor]])[, drop = TRUE]
  lapply(.tr_state_rows(trans), function(r) unname(split(r, unit[r])))
}

# One bootstrap draw: the units are drawn with replacement, and each origin state gets the
# rows of their departures, unit after unit in the order drawn.
.tr_resample_rows <- function(units) {
  n_units <- length(units[[1L]])
  draw <- sample(n_units, n_units, replace = TRUE)
  lapply(units, function(u) unlist(u[draw], use.names = FALSE))
}
