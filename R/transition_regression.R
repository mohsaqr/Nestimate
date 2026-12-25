utils::globalVariables(c("value", "probability", "edge", "lower", "upper", "difference", "direction",
                         "evidence", "panel"))

# Transition regression: one multinomial logit of the next state per current state,
# with covariates. With no covariates the fitted probabilities are the relative TNA
# weights. Predicted networks average the fitted probabilities over each state's
# observed departures (g-computation); contrasts get cluster-bootstrap intervals.

# ---------------------------------------------------------------------------
# Transitions as a table
# ---------------------------------------------------------------------------

#' Transitions of a sequence network, one row per transition
#'
#' Turns a transition network into a table with one row per observed
#' transition: the state it leaves, the state it enters, the covariates of its
#' sequence and its position. This is the table [transition_regression()]
#' fits, and it is returned so the data the model sees can be inspected.
#'
#' @param net A network built from sequences: a `netobject` of counts
#'   ([build_ftna()]) or row proportions ([build_tna()]), a `netobject_group`
#'   (`build_network(group = )`, [cluster_network()]) or a `net_clustering`
#'   ([build_clusters()]). A model of the tna package is read in the same way:
#'   `tna::tna()` and `tna::ftna()` as a network, `tna::group_model()` as a
#'   grouped network. Its covariates are the columns that `tna::prepare_data()`
#'   kept, so a model built from sequences alone has none. A group or cluster
#'   becomes a covariate column named after the grouping
#'   (`attr(net, "group_col")`, e.g. `"cluster"`).
#' @param covariate_data Optional data frame of covariates kept outside the
#'   network, such as one row per student, joined to the transitions by `by`.
#' @param by Character. The key column(s) shared by the network's metadata and
#'   `covariate_data`. Each key must appear once in `covariate_data`.
#' @param session_progress Optional `c(session = , within = )`, two column
#'   names. Adds `session_progress`: the position of a session among the
#'   sessions of its `within` unit, divided by their number. Sessions are ordered
#'   by the number that ends their id.
#'
#' @return A data frame with one row per transition: `sequence`, `position`
#'   (the column of the state the transition leaves), `from`, `to` (factors
#'   over the network's states), the network's metadata, the columns of
#'   `covariate_data`, `progress` (`position` divided by the number of
#'   transitions of the sequence) and `session_progress` when requested. A
#'   transition is a pair of adjacent observed states, so a sequence with a
#'   missing position has fewer transitions than columns: `position` is then
#'   not the rank of the transition, and `progress` can exceed 1. For
#'   example, the sequence `NA, A, B, A` gives two transitions, at positions 2
#'   and 3, with `progress` 1 and 1.5; without missing positions, `position`
#'   1 is the first transition and `progress` runs up to 1.
#'
#' @details A metadata column named `sequence`, `position`, `from`, `to` or
#'   `progress` is left out, with a warning of class `nestimate_column_clash`,
#'   because the table computes a column of that name; rename it to keep it.
#'
#'   A tna model that keeps no sequences raises an error of class
#'   `nestimate_tna_unrebuilt`. The network's weights must be the counts or the row proportions of
#'   its adjacent transitions; any other weighting (attention, co-occurrence,
#'   windows, start or end states) raises an error of class
#'   `nestimate_not_transition_counts`. A key in `by` without a row in
#'   `covariate_data` gives missing covariates and a message; duplicated keys
#'   (`nestimate_duplicate_key`), missing or absent key columns
#'   (`nestimate_bad_key`) and covariate columns already in the metadata
#'   (`nestimate_column_clash`) are errors. Several grouping columns are
#'   restored by splitting the group names on `"-"`; a value that contains
#'   `"-"` raises `nestimate_ambiguous_group`.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' head(transition_data(net))
#'
#' @seealso [transition_regression()]
#' @export
transition_data <- function(net, covariate_data = NULL, by = NULL, session_progress = NULL) {
  net <- .tna_input(net, "transition_data()", need_data = TRUE)
  if (inherits(net, "net_clustering")) net <- build_network(net)
  out <- if (inherits(net, "netobject_group")) .tr_group_transitions(net) else .tr_net_transitions(net)
  if (!is.null(covariate_data)) out <- .tr_join_covariates(out, covariate_data, by)
  if (!is.null(session_progress)) out <- .tr_session_progress(out, session_progress)
  rownames(out) <- NULL
  out
}

.tr_net_transitions <- function(net) {
  if (!inherits(net, "netobject") || !is.data.frame(net$data)) {
    stop(errorCondition(
      "`net` must be a network built from sequences (build_ftna(), build_tna(), a grouped network or a clustering), with its data.",
      class = "nestimate_bad_input", call = NULL))
  }
  states <- colnames(net$weights)
  seqs <- as.matrix(net$data)
  n_pos <- ncol(seqs)
  from <- seqs[, -n_pos, drop = FALSE]
  to <- seqs[, -1L, drop = FALSE]
  keep <- !is.na(from) & !is.na(to)
  where <- which(keep, arr.ind = TRUE)
  meta <- net$metadata %||% data.frame(row.names = seq_len(nrow(seqs)))
  stopifnot("metadata rows must match sequences" = nrow(meta) == nrow(seqs))
  out <- data.frame(sequence = where[, "row"], position = where[, "col"],
                    from = factor(from[keep], levels = states),
                    to = factor(to[keep], levels = states))
  taken <- intersect(names(meta), c(names(out), "progress"))
  if (length(taken)) {
    warning(warningCondition(sprintf(paste(
      "The metadata column(s) %s have the name of a column that the table of transitions computes itself",
      "and are left out. Rename them to use them as covariates."), paste(taken, collapse = ", ")),
      class = "nestimate_column_clash"))
  }
  out <- cbind(out, meta[out$sequence, setdiff(names(meta), c(".session_label", taken)), drop = FALSE])
  out <- out[order(out$sequence, out$position), , drop = FALSE]
  out$progress <- out$position / stats::ave(out$position, out$sequence, FUN = length)
  rownames(out) <- NULL
  # The rows must recount the network: its counts, or for a relative network its row
  # proportions. Other weightings are not counts of adjacent transitions.
  counts <- unclass(table(out$from, out$to))
  shares <- counts / pmax(rowSums(counts), 1)
  w <- unclass(net$weights)
  same <- function(a) isTRUE(all.equal(a, w, check.attributes = FALSE))
  if (!same(counts) && !same(shares)) {
    stop(errorCondition(sprintf(paste0(
      "The network's weights (method \"%s\") are neither the counts nor the row proportions ",
      "of its adjacent transitions. Build it with build_ftna() or build_tna(), without ",
      "start or end states or windows."), net$method %||% "unknown"),
      class = "nestimate_not_transition_counts", call = NULL))
  }
  out
}

# Stack the transitions of every network of a group. build_network(group =) drops the
# grouping column(s) from each network's data, so they are restored from the group names
# (joined by "-" when there are several columns). Sequence numbers are offset so they stay
# unique; the states are the union of the groups' states.
.tr_group_transitions <- function(x) {
  group_col <- attr(x, "group_col") %||% "group"
  values <- if (length(group_col) == 1L) as.list(names(x)) else strsplit(names(x), "-", fixed = TRUE)
  if (!all(lengths(values) == length(group_col))) {
    stop(errorCondition(sprintf(paste0(
      "The group names (%s) cannot be split back into the %d grouping columns (%s): ",
      "a value contains \"-\"."), paste(names(x), collapse = ", "), length(group_col),
      paste(group_col, collapse = ", ")), class = "nestimate_ambiguous_group", call = NULL))
  }
  states <- sort(unique(unlist(lapply(x, function(n) colnames(n$weights)), use.names = FALSE)))
  parts <- Map(function(n, v) {
    tr <- .tr_net_transitions(n)
    tr$from <- factor(as.character(tr$from), levels = states)
    tr$to <- factor(as.character(tr$to), levels = states)
    absent <- setdiff(group_col, names(tr))   # a grouping column that is also a role stays
    tr[absent] <- as.list(v[match(absent, group_col)])
    tr
  }, x, values)
  columns <- lapply(parts, names)
  if (!all(vapply(columns, function(nm) setequal(nm, columns[[1L]]), logical(1)))) {
    stop(errorCondition("Every group network must carry the same metadata columns.",
                        class = "nestimate_bad_input", call = NULL))
  }
  offset <- cumsum(c(0, vapply(x, function(n) nrow(n$data), numeric(1))))[seq_along(parts)]
  parts <- Map(function(tr, k) {
    tr$sequence <- tr$sequence + k
    tr[columns[[1L]]]
  }, parts, offset)
  out <- do.call(rbind, unname(parts))
  stopifnot("stacking must keep every transition" =
              nrow(out) == sum(vapply(parts, nrow, integer(1))))
  out
}

# Join a covariate table by key. One row per key (a duplicate would copy transitions);
# match() keeps the transitions' order. Each key part is prefixed by its length, so two
# different keys never give the same string.
.tr_join_covariates <- function(out, covariate_data, by) {
  if (!is.data.frame(covariate_data)) {
    stop(errorCondition("`covariate_data` must be a data frame.",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (!is.character(by) || length(by) < 1L) {
    stop(errorCondition("`by` must name the key column(s) shared with `covariate_data`.",
                        class = "nestimate_bad_key", call = NULL))
  }
  absent <- unique(c(setdiff(by, names(out)), setdiff(by, names(covariate_data))))
  if (length(absent)) {
    stop(errorCondition(sprintf(
      "`by` column(s) %s must be in both the network's metadata and `covariate_data`.",
      paste(absent, collapse = ", ")), class = "nestimate_bad_key", call = NULL))
  }
  if (anyNA(out[by]) || anyNA(covariate_data[by])) {
    stop(errorCondition("A `by` column has missing ids; a missing id cannot be matched.",
                        class = "nestimate_bad_key", call = NULL))
  }
  clash <- setdiff(intersect(names(covariate_data), names(out)), by)
  if (length(clash)) {
    stop(errorCondition(sprintf(
      "`covariate_data` column(s) %s are already in the network's metadata.",
      paste(clash, collapse = ", ")), class = "nestimate_column_clash", call = NULL))
  }
  key <- function(d) do.call(paste0, lapply(d[by], function(v) {
    v <- as.character(v)
    sprintf("%d:%s", nchar(v), v)
  }))
  cov_key <- key(covariate_data)
  if (anyDuplicated(cov_key)) {
    stop(errorCondition(sprintf(
      "`covariate_data` has %d duplicated `by` key(s); it needs one row per key.",
      sum(duplicated(cov_key))), class = "nestimate_duplicate_key", call = NULL))
  }
  out_key <- key(out)
  at <- match(out_key, cov_key)
  unmatched <- unique(out_key[is.na(at)])
  if (length(unmatched)) {
    message(sprintf("%d of %d `by` keys have no row in `covariate_data`; their covariates are NA.",
                    length(unmatched), length(unique(out_key))))
  }
  added <- setdiff(names(covariate_data), by)
  out[added] <- covariate_data[at, added, drop = FALSE]
  out
}

.tr_session_progress <- function(out, session_progress) {
  if (!is.character(session_progress) || !all(c("session", "within") %in% names(session_progress)) ||
      !all(session_progress[c("session", "within")] %in% names(out))) {
    stop(errorCondition(
      "`session_progress` must be c(session = , within = ), naming two columns of the transitions.",
      class = "nestimate_bad_input", call = NULL))
  }
  sess <- as.character(out[[session_progress[["session"]]]])
  if (!all(grepl("[0-9]+$", sess))) {
    stop(errorCondition("Session ids must end in a number, which orders them.",
                        class = "nestimate_bad_input", call = NULL))
  }
  num <- as.numeric(sub(".*?([0-9]+)$", "\\1", sess))
  unit <- out[[session_progress[["within"]]]]
  sessions <- unique(data.frame(unit = unit, suffix = num, session = sess))
  if (anyNA(unit) || anyDuplicated(sessions[c("unit", "suffix")])) {
    stop(errorCondition("Session suffixes must uniquely order sessions within each non-missing unit.",
                        class = "nestimate_bad_input", call = NULL))
  }
  out$session_progress <- stats::ave(num, unit, FUN = function(v) match(v, sort(unique(v))) / length(unique(v)))
  out
}

# ---------------------------------------------------------------------------
# Fitting
# ---------------------------------------------------------------------------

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

.tr_fit_rows <- function(trans, covariates, estimator, standardize = TRUE) {
  states <- levels(trans$from)
  if (length(estimator) == 1L) estimator <- stats::setNames(rep(estimator, length(states)), states)
  fits <- lapply(states, function(s) {
    d <- trans[trans$from == s, , drop = FALSE]
    if (nrow(d) == 0L) return(list(empty = TRUE))     # state never left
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
    counts <- stats::aggregate(list(.n = rep(1L, nrow(d))), unname(as.list(d[c("to", used)])), sum)
    .nestimate_counts <- counts$.n
    counts <- stats::setNames(counts[-length(counts)], c("to", used))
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
           firth = .tr_original_units(brglm2::brmultinom(f, data = standardized, weights = .nestimate_counts,
                                                           contrasts = coding, type = "AS_mean"), map),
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

.tr_converged <- function(fits) vapply(fits, function(f) {
  if (isTRUE(f$empty) || !is.null(f$single)) return(TRUE)
  if (inherits(f, "brmultinom")) isTRUE(f$converged) else identical(as.integer(f$convergence), 0L)
}, logical(1))

# Within-between decomposition (Curran & Bauer 2011; Bell & Jones 2015): each column in
# `vars` becomes `<v>_between`, the mean of `v` over the actor's departures from the
# row's origin state (the rows that origin's model fits), and `<v>_within`, the deviation
# from that mean. The two replace `v` in `covariates`, in its place. Computed once on the data that is fitted, so
# a resampled actor keeps its mean and every refit reads the same columns.
.tr_within_between <- function(trans, covariates, vars, actor) {
  bad <- function(msg) stop(errorCondition(msg, class = "nestimate_bad_input", call = NULL))
  if (is.null(vars)) return(list(transitions = trans, covariates = covariates))
  if (!is.character(vars) || !length(vars) || anyDuplicated(vars)) {
    bad("`within_between` must name covariates, each once.")
  }
  outside <- setdiff(vars, covariates)
  if (length(outside)) {
    bad(sprintf("`within_between` names columns that are not in `covariates`: %s.", paste(outside, collapse = ", ")))
  }
  numeric_vars <- vapply(vars, function(v) is.numeric(trans[[v]]), logical(1))
  if (!all(numeric_vars)) {
    bad(sprintf("`within_between` needs numeric covariates: %s is not.", paste(vars[!numeric_vars], collapse = ", ")))
  }
  new_names <- as.vector(rbind(paste0(vars, "_between"), paste0(vars, "_within")))
  taken <- intersect(new_names, names(trans))
  if (length(taken)) {
    bad(sprintf("`within_between` would overwrite the column(s) %s; rename them first.", paste(taken, collapse = ", ")))
  }
  # Centred over the rows each origin's model weights: the actor's departures from that
  # origin. Centring over sequences instead lets an actor whose departure counts move with
  # the covariate put a between-actor difference into the within slope.
  actor_key <- as.character(trans[[actor]])
  origin_key <- as.character(trans$from)
  parts <- lapply(vars, function(v) {
    between <- stats::ave(trans[[v]], paste(actor_key, origin_key, sep = "\r"))
    list(between, trans[[v]] - between)
  })
  trans[new_names] <- unlist(parts, recursive = FALSE)
  expanded <- lapply(covariates, function(cv) if (cv %in% vars) paste0(cv, c("_between", "_within")) else cv)
  list(transitions = trans, covariates = unlist(expanded))
}

# Does the maximum-likelihood fit of one origin state show separation: covariate values
# that predict a next state perfectly, so that no finite estimate exists? The information
# on the separating direction then vanishes and its standard error grows without limit. It
# is read on the standardized covariates and divided by the inflation that collinear
# covariates alone produce, which is not separation.
.tr_separated <- function(f, max_se = 10) {
  back <- solve(.tr_unit_matrix(f$vcoefnames, f$standardizer))
  z <- stats::model.matrix(f) %*% back
  # collinear columns are left out first: with the others, only separation removes information
  independent <- qr(z)
  kept <- sort(independent$pivot[seq_len(independent$rank)])
  if (length(kept) < 2L) return(FALSE)
  z <- z[, kept, drop = FALSE]
  in_model <- rep(seq_len(ncol(back)) %in% kept, times = length(f$lev) - 1L)
  information <- .ct_information(f, back)[in_model, in_model, drop = FALSE]
  covariance <- tryCatch(solve(information, tol = 1e-14), error = function(e) NULL)
  if (is.null(covariance) || any(!is.finite(diag(covariance)) | diag(covariance) <= 0)) return(TRUE)
  se <- matrix(sqrt(diag(covariance)), nrow = ncol(z))
  # the standard error each slope would have beside the others over that it would have alone
  cross <- crossprod(sweep(z[, -1L, drop = FALSE], 2L, colMeans(z[, -1L, drop = FALSE])))
  inflation <- sqrt(pmax(diag(solve(cross, tol = 1e-14)) * diag(cross), 1))
  any(se[-1L, , drop = FALSE] / inflation > max_se)
}

# The generalized inverse of a symmetric matrix: the inverse on the directions it determines.
.tr_pseudo_inverse <- function(m, tol = 1e-12) {
  e <- eigen(m, symmetric = TRUE)
  kept <- e$values > tol * max(e$values, 0)
  e$vectors[, kept, drop = FALSE] %*% (t(e$vectors[, kept, drop = FALSE]) / e$values[kept])
}

# Which columns of a design matrix have a coefficient of their own: those not a linear
# combination of the others. Of two identical covariates neither has one.
.tr_estimable <- function(z) {
  size <- sqrt(colSums(z^2))
  s <- svd(sweep(z, 2L, ifelse(size > 0, size, 1), `/`), nu = 0L, nv = ncol(z))
  null <- s$v[, c(s$d, rep(0, ncol(z) - length(s$d))) <= 1e-7 * max(s$d), drop = FALSE]
  stats::setNames(rowSums(abs(null) > 1e-6) == 0L, colnames(z))
}

# "auto": maximum likelihood, refitted penalized where it does not converge, the data are
# separated (.tr_separated()) or a slope exceeds `max_slope` in absolute value, a numeric
# covariate's slope being taken per standard deviation, so the choice does not depend on
# its units. Chosen once on the full data and reused by every bootstrap refit.
.tr_fit_model <- function(trans, covariates, estimator, standardize = TRUE, max_slope = 10) {
  states <- levels(trans$from)
  if (estimator != "auto") {
    estimators <- stats::setNames(rep(estimator, length(states)), states)
    return(list(fits = .tr_fit_rows(trans, covariates, estimator, standardize), estimators = estimators))
  }
  ml <- .tr_fit_rows(trans, covariates, "multinom", standardize)
  broken <- vapply(states, function(s) {
    f <- ml[[s]]
    if (isTRUE(f$empty) || !is.null(f$single)) return(FALSE)
    cf <- stats::coef(f)
    if (is.null(dim(cf))) cf <- matrix(cf, 1L, dimnames = list(NULL, names(cf)))
    map <- .tr_standardizer(trans[trans$from == s, covariates, drop = FALSE], standardize)
    per_sd <- match(names(map$center), gsub("`", "", colnames(cf), fixed = TRUE))
    kept <- !is.na(per_sd)     # a covariate constant among these departures is not in the model
    cf[, per_sd[kept]] <- sweep(cf[, per_sd[kept], drop = FALSE], 2L, map$scale[kept], `*`)
    slopes <- cf[, colnames(cf) != "(Intercept)", drop = FALSE]
    !identical(as.integer(f$convergence), 0L) || (length(slopes) > 0L && max(abs(slopes)) > max_slope) ||
      .tr_separated(f)
  }, logical(1))
  estimators <- stats::setNames(ifelse(broken, "penalized", "auto"), states)
  if (any(broken)) {
    refit <- trans[trans$from %in% states[broken], , drop = FALSE]
    refit$from <- droplevels(refit$from)
    ml[broken] <- .tr_fit_rows(refit, covariates, "penalized", standardize)
  }
  list(fits = ml, estimators = estimators)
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
.tr_marginal_matrix <- function(fits, trans, values = list()) {
  states <- levels(trans$from)
  rows <- lapply(states, function(s) {
    d <- trans[trans$from == s, , drop = FALSE]
    if (nrow(d) == 0L) return(rep(NA_real_, length(states)))
    for_level <- vapply(names(values), function(v) is.factor(trans[[v]]) || is.character(trans[[v]]), logical(1))
    if (any(for_level)) {
      present <- vapply(names(values)[for_level], function(v)
        as.character(values[[v]]) %in% as.character(d[[v]]), logical(1))
      if (!all(present)) return(rep(NA_real_, length(states)))
    }
    d[names(values)] <- lapply(names(values), function(v) {
      if (is.factor(trans[[v]]) || is.character(trans[[v]])) {
        lev <- if (is.factor(trans[[v]])) levels(trans[[v]]) else sort(unique(trans[[v]]))
        factor(rep(as.character(values[[v]]), nrow(d)), levels = lev)
      } else rep(values[[v]], nrow(d))
    })
    colMeans(.tr_predict_row(fits[[s]], d, states))
  })
  matrix(unlist(rows), length(states), byrow = TRUE, dimnames = list(states, states))
}

#' Model how the transitions between states differ with covariates
#'
#' @description
#' `transition_regression()` relates the transitions of a sequence network to
#' covariates, such as the achievement of a student or the progress of a
#' session. For every state it models which state comes next, given the
#' covariates of the sequence at that point. The result is one model per origin
#' state, the state a transition leaves, fitted on the transitions that leave
#' it.
#'
#' A transition network averages over everyone. Building one network per group
#' shows how groups differ, but it needs a categorical covariate and takes one
#' grouping at a time. The regression also takes numeric covariates, and it
#' takes several covariates together, so each is read with the others held
#' constant. Without covariates it gives the transition probabilities of
#' [build_tna()].
#'
#' The coefficients are associations. A covariate that goes with a transition
#' does not thereby cause it. They are log odds and hard to read directly:
#' [transition_effects()] turns them into differences in transition
#' probability with intervals, [predicted_network()] into the network expected
#' at a value of a covariate, and [transition_curve()] into the probabilities
#' along a numeric one.
#'
#' @param x A transition network built from sequences with [build_ftna()] or
#'   [build_tna()], a grouped network, a clustering from [build_clusters()], or
#'   a table from [transition_data()]. A model of the tna package is also
#'   accepted: `tna::tna()`, `tna::ftna()` or `tna::group_model()`, built from
#'   `tna::prepare_data()` so that it keeps the covariates. In a grouped network
#'   or a clustering, the group or cluster can be used as a covariate. For the
#'   `print()` and `plot()`
#'   methods, the fitted model.
#' @param covariates The names of the covariates: columns of the network's
#'   metadata, of `covariate_data`, or `progress` and `session_progress` (see
#'   [transition_data()]). A numeric covariate has one slope; a character or
#'   factor covariate has one coefficient for every level but the first, which
#'   is the reference. `NULL` (default) fits the model without covariates.
#' @param actor The column that says who produced each sequence, such as the
#'   student of a session or the team of a student. The intervals of
#'   [transition_effects()] and [transition_curve()] and the standard errors of
#'   [coef_table()] then allow for the likeness of one actor's sequences.
#'   With `NULL` (default) the first two resample sequences, and [coef_table()]
#'   treats the transitions as independent. The coefficients are the same either
#'   way, unless `within_between` or `mixed` is used. See *Nested data*.
#' @param estimator How the coefficients are estimated: `"auto"` (default),
#'   `"penalized"`, `"firth"` or `"multinom"`. See *Estimators*.
#' @param drop_missing What happens to transitions with a missing covariate.
#'   `FALSE` (default) stops with their number; `TRUE` leaves them out and says
#'   how many. Leaving them out can bias the result when the missing values are
#'   not random.
#' @param covariate_data A data frame of covariates that are not in the
#'   network, such as one row per student. It is joined to the transitions by
#'   `by`, and can be given only when `x` is a network. Default `NULL`.
#' @param by The key column or columns shared by the network's metadata and
#'   `covariate_data`. Each key must occur once in `covariate_data`. A key
#'   without a row there gives missing covariates and a message.
#' @param session_progress `c(session = , within = )`, the names of the session
#'   column and of the column of the unit that has the sessions, such as the
#'   student. It adds the covariate `session_progress`: the position of a session
#'   among the sessions of its unit, divided by their number. The sessions are
#'   ordered by the number that ends their id. Default `NULL`.
#' @param mixed Whether to fit random intercepts for the actors and the units
#'   within them. `FALSE` (default) fits the model without them. `TRUE` needs
#'   `covariates`, `actor` and the \pkg{glmmTMB} package (1.1.9 or later), and
#'   does not use `estimator`. See *Mixed model*.
#' @param unit With `mixed = TRUE`: the column of the level nested in `actor`,
#'   such as the chat of a student. `NULL` (default) uses the sequence.
#' @param within_between Numeric covariates, also named in `covariates`, to
#'   split into a difference between actors and a change within an actor.
#'   `NULL` (default) splits none. See *Between and within actors*.
#' @param standardize Whether numeric covariates are standardized while the
#'   model is fitted (default `TRUE`). The coefficients are reported in the
#'   original units either way. See *Units of numeric covariates*.
#' @param object For the `summary()` methods: the fitted model.
#' @param term,value For the `plot()` methods: the covariate, and the value or
#'   values it is set to, as in [predicted_network()]. With `term` and no
#'   `value`, a numeric covariate is drawn at its 25th and 75th percentile and a
#'   categorical one at each level. Without `term`, one network is drawn, with
#'   the covariates as observed.
#' @param ... For the `plot()` methods: further arguments of
#'   `cograph::splot()`, and `nrow` or `ncol` to arrange several networks, of
#'   which up to four share a row. Not used by the other methods.
#'
#' @return A `net_transition_regression` object, or a `net_transition_mixed`
#' object with `mixed = TRUE`. `print()` gives the number of transitions and
#' states, the covariates, and how the states were fitted. `plot()` draws the
#' predicted networks with the cograph package. `coef()` returns the
#' coefficients and [coef_table()] adds their standard errors and tests.
#'
#' `summary()` returns a data frame with one row per origin state, which shows
#' what the model of that state rests on:
#' \describe{
#'   \item{`from`}{The origin state.}
#'   \item{`transitions`}{The number of transitions that leave it. A state with
#'     few transitions has imprecise coefficients.}
#'   \item{`targets`}{The number of different next states observed after it.
#'     A next state that was never observed after it has probability 0.}
#'   \item{`parameters`}{The number of coefficients, intercepts included.}
#'   \item{`deviance`}{Minus twice the log-likelihood, lower for a closer fit.
#'     It grows with the number of transitions, so it is not comparable between
#'     states. For a penalized state it includes the penalty; [logLik()] does
#'     not.}
#'   \item{`estimator`}{The estimator that was used: `"multinom"`,
#'     `"penalized"` or `"firth"`, or `"none"` for a state that is never left or
#'     always left to the same state, where there is nothing to estimate.}
#'   \item{`converged`}{Whether the estimation reached a solution. Do not
#'     interpret a state for which it is `FALSE`.}
#' }
#' For a mixed model the columns after `transitions` are:
#' \describe{
#'   \item{`units`}{The number of units with a transition from the state.}
#'   \item{`converged`}{As above. It is `NA`, as are the columns below, for a
#'     state without a mixed model: one that is never left, is always left to
#'     the same state, or has no covariate that varies.}
#'   \item{`warnings`}{The number of warnings raised during the estimation.}
#'   \item{`sd_actor`, `sd_unit`}{The standard deviations of the random
#'     intercepts, in log odds: how much actors, and units of one actor, differ
#'     in their tendency to move to a given next state after the covariates are
#'     taken into account. `sd_unit` is `NA` when every actor has one unit.}
#'   \item{`share_actor`, `share_unit`}{The same as shares of the total
#'     variance, from 0 to 1. Near 0, actors or units are alike. The total is
#'     `sd_actor^2 + sd_unit^2 + pi^2 / 6`, the last term being the variance of
#'     the choice of one next state in a logit model.}
#' }
#' The object also holds:
#' \describe{
#'   \item{`fits`}{The fitted model of every origin state.}
#'   \item{`transitions`}{The table that was fitted, one row per transition.}
#'   \item{`covariates`, `actor`, `standardize`}{The settings used, with
#'     covariates named in `within_between` replaced by their two parts, and
#'     `"sequence"` for an `actor` of `NULL`.}
#'   \item{`estimator`}{Only without `mixed`: the estimator each state is
#'     refitted with in the resamples of [transition_effects()].}
#'   \item{`unit`, `within_between`}{Only with `mixed`: the level nested in the
#'     actor and, when given, the covariates that were split.}
#'   \item{`converged`}{Whether each state converged.}
#'   \item{`call`}{The call, so `update(fit, covariates = "Course")` fits the
#'     model again with one argument changed.}
#' }
#'
#' @section How to read the result:
#' Start with `summary()`: the number of transitions behind each origin state,
#' and whether it converged. Then read the effects as probabilities with
#' [transition_effects()]. In the example, a high achiever moves from discuss to
#' consensus with a probability of 0.42 and a low achiever with 0.21, so the
#' transition is about twice as likely among high achievers.
#'
#' The coefficients compare one next state with another, not with all of them.
#' The coefficient of a next state is the change in the log odds of moving there
#' rather than to the baseline, which is the first next state in the order of
#' the network's states. A positive coefficient therefore does not mean that the
#' transition becomes more likely; the baseline may have become less likely.
#' [coef_table()] shows an example.
#'
#' The probabilities that leave one state sum to 1. When one of them rises,
#' others have to fall, so the effects of a covariate on the transitions from one
#' state are not separate findings.
#'
#' @section The model:
#' For origin state \eqn{i}, the probability of moving to state \eqn{j} with
#' covariates \eqn{z} is a multinomial logit:
#' \deqn{P(X_{t+1} = j \mid X_t = i, z) = \frac{\exp(\alpha_{ij} + \beta_{ij}^\top z)}{\sum_k \exp(\alpha_{ik} + \beta_{ik}^\top z)}.}
#' The sum runs over the next states observed after \eqn{i}, and
#' \eqn{\alpha} and \eqn{\beta} are 0 for the baseline. As in a transition
#' network, the next state depends on the present state and the covariates and
#' not on the states before it.
#'
#' A covariate that has only one value among the transitions from a state cannot
#' be related to where they go. It is left out of that state's model, and the
#' interval of its effect there is missing. A level of a categorical covariate
#' that never occurs among these transitions is left out too; when it is the
#' reference level, the next level that occurs takes its place in that state.
#'
#' @section Estimators:
#' \describe{
#'   \item{`"auto"`}{Maximum likelihood, and `"penalized"` for the states where
#'     maximum likelihood fails: the estimation does not converge, a
#'     coefficient exceeds 10 in absolute value, or its standard error, after
#'     allowing for the correlation between covariates, exceeds 10 (for a
#'     numeric covariate, per standard deviation). This usually happens when a next state never occurs at some
#'     level of a covariate, because the estimate then grows without limit. In
#'     the example, high achievers never move from adapt to coregulate. The
#'     column `estimator` of `summary()` shows where the penalty was used.}
#'   \item{`"penalized"`}{The penalty for every state. It is a normal prior with
#'     mean 0 and standard deviation 5 on every coefficient, intercepts
#'     included. It keeps the estimates finite and changes a coefficient that
#'     the data determine well very little.}
#'   \item{`"firth"`}{Firth's (1993) bias reduction, from
#'     [brglm2::brmultinom()]. It also keeps the estimates finite and reduces
#'     their bias in small samples. It is slow with continuous covariates.}
#'   \item{`"multinom"`}{Maximum likelihood for every state, from
#'     [nnet::multinom()]. Choose it when no penalty may be used, and check
#'     for very large coefficients.}
#' }
#' Without covariates, `"auto"` and `"multinom"` reproduce the probabilities of
#' the transition network; the other two come very close to them.
#'
#' @section Units of numeric covariates:
#' A coefficient of a numeric covariate is the change in log odds for one unit of
#' it. A grade recorded from 0 to 1 therefore has a coefficient 100 times as large
#' as the same grade from 0 to 100, although the effect is the same.
#'
#' By default every numeric covariate is centred at its mean and divided by its
#' standard deviation over the transitions from the origin state while the model
#' is fitted, and the coefficients are converted back to the original units.
#' The penalty and the limit of 10 then treat all covariates alike, and the
#' predicted probabilities do not depend on whether a grade is out of 1 or 100, or
#' on a covariate that starts far from 0, such as a calendar year. Categorical
#' covariates are not changed.
#'
#' With `standardize = FALSE` the covariates are used as they are. The penalty
#' and the limit then depend on their units, and a covariate far from 0 can give
#' wrong estimates without a warning. Every refit, in the resamples of
#' [transition_effects()] and the folds of [transition_cv()], uses the same
#' setting.
#'
#' @section Between and within actors:
#' A numeric covariate that varies within an actor carries two questions: do
#' actors with higher values behave differently, and does an actor behave
#' differently when its own value is higher? One slope mixes the two answers,
#' which can even have opposite signs. `within_between` separates them (Curran &
#' Bauer, 2011; Bell & Jones, 2015) by replacing covariate `v` with two:
#' \describe{
#'   \item{`v_between`}{The actor's mean of `v`. Its coefficient compares actors
#'     with each other.}
#'   \item{`v_within`}{The deviation from that mean. Its coefficient compares an
#'     actor with itself, so stable differences between actors do not affect
#'     it.}
#' }
#' The mean is taken over the actor's transitions from the origin state, the
#' rows that state's model is fitted on, so it can differ between origin states.
#' Without `actor`, the sequence takes its place. Use the new names, such as
#' `term = "v_within"`, in [transition_effects()], [predicted_network()] and
#' [transition_curve()].
#'
#' @section Nested data:
#' Transitions are often nested: a student has several sessions, or a team
#' several students, and sequences of one actor resemble each other. Treating
#' them as independent can make the intervals too narrow. There are two ways to
#' deal with this.
#'
#' With `actor`, the coefficients describe the average over all transitions, and
#' the uncertainty is computed over actors: [transition_effects()] resamples
#' whole actors, and [coef_table()] clusters its standard errors by actor. Both
#' need many actors to be accurate. An actor with more transitions counts more,
#' and stable differences between actors can be attributed to a covariate that
#' goes with them.
#'
#' With `mixed = TRUE`, every actor has its own tendencies, and the
#' coefficients describe a typical actor. It is the choice when the differences
#' between actors are of interest or when a few actors produced much of the
#' data. It takes longer and depends on more assumptions.
#'
#' @section Mixed model:
#' Each actor, and each unit within an actor, has a random intercept for every
#' next state. For each origin state, the number of moves \eqn{n_{sj}} of
#' sequence \eqn{s} to next state \eqn{j} has a Poisson model,
#' \deqn{\log E[n_{sj}] = \gamma_s + \alpha_j + \beta_j^\top z_s + a_{uj} + b_{vj},}
#' where \eqn{\gamma_s} is the intercept of the sequence,
#' \eqn{a_{uj} \sim N(0, \sigma_{actor}^2)} the random intercept of actor
#' \eqn{u} and \eqn{b_{vj} \sim N(0, \sigma_{unit}^2)} that of unit \eqn{v}.
#' When every actor has one unit among the transitions from a state, only the
#' actor's intercept is fitted there.
#'
#' The model describes how a sequence divides its moves over the next states, so
#' how many moves it makes should have no influence. The intercept
#' \eqn{\gamma_s} is therefore averaged over a very wide normal distribution
#' (standard deviation 20). This is how a multinomial logit with random
#' intercepts is fitted through a Poisson model (Baker, 1994; Chen & Kuo, 2001).
#'
#' *Accuracy.* In 1,000 simulated datasets with 50 to 200 actors, 500 to 1,000
#' sequences and up to 20 states per sequence, the 95% intervals of the
#' coefficients contained the true value in 95% of cases. The estimated
#' `sd_actor` was on average 0.18, 0.28 and 0.47 for a true 0.2, 0.3 and 0.5. It
#' is never exactly 0: for actors who did not differ at all it was 0.10 on
#' average and rarely above 0.17. A value of this size is not evidence that
#' actors differ. `sd_unit` needs many transitions per unit; with these data it
#' was 0.14 when the true value was 0.
#'
#' *Requirements.* Every sequence belongs to one actor and one unit, and the
#' covariates are constant within a sequence. The model counts the moves of a
#' whole sequence, so a covariate that changes inside it, such as `progress`,
#' belongs in a model with `mixed = FALSE`.
#'
#' *Estimation.* The estimates are the most probable values under weak priors:
#' normal with mean 0 and standard deviation 5 on the fixed coefficients, with
#' numeric covariates standardized unless `standardize = FALSE`, and gamma(1, 2)
#' on the standard deviations, which keeps them from being estimated as exactly 0
#' (Chung et al., 2013).
#'
#' *Reading it.* [transition_effects()], [predicted_network()] and
#' [transition_curve()] give the probabilities of a typical actor and unit, whose
#' random intercepts are 0. The intervals come from the estimated distribution of
#' the fixed coefficients, not from resampled actors. They rely on the random
#' intercepts being specified correctly and are usually narrower. A level of a
#' categorical covariate that never occurs among the transitions from a state has
#' no estimate there. [transition_cv()] predicts an actor left out of the fit by
#' averaging over the random intercepts, and [simulate()][simulate.net_transition_regression]
#' draws new ones. `logLik()`, and so `AIC()` and `BIC()`, are not available,
#' because the likelihood is on another scale than that of a model without random
#' intercepts; compare the two with [transition_cv()].
#'
#' @section Errors and warnings:
#' \describe{
#'   \item{`nestimate_not_transition_counts`}{The network's weights are not the
#'     counts or proportions of its adjacent transitions, as in attention or
#'     co-occurrence networks and in networks with windows, start or end
#'     states.}
#'   \item{`nestimate_missing_covariate`}{A covariate is missing for some
#'     transitions and `drop_missing` is `FALSE`.}
#'   \item{`nestimate_bad_key`, `nestimate_duplicate_key`,
#'     `nestimate_column_clash`}{`by` is missing or not in both tables, a key
#'     occurs twice in `covariate_data`, or `covariate_data` has a column that
#'     the network already has.}
#'   \item{`nestimate_ambiguous_group`}{The network was grouped by several
#'     columns and a group's value contains `"-"`, so the columns cannot be
#'     restored from the group names.}
#'   \item{`nestimate_missing_package`}{\pkg{glmmTMB} is needed for
#'     `mixed = TRUE`, or \pkg{cograph} for `plot()`, and is not installed.}
#'   \item{`nestimate_bad_input`}{Any other argument that cannot be used, such as
#'     a covariate that is not a column, an `actor` that is also a covariate, a
#'     `unit` without `mixed`, a covariate that varies within a sequence with
#'     `mixed`, or a `within_between` covariate that is not numeric.}
#'   \item{`nestimate_no_converge`}{A warning that names the states whose model
#'     did not converge.}
#' }
#'
#' @references
#' Baker, S. G. (1994). The multinomial-Poisson transformation.
#' \emph{The Statistician}, 43(4), 495-504. \doi{10.2307/2348134}
#'
#' Bell, A., & Jones, K. (2015). Explaining fixed effects: Random effects
#' modeling of time-series cross-sectional and panel data. \emph{Political
#' Science Research and Methods}, 3(1), 133-153. \doi{10.1017/psrm.2014.7}
#'
#' Chen, Z., & Kuo, L. (2001). A note on the estimation of the multinomial
#' logit model with random effects. \emph{The American Statistician}, 55(2),
#' 89-95. \doi{10.1198/000313001750358545}
#'
#' Chung, Y., Rabe-Hesketh, S., Dorie, V., Gelman, A., & Liu, J. (2013). A
#' nondegenerate penalized likelihood estimator for variance parameters in
#' multilevel models. \emph{Psychometrika}, 78(4), 685-709.
#' \doi{10.1007/s11336-013-9328-2}
#'
#' Curran, P. J., & Bauer, D. J. (2011). The disaggregation of within-person
#' and between-person effects in longitudinal models of change. \emph{Annual
#' Review of Psychology}, 62, 583-619. \doi{10.1146/annurev.psych.093008.100356}
#'
#' Firth, D. (1993). Bias reduction of maximum likelihood estimates.
#' \emph{Biometrika}, 80(1), 27-38. \doi{10.1093/biomet/80.1.27}
#'
#' Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
#' Tikka, S. (2025). Transition network analysis: A novel framework for
#' modeling, visualizing, and identifying the temporal patterns of learners
#' and learning processes. \emph{Proceedings of LAK 2025}, 351-361.
#' \doi{10.1145/3706468.3706513}
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#'
#' # do high and low achievers move differently between the states?
#' fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
#' summary(fit)
#'
#' # the predicted transitions of high achievers
#' predicted_network(fit, term = "Achiever", value = "High")
#'
#' # progress split into differences between groups and changes within a group
#' split <- transition_regression(net, covariates = "progress", actor = "Group",
#'                                within_between = "progress")
#' split
#' \donttest{
#' # random intercepts per group and per sequence, on 30 groups for speed
#' if (requireNamespace("glmmTMB", quietly = TRUE)) {
#'   some <- subset(group_regulation_long, Group %in% c(1:15, 101:115))
#'   some_net <- build_ftna(some, action = "Action", actor = "Actor", time = "Time")
#'   mixed <- transition_regression(some_net, covariates = "Achiever",
#'                                  actor = "Group", mixed = TRUE)
#'   summary(mixed)
#' }
#' }
#'
#' @seealso [transition_effects()] for differences in probability with
#'   intervals; [predicted_network()] for the network at a value of a covariate;
#'   [transition_curve()] for the probabilities along a numeric covariate;
#'   [coef_table()] for the coefficients with their tests; [transition_cv()] to
#'   compare models by how well they predict; [transition_data()] for the table
#'   that is fitted; [permutation()] to compare two groups without a model.
#' @order 1
#' @export
transition_regression <- function(x, covariates = NULL, actor = NULL,
                                  estimator = c("auto", "penalized", "firth", "multinom"),
                                  drop_missing = FALSE, covariate_data = NULL, by = NULL,
                                  session_progress = NULL, mixed = FALSE, unit = NULL,
                                  within_between = NULL, standardize = TRUE) {
  if (!isTRUE(mixed) && !isFALSE(mixed)) {
    stop(errorCondition("`mixed` must be TRUE or FALSE.", class = "nestimate_bad_input", call = NULL))
  }
  if (!isTRUE(standardize) && !isFALSE(standardize)) {
    stop(errorCondition("`standardize` must be TRUE or FALSE.", class = "nestimate_bad_input", call = NULL))
  }
  if (isFALSE(mixed) && !is.null(unit)) {
    stop(errorCondition("`unit` is read only with `mixed = TRUE`.", class = "nestimate_bad_input", call = NULL))
  }
  x <- .tna_input(x, "transition_regression()", need_data = TRUE, actor = actor)
  partition <- .tr_partition(x)
  if (isTRUE(mixed)) {
    fit <- .tm_fit(x, covariates, actor, unit, drop_missing, covariate_data, by, session_progress,
                   within_between, standardize)
    # the call is kept so that update(fit, covariates = ...) refits with one argument changed
    fit$call <- match.call()
    fit$partition <- partition
    return(fit)
  }
  estimator <- match.arg(estimator)
  is_network <- inherits(x, c("netobject", "netobject_group", "net_clustering"))
  if (!is_network && !is.null(c(covariate_data, by, session_progress))) {
    stop(errorCondition(
      "`covariate_data`, `by` and `session_progress` are read only when `x` is a network.",
      class = "nestimate_bad_input", call = NULL))
  }
  trans <- if (is_network) {
    transition_data(x, covariate_data = covariate_data, by = by, session_progress = session_progress)
  } else x
  if (!is.data.frame(trans) || !all(c("sequence", "from", "to") %in% names(trans))) {
    stop(errorCondition("`x` must be a network or a table from transition_data().",
                        class = "nestimate_bad_input", call = NULL))
  }
  absent <- setdiff(covariates, names(trans))
  if (length(absent)) {
    stop(errorCondition(sprintf("Covariate(s) %s are not columns of the transitions.",
                                paste(absent, collapse = ", ")), class = "nestimate_bad_input", call = NULL))
  }
  actor <- actor %||% "sequence"
  if (!actor %in% names(trans) || actor %in% covariates) {
    stop(errorCondition("`actor` must be a column of the transitions and not a covariate.",
                        class = "nestimate_bad_input", call = NULL))
  }
  missing <- if (length(covariates)) !stats::complete.cases(trans[covariates]) else logical(nrow(trans))
  if (any(missing)) {
    if (!isTRUE(drop_missing)) {
      stop(errorCondition(sprintf(
        "%d transitions have a missing covariate; pass drop_missing = TRUE to leave them out.",
        sum(missing)), class = "nestimate_missing_covariate", call = NULL))
    }
    message(sprintf("Left out %d of %d transitions (%d sequences) with a missing covariate.",
                    sum(missing), nrow(trans), length(unique(trans$sequence[missing]))))
    trans <- trans[!missing, , drop = FALSE]
  }
  if (anyNA(trans[[actor]])) {
    stop(errorCondition("`actor` has missing ids.", class = "nestimate_bad_input", call = NULL))
  }
  .tr_check_names(covariates)
  trans[covariates] <- lapply(trans[covariates], .tr_logical_levels)
  wb <- .tr_within_between(trans, covariates, within_between, actor)
  trans <- wb$transitions; covariates <- wb$covariates
  if (!nrow(trans) || anyNA(trans$from) || anyNA(trans$to)) {
    stop(errorCondition("The transition table must contain at least one row and no missing states.",
                        class = "nestimate_bad_input", call = NULL))
  }
  states <- unique(c(if (is.factor(trans$from)) levels(trans$from) else as.character(trans$from),
                     if (is.factor(trans$to)) levels(trans$to) else as.character(trans$to)))
  trans$from <- factor(trans$from, levels = states)
  trans$to <- factor(trans$to, levels = states)
  model <- .tr_fit_model(trans, covariates, estimator, standardize)
  fits <- model$fits
  conv <- .tr_converged(fits)
  if (!all(conv)) {
    warning(warningCondition(sprintf("The fit did not converge for: %s.",
                                     paste(names(conv)[!conv], collapse = ", ")),
                             class = "nestimate_no_converge"))
  }
  .tr_warn_aliased(fits)
  # the call is kept so that update(fit, covariates = ...) refits with one argument changed
  fit <- structure(list(fits = fits, transitions = trans, covariates = covariates, actor = actor,
                        estimator = model$estimators, requested = estimator, converged = conv,
                        standardize = standardize, within_between = within_between, call = match.call()),
                   class = "net_transition_regression")
  fit$partition <- partition
  fit
}

# Which party each state of an htna network belongs to, over the groups of a grouped one.
# NULL for every other input, so that nothing is added to their fits.
.tr_partition <- function(x) {
  nets <- if (inherits(x, "netobject_group")) x else list(x)
  if (!length(nets) || !all(vapply(nets, inherits, logical(1), "htna"))) return(NULL)
  groups <- unique(do.call(rbind, lapply(unname(nets), function(n) n$node_groups[c("node", "group")])))
  rownames(groups) <- NULL
  list(node_groups = groups, actor_levels = unique(unlist(lapply(unname(nets), function(n) n$actor_levels))))
}

# A network of the model of an htna network is an htna network again.
.tr_restore_partition <- function(net, partition) {
  if (is.null(partition)) return(net)
  own <- partition$node_groups[match(net$nodes$label, partition$node_groups$node), , drop = FALSE]
  rownames(own) <- NULL
  attr(own, "actor_levels") <- partition$actor_levels
  net$node_groups <- own
  net$nodes$groups <- factor(own$group, levels = partition$actor_levels)
  net$actor_levels <- partition$actor_levels
  class(net) <- c("htna", class(net))
  net
}

#' @rdname transition_regression
#' @export
print.net_transition_regression <- function(x, ...) {
  s <- summary(x)
  cat(sprintf("Transition regression: %d transitions from %d states\n", sum(s$transitions), nrow(s)))
  cat(sprintf("  Covariates: %s\n", if (length(x$covariates)) paste(x$covariates, collapse = ", ") else "none (TNA)"))
  cat(sprintf("  Resampling unit: %s\n", x$actor))
  est <- table(s$estimator)
  cat(sprintf("  Rows fitted: %s\n", paste(sprintf("%d %s", as.integer(est), names(est)), collapse = ", ")))
  cat(sprintf("  Converged: %d of %d rows\n", sum(s$converged), nrow(s)))
  cat("  summary() gives the fit of every row; transition_effects() and predicted_network() read the model.\n")
  invisible(x)
}

# The table's own state columns cannot be covariates of the model of the next state.
.tr_check_names <- function(covariates) {
  states <- intersect(covariates, c("from", "to"))
  if (length(states)) {
    stop(errorCondition(sprintf("%s holds the states of a transition and cannot be a covariate.",
                                paste(sprintf("`%s`", states), collapse = " and ")),
                        class = "nestimate_bad_input", call = NULL))
  }
}

# A logical covariate as a factor, FALSE first, so that fitting, contrasts and predictions
# read the same two levels.
.tr_logical_levels <- function(v) if (is.logical(v)) factor(v, levels = c(FALSE, TRUE)) else v

# Covariates that carry the same information among the departures from a state: their
# coefficients cannot be told apart, though the fitted probabilities are defined.
.tr_warn_aliased <- function(fits) {
  aliased <- vapply(fits, function(f) {
    if (isTRUE(f$empty) || !is.null(f$single)) return("")
    ok <- .tr_estimable(stats::model.matrix(f))
    paste(gsub("`", "", names(ok)[!ok], fixed = TRUE), collapse = ", ")
  }, character(1))
  aliased <- aliased[nzchar(aliased)]
  if (length(aliased)) {
    warning(warningCondition(sprintf(
      "Some coefficients cannot be estimated separately, because the covariates are collinear among the departures: %s.",
      paste(sprintf("%s (%s)", names(aliased), aliased), collapse = "; ")), class = "nestimate_rank_deficient"))
  }
}

# The unpenalised multinomial log-likelihood of each origin state at its estimates: the sum
# over its transitions of the log fitted probability of the destination that occurred. It
# is read from the predictions, so it means the same under every estimator (the deviance
# nnet reports for a penalised row includes the penalty).
.tr_loglik_rows <- function(x) {
  states <- levels(x$transitions$from)
  vapply(states, function(s) {
    d <- x$transitions[x$transitions$from == s, , drop = FALSE]
    if (!nrow(d) || isTRUE(x$fits[[s]]$empty)) return(0)
    p <- .tr_predict_row(x$fits[[s]], d, states)
    sum(log(p[cbind(seq_len(nrow(d)), match(as.character(d$to), states))]))
  }, numeric(1))
}

.tr_penalised_rows <- function(x) {
  fit <- summary(x)
  fit$from[fit$estimator %in% c("penalized", "firth")]
}

#' Likelihood and coefficients of a transition regression
#'
#' `logLik()` gives the multinomial log-likelihood of the fitted model, summed
#' over the origin states; `AIC()` and `BIC()` are computed from it. `nobs()`
#' gives the number of transitions and `coef()` the coefficients as one tidy
#' table.
#'
#' The log-likelihood is the sum, over the transitions, of the log fitted
#' probability of the destination that occurred. It is unpenalised under every
#' estimator, so models whose origin states use different estimators are on
#' one scale. Its `df` counts every coefficient the data determine, so a
#' covariate that repeats another adds none. For an origin state
#' fitted with the penalised or the bias-reduced estimator that count
#' overstates the model's freedom, so `AIC()` and `BIC()` are then approximate:
#' `logLik()` warns with class `nestimate_penalized_df` and names the states.
#' Transitions of one actor are not independent; `BIC()` uses the number of
#' transitions as the sample size, which favours smaller models more than the
#' number of actors would. Compare models whose conclusions matter with a
#' method that respects the clustering.
#'
#' @param object A `net_transition_regression` from [transition_regression()].
#' @param ... Unused.
#'
#' @return `logLik()`: an object of class `logLik` with attributes `df` (the
#'   number of coefficients) and `nobs` (the number of transitions). `nobs()`:
#'   an integer. `coef()`: a data frame with one row per coefficient and columns
#'   `from` (origin state), `to` (destination), `baseline` (the destination the
#'   logit is taken against), `term` and `estimate` (on the logit scale);
#'   origin states with a single destination have no rows.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "progress", actor = "Group")
#' logLik(fit)
#' AIC(fit)
#' head(coef(fit))
#'
#' @seealso [transition_regression()]
#' @importFrom stats logLik nobs coef
#' @export
logLik.net_transition_regression <- function(object, ...) {
  .tr_check_fit(object)
  penalised <- .tr_penalised_rows(object)
  if (length(penalised)) {
    warning(warningCondition(sprintf(
      "The degrees of freedom count every coefficient, also of the penalised origin states (%s): AIC and BIC are approximate.",
      paste(penalised, collapse = ", ")), class = "nestimate_penalized_df"))
  }
  structure(sum(.tr_loglik_rows(object)), df = sum(summary(object)$parameters),
            nobs = nrow(object$transitions), class = "logLik")
}

#' @rdname logLik.net_transition_regression
#' @export
nobs.net_transition_regression <- function(object, ...) {
  .tr_check_fit(object)
  nrow(object$transitions)
}

#' @rdname logLik.net_transition_regression
#' @export
coef.net_transition_regression <- function(object, ...) {
  .tr_check_fit(object)
  rows <- lapply(names(object$fits), function(s) {
    f <- object$fits[[s]]
    if (isTRUE(f$empty) || !is.null(f$single)) return(NULL)
    cf <- .tr_coef(f)
    # two destinations: a named vector for the second against the first
    if (is.null(dim(cf))) cf <- matrix(cf, nrow = 1L, dimnames = list(f$lev[2L], names(cf)))
    data.frame(from = s, to = rep(rownames(cf), times = ncol(cf)), baseline = f$lev[1L],
               term = rep(gsub("`", "", colnames(cf), fixed = TRUE), each = nrow(cf)), estimate = as.vector(cf))
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(from = character(0), to = character(0), baseline = character(0),
                      term = character(0), estimate = numeric(0))
  }
  rownames(out) <- NULL
  out
}

# coef() dispatches to nnet's (or brglm2's) method, which is registered only once its
# namespace is loaded: for a fit restored with readRDS() or from a knitr cache in a new
# session, stats::coef() would otherwise fall through to the default and return NULL
.tr_coef <- function(fit) {
  loadNamespace(if (inherits(fit, "brmultinom")) "brglm2" else "nnet")
  stats::coef(fit)
}

#' @rdname transition_regression
#' @export
summary.net_transition_regression <- function(object, ...) {
  fits <- object$fits
  # a fit read from a file in a new session needs the methods of the package that made it
  loadNamespace("nnet")
  states <- names(fits)
  data.frame(
    from = states,
    transitions = vapply(states, function(s) sum(object$transitions$from == s), integer(1)),
    targets = vapply(fits, function(f) if (isTRUE(f$empty)) 0L else if (!is.null(f$single)) 1L else
      length(f$lev), integer(1)),
    # the coefficients the data determine: collinear covariates add none
    parameters = vapply(fits, function(f) if (isTRUE(f$empty) || !is.null(f$single)) 0L else
      qr(stats::model.matrix(f))$rank * (length(f$lev) - 1L), integer(1)),
    deviance = vapply(fits, function(f) if (isTRUE(f$empty)) NA_real_ else if (!is.null(f$single)) 0 else
      f$deviance, numeric(1)),
    estimator = vapply(fits, function(f) {
      if (isTRUE(f$empty) || !is.null(f$single)) "none"
      else if (inherits(f, "brmultinom")) "firth"
      else if (isTRUE(f$decay > 0)) "penalized" else "multinom"
    }, character(1)),
    converged = unname(object$converged), row.names = NULL)
}

#' @rdname transition_regression
#' @export
plot.net_transition_regression <- function(x, term = NULL, value = NULL, ...) {
  if (!requireNamespace("cograph", quietly = TRUE)) {
    stop(errorCondition("plot() of a transition regression needs the cograph package.",
                        class = "nestimate_missing_package", call = NULL))
  }
  nets <- predicted_network(x, term = term, value = value)
  passed <- list(...)
  # several networks share one row (up to four) unless the caller lays them out
  if (inherits(nets, "netobject_group") && is.null(passed$nrow) && is.null(passed$ncol)) {
    grid <- .tr_grid(length(nets))
    passed$nrow <- grid[1]
    passed$ncol <- grid[2]
  }
  do.call(plot, c(list(nets), passed))
  invisible(x)
}

#' @rdname transition_regression
#' @export
plot.net_transition_mixed <- function(x, term = NULL, value = NULL, ...) {
  plot.net_transition_regression(x, term = term, value = value, ...)
}

#' Predict the transition network at a value of a covariate
#'
#' `predicted_network()` returns the network that a [transition_regression()]
#' expects at a chosen value of a covariate, for example the network of students
#' with high achievement. The result is a network like that of [build_tna()] and
#' can be drawn and inspected in the same way.
#'
#' A network built only from the students with high achievement would also reflect
#' anything else in which they differ, such as the week of the course. The
#' predicted network holds the other covariates of the model at the values that
#' were observed for everyone. It changes one covariate and leaves the rest as they
#' are. It allows only for covariates that are in the model, and it carries no
#' intervals; [transition_effects()] gives them.
#'
#' For each state, the covariate is set to the chosen value in every transition
#' that leaves the state, the model predicts the probabilities of the next state,
#' and these are averaged over the transitions. This is called standardization or
#' g-computation (Robins, 1986). Sequences with more transitions weigh more in the
#' average.
#'
#' @param x A fitted model from [transition_regression()]. With `mixed = TRUE` the
#'   network is that of a typical actor and unit, with the random effects at zero.
#' @param term Character or `NULL`. The covariate to set. `NULL` averages the
#'   fitted probabilities over the data, which for a model without covariates
#'   fitted by maximum likelihood is the TNA network.
#' @param value The value(s) `term` is set to: numbers, or levels for a factor.
#'   One value gives one network. Several, or none, give a `netobject_group`
#'   with one network per value; without values, a numeric covariate is set to
#'   its 25th and 75th percentile over the transitions the model is fitted on
#'   (named `p25` and `p75`), and a factor to each of its levels, one network
#'   per level. Named values name the networks.
#'
#' @return For one value, or without `term`, a `netobject` (method
#'   `"relative"`) whose weights are the predicted probabilities; for several
#'   values, a `netobject_group` of them, named like `"achievement: p25
#'   (0.268)"` or `"week = 12"`. `plot()` draws either. A state that is never
#'   left, or whose departures never have the requested level, has a row of
#'   zeros and is listed in `params$unavailable_rows`.
#'   When the model was fitted on an htna network, the result is one too: each state keeps its
#'   party, such as human or AI, and `htna::plot_htna()` draws it.
#'
#' @references
#' Robins, J. (1986). A new approach to causal inference in mortality studies
#' with a sustained exposure period. \emph{Mathematical Modelling}, 7,
#' 1393-1512. \doi{10.1016/0270-0255(86)90088-6}
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
#' # the expected network if every sequence came from a high achiever
#' predicted_network(fit, term = "Achiever", value = "High")
#'
#' @seealso [transition_regression()] to fit the model; [transition_effects()] for
#'   the differences between two values, with intervals.
#' @export
predicted_network <- function(x, term = NULL, value = NULL) {
  mixed <- inherits(x, "net_transition_mixed")
  if (!mixed) .tr_check_fit(x)
  one <- function(v) {
    values <- .tr_values(x, term, v)
    m <- if (mixed) .tm_marginal_matrix(x, values) else .tr_marginal_matrix(x$fits, x$transitions, values)
    unavailable <- rownames(m)[rowSums(is.na(m)) > 0L]
    m[is.na(m)] <- 0
    net <- .wrap_netobject(m, method = "relative",
                           params = list(term = term, value = v, unavailable_rows = unavailable))
    .tr_restore_partition(net, x$partition)
  }
  if (is.null(term)) return(one(NULL))
  .tr_check_term(x, term)
  chosen <- .tr_chosen_values(x, term, value)
  if (length(chosen$values) == 1L) return(one(chosen$values))
  nets <- lapply(chosen$values, one)
  names(nets) <- .tr_value_names(term, chosen)
  attr(nets, "group_col") <- term
  class(nets) <- "netobject_group"
  if (!is.null(x$partition)) {
    attr(nets, "actor_levels") <- x$partition$actor_levels
    class(nets) <- c("htna_group", "netobject_group", "list")
  }
  nets
}

.tr_check_fit <- function(x) {
  if (inherits(x, "net_transition_mixed")) {
    stop(errorCondition("This function reads a transition regression fitted with `mixed = FALSE`.",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (!inherits(x, "net_transition_regression")) {
    stop(errorCondition("`x` must be a transition regression (transition_regression()).",
                        class = "nestimate_bad_input", call = NULL))
  }
}

.tr_check_term <- function(x, term) {
  if (!is.character(term) || length(term) != 1L || !term %in% x$covariates) {
    stop(errorCondition(sprintf("`term` must be one of the model's covariates: %s.",
                                paste(x$covariates, collapse = ", ")), class = "nestimate_bad_input", call = NULL))
  }
}

# The values of `term` to compare, with their labels. Without values: a numeric covariate's
# 25th and 75th percentile over the transitions the model is fitted on (the interquartile
# contrast), labelled p25 and p75; a factor's levels, the first being the reference. Given values keep their
# names as labels, or are labelled by themselves.
.tr_chosen_values <- function(x, term, values) {
  shown <- .tr_shown_values
  if (is.null(values)) {
    v <- x$transitions[[term]]
    if (is.numeric(v)) {
      q <- stats::quantile(v, c(0.25, 0.75), names = FALSE)
      return(list(values = q, labels = c("p25", "p75"), shown = shown(q)))
    }
    lv <- if (is.factor(v)) levels(v) else sort(unique(as.character(v)))
    if (length(lv) < 2L) {
      stop(errorCondition(sprintf("`%s` has a single level; there is nothing to compare.", term),
                          class = "nestimate_bad_input", call = NULL))
    }
    return(list(values = lv, labels = lv, shown = lv))
  }
  if (anyNA(values)) {
    stop(errorCondition("`values` must not be missing.", class = "nestimate_bad_input", call = NULL))
  }
  named <- !is.null(names(values)) && all(nzchar(names(values)))
  list(values = unname(values), labels = if (named) names(values) else shown(unname(values)),
       shown = shown(unname(values)))
}

# Values as text: three significant digits, but never fewer than the whole part of a number
# (a year), and more where two different values would read the same.
.tr_shown_values <- function(v) {
  if (!is.numeric(v)) return(as.character(v))
  written <- function(digits) vapply(v, format, character(1), digits = digits, trim = TRUE)
  distinct <- vapply(3:15, function(k) !anyDuplicated(written(k)[!duplicated(v)]), logical(1))
  written(if (any(distinct)) (3:15)[which(distinct)[1L]] else 15L)
}

# "achievement: p25 (0.268)" or, when a value is its own label, "week = 12".
.tr_value_names <- function(term, chosen) {
  ifelse(chosen$labels == chosen$shown, sprintf("%s = %s", term, chosen$shown),
         sprintf("%s: %s (%s)", term, chosen$labels, chosen$shown))
}

.tr_values <- function(x, term, value) {
  if (is.null(term)) return(list())
  .tr_check_term(x, term)
  if (length(value) != 1L || is.na(value)) {
    stop(errorCondition("`value` must be a single value of `term`.", class = "nestimate_bad_input", call = NULL))
  }
  stats::setNames(list(value), term)
}

# ---------------------------------------------------------------------------
# Bootstrap
# ---------------------------------------------------------------------------

# Resample `actor` clusters with replacement. A cluster drawn twice becomes two clusters:
# its sequence ids and actor ids get the draw number.
.tr_resample <- function(trans, actor) {
  idx <- split(seq_len(nrow(trans)), trans[[actor]], drop = TRUE)
  draw <- sample(length(idx), length(idx), replace = TRUE)
  rows <- unlist(idx[draw], use.names = FALSE)
  copy <- rep(seq_along(draw), lengths(idx[draw]))
  out <- trans[rows, , drop = FALSE]
  cols <- unique(c("sequence", actor))
  out[cols] <- lapply(out[cols], function(v) paste(copy, v))
  rownames(out) <- NULL
  out
}

# Independent bootstrap draws, in parallel when cores > 1 (see .tr_parallel()); set.seed()
# before the call reproduces the draws for the same `cores`. Warnings in a worker are counted there (a
# fork cannot pass them back) and reported once.
.tr_boot_draws <- function(iter, cores, one) {
  counted <- function(i) {
    n_warn <- 0L
    out <- withCallingHandlers(one(), warning = function(w) {
      n_warn <<- n_warn + 1L
      invokeRestart("muffleWarning")
    })
    out$warnings <- n_warn
    out
  }
  draws <- if (cores > 1L) .tr_parallel(iter, cores, counted) else lapply(seq_len(iter), counted)
  failed <- !vapply(draws, is.list, logical(1))
  if (any(failed)) {
    stop(errorCondition(sprintf("%d of %d bootstrap draws failed: %s", sum(failed), iter,
                                format(draws[[which(failed)[1L]]])), class = "nestimate_bootstrap_failed",
                        call = NULL))
  }
  n_warn <- sum(vapply(draws, function(d) d$warnings, integer(1)))
  if (n_warn > 0L) {
    warning(warningCondition(sprintf(
      "%d warnings were raised while refitting the %d bootstrap draws.", n_warn, iter),
      class = "nestimate_boot_warnings"))
  }
  bad <- sum(vapply(draws, function(d) d$nonconverged, numeric(1)))
  if (bad > 0) {
    warning(warningCondition(sprintf("%d bootstrap row fits did not converge.", bad),
                             class = "nestimate_no_converge"))
  }
  draws
}

# Parallel draws need one independent stream per worker (L'Ecuyer-CMRG). The streams are
# seeded from the caller's own generator, so set.seed() alone makes the run reproducible;
# the caller's generator and its state are restored afterwards, advanced by the one draw
# that seeded the streams.
.tr_parallel <- function(iter, cores, counted) {
  stream_seed <- sample.int(.Machine$integer.max, 1L)
  saved_seed <- get(".Random.seed", envir = globalenv())
  saved_kind <- RNGkind()
  on.exit({
    RNGkind(saved_kind[1], saved_kind[2], saved_kind[3])
    assign(".Random.seed", saved_seed, envir = globalenv())
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(stream_seed)
  parallel::mclapply(seq_len(iter), counted, mc.cores = cores, mc.set.seed = TRUE)
}

.tr_check_cores <- function(iter, cores, level) {
  stopifnot(
    "`iter` must be an integer of at least 2" = length(iter) == 1L && is.finite(iter) && iter >= 2 && iter == floor(iter),
    "`cores` must be a single positive integer" = length(cores) == 1L && is.finite(cores) && cores >= 1 && cores == floor(cores),
    "`level` must be a single number between 0 and 1" = length(level) == 1L && level > 0 && level < 1)
}

# Percentile limits at rank (B + 1) p of B resamples, where each tail holds p of the distribution
# (Davison & Hinkley 1997). R's default rank (B - 1) p + 1 lies further in: 94% for 95% at B = 200.
.tr_quantile <- function(v, probs) {
  v <- v[!is.na(v)]
  if (length(v)) stats::quantile(v, probs = probs, names = FALSE, type = 6) else rep(NA_real_, length(probs))
}

# Two-sided bootstrap p-value: twice the smaller share of draws on either side of zero,
# with one added to each count and to the number of draws.
.tr_boot_p <- function(v) {
  v <- v[!is.na(v)]
  if (!length(v)) return(NA_real_)
  if (all(abs(v) < 1e-12)) return(1)
  n <- length(v)
  min(1, 2 * min((sum(v <= 0) + 1) / (n + 1), (sum(v >= 0) + 1) / (n + 1)))
}

# Storey's adaptive FDR: BH times pi0 = #(p > lambda) / ((1 - lambda) m), capped at 1
# (Storey 2002, lambda = 0.5). pi0 <= 1, so the adjusted values are never larger than BH's.
# A missing p-value stays missing and is not counted among the tests.
.tr_storey <- function(p, lambda = 0.5) {
  ok <- !is.na(p)
  q <- rep(NA_real_, length(p))
  if (!any(ok)) return(q)
  upper_tail <- sum(p[ok] > lambda)
  # Fall back to BH when the upper tail cannot estimate the null proportion.
  pi0 <- if (upper_tail == 0L) 1 else min(1, upper_tail / ((1 - lambda) * sum(ok)))
  q[ok] <- pmin(1, pi0 * stats::p.adjust(p[ok], method = "BH"))
  q
}

# ---------------------------------------------------------------------------
# Contrasts
# ---------------------------------------------------------------------------

#' Estimate how much each transition changes with a covariate
#'
#' `transition_effects()` compares the networks that a [transition_regression()]
#' predicts at two values of a covariate, such as low and high achievement. Each
#' row of the result is one transition, with its probability at both values, the
#' difference between them, their ratio and 95% intervals.
#'
#' A coefficient of the regression compares one next state with a reference next
#' state on the log-odds scale, which is hard to read as a change in the network.
#' The difference is on the scale of the network itself: 0.10 means that the
#' transition is ten percentage points more likely at the second value. An
#' interval that excludes zero supports a change in that direction under the
#' fitted model. An interval that includes zero does not show that the transition
#' stays the same, because a small change can remain undetected. The effects are
#' associations and do not show that the covariate causes the change.
#'
#' @param x A fitted model from [transition_regression()], also one with
#'   `mixed = TRUE` (see *Mixed models*). For the `print()` and `plot()`
#'   methods: a table from `transition_effects()`, or its `summary()` for
#'   `print()`.
#' @param term Character or `NULL`. The covariate whose effect is reported;
#'   the other covariates keep their observed values. `NULL` (default)
#'   reports every covariate of the model, each against its own reference
#'   value. For the `plot()`, `summary()` and
#'   `as.data.frame()` methods: `NULL` (default) for every covariate of the
#'   table, or the covariate(s) whose contrasts are drawn or listed, so that a table
#'   computed for several covariates gives one covariate's change network or
#'   bars per call. A name absent from the table raises `nestimate_bad_input`.
#' @param values `NULL` (default) or two values: the reference, then the
#'   comparison. Numbers for a numeric covariate, levels for a factor. By
#'   default a numeric covariate is compared at its 75th against its 25th
#'   percentile over the transitions the model is fitted on (the interquartile
#'   contrast; labelled `p75` and `p25`), and a factor level by level against
#'   its first level, one contrast per other level (with levels `A`, `B` and
#'   `C`: `B` against `A` and `C` against `A`). `values` is accepted only
#'   with a single `term`. The model is fitted once, so any two values can
#'   be read without refitting.
#'   Names given to the values label the table and the plots.
#' @param iter The number of bootstrap resamples (default 200; at least 2). More
#'   resamples make the limits of the intervals more stable from run to run. They
#'   do not make the intervals narrower.
#' @param level The confidence level of the intervals (default 0.95). See
#'   *Intervals*.
#' @param min_probability Numeric. Only transitions whose pooled probability
#'   (the TNA weight, covariates ignored) is at least this value are tested
#'   (default 0.05). Rare transitions have little data behind them. The choice
#'   depends on the overall probability and not on the size of the change, so it
#'   does not favour transitions that differ (Bourgon et al., 2010).
#' @param adjust Whether the table also holds p-values, and whether they are
#'   adjusted for the number of transitions tested. The intervals are the same
#'   with every choice.
#'   * `FALSE` (default) gives the intervals only.
#'   * `"none"` adds the unadjusted p-value `p`.
#'   * `TRUE` or `"storey"` adds `p` and the adjusted p-value `p_adjusted`. See
#'     *P-values*.
#' @param min_resamples Number between 1 and `iter`. An interval is reported
#'   only when at least this many bootstrap draws gave a usable value for the
#'   transition (default half of `iter`). A draw is not usable for an origin
#'   state that was absent from the resample or whose refit did not converge.
#'   With fewer usable draws the interval is missing, the direction is
#'   `"unavailable"`, and a warning of class `nestimate_few_resamples` says how
#'   many transitions are concerned.
#' @param what For `as.data.frame()`: `"effects"` (default) the table of
#'   contrasts, or `"support"`, one row per origin state with what its
#'   intervals rest on: `transitions`, `actors` (the resampled units with a
#'   departure from the state), `estimator`, `converged`, `nonconverged_refits`
#'   (bootstrap refits of the state that did not converge and were left out),
#'   `tested` (transitions tested per contrast) and `min_resamples` (the fewest
#'   usable draws among them).
#' @param digits For the `print()` method: decimals shown. Default `2`.
#' @param sort Logical. `TRUE` (default) sorts by the size of the difference;
#'   `FALSE` by transition.
#' @param cores Integer. Cores for the bootstrap. Default `1`. With more than
#'   one, each core draws from its own L'Ecuyer-CMRG stream, seeded from the
#'   session's random state, so `set.seed()` before the call reproduces the
#'   result for the same `cores`; the session's generator is restored
#'   afterwards. Parallel draws use forked processes, which Windows does not
#'   have.
#' @param object For the `summary()` method: an object of class
#'   `net_transition_effects`.
#' @param alpha For the `summary()` method: the level at which adjusted
#'   p-values are counted. Default `0.05`.
#' @param type For the `plot()` method: `"network"` (default) draws the change
#'   network with `cograph::splot()`; the others return a ggplot. `"bars"`
#'   draws the differences with their intervals. `"dumbbell"` draws one row
#'   per transition whose interval excludes zero, from its probability at the
#'   reference value (open circle) to its probability at the comparison value
#'   (filled circle), with the difference beside it; several contrasts are
#'   stacked on one probability scale. `"terms"` draws the same transitions
#'   under every covariate of the table, each difference with its interval,
#'   and needs at least two contrasts.
#' @param width For `type = "network"`: `"change"` (default) draws only the
#'   transitions whose interval excludes zero, with width by the size of the
#'   change; `"probability"` draws every transition, width by probability, the
#'   ones whose interval includes zero grey and dotted.
#' @param minimum For `type = "network"`: transitions below this probability
#'   at both values are not drawn. Default `0.05`.
#' @param show_top,label_top For `type = "network"`: the number of largest
#'   changes drawn and labelled (default all).
#' @param label_with For `type = "network"`: what the edge labels show.
#'   `"difference"` (default) the signed difference in probability, comparison
#'   minus reference, such as `-0.13`; `"probabilities"` the two predicted
#'   probabilities, reference first, such as `0.24 -> 0.12`.
#' @param key Logical. For `type = "network"`: `TRUE` (default) draws a key
#'   under the network that says what the colours, the line types and the
#'   labels mean.
#' @param top_n For `type = "bars"`, `"dumbbell"` and `"terms"`: the number
#'   of largest differences drawn. Default `20`.
#' @param title For `type = "network"`: the title; by default the covariate and
#'   its two values.
#' @param ... For the `plot()` method with `type = "network"`: passed to
#'   `cograph::splot()`. Otherwise ignored.
#'
#' @return A data frame of class `net_transition_effects` with one row per tested
#'   transition of each contrast:
#'   \describe{
#'     \item{`from`, `to`}{The state the transition leaves and the state it enters.}
#'     \item{`term`, `reference`, `comparison`}{The covariate and the two values that
#'       are compared.}
#'     \item{`pooled`}{The probability of the transition with the covariates ignored,
#'       which is its TNA weight.}
#'     \item{`prob_reference`, `prob_comparison`}{The predicted probabilities at the
#'       two values.}
#'     \item{`difference`, `lower`, `upper`}{The comparison probability minus the
#'       reference probability, and its interval. A positive value means that the
#'       transition is more likely at the comparison value.}
#'     \item{`excludes_zero`}{Whether the interval of the difference lies entirely
#'       above or below zero.}
#'     \item{`ratio`, `ratio_lower`, `ratio_upper`}{The comparison probability divided
#'       by the reference probability, and its interval from the same resamples. A
#'       ratio of 2 means twice as likely. A small difference can have a large ratio
#'       when both probabilities are low. It is `NA` when the reference probability
#'       is 0.}
#'     \item{`p`, `p_adjusted`}{The p-values, when `adjust` asks for them.}
#'     \item{`resamples`}{The number of draws in which the contrast could be
#'       calculated.}
#'   }
#'
#'   `print()` names the covariate and its values above the table, gives the number
#'   of transitions tested and how many intervals exclude zero, and rounds to
#'   `digits` decimals.
#'
#'   `summary()` returns only the transitions whose interval excludes zero, with the
#'   same columns. Its print also counts how many rise and fall and, with adjusted
#'   p-values, how many are below `alpha`.
#'
#'   `as.data.frame()` returns every tested transition as a plain data frame, with a
#'   further column `direction`: `"rises"` or `"falls"` when the interval lies above
#'   or below zero, `"unclear"` when it includes zero and `"unavailable"` when there
#'   is no interval.
#'
#'   `plot()` returns invisibly the drawn edges for `type = "network"` (`from`, `to`,
#'   `prob_reference`, `prob_comparison`, `difference`, `direction`), and a ggplot for
#'   the other types.
#'
#' @section Intervals:
#' The intervals come from a cluster bootstrap. Each resample draws the actors of
#' the model with replacement, together with all their transitions, refits the
#' model and calculates the difference and the ratio again. Drawing whole actors
#' allows for the likeness of one actor's sequences. Without an `actor` in the
#' model, whole sequences are drawn.
#'
#' The limits are percentiles of the resampled values. With \eqn{B} resamples and
#' a share \eqn{p} left out in each tail, they are the values of rank
#' \eqn{(B + 1) p} and \eqn{(B + 1)(1 - p)}, interpolated between neighbours
#' (Davison & Hinkley, 1997).
#'
#' @section P-values:
#' The p-value `p` is two-sided and counts how often the resampled difference falls
#' on the other side of zero. With \eqn{B} usable resamples, of which \eqn{n_1}
#' are at or below zero and \eqn{n_2} at or above it, it is
#' \eqn{\min(1, 2 (\min(n_1, n_2) + 1) / (B + 1))}, or 1 when every resampled
#' difference is zero. Its smallest possible value
#' therefore depends on `iter`: with 200 resamples it is 0.01.
#'
#' `p_adjusted` controls the expected share of false findings among the transitions
#' of one contrast that are declared significant (the false discovery rate) with
#' the method of Storey (2002). It is never larger than the adjustment of
#' Benjamini and Hochberg, which is used when no p-value lies above 0.5. The
#' probabilities that leave one state sum to one, so the tests depend on each other
#' and the adjusted values are approximate.
#'
#' @section Mixed models:
#' For a model fitted with `mixed = TRUE`, the probabilities are those of a typical
#' actor and unit, with the random effects at zero. The intervals and p-values come
#' from `iter` draws of the fixed effects from their estimated sampling
#' distribution and not from a bootstrap. `cores` and `min_resamples` are not used.
#'
#' @section The change network:
#' `plot()` draws the transitions that change as a network. Blue solid edges are
#' more likely at the comparison value, and red dashed edges are less likely. Each
#' label gives the signed difference in probability or, with
#' `label_with = "probabilities"`, the two probabilities with the reference first.
#' Up to four contrasts are drawn in one row.
#'
#' @references
#' Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and Their
#' Application*. Cambridge University Press. \doi{10.1017/CBO9780511802843}
#'
#' Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering
#' increases detection power for high-throughput experiments. \emph{PNAS},
#' 107(21), 9546-9551. \doi{10.1073/pnas.0914005107}
#'
#' Storey, J. D. (2002). A direct approach to false discovery rates.
#' \emph{Journal of the Royal Statistical Society B}, 64(3), 479-498.
#' \doi{10.1111/1467-9868.00346}
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = c("Achiever", "progress"),
#'                              actor = "Group")
#' set.seed(1)
#' # 20 resamples for speed; use at least 200 in an analysis
#' eff <- transition_effects(fit, term = "Achiever", values = c("Low", "High"),
#'                           iter = 20)
#' # the transitions whose interval excludes zero
#' summary(eff)
#' # the largest differences, with or without support
#' head(eff)
#'
#' @seealso [transition_regression()] to fit the model; [predicted_network()] for
#'   the network at one value; [transition_curve()] for the change over many values
#'   of a numeric covariate; [effects_agreement()] to compare two tables of effects.
#' @export
transition_effects <- function(x, term = NULL, values = NULL, iter = 200, level = 0.95, min_probability = 0.05,
                               adjust = FALSE, sort = TRUE, cores = 1L,
                               min_resamples = ceiling(iter / 2)) {
  adjust <- .tr_adjust(adjust)
  # a mixed fit: intervals from draws of its fixed effects, no refitting, so no cores
  if (inherits(x, "net_transition_mixed")) {
    .tr_check_cores(iter, 1L, level)
    return(.tm_effects(x, term, values, iter, level, min_probability, adjust, sort))
  }
  .tr_check_cores(iter, cores, level)
  .tr_check_fit(x)
  if (!is.numeric(min_resamples) || length(min_resamples) != 1L || !is.finite(min_resamples) ||
      min_resamples < 1 || min_resamples > iter) {
    stop(errorCondition("`min_resamples` must be a single number between 1 and `iter`.",
                        class = "nestimate_bad_input", call = NULL))
  }
  terms <- term %||% x$covariates
  if (!length(terms)) {
    stop(errorCondition("The model has no covariates, so there is no effect to report.",
                        class = "nestimate_bad_input", call = NULL))
  }
  lapply(terms, .tr_check_term, x = x)
  if (!is.null(values) && (length(terms) != 1L || length(values) != 2L)) {
    stop(errorCondition("`values` must be two values of one `term`, reference first.",
                        class = "nestimate_bad_input", call = NULL))
  }
  specs <- .tr_contrast_specs(x, terms, values)
  point <- lapply(specs, function(sp) list(
    a = .tr_marginal_matrix(x$fits, x$transitions, sp$ref),
    b = .tr_marginal_matrix(x$fits, x$transitions, sp$cmp)))
  # each resample is refitted once; every contrast is read from that refit
  draws <- .tr_boot_draws(iter, cores, function() {
    tr <- .tr_resample(x$transitions, x$actor)
    fits <- .tr_fit_rows(tr, x$covariates, x$estimator, isTRUE(x$standardize))
    pairs <- lapply(specs, function(sp) list(a = .tr_marginal_matrix(fits, tr, sp$ref),
                                             b = .tr_marginal_matrix(fits, tr, sp$cmp)))
    # a row whose refit did not converge contributes nothing to this draw
    bad <- !.tr_converged(fits)
    list(difference = lapply(pairs, function(pr) .tr_blank_rows(pr$b - pr$a, bad)),
         ratio = lapply(pairs, function(pr) .tr_blank_rows(.tr_ratio(pr$b, pr$a), bad)),
         nonconverged = sum(bad), nonconverged_from = bad)
  })
  pooled <- prop.table(table(x$transitions$from, x$transitions$to), 1)
  states <- rownames(point[[1L]]$a)
  as_array <- function(m) array(unlist(m), dim = c(length(states), length(states), iter),
                                dimnames = list(states, states, NULL))
  single <- .tr_single_actor(x$transitions, x$actor)
  parts <- Map(function(sp, pt, j) {
    boot <- as_array(lapply(draws, function(d) d$difference[[j]]))
    boot_ratio <- as_array(lapply(draws, function(d) d$ratio[[j]]))
    # one actor gives the same estimate in every resample, and a covariate that never
    # varies gives no difference: neither is an interval
    unknown <- states %in% c(single, .tr_constant_states(x$transitions, sp$term))
    boot[unknown, , ] <- NA_real_
    boot_ratio[unknown, , ] <- NA_real_
    .tr_contrast_rows(sp, pt, boot, boot_ratio, level, states, pooled, min_probability, j, adjust,
                      min_resamples)
  }, specs, point, seq_along(specs))
  out <- do.call(rbind, unname(parts))
  # a contrast with no point estimate (a level absent from an origin state) is unavailable
  # by construction, not for want of draws
  few <- sum(out$resamples < min_resamples & !is.na(out$difference))
  if (few > 0L) {
    warning(warningCondition(sprintf(
      "%d tested contrasts rest on fewer than %d usable bootstrap draws; their intervals are reported as unavailable. See as.data.frame(x, what = \"support\").",
      few, as.integer(min_resamples)), class = "nestimate_few_resamples"))
  }
  support <- .tr_support(x, draws, out, states)
  out <- .tr_effects_table(out, specs, adjust, sort, states, iter, x$actor, level)
  attr(out, "support") <- support
  out
}

# Origin states whose departures all come from one actor.
.tr_single_actor <- function(trans, actor) {
  n <- tapply(as.character(trans[[actor]]), trans$from, function(v) length(unique(v)))
  names(n)[!is.na(n) & n == 1L]
}

# Origin states with several next states among whose departures `term` has one value: its
# effect there is not estimated.
.tr_constant_states <- function(trans, term) {
  values <- tapply(as.character(trans[[term]]), trans$from, function(v) length(unique(v)))
  targets <- tapply(as.character(trans$to), trans$from, function(v) length(unique(v)))
  names(values)[!is.na(values) & values == 1L & targets > 1L]
}

# `adjust` as the user gives it: FALSE (the interval only), TRUE (the default adjustment,
# Storey's), or the name of what to report: "storey", "none" (the unadjusted p-value) or
# "interval". Returned as one of the three names.
.tr_adjust <- function(adjust) {
  if (is.null(adjust) || isFALSE(adjust)) return("interval")
  if (isTRUE(adjust)) return("storey")
  types <- c("interval", "storey", "none")
  # a type may be abbreviated, as it could when the argument was matched by match.arg()
  adjust <- if (is.character(adjust) && length(adjust) == 1L && !is.na(adjust)) types[pmatch(adjust, types)] else NA
  if (is.na(adjust)) {
    stop(errorCondition("`adjust` must be TRUE, FALSE, or one of \"storey\" and \"none\".",
                        class = "nestimate_bad_input", call = NULL))
  }
  adjust
}

# The finished effects table: ordered, with its columns in their documented order and the
# attributes print(), summary() and plot() read.
.tr_effects_table <- function(out, specs, adjust, sort, states, iter, actor, level) {
  reported <- switch(adjust, interval = character(0), none = "p", storey = c("p", "p_adjusted"))
  keys <- if (sort) list(out$contrast, -abs(out$difference), out$from, out$to) else
    list(out$contrast, out$from, out$to)
  out <- out[do.call(order, keys), , drop = FALSE]
  contrasts <- .tr_contrast_table(specs, out)
  out <- out[c("from", "to", "term", "reference", "comparison", "pooled", "prob_reference",
               "prob_comparison", "difference", "lower", "upper", "excludes_zero", "ratio", "ratio_lower",
               "ratio_upper", reported, "resamples")]
  rownames(out) <- NULL
  attr(out, "states") <- states
  attr(out, "iter") <- iter
  attr(out, "actor") <- actor
  attr(out, "level") <- level
  # one row per contrast, with the whole table's counts: print() of head() still reports them
  attr(out, "contrasts") <- contrasts
  class(out) <- c("net_transition_effects", "data.frame")
  out
}

# Rows (origin states) flagged in `bad` are set to missing: a refit that did not converge
# gives no usable prediction for that state in that draw.
.tr_blank_rows <- function(m, bad) {
  drop <- intersect(names(bad)[bad], rownames(m))
  if (length(drop)) m[drop, ] <- NA_real_
  m
}

# What the intervals of each origin state rest on: its transitions, the resampled units
# (actors) that contribute a departure from it, its estimator, the bootstrap refits that
# did not converge, and the fewest usable draws among its tested transitions.
.tr_support <- function(x, draws, out, states) {
  fit <- summary(x)
  from <- as.character(x$transitions$from)
  actors <- vapply(states, function(s) length(unique(x$transitions[[x$actor]][from == s])), integer(1))
  failed <- Reduce(`+`, lapply(draws, function(d) as.integer(d$nonconverged_from[states] %in% TRUE)),
                   integer(length(states)))
  fewest <- vapply(states, function(s) {
    v <- out$resamples[out$from == s]
    if (length(v)) as.integer(min(v)) else NA_integer_
  }, integer(1))
  data.frame(from = states, transitions = fit$transitions[match(states, fit$from)], actors = actors,
             estimator = fit$estimator[match(states, fit$from)],
             converged = fit$converged[match(states, fit$from)],
             nonconverged_refits = failed, tested = as.integer(table(factor(out$from, levels = states))) %/%
               max(1L, length(unique(out$contrast))),
             min_resamples = fewest, row.names = NULL)
}

# A probability of 0 at the reference has no ratio.
.tr_ratio <- function(b, a) ifelse(a > 0, b / a, NA_real_)

# The contrasts to compute: for each term, its reference value against every other value
# (one contrast for a numeric covariate or for given values; one per level after the first
# for a factor).
.tr_contrast_specs <- function(x, terms, values) {
  unlist(lapply(terms, function(t) {
    ch <- .tr_chosen_values(x, t, values)
    lapply(seq.int(2L, length(ch$values)), function(j) list(
      term = t, ref = .tr_values(x, t, ch$values[1L]), cmp = .tr_values(x, t, ch$values[j]),
      reference = ch$labels[1L], comparison = ch$labels[j],
      reference_value = ch$shown[1L], comparison_value = ch$shown[j]))
  }), recursive = FALSE)
}

.tr_contrast_rows <- function(sp, pt, boot, boot_ratio, level, states, pooled, min_probability, j, adjust,
                              min_resamples = 1) {
  a <- (1 - level) / 2
  out <- data.frame(from = rep(states, times = length(states)), to = rep(states, each = length(states)),
                    term = sp$term, reference = sp$reference, comparison = sp$comparison,
                    prob_reference = as.vector(pt$a), prob_comparison = as.vector(pt$b),
                    difference = as.vector(pt$b - pt$a),
                    lower = as.vector(apply(boot, c(1, 2), .tr_quantile, probs = a)),
                    upper = as.vector(apply(boot, c(1, 2), .tr_quantile, probs = 1 - a)),
                    ratio = as.vector(.tr_ratio(pt$b, pt$a)),
                    ratio_lower = as.vector(apply(boot_ratio, c(1, 2), .tr_quantile, probs = a)),
                    ratio_upper = as.vector(apply(boot_ratio, c(1, 2), .tr_quantile, probs = 1 - a)),
                    resamples = as.vector(apply(!is.na(boot), c(1, 2), sum)), contrast = j)
  out$pooled <- as.vector(pooled[cbind(out$from, out$to)])
  tested <- which(out$pooled > 0 & out$pooled >= min_probability)
  out <- out[tested, , drop = FALSE]
  if (adjust != "interval") {
    out$p <- as.vector(apply(boot, c(1, 2), .tr_boot_p))[tested]
  }
  # an interval on too few usable draws is not reported; a draw whose reference probability
  # is 0 has a difference but no ratio, so the ratios are counted on their own
  few <- out$resamples < min_resamples
  out[few, c("lower", "upper")] <- NA_real_
  ratios <- as.vector(apply(!is.na(boot_ratio), c(1, 2), sum))[tested]
  out[few | ratios < min_resamples, c("ratio_lower", "ratio_upper")] <- NA_real_
  unavailable <- is.na(out$difference) | is.na(out$lower) | is.na(out$upper)
  out$excludes_zero <- ifelse(unavailable, NA, out$lower > 0 | out$upper < 0)
  # the false discovery rate is taken over the transitions of one contrast, one network
  if (adjust != "interval") out$p[unavailable] <- NA_real_
  if (adjust == "storey") out$p_adjusted <- .tr_storey(out$p)
  out
}

.tr_contrast_table <- function(specs, out) {
  per <- split(out, factor(out$contrast, levels = seq_along(specs)))
  data.frame(term = vapply(specs, function(sp) sp$term, ""),
             reference = vapply(specs, function(sp) sp$reference, ""),
             comparison = vapply(specs, function(sp) sp$comparison, ""),
             reference_value = vapply(specs, function(sp) sp$reference_value, ""),
             comparison_value = vapply(specs, function(sp) sp$comparison_value, ""),
             tested = vapply(per, nrow, integer(1)),
             unavailable = vapply(per, function(d) sum(is.na(d$excludes_zero)), integer(1)),
             excluding = vapply(per, function(d) sum(d$excludes_zero, na.rm = TRUE), integer(1)),
             rises = vapply(per, function(d) sum(.tr_direction(d) == "rises"), integer(1)),
             falls = vapply(per, function(d) sum(.tr_direction(d) == "falls"), integer(1)),
             row.names = NULL)
}

# The rows of an effects table split by contrast, in the order of its contrasts attribute,
# each keeping the table's attributes and with the matching contrast row as "contrast".
.tr_split_contrasts <- function(x) {
  d <- structure(x, class = "data.frame")
  info <- attr(x, "contrasts")
  key <- paste(d$term, d$reference, d$comparison, sep = "\r")
  info_key <- if (is.null(info)) unique(key) else paste(info$term, info$reference, info$comparison, sep = "\r")
  info_key <- info_key[info_key %in% key]
  lapply(info_key, function(k) {
    part <- x[key == k, , drop = FALSE]
    attr(part, "contrast") <- if (is.null(info)) NULL else info[match(k, paste(info$term, info$reference,
                                                                           info$comparison, sep = "\r")), ]
    part
  })
}

# The rows of an effects table for the covariates in `term` (every row when NULL). The
# contrasts attribute keeps the matching contrasts, so counts and titles stay those of the
# full table; `[` keeps the other attributes and the class.
.tr_select_terms <- function(x, term) {
  if (is.null(term)) return(x)
  d <- structure(x, class = "data.frame")
  info <- attr(x, "contrasts")
  known <- unique(c(info$term, d$term))
  if (!is.character(term) || !length(term) || anyNA(term) || !all(term %in% known)) {
    stop(errorCondition(sprintf("`term` must be among the table's covariates: %s.",
                                paste(known, collapse = ", ")), class = "nestimate_bad_input", call = NULL))
  }
  out <- x[d$term %in% term, , drop = FALSE]
  if (!is.null(info)) {
    info <- info[info$term %in% term, , drop = FALSE]
    rownames(info) <- NULL
    attr(out, "contrasts") <- info
  }
  out
}

# "Transition effects of week: 12 against 1", with the values beside their labels when
# they differ ("p75 (0.805) against p25 (0.364)").
.tr_effects_title <- function(part) {
  d <- structure(part, class = "data.frame")
  info <- attr(part, "contrast")
  labels <- c(d$reference[1], d$comparison[1])
  values <- if (is.null(info)) labels else c(info$reference_value, info$comparison_value)
  shown <- ifelse(labels == values, labels, sprintf("%s (%s)", labels, values))
  sprintf("Transition effects of %s: %s against %s", d$term[1], shown[2], shown[1])
}

.tr_interval_note <- function(level) {
  sprintf("  [%s interval]; * the interval of the difference excludes zero",
          if (is.null(level)) "percentile" else paste0(format(100 * level), "%"))
}

#' @rdname transition_effects
#' @export
print.net_transition_effects <- function(x, digits = 2L, ...) {
  d <- structure(x, class = "data.frame")
  if (!nrow(d) || !all(.tr_effect_columns %in% names(d))) {
    print(d, ...)
    return(invisible(x))
  }
  invisible(lapply(.tr_split_contrasts(x), function(part) {
    info <- attr(part, "contrast")
    cat(.tr_effects_title(part), "\n", sep = "")
    if (is.null(info)) {
      cat(sprintf("  %d transitions, %d with an interval that excludes zero\n", nrow(part),
                  sum(part$excludes_zero, na.rm = TRUE)))
    } else {
      cat(sprintf("  %d transitions tested, %d with an interval that excludes zero%s\n", info$tested,
                  info$excluding, if (nrow(part) < info$tested) sprintf("; %d shown", nrow(part)) else ""))
    }
    cat(.tr_interval_note(attr(x, "level")), "\n\n", sep = "")
    print(.tr_effects_display(structure(part, class = "data.frame"), digits, attr(x, "iter")),
          row.names = FALSE, right = TRUE, ...)
    cat("\n")
  }))
  invisible(x)
}

.tr_effect_columns <- c("from", "to", "term", "reference", "comparison", "prob_reference", "prob_comparison",
                        "difference", "lower", "upper", "excludes_zero", "ratio", "ratio_lower", "ratio_upper")

# One printed line per transition: the two probabilities headed by their values, each
# effect as "estimate [lower, upper]" with a star when the interval of the difference
# excludes zero, p-values to 2 significant digits; `resamples` only when some draws could
# not compute the contrast. The data frame itself keeps every column.
.tr_effects_display <- function(d, digits, iter) {
  num <- function(v) formatC(round(v, digits), format = "f", digits = digits)
  with_interval <- function(v, lo, hi) sprintf("%s [%s, %s]", num(v), num(lo), num(hi))
  # headed by the values compared, whatever they are called
  shown <- stats::setNames(data.frame(d$from, d$to, num(d$prob_reference), num(d$prob_comparison)),
                           c("from", "to", d$reference[1], d$comparison[1]))
  shown$difference <- paste0(with_interval(d$difference, d$lower, d$upper), ifelse(d$excludes_zero, " *", "  "))
  shown$ratio <- with_interval(d$ratio, d$ratio_lower, d$ratio_upper)
  if ("p" %in% names(d)) shown$p <- signif(d$p, 2)
  if ("p_adjusted" %in% names(d)) shown$p_adjusted <- signif(d$p_adjusted, 2)
  if ("resamples" %in% names(d) && !is.null(iter) && any(d$resamples < iter)) shown$resamples <- d$resamples
  shown
}

#' @rdname transition_effects
#' @export
summary.net_transition_effects <- function(object, alpha = 0.05, term = NULL, ...) {
  object <- .tr_select_terms(object, term)
  d <- structure(object, class = "data.frame")
  out <- object[which(d$excludes_zero), , drop = FALSE]
  info <- attr(object, "contrasts")
  if (!is.null(info) && "p_adjusted" %in% names(d)) {
    info$below_alpha <- vapply(seq_len(nrow(info)), function(i) {
      sum(d$p_adjusted[d$term == info$term[i] & d$reference == info$reference[i] &
                         d$comparison == info$comparison[i]] < alpha, na.rm = TRUE)
    }, integer(1))
  }
  attr(out, "contrasts") <- info
  attr(out, "alpha") <- alpha
  class(out) <- c("summary.net_transition_effects", "data.frame")
  out
}

#' @rdname transition_effects
#' @export
print.summary.net_transition_effects <- function(x, digits = 2L, ...) {
  info <- attr(x, "contrasts")
  d <- structure(x, class = "data.frame")
  # every contrast is reported, also one whose intervals all include zero
  rows <- if (is.null(info)) unique(d[c("term", "reference", "comparison")]) else info
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i, , drop = FALSE]
    part <- x[d$term == r$term & d$reference == r$reference & d$comparison == r$comparison, , drop = FALSE]
    attr(part, "contrast") <- if (is.null(info)) NULL else r
    title <- if (nrow(part)) .tr_effects_title(part) else
      sprintf("Transition effects of %s: %s against %s", r$term, r$comparison, r$reference)
    cat(title, "\n", sep = "")
    below <- if ("below_alpha" %in% names(r)) sprintf("; %d below adjusted p %s", r$below_alpha,
                                                       format(attr(x, "alpha"))) else ""
    excluding <- if (is.null(info)) nrow(part) else r$excluding
    cat(sprintf("  %s%d intervals exclude zero (%d rise, %d fall)%s%s\n",
                if (is.null(info)) "" else sprintf("%d transitions tested; ", r$tested), excluding,
                if (is.null(info)) sum(.tr_direction(part) == "rises") else r$rises,
                if (is.null(info)) sum(.tr_direction(part) == "falls") else r$falls, below,
                if (nrow(part) < excluding) sprintf("; %d shown", nrow(part)) else ""))
    if (isTRUE(r$unavailable > 0L)) {
      cat(sprintf("  Intervals unavailable for %d transitions.\n", r$unavailable))
    }
    if (!nrow(part)) {
      cat("  No interval excludes zero.\n\n")
      return(invisible())
    }
    cat(sub("; \\*.*$", "", .tr_interval_note(attr(x, "level"))), "\n\n", sep = "")
    shown <- .tr_effects_display(structure(part, class = "data.frame"), digits, attr(x, "iter"))
    shown$difference <- sub(" \\*$", "", shown$difference)
    print(shown, row.names = FALSE, right = TRUE, ...)
    cat("\n")
  }))
  invisible(x)
}

#' @rdname transition_effects
#' @export
plot.net_transition_effects <- function(x, type = c("network", "bars", "dumbbell", "terms"),
                                        width = c("change", "probability"),
                                        minimum = 0.05, show_top = Inf, label_top = Inf, top_n = 20,
                                        title = NULL, term = NULL,
                                        label_with = c("difference", "probabilities"), key = TRUE, ...) {
  type <- match.arg(type)
  width <- match.arg(width)
  label_with <- match.arg(label_with)
  if (!isTRUE(key) && !isFALSE(key)) {
    stop(errorCondition("`key` must be TRUE or FALSE.", class = "nestimate_bad_input", call = NULL))
  }
  x <- .tr_select_terms(x, term)
  parts <- .tr_split_contrasts(x)
  if (identical(type, "bars")) return(.tr_plot_bars(parts, top_n))
  if (identical(type, "dumbbell")) return(.tr_plot_dumbbell(parts, top_n))
  if (identical(type, "terms")) return(.tr_plot_terms(parts, top_n))
  if (length(parts) == 1L) {
    return(.tr_plot_change(x, width = width, minimum = minimum, show_top = show_top, label_top = label_top,
                           title = title, label_with = label_with, key = key, ...))
  }
  # one change network per contrast, side by side; par() is restored afterwards
  old <- graphics::par(mfrow = .tr_grid(length(parts)))
  on.exit(graphics::par(old), add = TRUE)
  drawn <- lapply(parts, function(part) {
    if (identical(width, "change") && !any(part$excludes_zero, na.rm = TRUE)) {
      graphics::plot.new()
      graphics::title(main = sprintf("%s: %s \u2192 %s", part$term[1], part$reference[1], part$comparison[1]))
      graphics::text(0.5, 0.5, "No interval excludes zero")
      return(NULL)
    }
    e <- .tr_plot_change(part, width = width, minimum = minimum, show_top = show_top, label_top = label_top,
                         title = NULL, label_with = label_with, key = key, ...)
    if (nrow(e)) cbind(term = part$term[1], reference = part$reference[1], comparison = part$comparison[1], e)
  })
  invisible(do.call(rbind, drawn))
}

# The verdict of each row of an effects table: "rises" or "falls" when the interval of the
# difference lies above or below zero, "unclear" when it includes zero, "unavailable"
# when no interval could be computed.
.tr_direction <- function(d) {
  ifelse(is.na(d$excludes_zero), "unavailable",
         ifelse(d$excludes_zero & d$lower > 0, "rises", ifelse(d$excludes_zero & d$upper < 0, "falls", "unclear")))
}

#' @rdname transition_effects
#' @param row.names,optional For the `as.data.frame()` method: ignored; the
#'   rows are numbered.
#' @export
as.data.frame.net_transition_effects <- function(x, row.names = NULL, optional = FALSE, term = NULL,
                                                 what = c("effects", "support"), ...) {
  what <- match.arg(what)
  if (identical(what, "support")) {
    support <- attr(x, "support")
    if (is.null(support)) {
      stop(errorCondition("This table carries no bootstrap support. Read it from the table as transition_effects() returned it (before subset()), computed with this version.",
                          class = "nestimate_bad_input", call = NULL))
    }
    return(support)
  }
  x <- .tr_select_terms(x, term)
  d <- structure(x, class = "data.frame")
  if (!all(.tr_effect_columns %in% names(d))) return(d)
  after <- match("excludes_zero", names(d))
  out <- data.frame(d[seq_len(after)], direction = .tr_direction(d), d[-seq_len(after)], row.names = NULL)
  attributes(out) <- attributes(out)[c("names", "row.names", "class")]
  out
}

#' Compare two tables of transition effects
#'
#' `effects_agreement()` measures how far two [transition_effects()] tables lead to
#' the same conclusions about the transitions they share. It answers two common
#' questions: whether the results depend on the random resamples, by comparing two
#' runs with different seeds, and whether they depend on how a covariate is coded,
#' for example as a score or in groups. Each row of the result is one contrast.
#'
#' Good agreement shows as a correlation and a `same_verdict` close to 1, no
#' `opposite` transitions, and small differences between the limits. Two runs of one
#' model share their point estimates, so their correlation is 1 (missing when all differences are equal), and only the
#' measures of the intervals are informative. Agreement shows that the results are
#' stable against that choice. It does not show that they are correct.
#'
#' @param a,b Two `net_transition_effects` tables. Two tables of one
#'   contrast each are compared directly, also when their terms differ (one
#'   covariate coded two ways); otherwise each contrast of `a` is compared with
#'   the same term and values in `b`, one row per contrast, with `term`,
#'   `reference` and `comparison` first.
#'
#' @return A data frame of class `net_effects_agreement` with one row per contrast:
#'   \describe{
#'     \item{`term`, `reference`, `comparison`}{The covariate and its two values,
#'       when several contrasts are compared.}
#'     \item{`compared`}{The number of transitions present in both tables with a
#'       difference and an interval in both. All other columns use these.}
#'     \item{`correlation`}{The correlation between the differences of the two
#'       tables, from -1 to 1.}
#'     \item{`same_sign`}{The share of transitions whose differences have the same
#'       sign, from 0 to 1.}
#'     \item{`excludes_zero_a`, `excludes_zero_b`, `excludes_zero_both`}{The number
#'       of transitions whose interval excludes zero in `a`, in `b` and in both.}
#'     \item{`opposite`}{The number of transitions whose intervals exclude zero in
#'       both tables but in opposite directions. Any value above 0 is a
#'       contradiction between the tables.}
#'     \item{`same_verdict`}{The share of transitions on which the tables agree
#'       whether the interval excludes zero, from 0 to 1.}
#'     \item{`max_limit_diff`, `mean_limit_diff`}{The largest and the mean absolute
#'       difference between the limits of the intervals, as probabilities.}
#'   }
#'   `print()` shows one line per measure and one column per contrast, rounded to
#'   `digits` decimals.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
#' set.seed(1)
#' a <- transition_effects(fit, term = "Achiever", values = c("Low", "High"), iter = 20)
#' set.seed(2)
#' b <- transition_effects(fit, term = "Achiever", values = c("Low", "High"), iter = 20)
#' # two seeds: only the limits of the intervals can differ (20 resamples for speed)
#' effects_agreement(a, b)
#'
#' @seealso [transition_effects()] for the tables that are compared.
#' @export
effects_agreement <- function(a, b) {
  if (!inherits(a, "net_transition_effects") || !inherits(b, "net_transition_effects")) {
    stop(errorCondition("`a` and `b` must be tables from transition_effects().",
                        class = "nestimate_bad_input", call = NULL))
  }
  parts_a <- .tr_split_contrasts(a)
  parts_b <- .tr_split_contrasts(b)
  # two single contrasts are compared directly, whatever their terms (a covariate coded two
  # ways); otherwise each contrast of `a` is compared with the same contrast of `b`
  if (length(parts_a) == 1L && length(parts_b) == 1L) {
    out <- .tr_agreement_row(parts_a[[1L]], parts_b[[1L]])
  } else {
    key <- function(part) paste(part$term[1], part$reference[1], part$comparison[1], sep = "\r")
    keys_b <- vapply(parts_b, key, "")
    rows <- lapply(parts_a, function(part) {
      at <- match(key(part), keys_b)
      if (is.na(at)) return(NULL)
      cbind(term = part$term[1], reference = part$reference[1], comparison = part$comparison[1],
            .tr_agreement_row(part, parts_b[[at]]))
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) {
      stop(errorCondition("`a` and `b` share no contrast (term and values).", class = "nestimate_bad_input",
                          call = NULL))
    }
  }
  rownames(out) <- NULL
  class(out) <- c("net_effects_agreement", "data.frame")
  out
}

#' @rdname effects_agreement
#' @param x For the `print()` method: the result of `effects_agreement()`.
#' @param digits For the `print()` method: decimals shown. Default `2`.
#' @param ... Ignored.
#' @export
print.net_effects_agreement <- function(x, digits = 2L, ...) {
  d <- structure(x, class = "data.frame")
  measures <- c(compared = "transitions compared", correlation = "correlation of the differences",
                same_sign = "share with the same sign", excludes_zero_a = "intervals excluding zero in a",
                excludes_zero_b = "intervals excluding zero in b", excludes_zero_both = "excluding zero in both",
                opposite = "of those, opposite signs", same_verdict = "share with the same verdict",
                max_limit_diff = "largest change of a limit", mean_limit_diff = "mean change of a limit")
  # one line per measure, one column per compared contrast
  shown <- data.frame(measure = unname(measures), check.names = FALSE)
  labels <- if ("term" %in% names(d)) d$term else "a against b"
  labels <- make.unique(labels)
  values <- lapply(seq_len(nrow(d)), function(i) {
    vapply(names(measures), function(m) {
      v <- d[[m]][i]
      counts <- c("compared", "excludes_zero_a", "excludes_zero_b", "excludes_zero_both", "opposite")
      if (m %in% counts) format(v) else formatC(v, format = "f", digits = digits)
    }, character(1))
  })
  shown[labels] <- values
  cat("Agreement of two transition effects tables\n\n")
  print(shown, row.names = FALSE, right = FALSE, ...)
  invisible(x)
}

.tr_agreement_row <- function(a, b) {
  a <- structure(a, class = "data.frame")
  b <- structure(b, class = "data.frame")
  at <- match(paste(a$from, a$to, sep = "\r"), paste(b$from, b$to, sep = "\r"))
  keep <- which(!is.na(at))
  keep <- keep[is.finite(a$difference[keep]) & is.finite(b$difference[at[keep]]) &
                 !is.na(a$excludes_zero[keep]) & !is.na(b$excludes_zero[at[keep]])]
  a <- a[keep, , drop = FALSE]
  b <- b[at[keep], , drop = FALSE]
  both <- a$excludes_zero & b$excludes_zero
  limits <- abs(c(a$lower - b$lower, a$upper - b$upper))
  variable <- function(v) length(unique(v)) > 1L
  share <- function(v) if (length(v)) mean(v) else NA_real_
  data.frame(compared = nrow(a),
             correlation = if (variable(a$difference) && variable(b$difference)) {
               stats::cor(a$difference, b$difference)
             } else NA_real_,
             same_sign = share(sign(a$difference) == sign(b$difference)),
             excludes_zero_a = sum(a$excludes_zero), excludes_zero_b = sum(b$excludes_zero),
             excludes_zero_both = sum(both),
             opposite = sum(both & .tr_direction(a) != .tr_direction(b)),
             same_verdict = share(a$excludes_zero == b$excludes_zero),
             max_limit_diff = if (length(limits)) max(limits) else NA_real_, mean_limit_diff = share(limits))
}

# ---------------------------------------------------------------------------
# Curves along a numeric covariate
# ---------------------------------------------------------------------------

#' Transition probabilities along a numeric covariate
#'
#' The probability of every transition that a [transition_regression()]
#' predicts at several values of a numeric covariate, the other covariates at
#' their observed values, with percentile intervals from the same cluster
#' bootstrap as [transition_effects()].
#'
#' @param x A `net_transition_regression`, or a `net_transition_mixed`, whose
#'   intervals come from draws of its fixed effects (no refitting; `cores` is
#'   not used). For the `print()` and `plot()`
#'   methods: a `net_transition_curve`, or its `summary()` for `print()`.
#' @param term Character. A numeric covariate of the model.
#' @param at Numeric vector or `NULL` (default). The values at which the
#'   network is predicted; by default round values across the observed range
#'   of `term` (from `pretty()`).
#' @inheritParams transition_effects
#' @param object For the `summary()` method: an object of class
#'   `net_transition_curve`.
#' @param top_n For the `plot()` method: the number of transitions that change
#'   most that are drawn. Default `4`.
#' @param type For the `plot()` method: `"lines"` (default) draws the
#'   transitions in one panel; `"panels"` draws one panel per transition, on
#'   its own scale, blue and solid when its change over the range rises, red
#'   and dashed when it falls, grey and dotted when the interval of the change
#'   includes zero; `"composition"` draws, for each origin state in `from`,
#'   where its departures go along the covariate, as stacked areas that sum to
#'   one.
#' @param from For `type = "composition"`: the origin state(s) drawn, one
#'   panel each. `NULL` (default) takes the origin states of the `top_n`
#'   transitions that change most. A name that is not an origin state of the
#'   curve raises `nestimate_bad_input`.
#' @param digits For the `print()` methods: decimals shown. Default `2`.
#' @param ... Ignored.
#'
#' @return An object of class `net_transition_curve`, a data frame with one row
#'   per observed transition and value: `from`, `to`, `term`, `value`,
#'   `probability`, `lower`, `upper`. Transitions that never occur in the data
#'   are left out. `summary()` returns one row per transition: `term`, `from`,
#'   `to`, `start` and `end` (the probability at the smallest and largest value
#'   of `at`), `change`, its percentile interval `lower`, `upper` from the same
#'   bootstrap, and `excludes_zero`, sorted by the size of the change, as a data
#'   frame of class `summary.net_transition_curve`; its print gives each change
#'   with its interval, to `digits` decimals. `plot()` returns a ggplot:
#'   one line per transition, told apart by colour, line type and point shape
#'   (`"lines"`), one panel per transition (`"panels"`), or one panel of
#'   stacked areas per origin state (`"composition"`), in which the seven most
#'   probable next states keep their own colour and the rest are summed as
#'   "other".
#'
#' @details The covariate enters the logit linearly, so each curve is a smooth
#'   trend: it shows how far a transition moves across the range and how wide
#'   the uncertainty is, not a bend at a particular value.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "progress", actor = "Group")
#' set.seed(1)
#' curve <- transition_curve(fit, term = "progress", iter = 20)
#' summary(curve)
#'
#' @seealso [transition_effects()]
#' @export
transition_curve <- function(x, term, at = NULL, iter = 200, level = 0.95, cores = 1L) {
  # a mixed fit: intervals from draws of its fixed effects, no refitting, so no cores
  mixed <- inherits(x, "net_transition_mixed")
  if (!mixed) .tr_check_fit(x)
  .tr_check_cores(iter, if (mixed) 1L else cores, level)
  if (!is.character(term) || length(term) != 1L || !term %in% x$covariates ||
      !is.numeric(x$transitions[[term]])) {
    stop(errorCondition("`term` must be a numeric covariate of the model.",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (is.null(at)) {
    # round values across the observed range of the covariate
    observed <- range(x$transitions[[term]])
    at <- pretty(observed, n = 6)
    at <- at[at >= observed[1] & at <= observed[2]]
  }
  if (!is.numeric(at) || !length(at) || any(!is.finite(at))) {
    stop(errorCondition("`at` must be numeric values of `term`.", class = "nestimate_bad_input", call = NULL))
  }
  at <- unique(at)
  states <- levels(x$transitions$from)
  if (mixed) {
    curve <- .tm_curve(x, term, at, iter)
    est <- curve$est
    boot <- curve$boot
  } else {
    curves <- function(fits, trans) matrix(unlist(lapply(at, function(v)
      as.vector(.tr_marginal_matrix(fits, trans, stats::setNames(list(v), term))))), nrow = length(states)^2)
    est <- curves(x$fits, x$transitions)
    draws <- .tr_boot_draws(iter, cores, function() {
      tr <- .tr_resample(x$transitions, x$actor)
      fits <- .tr_fit_rows(tr, x$covariates, x$estimator, isTRUE(x$standardize))
      # a row whose refit did not converge contributes nothing to this draw; the rows of
      # `value` run over the origin states within each destination
      bad <- !.tr_converged(fits)
      value <- curves(fits, tr)
      value[rep(states %in% names(bad)[bad], times = length(states)), ] <- NA_real_
      list(value = value, nonconverged = sum(bad))
    })
    boot <- array(unlist(lapply(draws, function(d) d$value)), dim = c(length(states)^2, length(at), iter))
    # one actor gives the same estimate in every resample: that is not an interval
    boot[rep(states %in% .tr_single_actor(x$transitions, x$actor), times = length(states)), , ] <- NA_real_
  }
  a <- (1 - level) / 2
  # the change from the smallest to the largest value of `at`, per draw
  first <- which.min(at)
  last <- which.max(at)
  moved <- matrix(boot[, last, ] - boot[, first, ], nrow = length(states)^2)
  moved[rep(states %in% .tr_constant_states(x$transitions, term), times = length(states)), ] <- NA_real_
  change <- data.frame(from = rep(states, times = length(states)), to = rep(states, each = length(states)),
                       lower = apply(moved, 1, .tr_quantile, probs = a),
                       upper = apply(moved, 1, .tr_quantile, probs = 1 - a))
  out <- data.frame(from = rep(rep(states, times = length(states)), times = length(at)),
                    to = rep(rep(states, each = length(states)), times = length(at)),
                    term = term, value = rep(at, each = length(states)^2),
                    probability = as.vector(est),
                    lower = as.vector(apply(boot, c(1, 2), .tr_quantile, probs = a)),
                    upper = as.vector(apply(boot, c(1, 2), .tr_quantile, probs = 1 - a)))
  # transitions that never occur are left out, as transition_effects() leaves them out
  observed <- table(x$transitions$from, x$transitions$to)
  out <- out[!is.na(out$probability) & observed[cbind(out$from, out$to)] > 0, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "at") <- at
  attr(out, "level") <- level
  attr(out, "change") <- change
  class(out) <- c("net_transition_curve", "data.frame")
  out
}

#' @rdname transition_curve
#' @export
print.net_transition_curve <- function(x, digits = 2L, ...) {
  d <- structure(x, class = "data.frame")
  if (!nrow(d) || !all(c("term", "value") %in% names(d))) {
    print(d, ...)
    return(invisible(x))
  }
  at <- attr(x, "at") %||% unique(d$value)
  cat(sprintf("Transition probabilities along %s at %d values (%s)\n", d$term[1], length(at),
              paste(format(at), collapse = ", ")))
  d[c("probability", "lower", "upper")] <- lapply(d[c("probability", "lower", "upper")], round, digits)
  print(d[setdiff(names(d), "term")], row.names = FALSE, ...)
  invisible(x)
}

#' @rdname transition_curve
#' @export
summary.net_transition_curve <- function(object, ...) {
  lo <- object[object$value == min(object$value), , drop = FALSE]
  hi <- object[object$value == max(object$value), , drop = FALSE]
  key <- function(d) paste(d$from, d$to, sep = "\r")
  hi <- hi[match(key(lo), key(hi)), , drop = FALSE]
  out <- data.frame(term = lo$term, from = lo$from, to = lo$to, start = lo$probability,
                    end = hi$probability, change = hi$probability - lo$probability)
  interval <- attr(object, "change")
  grid <- attr(object, "at")
  if (!is.null(grid) && !identical(range(grid), range(object$value))) interval <- NULL
  at <- if (is.null(interval)) NA_integer_ else match(key(out), key(interval))
  out$lower <- if (is.null(interval)) NA_real_ else interval$lower[at]
  out$upper <- if (is.null(interval)) NA_real_ else interval$upper[at]
  out$excludes_zero <- !is.na(out$lower) & !is.na(out$upper) & (out$lower > 0 | out$upper < 0)
  out <- out[order(-abs(out$change), out$from, out$to), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "values") <- range(object$value)
  attr(out, "level") <- attr(object, "level")
  attr(out, "transitions") <- nrow(out)
  attr(out, "excluding") <- sum(out$excludes_zero)
  class(out) <- c("summary.net_transition_curve", "data.frame")
  out
}

#' @rdname transition_curve
#' @export
print.summary.net_transition_curve <- function(x, digits = 2L, ...) {
  d <- structure(x, class = "data.frame")
  values <- attr(x, "values")
  total <- attr(x, "transitions") %||% nrow(d)
  cat(sprintf("Change along %s from %s to %s\n", d$term[1] %||% "the covariate",
              format(values[1] %||% NA), format(values[2] %||% NA)))
  cat(sprintf("  %d transitions, %d with an interval of the change that excludes zero%s\n", total,
              attr(x, "excluding") %||% sum(d$excludes_zero),
              if (nrow(d) < total) sprintf("; %d shown", nrow(d)) else ""))
  level <- attr(x, "level")
  coverage <- if (is.null(level)) "percentile" else paste0(format(100 * level), "%")
  cat(sprintf("  change [%s interval]; * the interval excludes zero\n\n", coverage))
  num <- function(v) formatC(round(v, digits), format = "f", digits = digits)
  shown <- data.frame(from = d$from, to = d$to, check.names = FALSE)
  shown[[sprintf("%s %s", d$term[1], format(values[1]))]] <- num(d$start)
  shown[[sprintf("%s %s", d$term[1], format(values[2]))]] <- num(d$end)
  shown$change <- paste0(sprintf("%s [%s, %s]", num(d$change), num(d$lower), num(d$upper)),
                         ifelse(d$excludes_zero, " *", "  "))
  print(shown, row.names = FALSE, right = TRUE, ...)
  invisible(x)
}

#' @rdname transition_curve
#' @export
plot.net_transition_curve <- function(x, top_n = 4, type = c("lines", "panels", "composition"), from = NULL, ...) {
  type <- match.arg(type)
  if (identical(type, "panels")) return(.tr_curve_panels(x, top_n))
  if (identical(type, "composition")) return(.tr_curve_composition(x, from, top_n))
  changes <- summary(x)
  edges <- utils::head(paste(changes$from, "\u2192", changes$to), top_n)
  d <- structure(x, class = "data.frame")
  d$edge <- paste(d$from, "\u2192", d$to)
  d <- d[d$edge %in% edges, , drop = FALSE]
  d$edge <- factor(d$edge, levels = edges)
  values <- sort(unique(d$value))
  axis_breaks <- if (length(values) <= 8L) values else {
    ticks <- pretty(values, n = 6)
    ticks[ticks >= min(values) & ticks <= max(values)]
  }
  # colours, shapes and line types are recycled at different lengths, so every line of a
  # long list keeps its own combination
  colours <- rep(.okabe_ito[c(1, 2, 3, 5, 6, 7, 8, 9)], length.out = length(edges))
  ggplot2::ggplot(d, ggplot2::aes(x = value, y = probability, colour = edge,
                                  linetype = edge, shape = edge)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper, fill = edge),
                         alpha = 0.15, colour = NA) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_shape_manual(values = rep(.tr_shapes, length.out = length(edges))) +
    ggplot2::scale_linetype_manual(values = rep(.tr_linetypes, length.out = length(edges))) +
    ggplot2::scale_x_continuous(breaks = axis_breaks, expand = ggplot2::expansion(mult = 0.02)) +
    ggplot2::labs(x = x$term[1], y = "Transition probability",
                  colour = NULL, linetype = NULL, shape = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2),
                    linetype = ggplot2::guide_legend(ncol = 2),
                    shape = ggplot2::guide_legend(ncol = 2)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
}

# ---------------------------------------------------------------------------
# Inside a unit or across units
# ---------------------------------------------------------------------------

#' Transitions inside one unit or across units
#'
#' When an event log records several codes per unit, such as several codes in
#' one message, a transition joins either two codes of the same unit or the
#' last code of one unit and the first of the next. The first kind describes
#' how a unit is composed, the second the move from one unit to the next (a
#' turn). `transition_scope()` counts both for every transition, sorting the
#' events as [build_network()] does.
#'
#' @param data Data frame of events, one row per event.
#' @param action,actor Character. The event column and the column that defines
#'   a sequence, as in [build_network()].
#' @param unit Character. The column whose equal consecutive values mark one
#'   unit, such as a message id.
#' @param time,order Character or `NULL`. The columns that sort the events
#'   within a sequence: by `time`, ties broken by `order`. `NULL` keeps the row
#'   order. A character `time` is read as
#'   [prepare()] reads it. Events without an actor are left out.
#' @param edges `NULL`, or a data frame with `from` and `to` columns (such as a
#'   [transition_effects()] table): the rows for those transitions, in that
#'   order.
#' @param by_edge Logical. `TRUE` (default) one row per transition; `FALSE` one
#'   row for all transitions.
#'
#' @return A data frame with one row per transition: `from`, `to`,
#'   `transitions`, `within` (inside one unit), `between` (across units) and
#'   `share_within`, sorted by `transitions`. With `by_edge = FALSE`, one row
#'   with the same counts over all transitions.
#'
#' @examples
#' events <- data.frame(
#'   chat = c(1, 1, 1, 1, 2, 2, 2),
#'   message = c(1, 1, 2, 3, 4, 5, 5),
#'   code = c("ask", "code", "explain", "ask", "ask", "explain", "example"))
#' transition_scope(events, action = "code", actor = "chat", unit = "message")
#' transition_scope(events, action = "code", actor = "chat", unit = "message",
#'                  by_edge = FALSE)
#'
#' @seealso [transition_regression()]
#' @export
transition_scope <- function(data, action, actor, unit, time = NULL, order = NULL, edges = NULL,
                             by_edge = TRUE) {
  if (!is.data.frame(data)) {
    stop(errorCondition("`data` must be a data frame.", class = "nestimate_bad_input", call = NULL))
  }
  roles <- c(action = action, actor = actor, unit = unit, time = time, order = order)
  if (!all(vapply(list(action, actor, unit), function(v) is.character(v) && length(v) == 1L, logical(1))) ||
      !all(roles %in% names(data))) {
    stop(errorCondition("`action`, `actor`, `unit`, `time` and `order` must name columns of `data`.",
                        class = "nestimate_bad_input", call = NULL))
  }
  when <- if (is.null(time)) NULL else if (is.numeric(data[[time]])) data[[time]] else
    as.numeric(.parse_time(data[[time]]))
  keys <- c(list(data[[actor]]), if (!is.null(when)) list(when), if (!is.null(order)) list(data[[order]]),
            list(seq_len(nrow(data))))
  d <- data[do.call(base::order, keys), , drop = FALSE]
  d <- d[!is.na(d[[action]]), , drop = FALSE]
  n <- nrow(d)
  if (n < 2L) {
    pairs <- data.frame(from = character(0), to = character(0), within = logical(0))
  } else {
    # an event without an actor belongs to no sequence
    same_actor <- (d[[actor]][-1] == d[[actor]][-n]) %in% TRUE
    pairs <- data.frame(from = as.character(d[[action]][-n]), to = as.character(d[[action]][-1]),
                        within = d[[unit]][-1] == d[[unit]][-n])[same_actor, , drop = FALSE]
  }
  if (!isTRUE(by_edge)) {
    return(data.frame(transitions = nrow(pairs), within = sum(pairs$within),
                      between = sum(!pairs$within),
                      share_within = if (nrow(pairs)) mean(pairs$within) else NA_real_))
  }
  key <- paste(pairs$from, pairs$to, sep = "\r")
  n_all <- tapply(pairs$within, key, length)
  n_in <- tapply(pairs$within, key, sum)
  parts <- strsplit(names(n_all) %||% character(0), "\r", fixed = TRUE)
  out <- data.frame(from = vapply(parts, `[`, character(1), 1L), to = vapply(parts, `[`, character(1), 2L),
                    transitions = as.integer(n_all), within = as.integer(n_in[names(n_all)]))
  if (!is.null(edges)) {
    if (!is.data.frame(edges) || !all(c("from", "to") %in% names(edges))) {
      stop(errorCondition("`edges` must be a data frame with `from` and `to` columns.",
                          class = "nestimate_bad_input", call = NULL))
    }
    at <- match(paste(edges$from, edges$to, sep = "\r"), paste(out$from, out$to, sep = "\r"))
    out <- data.frame(from = as.character(edges$from), to = as.character(edges$to),
                      transitions = ifelse(is.na(at), 0L, out$transitions[at]),
                      within = ifelse(is.na(at), 0L, out$within[at]))
  }
  out$between <- out$transitions - out$within
  out$share_within <- ifelse(out$transitions > 0, out$within / out$transitions, NA_real_)
  if (is.null(edges)) out <- out[order(-out$transitions, out$from, out$to), , drop = FALSE]
  rownames(out) <- NULL
  out
}
