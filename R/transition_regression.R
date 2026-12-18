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
#'   ([build_clusters()]). A group or cluster becomes a covariate column named
#'   after the grouping (`attr(net, "group_col")`, e.g. `"cluster"`).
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
#' @details The network's weights must be the counts or the row proportions of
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
  out <- cbind(out, meta[out$sequence, setdiff(names(meta), ".session_label"), drop = FALSE])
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

.tr_fit_rows <- function(trans, covariates, estimator) {
  states <- levels(trans$from)
  if (length(estimator) == 1L) estimator <- stats::setNames(rep(estimator, length(states)), states)
  fits <- lapply(states, function(s) {
    d <- trans[trans$from == s, , drop = FALSE]
    if (nrow(d) == 0L) return(list(empty = TRUE))     # state never left
    d$to <- droplevels(d$to)
    if (nlevels(d$to) < 2L) return(list(single = levels(d$to)))
    # a covariate with one value among this state's departures has no effect to estimate
    used <- covariates[vapply(covariates, function(v) length(unique(d[[v]])) > 1L, logical(1))]
    f <- stats::as.formula(paste("to ~", if (length(used)) paste(used, collapse = " + ") else "1"))
    environment(f) <- environment()
    # fitted on counts: one row per covariate pattern and next state, weighted by its count
    counts <- stats::aggregate(list(.n = rep(1L, nrow(d))), d[c("to", used)], sum)
    ml <- function(decay = 0) nnet::multinom(f, data = counts, weights = counts$.n, decay = decay,
                                             trace = FALSE, maxit = 5000, reltol = 1e-12)
    switch(estimator[[s]],
           firth = brglm2::brmultinom(f, data = counts, weights = counts$.n, type = "AS_mean"),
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
    between <- stats::ave(trans[[v]], actor_key, origin_key)
    list(between, trans[[v]] - between)
  })
  trans[new_names] <- unlist(parts, recursive = FALSE)
  expanded <- lapply(covariates, function(cv) if (cv %in% vars) paste0(cv, c("_between", "_within")) else cv)
  list(transitions = trans, covariates = unlist(expanded))
}

# "auto": maximum likelihood, refitted penalized where it does not converge or a slope
# exceeds `max_slope` in absolute value (separation). Chosen once on the full data and
# reused by every bootstrap refit.
.tr_fit_model <- function(trans, covariates, estimator, max_slope = 10) {
  states <- levels(trans$from)
  if (estimator != "auto") {
    estimators <- stats::setNames(rep(estimator, length(states)), states)
    return(list(fits = .tr_fit_rows(trans, covariates, estimator), estimators = estimators))
  }
  ml <- .tr_fit_rows(trans, covariates, "multinom")
  broken <- vapply(ml, function(f) {
    if (isTRUE(f$empty) || !is.null(f$single)) return(FALSE)
    cf <- stats::coef(f)
    slopes <- if (is.null(dim(cf))) cf[names(cf) != "(Intercept)"] else
      cf[, colnames(cf) != "(Intercept)", drop = FALSE]
    !identical(as.integer(f$convergence), 0L) || (length(slopes) > 0L && max(abs(slopes)) > max_slope)
  }, logical(1))
  estimators <- stats::setNames(ifelse(broken, "penalized", "auto"), states)
  if (any(broken)) {
    refit <- trans[trans$from %in% states[broken], , drop = FALSE]
    refit$from <- droplevels(refit$from)
    ml[broken] <- .tr_fit_rows(refit, covariates, "penalized")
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
  p <- if (is.null(dim(p)) && length(fit$lev) == 2L) cbind(1 - p, p) else matrix(p, nrow = nrow(newdata))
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

#' Transition regression
#'
#' Regresses the next state of a sequence on covariates, separately for every
#' current state: one multinomial logit per row of the transition matrix,
#' \deqn{P(X_{t+1} = j \mid X_t = i, z) = \frac{\exp(\alpha_{ij} + \beta_{ij}^\top z)}{\sum_k \exp(\alpha_{ik} + \beta_{ik}^\top z)}.}
#' Row \eqn{i} is fitted only on the transitions that leave \eqn{i}. With no
#' covariates the fitted probabilities are the observed row proportions, the
#' relative TNA weights. Effects are read from the fitted model with
#' [transition_effects()], [predicted_network()] and [transition_curve()].
#'
#' @param x A network (see [transition_data()]) or a table returned by
#'   [transition_data()].
#' @param covariates Character vector of covariate columns. Numeric columns
#'   enter as a slope, character or factor columns as one slope per level
#'   against the first. `NULL` fits intercepts only, which reproduces TNA.
#' @param actor Character or `NULL`. The column whose units the bootstraps of
#'   [transition_effects()] and [transition_curve()] resample, such as the
#'   student when each student holds several sequences. `NULL` resamples
#'   sequences. Without `within_between` and `mixed`, the fit itself does not
#'   use it; with `within_between` it defines the actor means, and with
#'   `mixed = TRUE` it carries the outer random intercept.
#' @param estimator `"auto"` (default): maximum likelihood with
#'   [nnet::multinom()], refitted penalized for a row whose fit does not
#'   converge or has a slope above 10 in absolute value (separation).
#'   `"penalized"`: every row with a normal(0, 5) prior on the coefficients
#'   (`multinom(decay = 0.02)`). `"firth"`: Firth's bias reduction
#'   ([brglm2::brmultinom()]), slow with continuous covariates. `"multinom"`:
#'   maximum likelihood only.
#' @param drop_missing Logical. `FALSE` (default) stops when a transition has a
#'   missing covariate (class `nestimate_missing_covariate`); `TRUE` leaves
#'   those transitions out with a message.
#' @inheritParams transition_data
#' @param mixed Logical. `FALSE` (default) fits the regression described
#'   above. `TRUE` fits the mixed model of the section "Mixed model", with
#'   random intercepts for `actor` and for `unit` within it; it needs the
#'   glmmTMB package and says so when it is missing. `estimator` is then not
#'   used, `covariates` must be given and be constant within a sequence, and
#'   `actor` must be given.
#' @param unit With `mixed = TRUE`: the column naming the level nested in
#'   `actor` (for example the chat of a student). `NULL` (default) uses the
#'   sequence.
#' @param within_between Character or `NULL` (default). Numeric covariates,
#'   also named in `covariates`, to split into a between part and a within
#'   part (Curran & Bauer, 2011; Bell & Jones, 2015). Each such covariate `v`
#'   is replaced by `v_between`, the mean of `v` over the actor's departures
#'   from the origin state, and `v_within`, the deviation from that mean. Each
#'   origin state's model weights departures, so the mean is taken over the
#'   same rows the model reads, and differs between origin states. `v_between`
#'   compares actors; `v_within` compares an actor with itself, free of stable
#'   differences between actors. With `actor = NULL` (only without
#'   `mixed`, which needs `actor`) the sequence stands in for the actor. Read the two parts with `term = "v_between"` or
#'   `term = "v_within"` in [transition_effects()], [predicted_network()] and
#'   [transition_curve()]. The new column names must be free.
#' @param object,... For the `summary()` method: an object of class
#'   `net_transition_regression` or `net_transition_mixed`; further arguments
#'   are ignored. For the
#'   `plot()` method, `...` is passed to `cograph::splot()`.
#' @param term,value For the `plot()` method: the covariate and its value(s),
#'   as in [predicted_network()]. With `term` and no `value`, the networks at
#'   its two default values are drawn side by side. Up to four networks
#'   share one row; pass `nrow` or `ncol` for another layout.
#'
#' @return An object of class `net_transition_regression`: a list with `fits`
#'   (one fitted model per current state), `transitions` (the table that was
#'   fitted), `covariates`, `actor` (`"sequence"` when `NULL` was given),
#'   `estimator` (per state, the setting the bootstraps refit with: under
#'   `"auto"`, `"penalized"` for a state that was refitted penalized and
#'   `"auto"` otherwise; under another estimator, its name), `converged`
#'   (per state) and `call`, so that `update(fit, covariates = ...)` refits
#'   with one argument changed. `summary()` returns a data frame with one row per current
#'   state: `from`, `transitions`, `targets` (next states reached),
#'   `parameters`, `deviance` (as the fitting function reports it, so for a
#'   penalized state it includes the penalty; [logLik()] is unpenalized),
#'   `estimator` (the estimator that produced the fit: `"multinom"`,
#'   `"penalized"`, `"firth"`, or `"none"` for a state never left or left
#'   to a single next state), `converged`. `print()` returns `x`
#'   invisibly; `plot()` draws the predicted network(s) with cograph and
#'   returns `x` invisibly.
#'
#' @section Mixed model: Transitions are often nested: several sequences
#'   (chats, sessions) of one actor (student), and many transitions within a
#'   sequence. The default fit gives every transition the same weight and has
#'   no term for the actor, so stable differences between actors can be
#'   attributed to the covariates. With `mixed = TRUE` each actor, and each
#'   unit within an actor, has its own tendency towards every next state. For
#'   each origin state the counts of sequence \eqn{s} moving to next state
#'   \eqn{j} are given a Poisson model with the linear predictor of a
#'   baseline-category logit,
#'   \deqn{\log E[n_{sj}] = \gamma_s + \alpha_j + \beta_j' z_s + a_{uj} + b_{vj},}
#'   with a fixed intercept \eqn{\gamma_s} per sequence, next state intercepts
#'   and covariate slopes, and random intercepts
#'   \eqn{a_{uj} \sim N(0, \sigma_{actor}^2)} per actor and next state and
#'   \eqn{b_{vj} \sim N(0, \sigma_{unit}^2)} per unit and next state. Without
#'   the random intercepts this is exactly the multinomial logit given each
#'   sequence's departures (Baker, 1994). With them it is a Poisson surrogate
#'   of the multinomial mixed logit (Chen & Kuo, 2001) and not the same
#'   likelihood: the number of departures of a sequence also informs the
#'   random intercepts. In simulations from a multinomial mixed logit the
#'   contrasts of [transition_effects()] were close to the truth at every
#'   size tried. The standard deviations need many departures per unit to be
#'   estimated and came out too small: with about four departures per unit
#'   the data hardly identify them (0.40 for a true 0.6 at the actor level,
#'   and the unit level not at all), and with sixty they were 0.52 for 0.6
#'   and 0.20 for 0.3. Read `sd_actor` and `sd_unit` as lower bounds. When every actor has one unit the two
#'   levels are one grouping, and only the actor's intercept is fitted.
#'   Estimation is by maximum a posteriori with weak priors: normal(0, 5) on
#'   the fixed effects and gamma(1, 2) on each standard deviation, which keeps
#'   it off the zero boundary (Chung et al., 2013). The fixed intercept per
#'   sequence absorbs whatever varies only inside a sequence, so a covariate of
#'   the position within a sequence belongs in the default fit, and every
#'   sequence must belong to one actor and one unit.
#'
#'   The result has class `net_transition_mixed`: a list with `fits` (one
#'   fit per origin state), `transitions` (the table that was fitted),
#'   `covariates` (after any `within_between` split), `actor`, `unit`
#'   (`"sequence"` when `NULL` was given), `converged` (per origin state),
#'   `within_between` and `call`; it has no `estimator`. Its `summary()` has one row
#'   per origin state: `from`, `transitions`, `units` (units with a departure
#'   from the state), `converged`, `warnings` (raised while fitting),
#'   `sd_actor` and `sd_unit` (the standard deviations of the random
#'   intercepts) and `share_actor`, `share_unit` (their shares of the latent
#'   variance, \eqn{\sigma^2 / (\sigma_{actor}^2 + \sigma_{unit}^2 + \pi^2 / 3)}).
#'   [transition_effects()] reads it into the same table as the default fit,
#'   with the random effects at zero (a typical actor and unit) and intervals
#'   from draws of the fixed effects, which are valid when the random effects
#'   are specified correctly and are usually narrower than the actor
#'   bootstrap. A level of a categorical covariate that never occurs among the
#'   departures of an origin state has no estimate there, and its contrasts
#'   are unavailable. [predicted_network()], `plot()` and [transition_curve()]
#'   read a mixed fit the same way: random effects at zero, intervals from draws
#'   of the fixed effects. [transition_cv()] refits it on each training fold and
#'   predicts a held-out actor by averaging over the random effects, because
#'   that actor's own are unknown. `simulate()` draws new random intercepts for
#'   every copy, actor and unit. `coef()` gives the fixed effects and `nobs()`
#'   the number of transitions; `logLik()` raises `nestimate_bad_input`,
#'   because the Poisson surrogate's likelihood is not on the scale of the
#'   multinomial likelihood of a fit without random effects. A missing glmmTMB
#'   raises `nestimate_missing_package`.
#'
#' @details A row that does not converge raises a warning of class
#'   `nestimate_no_converge`. The penalized fit is the maximum a posteriori
#'   estimate under independent normal(0, 5) priors; it keeps the estimates
#'   finite under separation and moves a well-identified slope little.
#'
#' @references
#' Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
#' Tikka, S. (2025). Transition network analysis: A novel framework for
#' modeling, visualizing, and identifying the temporal patterns of learners
#' and learning processes. \emph{Proceedings of LAK 2025}, 351-361.
#' \doi{10.1145/3706468.3706513}
#'
#' Baker, S. G. (1994). The multinomial-Poisson transformation.
#' \emph{The Statistician}, 43(4), 495-504.
#'
#' Chen, Z., & Kuo, L. (2001). A note on the estimation of the multinomial
#' logit model with random effects. \emph{The American Statistician}, 55(2),
#' 89-95.
#'
#' Curran, P. J., & Bauer, D. J. (2011). The disaggregation of within-person
#' and between-person effects in longitudinal models of change. \emph{Annual
#' Review of Psychology}, 62, 583-619. \doi{10.1146/annurev.psych.093008.100356}
#'
#' Bell, A., & Jones, K. (2015). Explaining fixed effects: Random effects
#' modeling of time-series cross-sectional and panel data. \emph{Political
#' Science Research and Methods}, 3(1), 133-153. \doi{10.1017/psrm.2014.7}
#'
#' Chung, Y., Rabe-Hesketh, S., Dorie, V., Gelman, A., & Liu, J. (2013). A
#' nondegenerate penalized likelihood estimator for variance parameters in
#' multilevel models. \emph{Psychometrika}, 78(4), 685-709.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = c("Achiever", "progress"),
#'                              actor = "Group")
#' fit
#' summary(fit)
#' # progress split into each group's mean and the deviation from it
#' split <- transition_regression(net, covariates = "progress", actor = "Group",
#'                                within_between = "progress")
#' summary(split)
#' \donttest{
#' # random intercepts per group and per sequence within a group, on 30 groups
#' if (requireNamespace("glmmTMB", quietly = TRUE)) {
#'   some <- subset(group_regulation_long, Group %in% c(1:15, 101:115))
#'   some_net <- build_ftna(some, action = "Action", actor = "Actor", time = "Time")
#'   mixed <- transition_regression(some_net, covariates = "Achiever",
#'                                  actor = "Group", mixed = TRUE)
#'   summary(mixed)
#'   set.seed(1)
#'   transition_effects(mixed, iter = 200, adjust = TRUE)
#' }
#' }
#'
#' @seealso [transition_data()], [transition_effects()], [predicted_network()],
#'   [transition_curve()]
#' @export
transition_regression <- function(x, covariates = NULL, actor = NULL,
                                  estimator = c("auto", "penalized", "firth", "multinom"),
                                  drop_missing = FALSE, covariate_data = NULL, by = NULL,
                                  session_progress = NULL, mixed = FALSE, unit = NULL,
                                  within_between = NULL) {
  if (!isTRUE(mixed) && !isFALSE(mixed)) {
    stop(errorCondition("`mixed` must be TRUE or FALSE.", class = "nestimate_bad_input", call = NULL))
  }
  if (isFALSE(mixed) && !is.null(unit)) {
    stop(errorCondition("`unit` is read only with `mixed = TRUE`.", class = "nestimate_bad_input", call = NULL))
  }
  if (isTRUE(mixed)) {
    fit <- .tm_fit(x, covariates, actor, unit, drop_missing, covariate_data, by, session_progress,
                   within_between)
    # the call is kept so that update(fit, covariates = ...) refits with one argument changed
    fit$call <- match.call()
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
  model <- .tr_fit_model(trans, covariates, estimator)
  fits <- model$fits
  conv <- .tr_converged(fits)
  if (!all(conv)) {
    warning(warningCondition(sprintf("The fit did not converge for: %s.",
                                     paste(names(conv)[!conv], collapse = ", ")),
                             class = "nestimate_no_converge"))
  }
  # the call is kept so that update(fit, covariates = ...) refits with one argument changed
  structure(list(fits = fits, transitions = trans, covariates = covariates, actor = actor,
                 estimator = model$estimators, converged = conv, call = match.call()),
            class = "net_transition_regression")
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
#' one scale. Its `df` counts every estimated coefficient. For an origin state
#' fitted with the penalised or the bias-reduced estimator that count
#' overstates the model's freedom, so `AIC()` and `BIC()` are then approximate:
#' `logLik()` warns with class `nestimate_penalized_df` and names the states.
#' Transitions of one actor are not independent; `BIC()` uses the number of
#' transitions as the sample size, which favours larger models more than the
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
               term = rep(colnames(cf), each = nrow(cf)), estimate = as.vector(cf))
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
  states <- names(fits)
  data.frame(
    from = states,
    transitions = vapply(states, function(s) sum(object$transitions$from == s), integer(1)),
    targets = vapply(fits, function(f) if (isTRUE(f$empty)) 0L else if (!is.null(f$single)) 1L else
      length(f$lev), integer(1)),
    parameters = vapply(fits, function(f) if (isTRUE(f$empty) || !is.null(f$single)) 0L else
      length(.tr_coef(f)), integer(1)),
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

#' Predicted transition network of a transition regression
#'
#' The network a [transition_regression()] predicts with one covariate set to
#' one value: for every current state, the covariate is set to `value` in each
#' transition that leaves the state, the other covariates keep their observed
#' values, and the predicted probabilities are averaged (g-computation). The
#' result is a marginal network: a state's row averages over its observed
#' transitions, so sequences with more transitions weigh more.
#'
#' @param x A `net_transition_regression`, or a `net_transition_mixed`
#'   (`transition_regression(mixed = TRUE)`), whose network is that of a typical
#'   actor and unit (random effects at zero).
#' @param term Character or `NULL`. The covariate to set. `NULL` averages the
#'   fitted probabilities over the data, which for a model without covariates is
#'   the TNA network.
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
#' predicted_network(fit, term = "Achiever", value = "High")
#'
#' @seealso [transition_regression()], [transition_effects()]
#' @export
predicted_network <- function(x, term = NULL, value = NULL) {
  mixed <- inherits(x, "net_transition_mixed")
  if (!mixed) .tr_check_fit(x)
  one <- function(v) {
    values <- .tr_values(x, term, v)
    m <- if (mixed) .tm_marginal_matrix(x, values) else .tr_marginal_matrix(x$fits, x$transitions, values)
    unavailable <- rownames(m)[rowSums(is.na(m)) > 0L]
    m[is.na(m)] <- 0
    .wrap_netobject(m, method = "relative",
                    params = list(term = term, value = v, unavailable_rows = unavailable))
  }
  if (is.null(term)) return(one(NULL))
  .tr_check_term(x, term)
  chosen <- .tr_chosen_values(x, term, value)
  if (length(chosen$values) == 1L) return(one(chosen$values))
  nets <- lapply(chosen$values, one)
  names(nets) <- .tr_value_names(term, chosen)
  attr(nets, "group_col") <- term
  class(nets) <- "netobject_group"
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
  shown <- function(v) if (is.numeric(v)) vapply(signif(v, 3), format, character(1), trim = TRUE) else as.character(v)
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

.tr_quantile <- function(v, probs) {
  v <- v[!is.na(v)]
  if (length(v)) stats::quantile(v, probs = probs, names = FALSE) else rep(NA_real_, length(probs))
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

#' Effect of a covariate on every transition
#'
#' The difference and the ratio between the networks a [transition_regression()]
#' predicts at two values of one covariate, for every transition, with percentile
#' intervals from a cluster bootstrap. The difference is the absolute effect on
#' the transition probability, the ratio the relative one: unlike the odds
#' ratio of a coefficient, which compares a next state with a reference next
#' state, it belongs to the transition itself. Each resample draws the model's `actor`
#' units with replacement, refits the model and recomputes the difference.
#'
#' @param x A `net_transition_regression`. For the `print()` and `plot()`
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
#' @param iter Integer of at least two. Number of bootstrap resamples. Default `200`.
#' @param level Numeric. Coverage of the percentile interval. Default `0.95`.
#' @param min_probability Numeric. Only transitions whose pooled probability
#'   (the TNA weight, covariates ignored) is at least this value are tested.
#'   The filter does not look at the contrast (independent filtering, Bourgon,
#'   Gentleman & Huber 2010). Default `0.05`.
#' @param adjust Whether, and how, the table adjusts for the number of
#'   transitions tested. `FALSE` (default): the interval only. `TRUE`: adds
#'   `p`, the two-sided bootstrap p-value, and `p_adjusted`. Of the `B`
#'   usable draws of the difference, let `n_le` be those at or below 0 and
#'   `n_ge` those at or above 0; `p` is
#'   `min(1, 2 * min(n_le + 1, n_ge + 1) / (B + 1))`, and 1 when every draw
#'   is 0. `p_adjusted` is Storey's adaptive
#'   false discovery rate over the tested transitions of a contrast, whose
#'   values are never larger than Benjamini-Hochberg's (when the upper tail is
#'   empty, the adjustment uses Benjamini-Hochberg). A type may be named
#'   instead: `"storey"` is the same as `TRUE`, and `"none"` adds the
#'   unadjusted `p` only.
#' @section Mixed fits: `x` may also be a fit of
#'   `transition_regression(mixed = TRUE)`. The table has the same columns; the
#'   probabilities hold the random effects at zero, and the intervals and the
#'   p-values come from `iter` draws of the fixed effects from their estimated
#'   sampling distribution, not from a bootstrap. `cores` and `min_resamples`
#'   are not used.
#' @param min_resamples Number between 1 and `iter`. An interval is reported
#'   only when at least this many bootstrap draws gave a usable value for the
#'   transition; a draw is not usable for an origin state that was absent from
#'   the resample or whose refit did not converge. Otherwise the interval is
#'   missing, the direction is `"unavailable"`, and a warning of class
#'   `nestimate_few_resamples` says how many. Default: half of `iter`.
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
#' @return An object of class `net_transition_effects`, a data frame with one
#'   row per tested transition: `from`, `to`, `term`, `reference`,
#'   `comparison`, `pooled` (the TNA weight), `prob_reference`,
#'   `prob_comparison` (predicted probabilities), `difference` (comparison
#'   minus reference), `lower`, `upper` (percentile interval),
#'   `excludes_zero`, `ratio` (comparison divided by reference: how many times
#'   as likely the transition is at the comparison value), `ratio_lower`,
#'   `ratio_upper` (its percentile interval from the same resamples; a resample
#'   whose reference probability is 0 has no ratio), `p` and `p_adjusted`
#'   (with `adjust` `TRUE`, `"none"` or
#'   `"storey"`) and `resamples` (draws in which the contrast could be
#'   computed). `print()` names the covariate and its two values once, above
#'   the table, gives the number of transitions tested and how many intervals
#'   exclude zero (also for `head()` of the table), and rounds to `digits`
#'   decimals (default `2`), each effect beside its interval, p-values to two
#'   significant digits. `summary()` returns the rows whose interval of the
#'   difference excludes zero (of the covariates in `term`, when given), with
#'   the same columns, as a data frame of class
#'   `summary.net_transition_effects`; its print gives the number of
#'   transitions tested, how many intervals exclude zero, rise and fall, and,
#'   with adjusted p-values, how many are below `alpha`. `as.data.frame()`
#'   returns every tested transition (of the covariates in `term`, when
#'   given) as a plain data frame with the same columns and `direction` after
#'   `excludes_zero`: `"rises"` or `"falls"` when the interval lies above or
#'   below zero, `"unclear"` when it includes zero, `"unavailable"` without an
#'   interval. `plot()` returns invisibly the drawn edges (network: `from`,
#'   `to`, `prob_reference`, `prob_comparison`, `difference`, `direction`) or
#'   a ggplot (bars, dumbbell, terms). Several change networks, up to four,
#'   are drawn in one row.
#'
#' @details In the change network, blue solid edges rise from the reference to
#'   the comparison value and red dashed edges fall, as the key under the
#'   network says. Each label gives the signed difference in probability, or
#'   with `label_with = "probabilities"` the two probabilities, reference
#'   first; it sits beside its edge, away from nodes and other labels where
#'   the edge leaves room. The transitions of one
#'   row are dependent, since their probabilities sum to one, so `p_adjusted`
#'   is a network-wide benchmark rather than an exact error rate.
#'
#' @references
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
#' eff <- transition_effects(fit, term = "Achiever", values = c("Low", "High"),
#'                           iter = 20)
#' summary(eff)
#' head(eff)
#'
#' @seealso [transition_regression()], [predicted_network()], [effects_agreement()]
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
    fits <- .tr_fit_rows(tr, x$covariates, x$estimator)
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
  parts <- Map(function(sp, pt, j) {
    boot <- simplify2array(lapply(draws, function(d) d$difference[[j]]))
    boot_ratio <- simplify2array(lapply(draws, function(d) d$ratio[[j]]))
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
  # an interval on too few usable draws is not reported
  few <- out$resamples < min_resamples
  out[few, c("lower", "upper", "ratio_lower", "ratio_upper")] <- NA_real_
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
             rises = vapply(per, function(d) sum(d$excludes_zero & d$difference > 0, na.rm = TRUE), integer(1)),
             falls = vapply(per, function(d) sum(d$excludes_zero & d$difference < 0, na.rm = TRUE), integer(1)),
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
  shown <- data.frame(from = d$from, to = d$to, check.names = FALSE)
  shown[[d$reference[1]]] <- num(d$prob_reference)
  shown[[d$comparison[1]]] <- num(d$prob_comparison)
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
                if (is.null(info)) sum(part$difference > 0) else r$rises,
                if (is.null(info)) sum(part$difference < 0) else r$falls, below,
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

#' Agreement of two transition effects tables
#'
#' Compares two [transition_effects()] tables on the transitions they share:
#' the same contrast from two bootstrap seeds, or one covariate coded two ways
#' (e.g. continuous and in groups).
#'
#' @param a,b Two `net_transition_effects` tables. Two tables of one
#'   contrast each are compared directly, also when their terms differ (one
#'   covariate coded two ways); otherwise each contrast of `a` is compared with
#'   the same term and values in `b`, one row per contrast, with `term`,
#'   `reference` and `comparison` first.
#'
#' @return A data frame with one row per compared contrast: `compared` (the
#'   transitions present in both tables with a finite difference and an
#'   available interval in both; every other measure is computed on these),
#'   `correlation` of the differences, `same_sign` (share of differences with
#'   the same sign), `excludes_zero_a`, `excludes_zero_b`, `excludes_zero_both`,
#'   `opposite` (transitions whose intervals exclude zero in both with opposite
#'   signs), `same_verdict` (share with the same verdict on whether the
#'   interval excludes zero), and `max_limit_diff`, `mean_limit_diff` (largest
#'   and mean absolute difference of the interval limits), of class
#'   `net_effects_agreement`. `print()` shows one line per measure and one
#'   column per contrast, to `digits` decimals.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
#' set.seed(1)
#' a <- transition_effects(fit, term = "Achiever", values = c("Low", "High"), iter = 20)
#' set.seed(2)
#' b <- transition_effects(fit, term = "Achiever", values = c("Low", "High"), iter = 20)
#' effects_agreement(a, b)
#'
#' @seealso [transition_effects()]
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
  at <- match(paste(a$from, a$to), paste(b$from, b$to))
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
             opposite = sum(both & sign(a$difference) != sign(b$difference)),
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
  states <- levels(x$transitions$from)
  if (mixed) {
    curve <- .tm_curve(x, term, at, iter)
    est <- curve$est
    boot <- curve$boot
  } else {
    curves <- function(fits, trans) vapply(at, function(v)
      as.vector(.tr_marginal_matrix(fits, trans, stats::setNames(list(v), term))), numeric(length(states)^2))
    est <- curves(x$fits, x$transitions)
    draws <- .tr_boot_draws(iter, cores, function() {
      tr <- .tr_resample(x$transitions, x$actor)
      fits <- .tr_fit_rows(tr, x$covariates, x$estimator)
      # a row whose refit did not converge contributes nothing to this draw; the rows of
      # `value` run over the origin states within each destination
      bad <- !.tr_converged(fits)
      value <- curves(fits, tr)
      value[rep(states %in% names(bad)[bad], times = length(states)), ] <- NA_real_
      list(value = value, nonconverged = sum(bad))
    })
    boot <- simplify2array(lapply(draws, function(d) d$value))
  }
  a <- (1 - level) / 2
  # the change from the smallest to the largest value of `at`, per draw
  first <- which.min(at)
  last <- which.max(at)
  moved <- matrix(boot[, last, ] - boot[, first, ], nrow = length(states)^2)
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
  hi <- hi[match(paste(lo$from, lo$to), paste(hi$from, hi$to)), , drop = FALSE]
  out <- data.frame(term = lo$term, from = lo$from, to = lo$to, start = lo$probability,
                    end = hi$probability, change = hi$probability - lo$probability)
  interval <- attr(object, "change")
  grid <- attr(object, "at")
  if (!is.null(grid) && !identical(range(grid), range(object$value))) interval <- NULL
  at <- if (is.null(interval)) NA_integer_ else match(paste(out$from, out$to), paste(interval$from, interval$to))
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
#'   order. A character `time` is read as a UTC date-time.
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
    as.numeric(as.POSIXct(data[[time]], tz = "UTC"))
  keys <- c(list(data[[actor]]), if (!is.null(when)) list(when), if (!is.null(order)) list(data[[order]]),
            list(seq_len(nrow(data))))
  d <- data[do.call(base::order, keys), , drop = FALSE]
  d <- d[!is.na(d[[action]]), , drop = FALSE]
  n <- nrow(d)
  if (n < 2L) {
    pairs <- data.frame(from = character(0), to = character(0), within = logical(0))
  } else {
    same_actor <- d[[actor]][-1] == d[[actor]][-n]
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
    at <- match(paste(edges$from, edges$to), paste(out$from, out$to))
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
