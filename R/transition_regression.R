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
#' @description
#' `transition_data()` converts a sequence transition network into a table with
#' one row for each observed transition. Each row records the starting state,
#' the destination state, the covariates of the sequence, and the position of
#' the transition. Researchers use this table to inspect the exact data that
#' [transition_regression()] fits.
#'
#' @details
#' ## Column rules
#'
#' Metadata columns named `sequence`, `position`, `from`, `to`, or `progress`
#' are omitted, with a warning, because the output computes columns with those
#' names. Rename such columns before calling the function if you need to keep
#' them.
#'
#' ## Joining and grouping
#'
#' When `covariate_data` is supplied, key values in `by` that lack a matching
#' row in `covariate_data` produce missing covariate values and a message. The
#' other columns of `covariate_data` must not already be in the metadata.
#' Multiple grouping columns are reconstructed by splitting group labels on
#' `"-"`, so their values must not contain `"-"`.
#'
#' @param net A network built from sequences, supplied as a network of counts
#'   ([build_ftna()]) or row proportions ([build_tna()]), a grouped network
#'   (`build_network(group = )`, [cluster_network()]), or a clustering
#'   ([build_clusters()]). Other weightings, such as attention, co-occurrence,
#'   windows, or start and end states, are not accepted. Models from the `tna`
#'   package (`tna::tna()`, `tna::ftna()`, `tna::group_model()`) are accepted in
#'   the same way if they keep their sequences. Their covariates are the columns
#'   that `tna::prepare_data()` kept, so a model built from sequences alone has
#'   none. A group or cluster becomes a covariate column named after the
#'   grouping, such as `"cluster"`.
#' @param covariate_data An optional data frame of external covariates, such as
#'   one row per student, joined onto the transition table using `by`. Leaving it
#'   as `NULL` skips the external join.
#' @param by A character vector naming the key column or columns shared by the
#'   network metadata and `covariate_data`. Each key value must appear once in
#'   `covariate_data` when joining external covariates, and no key may be
#'   missing.
#' @param session_progress An optional vector of two column names,
#'   `c(session = , within = )`, that adds a `session_progress` column. It
#'   measures a session's rank among the sessions of its `within` unit divided by
#'   the total number of those sessions. Sessions are ordered by the number that
#'   ends their identifier.
#' @return
#' The function returns a data frame with one row per observed transition. It
#' includes the following columns:
#'
#' * `sequence`: Identifier of the sequence containing the transition.
#' * `position`: Column index of the state that the transition leaves.
#' * `from`: Factor giving the starting state over the network state set.
#' * `to`: Factor giving the destination state over the network state set.
#' * Metadata columns: Columns carried over from the network metadata,
#'   excluding clashing names.
#' * External covariates: Columns joined from `covariate_data` when provided.
#' * `progress`: Value of `position` divided by the number of transitions in
#'   the sequence.
#' * `session_progress`: Relative session order when `session_progress` is
#'   supplied.
#'
#' Because a transition links two adjacent observed states, a missing value
#' before the last observed state leaves fewer transitions. In that case,
#' `position` can differ from the transition rank, and `progress` can exceed
#' `1`. For example, `NA, A, B, A` yields two transitions at positions `2` and
#' `3`, with `progress` equal to `1` and `1.5`. Without missing values,
#' `position` starts at `1` and `progress` reaches at most `1`.
#' @seealso
#' [transition_regression()]
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' head(transition_data(net))
#'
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

#' Model how the transitions between states differ with covariates
#'
#' @description
#' `transition_regression()` relates the transitions of a sequence network to
#' covariates, such as a student's achievement or the progress of a session.
#' For every origin state, the function models which state comes next given the
#' covariates at that point. The output contains one submodel per origin state,
#' fitted to the transitions that leave it.
#'
#' A standard transition network averages over everyone. Fitting one network
#' per group shows group differences, but it requires a categorical covariate
#' and handles one grouping at a time. `transition_regression()` accepts
#' numeric covariates and fits several covariates together, so each effect is
#' read with the others held constant. When no covariates are supplied, the
#' model reproduces the transition probabilities of [build_tna()].
#'
#' The estimated coefficients describe associations rather than causal effects.
#' Because they are log odds and hard to interpret directly,
#' [transition_effects()] converts them into differences in transition
#' probability with intervals. [predicted_network()] returns the network
#' expected at a chosen covariate value, and [transition_curve()] traces
#' probabilities along a numeric covariate.
#'
#' @details
#' ## Reading the fitted model
#'
#' Begin with `summary()` to inspect how many transitions support each origin
#' state and whether estimation converged. Next, inspect probabilities with
#' [transition_effects()]. In the example below, a high achiever moves from
#' `discuss` to `consensus` with probability `0.42` versus `0.21` for a low
#' achiever, roughly twice as often.
#'
#' Each coefficient is a change in log odds that compares one destination state
#' against a baseline rather than against all destinations together. The
#' baseline is the first destination state in the network's state order. A
#' positive coefficient therefore does not prove that a destination becomes
#' more likely; the baseline may have fallen instead. [coef_table()] shows an
#' example.
#'
#' Probabilities leaving one origin state must sum to `1`. When one destination
#' probability rises, at least one other must fall. Effects across destinations
#' from the same origin state are therefore coupled rather than independent
#' findings.
#'
#' ## The model
#'
#' For origin state `i`, the probability of moving to state `j` given
#' covariates `z` follows a multinomial logit:
#'
#' ```
#' P(next = j | present = i, z) = exp(alpha_ij + beta_ij' z) / sum_k(exp(alpha_ik + beta_ik' z))
#' ```
#'
#' The denominator sums over the destination states observed after `i`, with
#' `alpha` and `beta` set to `0` at the baseline. As in a transition network,
#' the next state depends on the current state and covariates rather than
#' earlier history.
#'
#' Covariates that are constant across transitions from origin state `i` are
#' omitted from that state's fit, leaving their intervals missing there.
#' Unobserved levels of a categorical covariate are also dropped; if the
#' reference level is absent, the next observed level serves as reference for
#' that state.
#'
#' ## Between and within actors
#'
#' A numeric covariate that varies within an actor blends two questions:
#' whether actors with higher levels behave differently, and whether an actor
#' shifts when its own level rises. Those two slopes can even have opposite
#' signs.
#'
#' `within_between` splits a covariate `v` into two terms (Curran & Bauer,
#' 2011; Bell & Jones, 2015):
#'
#' * `v_between`: Holds the actor's mean of `v`, comparing actors against one
#'   another.
#' * `v_within`: Holds the deviation from that mean, comparing an actor against
#'   itself without stable between-actor differences.
#'
#' Means are computed over the actor's transitions from each origin state, so
#' they can vary across origin states. When `actor` is omitted, the sequence
#' replaces the actor. Pass the split names, such as `term = "v_within"`, to
#' [transition_effects()], [predicted_network()], and [transition_curve()].
#'
#' ## Nested data
#'
#' When sequences are nested, such as sessions within students or students
#' within teams, treating transitions as independent can narrow intervals too
#' much. Two strategies address clustering:
#'
#' * Passing `actor` estimates population-average transition coefficients while
#'   computing uncertainty across actors. [transition_effects()] resamples
#'   whole actors, and [coef_table()] clusters standard errors by actor. Both
#'   need many actors to be accurate, and actors with more transitions weigh
#'   more heavily. Stable differences between actors can be attributed to a
#'   covariate that goes with them.
#' * Setting `mixed = TRUE` fits actor-specific tendencies so coefficients
#'   describe a typical actor. Choose this when between-actor differences
#'   matter or a few actors contribute much of the data, knowing it takes
#'   longer and rests on more assumptions.
#'
#' ## Estimators
#'
#' * `"auto"`: Uses maximum likelihood first, switching to `"penalized"` for
#'   origin states where estimation fails to converge, any coefficient other
#'   than an intercept exceeds `10` in magnitude, or its standard error, after
#'   allowing for the correlation between covariates, exceeds `10` (per
#'   standard deviation for numeric covariates). Separation, where a
#'   destination never occurs at some level of a covariate and the estimate
#'   grows without limit, commonly triggers this fallback. In the example, high
#'   achievers never move from `adapt` to `coregulate`. The column `estimator`
#'   of `summary()` shows where the penalty was used.
#' * `"penalized"`: Applies a normal prior with mean `0` and standard deviation
#'   `5` to every coefficient, including intercepts, for all origin states. It
#'   keeps estimates finite while barely shifting well-identified effects.
#' * `"firth"`: Applies Firth's (1993) bias reduction via
#'   `brglm2::brmultinom()`, keeping estimates finite and reducing small-sample
#'   bias. It runs slowly when numeric covariates are present.
#' * `"multinom"`: Fits unpenalized maximum likelihood via `nnet::multinom()`
#'   for every state. Use it only when penalties are unwanted, and inspect
#'   large coefficients carefully.
#'
#' Without covariates, `"auto"` and `"multinom"` match the transition network
#' probabilities, and the other estimators stay very close.
#'
#' ## Units of numeric covariates
#'
#' A numeric slope measures the log-odds change per unit of the predictor.
#' Rescaling a `0`-`100` grade to `0`-`1` multiplies its coefficient by `100`
#' even though the underlying effect is unchanged.
#'
#' By default, `standardize = TRUE` centers and scales numeric covariates by
#' their mean and standard deviation within each origin state during fitting,
#' then back-transforms the reported coefficients. Penalties, thresholds, and
#' predictions then stay invariant to scale or large offsets like calendar
#' years, while categorical covariates remain untouched.
#'
#' With `standardize = FALSE`, predictors remain unstandardized during
#' optimization. Penalties and thresholds then depend on raw units, and
#' covariates far from `0` can distort estimates without a warning. Refits in
#' [transition_effects()] and [transition_cv()] reuse the same setting.
#'
#' ## Mixed model
#'
#' When `mixed = TRUE`, each actor and each nested unit receives a random
#' intercept per destination state. For origin state `i`, move counts `n_sj` of
#' sequence `s` to destination `j` follow a Poisson log-linear formulation:
#'
#' ```
#' log(E[n_sj]) = gamma_s + alpha_j + beta_j' z_s + a_uj + b_vj
#' ```
#'
#' Here `gamma_s` is the sequence intercept, `a_uj ~ N(0, sigma_actor^2)` is
#' the random intercept of actor `u`, and `b_vj ~ N(0, sigma_unit^2)` is that
#' of unit `v`. If each actor has only one unit among transitions from a state,
#' only the actor intercept is fitted there.
#'
#' To make move counts irrelevant to how a sequence allocates transitions,
#' `gamma_s` is integrated over a wide normal prior with standard deviation
#' `20`, implementing the multinomial-Poisson random-effects equivalence
#' (Baker, 1994; Chen & Kuo, 2001).
#'
#' In 1,000 simulated datasets with `50` to `200` actors, `500` to `1,000`
#' sequences, and up to `20` states per sequence, 95% intervals covered the
#' true coefficient in 95% of cases. Estimated `sd_actor` averaged `0.18`,
#' `0.28`, and `0.47` for true values `0.2`, `0.3`, and `0.5`, and averaged
#' `0.10` (rarely above `0.17`) under zero actor variation. It is never exactly
#' `0`, so a value of this size is not evidence that actors differ. `sd_unit`
#' requires many transitions per unit; with these data it averaged `0.14` when
#' the true value was `0`.
#'
#' Each sequence must belong to one actor and one unit with covariates constant
#' within the sequence. The model counts the moves of a whole sequence, so
#' time-varying covariates like `progress` belong in a `mixed = FALSE` model.
#' The estimates are the most probable values under weak priors: normal with
#' mean `0` and standard deviation `5` on fixed effects (with numeric
#' covariates standardized unless `standardize = FALSE`), and gamma(1, 2) on
#' standard deviations, which prevents zero variance estimates (Chung et al.,
#' 2013).
#'
#' [transition_effects()], [predicted_network()] and [transition_curve()]
#' report probabilities for a typical actor and unit with zero random
#' intercepts. The intervals come from the estimated distribution of the fixed
#' effects, not from resampled actors. They rely on the random intercepts being
#' specified correctly and are typically narrower. A categorical level that
#' never occurs among the transitions from a state has no estimate there.
#' [transition_cv()] averages over random intercepts for held-out actors, and
#' `simulate()` draws new ones. `logLik()`, `AIC()`, and `BIC()` are
#' unavailable because the likelihood scale differs from non-mixed fits; use
#' [transition_cv()] to compare them.
#'
#' @param x Supplies the transition network or table to model. For
#'   `transition_regression()`, pass a network from [build_ftna()] or
#'   [build_tna()], a grouped network, a clustering from [build_clusters()], a
#'   table from [transition_data()], or a compatible model from `tna::tna()`,
#'   `tna::ftna()`, or `tna::group_model()` built with `tna::prepare_data()` so
#'   that it keeps the covariates. The weights must be the counts or proportions
#'   of adjacent transitions, so attention and co-occurrence networks and
#'   networks with windows, start or end states cannot be used. Grouped networks
#'   and clusterings allow the group or cluster column to act as a covariate.
#'   When a network was grouped by several columns, the group values cannot
#'   contain `"-"`. For `print()` and `plot()`, pass the fitted model object.
#' @param covariates Names the predictors included in the regression, taken
#'   from network metadata, `covariate_data`, or `progress` and
#'   `session_progress` (see [transition_data()]). The default is `NULL`, which
#'   fits an intercept-only model without covariates. Numeric covariates receive
#'   one slope, while character or factor covariates receive one coefficient for
#'   every level after the first reference level.
#' @param actor Identifies the column naming who produced each sequence, such
#'   as a student or team. It must be in the transitions table and cannot also be
#'   listed in `covariates`. The default is `NULL`, which uses the `sequence`
#'   column, so [transition_effects()] and [transition_curve()] resample
#'   sequences and [coef_table()] treats transitions as independent. Supplying
#'   `actor` adjusts intervals in [transition_effects()] and [transition_curve()]
#'   and clusters standard errors in [coef_table()], without changing point
#'   estimates unless `within_between` or `mixed` is used.
#' @param estimator Chooses the estimation method for non-mixed models,
#'   defaulting to `"auto"`. Other accepted choices are `"penalized"`, `"firth"`,
#'   and `"multinom"`. Changing it switches between maximum likelihood,
#'   ridge-style penalization, and bias-reduced estimation.
#' @param drop_missing Controls how rows with missing covariate values are
#'   handled. The default `FALSE` stops and reports how many transitions are
#'   missing a covariate. Setting `TRUE` removes those rows, reports how many
#'   transitions and sequences were dropped, and risks bias if missingness is not
#'   random.
#' @param covariate_data Provides an external data frame of covariates, such as
#'   one row per student, defaulting to `NULL`. It is joined to transitions using
#'   `by` and is allowed only when `x` is a network. Adding it supplies
#'   covariates that are not already stored in the network. Apart from the key
#'   columns, it cannot have a column that the network already has.
#' @param by Specifies the key column or columns shared by the network metadata
#'   and `covariate_data`. Each key value must appear once in `covariate_data`.
#'   Keys absent from `covariate_data` produce missing covariate values and a
#'   message.
#' @param session_progress Accepts `c(session = , within = )` to name the
#'   session column and the enclosing unit column, such as a student, defaulting
#'   to `NULL`. It adds `session_progress`, defined as a session's rank among its
#'   unit's sessions divided by the total count. Sessions are ordered by the
#'   trailing number in their identifier.
#' @param mixed Chooses whether to fit random intercepts for actors and units
#'   within them. The default `FALSE` fits fixed-effect multinomial models
#'   without random intercepts. Setting `TRUE` requires `covariates`, `actor`,
#'   and `glmmTMB` (1.1.9 or later), ignores `estimator`, and changes the model
#'   to a mixed specification.
#' @param unit Names the sub-actor grouping column, such as a chat within a
#'   student, when `mixed = TRUE`. The default `NULL` uses the sequence as the
#'   unit. Supplying `unit` replaces the sequence as the level nested in `actor`,
#'   and is not allowed when `mixed = FALSE`.
#' @param within_between Names numeric covariates that also appear in
#'   `covariates` to split into between-actor and within-actor terms. The default
#'   `NULL` leaves covariates unsplit. Splitting replaces each named covariate
#'   with two columns so cross-actor differences and within-actor shifts are
#'   estimated separately.
#' @param standardize Controls whether numeric covariates are centered and
#'   scaled by their standard deviation during fitting, defaulting to `TRUE`.
#'   Coefficients are returned on the original scale either way. Turning it off
#'   leaves predictors unscaled during optimization and can make penalties or
#'   thresholds sensitive to units.
#' @param object Supplies the fitted model to the `summary()` methods.
#' @param ... Forwards extra options to `cograph::splot()` in the `plot()`
#'   methods, including `nrow` or `ncol` to arrange multiple panels, of which up
#'   to four share a row by default. The other methods do not use these extra
#'   arguments.
#' @param term,value For the `plot()` methods, selects the covariate (`term`)
#'   and the value or values (`value`) to evaluate, matching
#'   [predicted_network()]. Passing `term` without `value` plots a numeric
#'   covariate at its 25th and 75th percentiles and a categorical one at every
#'   level. Omitting `term` draws one network at the observed covariate values.
#' @return
#' Returns the fitted regression, or the fitted mixed model when
#' `mixed = TRUE`. `print()` reports total transitions and states, covariates,
#' and how the states were fitted; `plot()` draws predicted networks with
#' `cograph`; `coef()` returns coefficients; and [coef_table()] adds standard
#' errors and tests.
#'
#' `summary()` returns a data frame with one row per origin state:
#'
#' * `from`: Names the origin state.
#' * `transitions`: Counts transitions leaving the state, where low counts
#'   imply imprecise estimates.
#' * `targets`: Counts distinct destination states observed after the state;
#'   unobserved targets have probability `0`.
#' * `parameters`: Counts estimated coefficients including intercepts.
#'   Collinear covariates add none.
#' * `deviance`: Gives minus twice the log-likelihood (lower means closer fit),
#'   which grows with the transition count and is not comparable between
#'   states. For penalized fits it includes the penalty, which `logLik()` does
#'   not. It is `NA` for a state that is never left.
#' * `estimator`: Records `"multinom"`, `"penalized"`, `"firth"`, or `"none"`
#'   when a state is never left or always transitions to one target.
#' * `converged`: Indicates whether estimation converged; do not interpret rows
#'   where this is `FALSE`.
#'
#' For a mixed model, the columns after `transitions` are:
#'
#' * `units`: Counts units with transitions from the state.
#' * `converged`: Matches the convergence flag above, and is `NA` (along with
#'   `units` and the columns below) when no mixed model was fitted for the
#'   state, because it is never left, always leads to one target, or has no
#'   covariate that varies.
#' * `warnings`: Counts warnings emitted during estimation.
#' * `sd_actor`, `sd_unit`: Give random-intercept standard deviations on the
#'   log-odds scale, that is, how much actors, and units of one actor, differ
#'   in their tendency to move to a given destination after the covariates are
#'   taken into account; `sd_unit` is `NA` when each actor has one unit.
#' * `share_actor`, `share_unit`: Give the same as shares of the total variance
#'   `sd_actor^2 + sd_unit^2 + pi^2 / 6`, from `0` to `1`. Near `0`, actors or
#'   units are alike. The last term is the variance of the choice of one
#'   destination in a logit model.
#'
#' The returned object also stores:
#'
#' * `fits`: Holds the per-origin-state fitted models.
#' * `transitions`: Stores the fitted transition table, one row per transition.
#' * `covariates`, `actor`, `standardize`: Record the active settings, with
#'   `within_between` covariates split into their two parts and `actor`
#'   recorded as `"sequence"` when `NULL`.
#' * `estimator`: Present only without `mixed`, recording the estimator each
#'   state is refitted with in [transition_effects()] resamples.
#' * `unit`: Present only with `mixed`, recording the nested unit.
#' * `within_between`: Records the covariates that were split, when given.
#' * `converged`: Records per-state convergence flags.
#' * `call`: Stores the matched call so `update(fit, covariates = "Course")`
#'   can refit with one changed argument.
#' @references
#' Baker, S. G. (1994). The multinomial-Poisson transformation. _The
#' Statistician_, 43(4), 495-504. \doi{10.2307/2348134}
#'
#' Bell, A., & Jones, K. (2015). Explaining fixed effects: Random effects
#' modeling of time-series cross-sectional and panel data. _Political Science
#' Research and Methods_, 3(1), 133-153. \doi{10.1017/psrm.2014.7}
#'
#' Chen, Z., & Kuo, L. (2001). A note on the estimation of the multinomial
#' logit model with random effects. _The American Statistician_, 55(2), 89-95.
#' \doi{10.1198/000313001750358545}
#'
#' Chung, Y., Rabe-Hesketh, S., Dorie, V., Gelman, A., & Liu, J. (2013). A
#' nondegenerate penalized likelihood estimator for variance parameters in
#' multilevel models. _Psychometrika_, 78(4), 685-709.
#' \doi{10.1007/s11336-013-9328-2}
#'
#' Curran, P. J., & Bauer, D. J. (2011). The disaggregation of within-person
#' and between-person effects in longitudinal models of change. _Annual Review
#' of Psychology_, 62, 583-619. \doi{10.1146/annurev.psych.093008.100356}
#'
#' Firth, D. (1993). Bias reduction of maximum likelihood estimates.
#' _Biometrika_, 80(1), 27-38. \doi{10.1093/biomet/80.1.27}
#'
#' Saqr, M., L\enc{ó}{o}pez-Pernas, S., T\enc{ö}{o}rm\enc{ä}{a}nen, T.,
#' Kaliisa, R., Misiejuk, K., & Tikka, S. (2025). Transition network analysis:
#' A novel framework for modeling, visualizing, and identifying the temporal
#' patterns of learners and learning processes. _Proceedings of LAK 2025_,
#' 351-361. \doi{10.1145/3706468.3706513}
#' @seealso
#' [transition_effects()] for probability differences with intervals;
#' [predicted_network()] for networks at covariate values; [transition_curve()]
#' for probabilities along numeric covariates; [coef_table()] for coefficient
#' tests; [transition_cv()] for predictive comparison; [transition_data()] for
#' the transition table; [permutation()] for nonparametric two-group
#' comparisons.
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
#' @description
#' `logLik()` computes the multinomial log-likelihood of a fitted transition
#' regression summed over origin states, which `AIC()` and `BIC()` use.
#' `nobs()` returns the number of transitions used in the fit. `coef()` returns
#' the estimated regression coefficients in one tidy table.
#'
#' @details
#' For a transition regression fit, the log-likelihood sums the log fitted
#' probability of each observed destination across all transitions. Because it
#' is unpenalised under every estimator, fits whose origin states use different
#' estimators remain on a common likelihood scale.
#'
#' The degrees of freedom count every coefficient determined by the data, so a
#' duplicate covariate adds none. When an origin state uses a penalised or
#' bias-reduced estimator, that count overstates model freedom, so `AIC()` and
#' `BIC()` are approximate, and `logLik()` gives a warning that names these
#' states. Because transitions within one actor are not independent and `BIC()`
#' uses transition count as sample size, it favours smaller models more than an
#' actor-level sample size would. Compare models whose conclusions matter with
#' a method that accounts for clustering.
#'
#' @param object A fitted model from [transition_regression()]. A mixed fit
#'   (`mixed = TRUE`) has coefficients and a number of transitions but no
#'   multinomial log-likelihood, so `logLik()`, `AIC()`, and `BIC()` cannot be
#'   used on it. Compare it with other models with [transition_cv()].
#' @param ... Unused additional arguments passed to the generic methods.
#' @return
#' * `logLik()`: A `logLik` object with `df` set to the sum of estimated
#'   parameters and `nobs` set to the number of transitions.
#' * `nobs()`: An integer giving the number of transitions.
#' * `coef()`: A data frame with one row per estimated coefficient and columns
#'   `from` (origin state), `to` (destination), `baseline` (reference
#'   destination for the logit), `term`, and `estimate` (on the logit scale).
#'   Origin states with a single destination contribute no rows.
#' @seealso
#' [transition_regression()]
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "progress", actor = "Group")
#' logLik(fit)
#' AIC(fit)
#' head(coef(fit))
#'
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
#' @description
#' `predicted_network()` computes the transition network expected by a
#' [transition_regression()] model at a chosen covariate value. For example, it
#' can represent the expected transition network for students with high
#' achievement. The result is a network like that of [build_tna()], so it can
#' be plotted and inspected with the same tools.
#'
#' @details
#' ## Standardization and covariates
#'
#' Building a network from a subset of students alone would also reflect other
#' differences, such as the week of the course. This function holds all other
#' covariates at their observed values and changes only the chosen covariate.
#' It allows only for covariates that are in the model, and the output does not
#' include uncertainty intervals; use [transition_effects()] for intervals and
#' contrasts.
#'
#' ## Averaging procedure
#'
#' For each starting state, `term` is set to the requested value across
#' transitions leaving that state, and the model predicts next-state
#' probabilities. Averaging those predictions across transitions implements
#' standardization, also known as g-computation (Robins, 1986). Longer
#' sequences with more transitions carry greater weight in the average.
#'
#' @param x A fitted model object returned by [transition_regression()]. With
#'   `mixed = TRUE`, the returned network represents a typical actor and unit
#'   with random effects set to zero.
#' @param term A character string naming the covariate to fix, or `NULL` to
#'   average fitted probabilities across the observed data. When `term` is `NULL`
#'   on a maximum-likelihood model without covariates, the result matches the TNA
#'   network.
#' @param value The target value or values for `term`, given as numbers or
#'   factor levels. A single value returns one network, whereas multiple values
#'   or `NULL` return a grouped network object with one network per value;
#'   omitting `value` uses the 25th and 75th percentiles (`p25` and `p75`) of a
#'   numeric covariate over the fitted transitions, or all levels for factors,
#'   and named values label the resulting networks.
#' @return
#' For a single value or when `term` is `NULL`, the function returns a relative
#' network object containing the predicted transition probabilities. For
#' multiple values, it returns a grouped network object with labels such as
#' `"achievement: p25 (0.268)"` or `"week = 12"`. Both forms can be drawn with
#' `plot()`.
#'
#' Any starting state that is never left, or whose departures never include the
#' requested level, receives a row of zeros and is recorded in
#' `params$unavailable_rows`. When the model was fitted on an htna network, the
#' result is one too: each state keeps its party, such as human or AI, and the
#' network can be drawn with `htna::plot_htna()`.
#' @references
#' Robins, J. (1986). A new approach to causal inference in mortality studies
#' with a sustained exposure period. _Mathematical Modelling_, 7, 1393-1512.
#' \doi{10.1016/0270-0255(86)90088-6}
#' @seealso
#' [transition_regression()] to fit the model; [transition_effects()] for the
#' differences between two values, with intervals.
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
#' # the expected network if every sequence came from a high achiever
#' predicted_network(fit, term = "Achiever", value = "High")
#'
#' @export
predicted_network <- function(x, term = NULL, value = NULL) {
  mixed <- inherits(x, "net_transition_mixed")
  if (!mixed) .tr_check_fit(x)
  one <- function(v) {
    values <- .tr_values(x, term, v)
    m <- if (mixed) .tm_marginal_matrix(x, values) else .tr_marginal_matrix(x$fits, x$transitions, x$covariates, values)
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
#' @description
#' `transition_effects()` compares the networks that a
#' [transition_regression()] model predicts at two values of a covariate, such
#' as low and high achievement. Each row of the returned table holds one tested
#' transition for one contrast. It reports the predicted probability at both
#' values, the difference between them, the ratio between them, and intervals
#' around both estimates.
#'
#' @details
#' A regression coefficient compares one destination state against a reference
#' destination state on the log-odds scale. That scale is hard to read as a
#' change in a transition network.
#'
#' Predicted probability differences sit directly on the network scale. A
#' difference of `0.10` means the transition is ten percentage points more
#' likely at the comparison value.
#'
#' An interval that excludes zero supports a change in that direction under the
#' fitted model. An interval that includes zero does not prove no change,
#' because a small difference can go undetected. These estimates describe
#' associations and do not establish causation.
#'
#' ## Intervals
#'
#' The intervals come from a cluster bootstrap. Each resample draws actors with
#' replacement along with all of their transitions, refits the model, and
#' recomputes differences and ratios. Sampling whole actors accounts for
#' similarity within an actor's sequences; if the model has no actor, whole
#' sequences are resampled instead.
#'
#' Interval limits are percentiles of the resampled estimates. For `B`
#' resamples and tail share `p`, they sit at ranks `(B + 1) * p` and
#' `(B + 1) * (1 - p)`, interpolated between neighbouring values (Davison &
#' Hinkley, 1997).
#'
#' ## P-values
#'
#' The two-sided p-value `p` counts how often resampled differences fall on the
#' opposite side of zero. With `B` usable resamples, `n_1` at or below zero,
#' and `n_2` at or above zero, it equals
#' `min(1, 2 * (min(n_1, n_2) + 1) / (B + 1))`, or `1` when all resampled
#' differences are zero. Its minimum therefore depends on `iter`, reaching
#' about `0.01` when `iter = 200`.
#'
#' `p_adjusted` controls the expected share of false discoveries within a
#' contrast using the method of Storey (2002). It never exceeds the
#' Benjamini-Hochberg adjustment, which is used when no p-value exceeds `0.5`.
#' Because outgoing probabilities from a state sum to one, tests are dependent
#' and the adjusted values are approximate.
#'
#' ## Mixed models
#'
#' For a model fitted with `mixed = TRUE`, probabilities are evaluated at zero
#' random effects, representing a typical actor and unit. Intervals and
#' p-values use `iter` draws from the fixed effects' estimated sampling
#' distribution rather than bootstrap refits, so `cores` and `min_resamples`
#' are unused.
#'
#' ## The change network
#'
#' When `plot()` draws a change network, blue solid edges indicate higher
#' probability at the comparison value and red dashed edges indicate lower
#' probability. Edge labels show the signed probability difference or, with
#' `label_with = "probabilities"`, both probabilities with the reference first.
#' Up to four contrasts appear in one row.
#'
#' @param x A fitted model from [transition_regression()], including one fitted
#'   with `mixed = TRUE`. For `print()` and `plot()`, supply a table from
#'   `transition_effects()`. For `print()` on a summary, supply the output of
#'   `summary()`.
#' @param term A character vector or `NULL` naming the covariate whose effect
#'   is reported, while other covariates stay at their observed values. The
#'   default `NULL` reports every covariate of the model, each against its own
#'   reference value. For `plot()`, `summary()`, and `as.data.frame()`, `NULL`
#'   keeps every covariate in the table, and naming one or more covariates
#'   filters the contrasts shown or returned. The names must be in the table.
#' @param values `NULL` (default) or two values giving the reference first and
#'   the comparison second, as numbers for a numeric covariate or levels for a
#'   factor. By default, a numeric covariate is compared at its 75th against its
#'   25th percentile over the transitions in the fit (labelled `p75` and `p25`),
#'   and a factor is compared level by level against its first level, so levels
#'   `A`, `B` and `C` give `B` against `A` and `C` against `A`. The model is
#'   fitted once, so any two values can be read without refitting. This argument
#'   is accepted only when `term` names a single covariate, and names on `values`
#'   label the table and plots.
#' @param iter The number of bootstrap resamples, defaulting to `200` and
#'   requiring at least `2`. More resamples make the interval limits more stable
#'   across runs, without narrowing the intervals.
#' @param level The confidence level of the intervals, defaulting to `0.95`.
#'   See Intervals below.
#' @param min_probability A numeric threshold, defaulting to `0.05`, for the
#'   pooled transition probability (the TNA weight ignoring covariates). Only
#'   transitions meeting this threshold are tested, which keeps rare transitions
#'   with sparse data out of the tests without favouring large changes (Bourgon
#'   et al., 2010).
#' @param adjust Controls whether p-values are included and adjusted across the
#'   transitions of a contrast. `FALSE` (default) omits p-values, `"none"` adds
#'   `p`, and `TRUE` or `"storey"` adds `p` and `p_adjusted` without changing the
#'   intervals.
#' @param sort A logical value, defaulting to `TRUE`, that orders rows by the
#'   size of the difference. Setting `FALSE` orders rows by transition instead.
#' @param cores The number of cores for the bootstrap, defaulting to `1`.
#'   Multiple cores use forked processes (unavailable on Windows) and separate
#'   L'Ecuyer-CMRG streams seeded from the session state so `set.seed()` remains
#'   reproducible for a fixed `cores` count. The session's generator is restored
#'   afterwards.
#' @param min_resamples A number between `1` and `iter` (default
#'   `ceiling(iter / 2)`) setting the fewest usable bootstrap draws needed to
#'   report an interval. Draws are unusable when the origin state is absent from
#'   the resample or its refit does not converge; fewer draws leave the interval
#'   missing, set direction to `"unavailable"`, and give a warning with the
#'   number of transitions concerned.
#' @param digits The number of decimal places shown by `print()`, defaulting to
#'   `2`.
#' @param ... Extra arguments forwarded to `cograph::splot()` when `plot()`
#'   uses `type = "network"`, and ignored otherwise.
#' @param object A table from `transition_effects()` passed to `summary()`.
#' @param alpha The significance threshold, defaulting to `0.05`, used by
#'   `summary()` to count the adjusted p-values below it.
#' @param type The plot style for `plot()`: `"network"` (default) draws the
#'   change network with `cograph::splot()`, while `"bars"`, `"dumbbell"`, and
#'   `"terms"` return a ggplot. `"bars"` shows differences with intervals,
#'   `"dumbbell"` plots transitions whose intervals exclude zero from reference
#'   (open) to comparison (filled) with the difference beside them, and `"terms"`
#'   compares the same transitions across covariates (needing at least two
#'   contrasts).
#' @param width For `type = "network"`, `"change"` (default) draws only
#'   transitions whose interval excludes zero with width scaled by change size.
#'   `"probability"` draws all transitions with width scaled by probability and
#'   marks intervals covering zero in grey and dotted lines.
#' @param minimum For `type = "network"`, transitions below this probability at
#'   both values are omitted, defaulting to `0.05`.
#' @param show_top For `type = "network"`, the number of largest changes drawn,
#'   defaulting to all transitions.
#' @param label_top For `type = "network"`, the number of largest changes
#'   labelled, defaulting to all transitions.
#' @param top_n For `"bars"`, `"dumbbell"`, and `"terms"`, the number of
#'   largest differences drawn, defaulting to `20`.
#' @param title For `type = "network"`, the plot title; by default it names the
#'   covariate and its two values.
#' @param label_with For `type = "network"`, `"difference"` (default) labels
#'   edges with comparison minus reference (such as `-0.13`), while
#'   `"probabilities"` shows both probabilities with reference first (such as
#'   `0.24 -> 0.12`).
#' @param key A logical value, defaulting to `TRUE`, that draws a legend
#'   beneath `type = "network"` explaining colours, line types, and labels.
#' @param row.names Ignored by `as.data.frame()`; output rows are numbered
#'   sequentially.
#' @param optional Ignored by `as.data.frame()`; output rows are numbered
#'   sequentially.
#' @param what Selects `"effects"` (default) for the contrast table or
#'   `"support"` for one summary row per origin state. The support table reports
#'   `transitions`, `actors` (resampled units departing the state), `estimator`,
#'   `converged`, `nonconverged_refits` (excluded nonconverged bootstrap refits),
#'   `tested` (transitions tested per contrast), and `min_resamples` (the fewest
#'   usable draws among them).
#' @return
#' A data frame with one row per tested transition in each contrast:
#'
#' * `from`: Origin state of the transition.
#' * `to`: Destination state of the transition.
#' * `term`: Covariate name for the contrast.
#' * `reference`: Reference value of the covariate.
#' * `comparison`: Comparison value of the covariate.
#' * `pooled`: Transition probability ignoring covariates, equal to the TNA
#'   weight.
#' * `prob_reference`: Predicted probability at the reference value.
#' * `prob_comparison`: Predicted probability at the comparison value.
#' * `difference`: `prob_comparison` minus `prob_reference`; positive values
#'   mean higher probability at the comparison value.
#' * `lower`: Lower interval limit for `difference`.
#' * `upper`: Upper interval limit for `difference`.
#' * `excludes_zero`: Whether the interval for `difference` lies wholly above
#'   or wholly below zero.
#' * `ratio`: `prob_comparison / prob_reference`, so `2` means twice as likely,
#'   or `NA` when `prob_reference` is `0`; low probabilities can produce large
#'   ratios from small differences.
#' * `ratio_lower`: Lower interval limit for `ratio` from the same resamples.
#' * `ratio_upper`: Upper interval limit for `ratio` from the same resamples.
#' * `p`: Unadjusted two-sided p-value when requested by `adjust`.
#' * `p_adjusted`: Adjusted p-value when requested by `adjust`.
#' * `resamples`: Number of resamples in which the contrast could be computed.
#'
#' `print()` writes the covariate, values, tested count, excluding-zero count,
#' and interval note above the table rounded to `digits`. `summary()` keeps
#' only transitions whose interval excludes zero with the same columns, and its
#' `print()` also reports how many rise and fall and, with adjusted p-values,
#' how many are below `alpha`. `as.data.frame()` returns every tested
#' transition as a plain data frame with a column `direction`. It is `"rises"`
#' or `"falls"` when the interval lies above or below zero, `"unclear"` when it
#' includes zero, and `"unavailable"` when there is no interval. `plot()`
#' invisibly returns drawn edges (`from`, `to`, `prob_reference`,
#' `prob_comparison`, `difference`, `direction`) for `"network"` and a ggplot
#' otherwise.
#' @references
#' Davison, A. C., & Hinkley, D. V. (1997). _Bootstrap Methods and Their
#' Application_. Cambridge University Press. \doi{10.1017/CBO9780511802843}
#'
#' Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering
#' increases detection power for high-throughput experiments. _PNAS_, 107(21),
#' 9546-9551. \doi{10.1073/pnas.0914005107}
#'
#' Storey, J. D. (2002). A direct approach to false discovery rates. _Journal
#' of the Royal Statistical Society B_, 64(3), 479-498.
#' \doi{10.1111/1467-9868.00346}
#' @seealso
#' [transition_regression()] to fit the model; [predicted_network()] for the
#' network at one value; [transition_curve()] for the change over many values
#' of a numeric covariate; [effects_agreement()] to compare two tables of
#' effects.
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
    a = .tr_marginal_matrix(x$fits, x$transitions, x$covariates, sp$ref),
    b = .tr_marginal_matrix(x$fits, x$transitions, x$covariates, sp$cmp)))
  # each resample is refitted once; every contrast is read from that refit
  units <- .tr_unit_rows(x$transitions, x$actor)
  draws <- .tr_boot_draws(iter, cores, function() {
    rows <- .tr_resample_rows(units)
    fits <- .tr_fit_rows(x$transitions, x$covariates, x$estimator, isTRUE(x$standardize), rows)
    pairs <- lapply(specs, function(sp) list(
      a = .tr_marginal_matrix(fits, x$transitions, x$covariates, sp$ref, rows),
      b = .tr_marginal_matrix(fits, x$transitions, x$covariates, sp$cmp, rows)))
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
#' @description
#' `effects_agreement()` measures how far two [transition_effects()] tables
#' lead to the same conclusions about the transitions they share. Researchers
#' use it to check stability across random resamples run with different seeds.
#' They also use it to check whether results change when a covariate is coded
#' in another way, such as a score or groups. Each row of the returned table
#' summarizes one contrast.
#'
#' @details
#' Strong agreement appears as a correlation and a `same_verdict` near `1`, an
#' `opposite` count of `0`, and small differences between the interval limits
#' of the two tables. When you compare two runs from the same fitted model,
#' both tables share the same point estimates. Their correlation is therefore
#' `1`, or missing when all differences are equal, so only the interval
#' measures are informative. Agreement shows that conclusions hold up under
#' that choice, not that they are correct.
#'
#' @param a,b Two tables produced by [transition_effects()] that contain the
#'   contrasts to compare. When both tables hold only one contrast, the function
#'   compares them directly even if their terms differ, such as one covariate
#'   coded two ways. When either table holds several contrasts, each contrast in
#'   `a` is matched to the same `term`, `reference`, and `comparison` in `b`, and
#'   the result places those three columns first. A contrast of `a` that `b` does
#'   not have is left out.
#' @param x The result object returned by `effects_agreement()`, passed to the
#'   `print()` method.
#' @param digits The number of decimal places shown when `print()` formats
#'   non-count measures, with a default of `2`. Changing this value only alters
#'   how rounded numbers are displayed.
#' @param ... Additional arguments that are ignored by `print()`.
#' @return
#' The function returns a data frame with one row per compared contrast.
#'
#' * `term`, `reference`, `comparison`: The covariate and its two compared
#'   values, included when several contrasts are compared.
#' * `compared`: The number of transitions present in both tables with a
#'   difference and an interval in both, which all remaining columns use.
#' * `correlation`: The correlation between the differences in the two tables,
#'   ranging from `-1` to `1`.
#' * `same_sign`: The share of compared transitions whose differences have the
#'   same sign, from `0` to `1`.
#' * `excludes_zero_a`, `excludes_zero_b`, `excludes_zero_both`: The counts of
#'   transitions whose interval excludes zero in `a`, in `b`, and in both
#'   tables.
#' * `opposite`: The count of transitions whose intervals exclude zero in both
#'   tables with opposite signs, where any value above `0` signals a
#'   contradiction.
#' * `same_verdict`: The share of compared transitions where both tables agree
#'   on whether the interval excludes zero, from `0` to `1`.
#' * `max_limit_diff`, `mean_limit_diff`: The largest and the mean absolute
#'   difference between the interval limits of the two tables, expressed as
#'   probabilities.
#'
#' Calling `print()` displays one row per measure and one column per contrast,
#' rounded to `digits` decimals.
#' @seealso
#' [transition_effects()] for creating the tables that this function compares.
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
#' @description
#' `transition_curve()` computes the predicted probability of every observed
#' transition across several values of a numeric covariate. Other covariates
#' stay at their observed values. Percentile intervals come from the same
#' cluster bootstrap used by [transition_effects()].
#'
#' @details
#' A **transition curve** tracks how a fitted model's predicted transition
#' probability shifts as one numeric covariate moves across its observed range.
#' Each covariate enters the logit linearly, so the curve is a smooth trend. It
#' shows the overall shift and uncertainty across the range rather than a sharp
#' bend at one point.
#'
#' ## Bootstrap and missing estimates
#'
#' For a standard regression fit, the bootstrap resamples units and refits the
#' model to build percentile intervals for both the curve and the net change
#' from the smallest to the largest value in `at`. An origin state whose refit
#' does not converge is left out of that draw, and an origin state whose
#' transitions all come from one actor has no intervals. Transitions that never
#' occur in the data are omitted from the output. When `term` has only one
#' value among the transitions from a state, their change has no interval.
#'
#' @param x A fitted regression model from [transition_regression()] also one
#'   fitted with `mixed = TRUE`. For a mixed model, intervals come from draws of
#'   the fixed effects without refitting, and `cores` is not used. For `print()`
#'   and `plot()`, pass a curve object, or its summary for `print()`.
#' @param term A single character string naming a numeric covariate in the
#'   model.
#' @param at A numeric vector of covariate values at which to predict
#'   probabilities, or `NULL` by default. When `NULL`, the function uses rounded
#'   values from `pretty()` within the observed range of `term`.
#' @param iter The number of bootstrap resamples, defaulting to `200` (at least
#'   `2`). More resamples make the interval endpoints more stable across runs,
#'   not narrower.
#' @param level The confidence level for the intervals, defaulting to `0.95`.
#' @param cores The number of CPU cores used for the bootstrap, defaulting to
#'   `1L`. With more than one core, each core uses its own L'Ecuyer-CMRG stream
#'   seeded from the session state, so `set.seed()` reproduces results for the
#'   same `cores` count. The session's generator is restored afterwards. Parallel
#'   execution uses forked processes, which are unavailable on Windows.
#' @param digits The number of decimal places shown by the `print()` methods,
#'   defaulting to `2L`.
#' @param ... Ignored.
#' @param object A curve object passed to `summary()`.
#' @param top_n The number of largest-changing transitions shown by `plot()`,
#'   defaulting to `4`.
#' @param type The plot layout for `plot()`: `"lines"` (default) puts selected
#'   transitions in one panel; `"panels"` gives each transition its own panel and
#'   scale, coloured blue and solid when the change rises, red and dashed when it
#'   falls, and grey and dotted when the interval includes zero; `"composition"`
#'   shows stacked areas summing to one for each origin state in `from`.
#' @param from Origin states to draw when `type = "composition"`, one panel per
#'   state. The default `NULL` selects the origin states of the `top_n`
#'   transitions with the largest changes, and an unknown state name is rejected.
#' @return
#' `transition_curve()` returns a data frame of curve estimates with one row
#' per observed transition and covariate value:
#'
#' * `from`: Origin state of the transition.
#' * `to`: Destination state of the transition.
#' * `term`: Name of the covariate evaluated.
#' * `value`: Covariate value in `at`.
#' * `probability`: Predicted transition probability.
#' * `lower`: Lower percentile interval bound for `probability`.
#' * `upper`: Upper percentile interval bound for `probability`.
#'
#' `summary()` returns a data frame of transition changes sorted by magnitude,
#' with one row per transition:
#'
#' * `term`: Name of the covariate evaluated.
#' * `from`: Origin state of the transition.
#' * `to`: Destination state of the transition.
#' * `start`: Predicted probability at the smallest value in `at`.
#' * `end`: Predicted probability at the largest value in `at`.
#' * `change`: Difference `end - start`.
#' * `lower`: Lower percentile interval bound for `change`.
#' * `upper`: Upper percentile interval bound for `change`.
#' * `excludes_zero`: Whether the interval for `change` excludes zero. It is
#'   `FALSE` when there is no interval.
#'
#' The `print()` method for `summary()` formats each change with its interval
#' to `digits` decimals. `plot()` returns a `ggplot` object: one line per
#' transition distinguished by colour, line type, and point shape for
#' `"lines"`; one panel per transition for `"panels"`; or one stacked-area
#' panel per origin state for `"composition"`, keeping individual colours for
#' the seven most probable destinations and grouping the rest as `"other"`.
#' @seealso
#' [transition_effects()]
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "progress", actor = "Group")
#' set.seed(1)
#' curve <- transition_curve(fit, term = "progress", iter = 20)
#' summary(curve)
#'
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
    curves <- function(fits, rows) matrix(unlist(lapply(at, function(v)
      as.vector(.tr_marginal_matrix(fits, x$transitions, x$covariates, stats::setNames(list(v), term), rows)))),
      nrow = length(states)^2)
    est <- curves(x$fits, .tr_state_rows(x$transitions))
    units <- .tr_unit_rows(x$transitions, x$actor)
    draws <- .tr_boot_draws(iter, cores, function() {
      rows <- .tr_resample_rows(units)
      fits <- .tr_fit_rows(x$transitions, x$covariates, x$estimator, isTRUE(x$standardize), rows)
      # a row whose refit did not converge contributes nothing to this draw; the rows of
      # `value` run over the origin states within each destination
      bad <- !.tr_converged(fits)
      value <- curves(fits, rows)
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
#' @description
#' When an event log records several codes inside one unit, such as several
#' codes in one message, two adjacent events can form a transition in two ways.
#' The transition can join two codes from the same unit, which shows how a unit
#' is composed. It can also join the last code of one unit and the first code
#' of the next unit, which marks a turn. `transition_scope()` sorts the events
#' as [build_network()] does, forms adjacent pairs within each actor, and
#' counts how many transitions fall inside units and how many cross units.
#'
#' @details
#' The function orders `data` by `actor`, optional parsed `time`, optional
#' `order`, and original row position. It then drops rows where `action` is
#' missing. Adjacent rows with the same non-missing `actor` form one transition
#' pair from the earlier `action` to the later `action`.
#'
#' A pair is marked as within-unit when `unit` matches on both rows, and as
#' between-unit when it differs. When `unit` is missing on either row,
#' `within`, `between` and `share_within` are `NA` for that transition, and for
#' the whole table when `by_edge` is `FALSE`. When `by_edge` is `TRUE`, counts
#' are aggregated by `(from, to)` pair, sorted by descending `transitions`,
#' then `from`, then `to`, unless `edges` fixes the order. When `by_edge` is
#' `FALSE`, counts are summed across all pairs.
#'
#' @param data A data frame of events with one row per event. It supplies the
#'   columns named by the other arguments. Changing it changes the sequences and
#'   transition counts.
#' @param action A character string naming the event column in `data`, as in
#'   [build_network()]. Rows with a missing value in this column are removed
#'   before pairs are formed. Changing it changes which codes appear in `from`
#'   and `to`.
#' @param actor A character string naming the column that defines a sequence,
#'   as in [build_network()]. Pairs are kept only when both events share the same
#'   non-missing actor value. Unlike [build_network()], the function does not
#'   start a new sequence after a long time gap. Changing it changes how events
#'   are grouped into sequences.
#' @param unit A character string naming the column whose equal consecutive
#'   values mark one unit, such as a message identifier. It determines whether a
#'   transition counts as within-unit or between-unit. Changing it changes
#'   `within`, `between`, and `share_within`.
#' @param time A character string naming a sorting column within each sequence,
#'   or `NULL` to keep row order unless `order` is given. Character values are
#'   parsed as [prepare()] reads them, and numeric values are used directly.
#'   Changing it changes which pairs are adjacent.
#' @param order A character string naming a tie-breaking column within each
#'   sequence, or `NULL` to break ties by row index. It is applied after `actor`
#'   and `time`, and without `time` it alone sorts the events of a sequence.
#'   Changing it can alter which pairs are adjacent when timestamps tie.
#' @param edges Either `NULL` or a data frame with `from` and `to` columns,
#'   such as a [transition_effects()] table. When supplied, the output keeps
#'   those transitions in that order and fills missing pairs with zeros. Changing
#'   it restricts or reorders the returned edges.
#' @param by_edge A logical value that defaults to `TRUE`. When `TRUE`, the
#'   function returns one row per transition; when `FALSE`, it returns one row
#'   summarizing all transitions together.
#' @return
#' When `by_edge` is `TRUE`, a data frame with one row per transition and these
#' columns:
#'
#' * `from`: Origin action label.
#' * `to`: Destination action label.
#' * `transitions`: Total number of transitions for the pair.
#' * `within`: Number of transitions inside one unit.
#' * `between`: Number of transitions across units, equal to
#'   `transitions - within`.
#' * `share_within`: Share of transitions inside one unit, equal to
#'   `within / transitions`, or `NA` when `transitions` is `0`.
#'
#' When `by_edge` is `FALSE`, a one-row data frame with `transitions`,
#' `within`, `between`, and `share_within` over all transitions (`NA` for
#' `share_within` when there are no transitions).
#' @seealso
#' [transition_regression()]
#' @examples
#' events <- data.frame(
#'   chat = c(1, 1, 1, 1, 2, 2, 2),
#'   message = c(1, 1, 2, 3, 4, 5, 5),
#'   code = c("ask", "code", "explain", "ask", "ask", "explain", "example"))
#' transition_scope(events, action = "code", actor = "chat", unit = "message")
#' transition_scope(events, action = "code", actor = "chat", unit = "message",
#'                  by_edge = FALSE)
#'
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
