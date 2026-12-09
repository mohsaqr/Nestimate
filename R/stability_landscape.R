# ---- Stability landscapes (ball-in-cup) of a transition network ----

utils::globalVariables(c("u", "y", "ymin", "ymax", "label", "state", "group", "value", "depth", "h",
                         "label_y", "run"))

#' @noRd
.ls_bad <- function(msg, class = "nestimate_bad_input") {
  stop(errorCondition(msg, class = class, call = NULL))
}

# Per-sequence transition counts: one row per sequence, k * k columns, where
# column f * k + t + 1 counts from-state f to to-state t (0-based codes). A
# pair counts when both positions are observed, as in build_network().
#' @noRd
.ls_counts <- function(states, alphabet, sequence_weights = NULL) {
  k <- length(alphabet)
  codes <- matrix(match(states, alphabet) - 1L, nrow = nrow(states))
  if (ncol(codes) < 2L) return(matrix(0L, nrow(codes), k * k))
  cell <- codes[, -ncol(codes), drop = FALSE] * k +
    codes[, -1L, drop = FALSE] + 1L
  # matrix(byrow = TRUE): with one state apply() returns a vector, not k^2 rows
  counts <- matrix(apply(cell, 1L, \(v) tabulate(v[!is.na(v)], nbins = k * k)),
                   nrow = nrow(cell), ncol = k * k, byrow = TRUE)
  if (is.null(sequence_weights)) counts else counts * sequence_weights
}

# Cup depth of every state from a pooled count matrix: log of the expected
# stay, log(1 / (1 - P_ii)). NA for a state with no outgoing transition,
# Inf for one that is never left.
#' @noRd
.ls_depth <- function(n) {
  out_n <- rowSums(n)
  stay <- ifelse(out_n > 0, diag(n) / out_n, NA_real_)
  -log1p(-stay)
}

# The stationary distribution of a finite chain, or NULL when it is not
# unique. It is unique exactly when the chain has one closed communicating
# class (Norris, 1997, Sections 1.5 and 1.7); the transient states outside
# it get probability 0.
#' @noRd
.ls_stationary <- function(P) {
  k <- nrow(P)
  # transitive closure of one-step reachability, by repeated squaring
  reach <- Reduce(\(r, i) (r %*% r) > 0,
                  seq_len(ceiling(log2(k)) + 1L),
                  (P > 0) | diag(k) > 0)
  # i is in a closed class when every state it reaches reaches it back
  closed <- vapply(seq_len(k), \(i) all(reach[reach[i, ], i]), logical(1))
  members <- which(closed)
  # one closed class: its members all reach one another
  if (length(members) == 0L || !all(reach[members, members])) return(NULL)
  pi <- numeric(k)
  pi[members] <- .mpt_stationary(P[members, members, drop = FALSE])
  pi
}

# Net circulation of a three-state chain: the net flux pi_1 P_12 - pi_2 P_21,
# which stationarity makes equal on all three edges of the cycle. NA when the
# chain has no unique stationary distribution.
#' @noRd
.ls_current <- function(n) {
  out_n <- rowSums(n)
  if (any(out_n == 0)) return(NA_real_)
  P <- n / out_n
  pi <- .ls_stationary(P)
  if (is.null(pi)) return(NA_real_)
  pi[1L] * P[1L, 2L] - pi[2L] * P[2L, 1L]
}

# Whether a network's window, if it has one, counts one-step transitions.
# The window the data records wins, as in .sequence_window(); otherwise the
# declared one, whose width defaults to 2 and span to 1 there.
#' @noRd
.ls_one_step_window <- function(data, params) {
  windowed <- isTRUE(attr(data, "windowed")) ||
    !is.null(.param_get(params, "window_size")) ||
    !is.null(.param_get(params, "window_span")) ||
    isTRUE(.param_get(params, "windowed"))
  if (!windowed) return(TRUE)
  recorded <- isTRUE(attr(data, "windowed"))
  size <- if (recorded) attr(data, "window_size") else NULL
  span <- if (recorded) attr(data, "window_span") else NULL
  size <- size %||% .param_get(params, "window_size", 2L)
  span <- span %||% .param_get(params, "window_span", 1L)
  identical(as.integer(size), 1L) && identical(as.integer(span), 1L)
}

#' @noRd
# Replay sequence preparation before counting or selecting bootstrap units.
.ls_sequences <- function(x, cols = NULL) {
  if (inherits(x, "cograph_network") && !inherits(x, "netobject")) {
    x <- .as_netobject(x)
  }
  if (inherits(x, "netobject") &&
      !isTRUE(x$method %in% c("relative", "frequency"))) {
    .mpt_not_a_chain(sprintf("A \"%s\" network", x$method %||% "unknown"))
  }
  if (is.data.frame(x) && is.null(cols)) {
    .refuse_undeclared_roles(x, "The landscape verbs", takes_action = FALSE)
  }
  seqs <- .as_sequences(x, cols = cols)
  seqs$sequence_weights <- rep(1, nrow(seqs$states))
  if (!inherits(x, "netobject")) return(seqs)
  if ((!is.null(x$scaling) && !identical(x$scaling, "none")) ||
      isTRUE(x$threshold > 0)) {
    .ls_bad("Landscapes require an unscaled, unthresholded transition network.")
  }
  params <- x$params %||% list()
  # An mcml layer combined by a mean, maximum, density, ... does not hold the
  # summed counts of its sequences, even where its weights happen to equal
  # them (a mean of ones); as in .precompute_per_sequence(), only
  # bootstrap_network() reads it.
  aggregation <- .param_get(params, "aggregation", "sum")
  if (!identical(aggregation, "sum")) {
    .ls_bad(sprintf(paste0(
      "This network combines its transitions by method = \"%s\", so its ",
      "weights are not counts; a landscape needs counts. Build the mcml ",
      "with method = \"sum\"."), aggregation))
  }
  # A cup's depth is the log expected stay in steps, from one-step
  # transitions; a windowed network counts transitions between blocks of
  # positions, whose self-transitions are not stays. Blocks of one position
  # (width 1, span 1) are the positions themselves, so those counts are the
  # one-step ones.
  if (!.ls_one_step_window(x$data, params)) {
    .ls_bad(paste(
      "Landscapes need one-step transitions; this network counts them",
      "between windows of positions (`params$window_size`). Build it",
      "without a window."))
  }
  concat <- as.integer(.param_get(params, "concat", 1L))
  prepared <- .prepare_sequence_wide(
    as.data.frame(seqs$states), concat = concat,
    begin_state = .param_get(params, "begin_state"),
    end_state = .param_get(params, "end_state"))
  if (concat > 1L) {
    groups <- split(seq_len(nrow(seqs$states)),
                    ceiling(seq_len(nrow(seqs$states)) / concat))
    # A covariate belongs to a merged unit only if its value is constant.
    ambiguous <- vapply(seqs$units, \(v) any(vapply(groups,
      \(idx) length(unique(v[idx])) > 1L, logical(1))), logical(1))
    seqs$ambiguous_covariates <- names(seqs$units)[ambiguous]
    seqs$units <- seqs$units[vapply(groups, \(idx) idx[1L], integer(1)),
                              !ambiguous, drop = FALSE]
    rownames(seqs$units) <- NULL
  }
  seqs$states <- prepared$matrix
  seqs$alphabet <- sort(unique(c(prepared$states, x$nodes$label)))
  seqs$sequence_weights <- if (isTRUE(.param_get(params, "weighted", FALSE))) {
    1 / pmax(rowSums(!is.na(seqs$states)), 1L)
  } else rep(1, nrow(seqs$states))
  # Pruned or otherwise modified weights do not describe the stored sequences.
  # A relative network is checked on its counts too: proportions alone agree
  # with any multiple of the counts.
  counts <- matrix(colSums(.ls_counts(seqs$states, seqs$alphabet,
                                      seqs$sequence_weights)),
                   length(seqs$alphabet), byrow = TRUE)
  reconstructed <- if (x$method == "relative") {
    counts / pmax(rowSums(counts), .Machine$double.xmin)
  } else counts
  agrees <- function(stored, rebuilt) {
    stored <- stored[seqs$alphabet, seqs$alphabet, drop = FALSE]
    isTRUE(all.equal(unname(stored), rebuilt, check.attributes = FALSE,
                     tolerance = 1e-10))
  }
  stored_counts <- x$frequency_matrix
  if (!agrees(x$weights, reconstructed) ||
      (is.matrix(stored_counts) &&
         all(seqs$alphabet %in% rownames(stored_counts)) &&
         !agrees(stored_counts, counts))) {
    .ls_bad(paste("The network weights cannot be reconstructed from its",
                  "stored sequences and estimation settings."))
  }
  seqs
}

# The resampling landscape verbs draw whole sequences (the rows of each
# part's prepared states): a network resting on one has every resample equal
# to the data, so its intervals would have zero width and read as certainty
# (the owner's rule for every resampling verb, as .stop_single_unit()).
# Without resamples (`iter = 0`) there are no intervals, so nothing is refused.
#' @noRd
.ls_refuse_single <- function(seqs, iter) {
  if (iter < 1) return(invisible(NULL))
  single <- vapply(seqs, \(s) nrow(s$states) == 1L, logical(1))
  if (!any(single)) return(invisible(NULL))
  where <- if (identical(names(seqs), "network")) "" else
    paste0(paste(names(seqs)[single], collapse = ", "), ": ")
  stop(errorCondition(paste0(
    where, "This network rests on one sequence, so there is nothing to ",
    "resample. Rebuild it with `actor` or `session` set to the column that ",
    "identifies the units, or pass `iter = 0` for the estimates alone."),
    class = c("nestimate_single_sequence", "nestimate_bad_input"),
    call = NULL))
}

# The networks a landscape verb draws one landscape each for: every group of
# a grouped network, a tna::group_tna() converted to one first, otherwise the
# one network.
#' @noRd
.ls_parts <- function(x, what) {
  if (inherits(x, "group_tna")) {
    x <- .tna_input(x, what = what, need_data = TRUE)
  }
  if (inherits(x, "netobject_group")) as.list(x) else list(network = x)
}

#' @noRd
.ls_states <- function(states, alphabet) {
  if (is.null(states)) return(alphabet)
  if (!is.character(states) || anyDuplicated(states) ||
      !setequal(states, alphabet)) {
    .ls_bad(sprintf(
      "`states` must name every state exactly once: %s.",
      paste(alphabet, collapse = ", ")))
  }
  states
}

# Percentile interval that tolerates Inf (a resample in which the state is
# never left): type 1 returns order statistics, so no Inf - Inf arithmetic.
#' @noRd
.ls_interval <- function(v, ci_level) {
  v <- v[!is.na(v)]
  if (length(v) < 2L) return(c(NA_real_, NA_real_))
  alpha <- (1 - ci_level) / 2
  stats::quantile(v, c(alpha, 1 - alpha), names = FALSE,
                  type = if (any(is.infinite(v))) 1L else 7L)
}

#' @noRd
.ls_fit <- function(states_mat, states, iter, ci_level, name,
                    sequence_weights = NULL) {
  k <- length(states)
  counts <- .ls_counts(states_mat, states, sequence_weights)
  as_matrix <- \(v) matrix(v, k, k, byrow = TRUE,
                           dimnames = list(states, states))
  pooled <- as_matrix(colSums(counts))
  if (sum(pooled) == 0) {
    .ls_bad(sprintf(paste(
      "'%s': no transition is observed (no sequence has two adjacent",
      "observed states), so there is no landscape."), name),
      class = "nestimate_landscape_unestimable")
  }
  depth <- .ls_depth(pooled)
  absorbing <- states[is.infinite(depth)]
  if (length(absorbing)) {
    .ls_bad(sprintf(paste(
      "'%s': %s is never left, so its expected stay (and cup depth) is",
      "infinite."), name, paste(absorbing, collapse = ", ")),
      class = "nestimate_landscape_unestimable")
  }
  boot <- lapply(seq_len(iter), \(b) as_matrix(colSums(
    counts[sample.int(nrow(counts), replace = TRUE), , drop = FALSE])))
  boot_depth <- if (iter > 0L) vapply(boot, .ls_depth, numeric(k)) else
    matrix(NA_real_, k, 0L)
  boot_depth <- matrix(boot_depth, nrow = k)
  ci <- t(apply(boot_depth, 1L, .ls_interval, ci_level = ci_level))
  occupancy <- tabulate(match(states_mat, states), nbins = k)
  out_n <- rowSums(pooled)
  cups <- data.frame(
    state = states, depth = depth, ci_lower = ci[, 1], ci_upper = ci[, 2],
    dwell = exp(depth), stay = diag(pooled) / ifelse(out_n > 0, out_n, NA),
    share = occupancy / sum(occupancy), n_from = out_n,
    resamples = rowSums(!is.na(boot_depth)), row.names = NULL)
  off <- which(row(pooled) != col(pooled), arr.ind = TRUE)
  off <- off[order(off[, 1], off[, 2]), , drop = FALSE]
  exits <- data.frame(
    from = states[off[, 1]], to = states[off[, 2]],
    probability = pooled[off] / ifelse(out_n[off[, 1]] > 0,
                                       out_n[off[, 1]], NA),
    count = pooled[off], row.names = NULL)
  circulation <- NULL
  if (k == 3L) {
    cur <- .ls_current(pooled)
    bc <- if (iter > 0L) vapply(boot, .ls_current, numeric(1)) else numeric(0)
    cv <- .ls_interval(bc, ci_level)
    flip <- isTRUE(cur < 0)
    cyc <- if (flip) rev(states) else states
    circulation <- data.frame(
      cycle = paste(c(cyc, cyc[1]), collapse = " -> "),
      current = abs(cur),
      ci_lower = if (flip) -cv[2] else cv[1],
      ci_upper = if (flip) -cv[1] else cv[2],
      resamples = sum(!is.na(bc)))
  }
  list(cups = cups, exits = exits, circulation = circulation,
       n_sequences = nrow(states_mat), n_transitions = sum(pooled))
}

#' Estimate the stability landscape of a transition network
#'
#' @description
#' `stability_landscape()` estimates the ball-in-cup landscape (Scheffer et
#' al. 2009) of a transition network, which `plot()` draws: one cup per
#' state, whose depth is the stability of that state, how long the process
#' stays once it is there. A
#' state with stay probability \eqn{P_{ii}} is left after
#' \eqn{1 / (1 - P_{ii})} steps on average (its expected stay, or dwell
#' time), and its cup depth is the log of that time, \eqn{-\log(1 - P_{ii})},
#' so that dwell time = \eqn{e^{depth}}: the escape-time law of a particle in
#' a potential well (Kramers 1940). A state that is left at once has depth 0,
#' no cup at all. It takes a `"relative"` or `"frequency"` network, a grouped
#' network (one landscape per group, on one state order) or the wide
#' sequences themselves, and gives every depth a percentile interval from
#' resampling whole sequences.
#'
#' Depth is a property of the state alone. How often the process enters the
#' state is its `share` of the observed time steps, reported beside the
#' depth, and where it goes next is in the exit probabilities
#' (`summary(x, table = "exits")`), the one-step transition probabilities
#' \eqn{P_{ij}}: their denominator includes the stays, so a state's exits
#' sum to \eqn{1 - P_{ii}}. The plot writes them under each cup. With three
#' states the result also reports the net circulation,
#' the net probability flux \eqn{\pi_i P_{ij} - \pi_j P_{ji}} around the
#' cycle, which stationarity makes equal on all three edges (Schnakenberg
#' 1976): zero for a chain whose every transition is as common as its
#' reverse. The depths pool every sequence and every time step; whether they
#' change over time or along a covariate is what [landscape_trend()]
#' shows, and how long the process takes to get from one state to another is
#' given by [passage_time()].
#'
#' @details
#' Network input replays the network's per-sequence weighting, concatenation
#' and boundary markers (a `start` or `end` state is a state of the
#' landscape), and the concatenated sequences are the resampling units. An
#' end state, or any state seen only at the last position of a sequence, has
#' no outgoing transitions, so its depth, stay and dwell are `NA`, and the
#' plot draws it flat at depth 0, without a cup.
#' Scaled, thresholded or otherwise modified networks whose weights do not
#' match their stored sequences are refused; pass the original sequences to
#' estimate a new landscape. The `share` column counts prepared positions
#' without sequence weighting.
#'
#' In a resample where a state is never left, its depth is infinite, so an
#' upper interval limit can be `Inf`; a resample in which a state never
#' occurs is left out of that state's interval (`resamples` counts the
#' rest). Only the cup floors carry data in the plot; the curve between them
#' is a smooth join, and every rim is drawn at 0.
#'
#' @param x The network or sequences: a transition network from
#'   [build_network()] with method `"relative"` or `"frequency"` (or a bare
#'   `cograph_network` of one), a grouped one (`netobject_group`, for example
#'   [build_network()] of a [build_clusters()] result), a `tna` model or a `group_tna` (one landscape
#'   per group), or a
#'   wide sequence data frame or matrix. A network must count one-step transitions (a
#'   window wider than one position raises an error) and carry its sequences;
#'   a network of another method (for example `"glasso"`) raises an error of
#'   class `nestimate_not_markov`. For the `print()` and `plot()` methods: a
#'   `net_landscape` object.
#' @param object For the `summary()` method: a `net_landscape` object.
#' @param states Every state, each named once, in the order to draw them (for
#'   example from least to most engaged). Default `NULL`, the alphabetical
#'   order. A vector that leaves out, adds or repeats a state raises an error
#'   of class `nestimate_bad_input`.
#' @param iter The number of bootstrap resamples of sequences behind the
#'   intervals, a non-negative whole number. Default `1000`; `0` skips the
#'   resampling and leaves the intervals `NA`.
#' @param ci_level The interval level, a number between 0 and 1. Default
#'   `0.95`.
#' @param cols For a wide data frame: the columns holding the positions.
#'   Needed when they are not a numbered run (`T1`, `T2`, ...) or one of them
#'   is called `action`; such a frame without `cols` raises an error of class
#'   `nestimate_bad_input`. Default `NULL`.
#' @param seed A seed for the resampling. It applies to this call only: the
#'   session's random state is restored afterwards. Default `NULL`.
#' @param table For the `summary()` method: which table to return, `"cups"`
#'   (default), `"exits"` or `"circulation"`. The circulation exists for
#'   three states only; asking for it otherwise raises an error of class
#'   `nestimate_bad_input`.
#' @param digits For the `print()` method: decimal places (the circulation
#'   gets two more). Default `2`.
#' @param ... Ignored.
#'
#' @return A `net_landscape` object. `print()` shows each state's depth with
#'   its interval, expected stay, stay probability and share, and the net
#'   circulation for three states; `summary()` returns the tables below;
#'   `plot()` returns the landscape as a `ggplot`, one panel per network, with
#'   the intervals as bars and the expected stay and share written under
#'   each cup (with two or three states also the exit probabilities), and with three states the net
#'   circulation and its interval at the top of the panel. `print()` returns its input
#'   invisibly.
#'
#'   `summary()` returns a data frame. With `table = "cups"`: one row per
#'   network and state, with `group`, `state`, `depth`, `ci_lower`,
#'   `ci_upper`, `dwell` (expected consecutive steps in the state), `stay`
#'   (\eqn{P_{ii}}), `share` (share of observed time steps in the state),
#'   `n_from` (transitions out of the state, self-transitions included) and
#'   `resamples`. With `table = "exits"`: one row per network and pair of
#'   distinct states, with `group`, `from`, `to`, `probability` (the one-step transition
#'   probability \eqn{P_{ij}}, stays included in the denominator) and `count`.
#'   With `table = "circulation"`: one row per network, with `group`,
#'   `cycle` (the direction of the net flow), `current`, `ci_lower`,
#'   `ci_upper` and `resamples` (resamples with a unique stationary
#'   distribution).
#'
#'   The object's fields:
#'   \describe{
#'     \item{fits}{One fit per network, named `"network"` for a single one
#'       and by group for a grouped one; each holds the cups, exits and
#'       circulation tables and the numbers of sequences and transitions.}
#'     \item{states}{The states, in drawing order.}
#'     \item{iter, ci_level}{The resampling settings.}
#'   }
#'
#' @section Errors:
#' `nestimate_latency_resampling` for a latency network (or a group holding
#' one);
#' `nestimate_single_sequence` for a network or data resting on one sequence
#' when `iter > 0`, whose intervals would have zero width;
#' `nestimate_not_markov` for a network that is not a transition network;
#' `nestimate_bad_input` for `states` that do not name every state once,
#' fewer than two states, input without sequences (a network built from an
#' edge list included), an mcml layer combined by other than a sum, or a
#' network whose weights cannot be rebuilt from its sequences;
#' `nestimate_landscape_unestimable` for a state that is never left or input
#' with no observed transition.
#'
#' @examples
#' net <- build_network(trajectories, method = "relative")
#' land <- stability_landscape(net,
#'   states = c("Disengaged", "Average", "Active"), iter = 20, seed = 1)
#' land
#' summary(land, table = "exits")
#' \donttest{
#' plot(land)
#' }
#'
#' @seealso \code{\link{landscape_surface}}, \code{\link{passage_time}},
#'   \code{\link{markov_stability}}
#'
#' @references
#' Kramers, H. A. (1940). Brownian motion in a field of force and the
#' diffusion model of chemical reactions. \emph{Physica}, 7, 284--304.
#'
#' Scheffer, M., Bascompte, J., Brock, W. A., et al. (2009). Early-warning
#' signals for critical transitions. \emph{Nature}, 461, 53--59.
#'
#' Schnakenberg, J. (1976). Network theory of microscopic and macroscopic
#' behavior of master equation systems. \emph{Reviews of Modern Physics},
#' 48, 571--585.
#'
#' @export
stability_landscape <- function(x, states = NULL, iter = 1000L,
                                ci_level = 0.95, seed = NULL, cols = NULL) {
  .assert(
    "`iter` must be a single non-negative integer" =
      length(iter) == 1L && is.numeric(iter) && is.finite(iter) && iter >= 0,
    "`ci_level` must be a single number in (0, 1)" =
      length(ci_level) == 1L && is.numeric(ci_level) && ci_level > 0 &&
      ci_level < 1
  )
  # latency networks are never resampled; checked before .ls_sequences(),
  # which would call one not a chain
  .stop_latency_resampling(list(x), "stability_landscape()")
  parts <- .ls_parts(x, "stability_landscape()")
  seqs <- lapply(parts, .ls_sequences, cols = cols)
  alphabet <- sort(unique(unlist(lapply(seqs, \(s) s$alphabet))))
  if (length(alphabet) < 2L) .ls_bad("A landscape needs at least two states.")
  states <- .ls_states(states, alphabet)
  .ls_refuse_single(seqs, iter)
  if (!is.null(seed)) .local_seed(seed)
  fits <- Map(\(s, nm) .ls_fit(s$states, states, as.integer(iter), ci_level,
                               nm, s$sequence_weights), seqs, names(parts))
  .carry_state_colors(
    structure(list(fits = fits, states = states, iter = as.integer(iter),
                   ci_level = ci_level),
              class = "net_landscape"),
    x)
}

#' @rdname stability_landscape
#' @export
summary.net_landscape <- function(object,
                                  table = c("cups", "exits", "circulation"),
                                  ...) {
  table <- match.arg(table)
  parts <- Map(\(f, g) {
    tab <- f[[table]]
    if (is.null(tab)) return(NULL)
    cbind(group = g, tab)
  }, object$fits, names(object$fits))
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0L) {
    .ls_bad("The net circulation is defined for three states only.")
  }
  do.call(rbind, c(parts, make.row.names = FALSE))
}

#' @rdname stability_landscape
#' @export
print.net_landscape <- function(x, digits = 2, ...) {
  n_net <- length(x$fits)
  cat(sprintf("Stability landscape: %d states, %d network%s, %d resamples\n\n",
              length(x$states), n_net, if (n_net == 1L) "" else "s", x$iter))
  cups <- summary(x)
  cups <- cups[, c("group", "state", "depth", "ci_lower", "ci_upper",
                   "dwell", "stay", "share")]
  num <- vapply(cups, is.numeric, logical(1))
  cups[num] <- lapply(cups[num], round, digits = digits)
  if (n_net == 1L) cups$group <- NULL
  cat("Cups (depth = log of the expected stay; deeper = more stable):\n")
  print(cups, row.names = FALSE)
  circ <- Filter(Negate(is.null), lapply(x$fits, \(f) f$circulation))
  if (length(circ)) {
    cat("\nNet circulation (per step):\n")
    invisible(Map(\(cc, g) cat(sprintf(
      "  %s%s: %s [%s, %s]%s\n", if (n_net > 1L) paste0(g, ", ") else "",
      cc$cycle, format(round(cc$current, digits + 2L)),
      format(round(cc$ci_lower, digits + 2L)),
      format(round(cc$ci_upper, digits + 2L)),
      if (cc$resamples < x$iter)
        sprintf(" (%d of %d resamples have a stationary distribution)",
                cc$resamples, x$iter) else "")),
      circ, names(circ)))
  }
  cat("\nExit probabilities: summary(x, table = \"exits\")\n")
  invisible(x)
}

# One cup per state on [i - 0.5, i + 0.5], rim at 0, floor at -depth; a
# cosine ease, flat at the floor and at the rims. Only the floors carry data.
#' @noRd
.ls_cup_profile <- function(depth, n = 60L) {
  s <- seq(0, 1, length.out = n)
  d <- ifelse(is.na(depth), 0, depth)
  out <- do.call(rbind, lapply(seq_along(d), \(i) data.frame(
    x = i - 1.5 + s, u = -d[i] * (1 - cos(2 * pi * s)) / 2)))
  out[!duplicated(out$x), ]
}

#' @param state_colors For the `plot()` method: colours for the states, for
#'   this figure only. Named, `c(state = "#0072B2")`, it overrides the states
#'   it names; unnamed, it gives one colour per state in `states` order.
#'   Default `NULL`: the colours of the network the result came from (set
#'   with [set_state_colors()]), Okabe-Ito for the rest, as every figure of
#'   that network draws them.
#' @rdname stability_landscape
#' @export
plot.net_landscape <- function(x, state_colors = NULL, ...) {
  states <- x$states
  k <- length(states)
  pal <- .figure_palette(x, states, state_colors)
  short <- \(s) substr(s, 1L, 3L)
  cups <- summary(x)
  cups$group <- factor(cups$group, levels = names(x$fits))
  exits <- summary(x, table = "exits")
  cups$exit_text <- vapply(seq_len(nrow(cups)), \(i) {
    e <- exits[exits$group == cups$group[i] & exits$from == cups$state[i], ]
    paste(sprintf("to %s %.2f", short(e$to), e$probability), collapse = ", ")
  }, character(1))
  cups$x <- match(cups$state, states) - 1
  cups$y <- -ifelse(is.na(cups$depth), 0, cups$depth)
  cups$ymin <- -cups$ci_upper
  cups$ymax <- -cups$ci_lower
  curve <- do.call(rbind, lapply(names(x$fits), \(g) transform(
    .ls_cup_profile(cups$depth[cups$group == g]), group = g)))
  curve$group <- factor(curve$group, levels = names(x$fits))
  deepest <- max(c(cups$depth, cups$ci_upper[is.finite(cups$ci_upper)]),
                 na.rm = TRUE)
  span <- max(deepest, 0.5)
  # the exits of more than three states do not fit under a cup
  cups$label <- if (k <= 3L) sprintf("dwell %.1f, share %.2f\n%s", cups$dwell,
                                     cups$share, cups$exit_text) else
    sprintf("dwell %.1f\nshare %.2f", cups$dwell, cups$share)
  cups$label_y <- pmin(cups$y, -ifelse(is.finite(cups$ci_upper),
                                       cups$ci_upper, deepest),
                       na.rm = TRUE) - 0.08 * span
  cups$state <- factor(cups$state, levels = states)
  circ <- do.call(rbind, Map(\(f, g) if (is.null(f$circulation)) NULL else
    transform(f$circulation, group = g), x$fits, names(x$fits)))
  p <- ggplot2::ggplot(curve, ggplot2::aes(x, u)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#999999", linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 1, colour = "#000000") +
    ggplot2::geom_errorbar(
      data = cups, ggplot2::aes(x = x, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, width = 0.07, colour = "#999999", na.rm = TRUE) +
    ggplot2::geom_point(
      data = cups, ggplot2::aes(x = x, y = y + 0.05 * span, fill = state,
                                shape = state),
      size = 7, stroke = 0.6, colour = "#000000") +
    ggplot2::geom_text(
      data = cups, ggplot2::aes(x = x, y = label_y, label = label),
      size = 3.1, vjust = 1, lineheight = 0.95) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_shape_manual(values = rep_len(c(21, 22, 24, 23, 25), k)) +
    ggplot2::scale_x_continuous(breaks = seq(0, k - 1), labels = .ls_wrap(states),
                                expand = ggplot2::expansion(add = 0.05)) +
    ggplot2::scale_y_continuous(
      name = "Cup depth, log of the expected stay",
      labels = \(b) format(-b),
      expand = ggplot2::expansion(mult = c(0.45, 0.2)),
      sec.axis = ggplot2::sec_axis(
        ~ exp(-.), name = "Expected stay (steps)",
        breaks = c(1, 1.5, 2, 3, 5, 10, 20, 50, 100))) +
    ggplot2::labs(x = NULL, fill = NULL, shape = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank())
  if (!is.null(circ)) {
    circ$group <- factor(circ$group, levels = names(x$fits))
    circ$label <- sprintf("net circulation %s: %.3f [%.3f, %.3f] per step",
                          circ$cycle, circ$current, circ$ci_lower,
                          circ$ci_upper)
    p <- p + ggplot2::geom_text(
      data = circ, ggplot2::aes(x = (k - 1) / 2, y = Inf, label = label),
      inherit.aes = FALSE, vjust = 1.5, size = 3.4)
  }
  if (length(x$fits) > 1L) p <- p + ggplot2::facet_wrap(~ group, ncol = 1L)
  p
}

# ---- landscape_surface() ----

.ls_measure_labels <- c(
  self_loop_tendency        = "Self-loop tendency (higher = more stable)",
  transition_rate           = "Transition rate (higher = less stable)",
  longitudinal_entropy      = "Longitudinal entropy (higher = less stable)",
  simpson_diversity         = "Simpson diversity (higher = less stable)",
  complexity_index          = "Complexity index (higher = less stable)",
  mean_spell_duration       = "Mean spell, steps (higher = more stable)",
  max_spell_duration        = "Longest spell, steps (higher = more stable)",
  cyclic_feedback_strength  = "Recurrence (higher = more returns)",
  initial_state_persistence = "Initial-state persistence (higher = more inertia)",
  dominant_proportion       = "Dominant-state share (higher = more stable)"
)
.ls_higher_is_stable <- c("self_loop_tendency", "mean_spell_duration",
                          "max_spell_duration", "initial_state_persistence",
                          "dominant_proportion")
.ls_higher_is_unstable <- c("transition_rate", "longitudinal_entropy",
                            "simpson_diversity", "complexity_index")

#' @noRd
.ls_surface_one <- function(states_mat, states, measure, k, n_grid, name,
                            sequence_weights = NULL) {
  # Every prepared column is a position, including boundary markers.
  met <- sequence_metrics(unname(states_mat))
  keep <- which(met$valid_n >= 2L & !is.na(met[[measure]]))
  if (length(keep) < 5L) {
    .ls_bad(sprintf(
      "'%s': fewer than 5 sequences with two or more observed states.", name),
      class = "nestimate_landscape_unestimable")
  }
  m <- met[[measure]][keep]
  counts <- .ls_counts(states_mat[keep, , drop = FALSE], states,
                        sequence_weights[keep])
  kk <- length(states)
  k_eff <- min(k, length(keep))
  if (diff(range(m)) == 0) {
    .ls_bad(sprintf("'%s': %s is the same for every sequence, so there is no axis to trace.",
                    name, sQuote(measure, FALSE)))
  }
  endpoints <- stats::quantile(m, c(0.05, 0.95), names = FALSE)
  if (diff(endpoints) == 0) endpoints <- range(m)
  grid <- seq(endpoints[1L], endpoints[2L], length.out = n_grid)
  floor_h <- diff(range(m)) / 50
  rows <- lapply(grid, \(y) {
    w <- .ls_kernel_weights(abs(m - y), k_eff, floor_h)
    n <- matrix(colSums(counts * w), kk, kk, byrow = TRUE)
    depth <- .ls_depth(n)
    data.frame(group = name, measure = measure, value = y, state = states,
               depth = depth, dwell = exp(depth),
               effective_n = sum(w)^2 / sum(w^2))
  })
  do.call(rbind, rows)
}

# Tricube weights of the sequences at distance `d` from a slice: the
# half-width is the distance to the k-th nearest, at least `floor_h`, and a
# sequence at the half-width weighs 0. When the k nearest all lie at the
# half-width itself (a measure or covariate with few distinct values, the
# slice between two of them) no sequence is inside it and every weight would
# be 0: those nearest sequences, all at one distance, then weigh equally.
#' @noRd
.ls_kernel_weights <- function(d, k, floor_h) {
  h <- max(sort(d)[k], floor_h)
  inside <- d < h
  if (!any(inside)) return(as.numeric(d <= h))
  ifelse(inside, (1 - (d / h)^3)^3, 0)
}

#' Trace a stability landscape across a sequence measure
#'
#' @description
#' `landscape_surface()` traces the cups of [stability_landscape()] over a
#' second axis, a per-sequence stability measure from [sequence_metrics()]
#' such as self-loop tendency or longitudinal entropy, and returns the cup
#' depth of every state at each point of that axis. At each of `n_grid`
#' values of the measure, sequences are weighted by a tricube kernel on their
#' distance to that value over the `k` nearest (Cleveland 1979), and each
#' state's cup depth, \eqn{-\log(1 - P_{ii})} (the log of its expected
#' stay), is computed from their weighted pooled transitions. With the
#' default measure, longitudinal entropy, moving up the axis goes from the
#' most stable to the most volatile sequences; for a measure where higher
#' means more stable (self-loop tendency, spell durations, initial-state
#' persistence, dominant-state share) it goes the other way. Several
#' measures give one surface each, and a grouped network one set per group.
#'
#' The measures are computed from the same sequences as the depths, so the
#' cups of the most stable sequences are deep by construction (self-loop
#' tendency in particular is closely tied to the stay probabilities). What
#' the surface adds is which cup deepens as stability rises. A slice's
#' `effective_n` (\eqn{(\sum w)^2 / \sum w^2}) shows how many sequences it
#' rests on, and a warning of class `nestimate_thin_slice` flags slices
#' resting on fewer than five. For change over time rather than
#' across sequences, use [landscape_trend()].
#'
#' @details
#' Network input replays the network's per-sequence weighting, concatenation
#' and boundary markers; concatenated sequences are weighted as one unit.
#' Scaled, thresholded or otherwise modified networks whose weights do not
#' match their stored sequences are refused; pass the original sequences to
#' estimate a new landscape.
#'
#' Sequences with fewer than two observed positions, or no value of the
#' measure, are left out. The kernel's half-width is the distance to the
#' `k`-th nearest sequence, but at least 1/50 of the measure's range; when
#' the `k` nearest all lie at that distance (many sequences share a value),
#' they weigh equally. A state
#' that does not occur in a slice has an `NA` depth and leaves a gap in the
#' surface, and one that is never left in a slice has an infinite depth.
#'
#' @param x The network or sequences: a transition network from
#'   [build_network()] with method `"relative"` or `"frequency"` (or a bare
#'   `cograph_network` of one), a grouped one (`netobject_group`), a `tna`
#'   model or a `group_tna` (one landscape per group), or a wide sequence data frame or matrix. A network must count one-step transitions (a
#'   window wider than one position raises an error) and carry its
#'   sequences; a network of another method (for example `"glasso"`) raises
#'   an error of class `nestimate_not_markov`. For the `print()` and `plot()`
#'   methods: a `net_landscape_surface` object.
#' @param object For the `summary()` method: a `net_landscape_surface`
#'   object.
#' @param measure The per-sequence measures to trace, one surface each: one
#'   or more numeric columns of [sequence_metrics()]. Default
#'   `"longitudinal_entropy"`. A name that is not a numeric column, or a
#'   measure that is the same for every sequence, raises an error of class
#'   `nestimate_bad_input`.
#' @param states Every state, each named once, in drawing order. Default
#'   `NULL`, the alphabetical order. A vector that leaves out, adds or
#'   repeats a state raises an error of class `nestimate_bad_input`.
#' @param k The number of nearest sequences each slice is weighted over, at
#'   least 5. Default `30`, capped at the number of usable sequences.
#' @param n_grid The number of slices, at least 2, spread evenly between the
#'   5th and 95th percentile of the measure. If these percentiles coincide
#'   for a measure that is not constant, its full range is used. Default
#'   `25`.
#' @param cols For a wide data frame: the columns holding the positions.
#'   Needed when they are not a numbered run (`T1`, `T2`, ...) or one of them
#'   is called `action`; such a frame without `cols` raises an error of class
#'   `nestimate_bad_input`. Default `NULL`.
#' @param ends For the `summary()` method: `TRUE` (default) compares the low
#'   and the high end of each measure; `FALSE` returns every slice.
#' @param max_stay For the `plot()` method: the longest expected stay drawn,
#'   in steps, a number above 1. Cups of states whose expected stay is longer
#'   (including states never left in a slice) are drawn at the depth
#'   `log(max_stay)`, a display floor only. Default `50`.
#' @param theta,phi For the `plot()` method: the viewing angles passed to
#'   [graphics::persp()]. Defaults `10` and `30`.
#' @param ncol For the `plot()` method: panels per row. Default `NULL`, one
#'   column per measure and one row per network.
#' @param digits For the `print()` method: decimal places. Default `2`.
#' @param ... Ignored.
#'
#' @return A `net_landscape_surface` object. `print()` shows each state's
#'   depth at the low and the high end of each measure and the range of
#'   effective sequences per slice; `summary()` returns the tables below;
#'   `plot()` draws one [graphics::persp()] surface per network and measure
#'   on a shared depth scale, the most stable end of each measure in front
#'   (for a measure with no stability direction, the low end) and the
#'   surface shaded from green (deep) to orange (shallow). `print()` and
#'   `plot()` return their input invisibly.
#'
#'   `summary()` returns a data frame. With `ends = TRUE`: one row per
#'   network, measure and state, with `group`, `measure`, `state`,
#'   `low_value`, `depth_at_low`, `high_value` and `depth_at_high`. With
#'   `ends = FALSE`: one row per network, measure, slice and state, with
#'   `group`, `measure`, `value`, `state`, `depth`, `dwell` and
#'   `effective_n`.
#'
#'   The object's fields:
#'   \describe{
#'     \item{slices}{Every slice, as `summary(x, ends = FALSE)` returns it.}
#'     \item{states}{The states, in drawing order.}
#'     \item{measure, groups}{The measures traced and the network names
#'       (`"network"` for a single one).}
#'     \item{k}{The number of nearest sequences per slice.}
#'   }
#'
#' @section Errors:
#' `nestimate_not_markov` for a network that is not a transition network;
#' `nestimate_bad_input` for an unknown, non-numeric or constant `measure`,
#' bad `states`, input without sequences, or a network whose weights cannot
#' be rebuilt from its sequences (a scaled or thresholded one included);
#' `nestimate_landscape_unestimable` for fewer than five usable sequences.
#' Warning `nestimate_thin_slice` when slices rest on fewer than five
#' effective sequences.
#'
#' @examples
#' net <- build_network(trajectories, method = "relative")
#' surf <- landscape_surface(net, measure = "longitudinal_entropy",
#'   states = c("Disengaged", "Average", "Active"))
#' surf
#' \donttest{
#' plot(surf)
#' }
#'
#' @seealso \code{\link{stability_landscape}}, \code{\link{sequence_metrics}}
#'
#' @references
#' Cleveland, W. S. (1979). Robust locally weighted regression and smoothing
#' scatterplots. \emph{Journal of the American Statistical Association}, 74,
#' 829--836.
#'
#' Kramers, H. A. (1940). Brownian motion in a field of force and the
#' diffusion model of chemical reactions. \emph{Physica}, 7, 284--304.
#'
#' @export
landscape_surface <- function(x, measure = "longitudinal_entropy",
                              states = NULL, k = 30L, n_grid = 25L, cols = NULL) {
  .assert(
    "`k` must be a single integer >= 5" =
      length(k) == 1L && is.numeric(k) && k >= 5,
    "`n_grid` must be a single integer >= 2" =
      length(n_grid) == 1L && is.numeric(n_grid) && n_grid >= 2
  )
  if (!is.character(measure) || length(measure) == 0L) {
    .ls_bad("`measure` must name one or more sequence_metrics() columns.")
  }
  parts <- .ls_parts(x, "landscape_surface()")
  seqs <- lapply(parts, .ls_sequences, cols = cols)
  alphabet <- sort(unique(unlist(lapply(seqs, \(s) s$alphabet))))
  states <- .ls_states(states, alphabet)
  probe <- sequence_metrics(unname(seqs[[1]]$states))
  numeric_cols <- names(probe)[vapply(probe, is.numeric, logical(1))]
  bad <- setdiff(measure, numeric_cols)
  if (length(bad)) {
    .ls_bad(sprintf(
      "`measure` must be numeric sequence_metrics() columns; not: %s.",
      paste(bad, collapse = ", ")))
  }
  slices <- do.call(rbind, unlist(lapply(names(parts), \(g)
    lapply(measure, \(m) .ls_surface_one(seqs[[g]]$states, states, m,
                                         as.integer(k), as.integer(n_grid),
                                         g, seqs[[g]]$sequence_weights))),
    recursive = FALSE))
  rownames(slices) <- NULL
  # tied measure values can leave a slice resting on one or two sequences
  thin <- slices$effective_n < 5
  if (any(thin)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d slices rest on fewer than 5 effective sequences (minimum",
      "%.1f), often because many sequences share one value of the measure;",
      "their depths are unstable."), sum(thin) %/% length(states),
      nrow(slices) %/% length(states), min(slices$effective_n)),
      class = "nestimate_thin_slice"))
  }
  .carry_state_colors(
    structure(list(slices = slices, states = states, measure = measure,
                   groups = names(parts), k = as.integer(k)),
              class = "net_landscape_surface"),
    x)
}

#' @rdname landscape_surface
#' @export
summary.net_landscape_surface <- function(object, ends = TRUE, ...) {
  s <- object$slices
  if (!isTRUE(ends)) return(s)
  keys <- unique(s[, c("group", "measure", "state")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), \(i) {
    r <- s[s$group == keys$group[i] & s$measure == keys$measure[i] &
             s$state == keys$state[i], ]
    lo <- which.min(r$value)
    hi <- which.max(r$value)
    data.frame(keys[i, ], low_value = r$value[lo], depth_at_low = r$depth[lo],
               high_value = r$value[hi], depth_at_high = r$depth[hi],
               row.names = NULL)
  }))
  rownames(out) <- NULL
  out
}

#' @rdname landscape_surface
#' @export
print.net_landscape_surface <- function(x, digits = 2, ...) {
  cat(sprintf(paste0("Landscape surface: %d states, %d network%s x %d measure%s,",
                     " %d nearest sequences per slice\n\n"),
              length(x$states), length(x$groups),
              if (length(x$groups) == 1L) "" else "s", length(x$measure),
              if (length(x$measure) == 1L) "" else "s", x$k))
  tab <- summary(x)
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], round, digits = digits)
  names(tab) <- c("group", "measure", "state", "low", "depth_at_low", "high",
                  "depth_at_high")
  if (length(x$groups) == 1L) tab$group <- NULL
  cat("Cup depth (log of the expected stay) at the low and the high end",
      "of each measure:\n")
  print(tab, row.names = FALSE)
  eff <- vapply(x$groups, \(g) {
    e <- x$slices$effective_n[x$slices$group == g]
    sprintf("%s %.1f-%.1f", g, min(e), max(e))
  }, character(1))
  cat(sprintf("\nEffective sequences per slice: %s\n",
              paste(eff, collapse = ", ")))
  invisible(x)
}

#' @rdname landscape_surface
#' @export
plot.net_landscape_surface <- function(x, max_stay = 50, theta = 10, phi = 30,
                                       ncol = NULL, ...) {
  .assert("`max_stay` must be a single number > 1" =
              length(max_stay) == 1L && is.numeric(max_stay) && max_stay > 1)
  states <- x$states
  kk <- length(states)
  floor_depth <- log(max_stay)
  panels <- unique(x$slices[, c("group", "measure")])
  surf_of <- function(g, m) {
    s <- x$slices[x$slices$group == g & x$slices$measure == m, ]
    values <- sort(unique(s$value))
    # the stable end of every measure faces the viewer, so its (deep) cups
    # are not hidden behind the rims of the shallow ones
    if (m %in% .ls_higher_is_stable) values <- rev(values)
    profs <- lapply(values, \(v) {
      d <- s$depth[s$value == v]
      d <- ifelse(is.finite(d) | is.na(d), pmin(d, floor_depth), floor_depth)
      p <- .ls_cup_profile(d, n = 16L)
      # a state absent from the slice leaves a gap, not a flat floor
      p$u[is.na(d[pmin(floor(p$x + 0.5) + 1, kk)])] <- NA_real_
      p
    })
    list(x = profs[[1]]$x, y = seq_along(values), values = values,
         z = vapply(profs, \(p) p$u, numeric(nrow(profs[[1]]))))
  }
  surfs <- Map(surf_of, panels$group, panels$measure)
  zlim <- range(c(0, unlist(lapply(surfs, \(s) s$z))), finite = TRUE)
  if (diff(zlim) == 0) zlim <- zlim + c(-0.5, 0.5)   # a flat surface
  depth_ticks <- seq(0, floor(-zlim[1]))
  ramp <- grDevices::colorRampPalette(c("#009E73", "#F0E442", "#E69F00"))(100L)
  ncol <- ncol %||% length(x$measure)
  old_par <- graphics::par(mfrow = c(ceiling(nrow(panels) / ncol), ncol),
                           mar = c(1, 2, 3, 6), oma = c(1.5, 0, 0, 4),
                           xpd = NA)
  on.exit(graphics::par(old_par), add = TRUE)
  invisible(Map(\(s, g, m) {
    z <- s$z
    zf <- (z[-1, -1] + z[-1, -ncol(z)] + z[-nrow(z), -1] +
             z[-nrow(z), -ncol(z)]) / 4
    col <- ramp[cut(zf, breaks = seq(zlim[1], zlim[2], length.out = 101L),
                    include.lowest = TRUE)]
    label <- unname(.ls_measure_labels[m])
    if (is.na(label)) label <- m
    main_title <- if (length(x$groups) > 1L) paste0(g, ": ", label) else label
    pm <- .ls_persp(s$x, s$y, z, zlim, width = .ls_box_width(kk),
                    theta = theta, phi = phi, col = col, border = "grey25",
                    lwd = 0.3, shade = 0.35, box = FALSE,
                    main = main_title, cex.main = 0.9)
    front <- min(s$y)
    back <- max(s$y)
    left <- min(s$x)
    right <- max(s$x)
    graphics::text(grDevices::trans3d(seq(0, kk - 1), front, zlim[1], pm),
                   labels = states, cex = 0.75, font = 2, adj = c(0.5, 1.6))
    # depth scale on the front-left edge, in log-stay units
    graphics::segments(
      grDevices::trans3d(left, front, 0, pm)$x,
      grDevices::trans3d(left, front, 0, pm)$y,
      grDevices::trans3d(left, front, zlim[1], pm)$x,
      grDevices::trans3d(left, front, zlim[1], pm)$y, col = "grey40")
    graphics::text(grDevices::trans3d(left, front, -depth_ticks, pm),
                   labels = depth_ticks, cex = 0.65, pos = 2)
    graphics::text(grDevices::trans3d(left, front, zlim[1] / 2, pm),
                   labels = "depth", cex = 0.7, pos = 2, offset = 1.6)
    # the two ends of the measure, with their values
    graphics::text(grDevices::trans3d(right, c(front, back), 0, pm),
                   labels = sprintf("%s: %s",
                                    if (m %in% c(.ls_higher_is_stable,
                                                 .ls_higher_is_unstable))
                                      c("most stable", "least stable") else
                                      c("low", "high"),
                                    format(round(c(s$values[1],
                                                   s$values[length(s$values)]),
                                                 2))),
                   cex = 0.65, pos = 4)
  }, surfs, panels$group, panels$measure))
  .ls_colour_key(ramp, zlim, "Depth", \(z) -z)
  if (any(x$slices$depth > floor_depth, na.rm = TRUE)) {
    graphics::mtext(sprintf("Stays above %g steps drawn as %g (max_stay).",
                            max_stay, max_stay),
                    side = 1, outer = TRUE, line = 0.3, cex = 0.7)
  }
  invisible(x)
}


# ---- landscape_trend() ----

# Pooled k x k count matrix from per-sequence counts and sequence weights.
#' @noRd
.ls_pool <- function(counts, w, k) {
  matrix(colSums(counts * w), k, k, byrow = TRUE)
}

# Occupancy landscape of one pooled count matrix: cups at -log(pi) (pi the
# stationary distribution) and ridges at -log of the symmetrised flux
# (pi_i P_ij + pi_j P_ji) / 2 between neighbours in state order and between
# the last and the first state. All NA when the chain has no unique
# stationary distribution; a transient state's cup is Inf (pi = 0) and a
# ridge never crossed is NA.
#' @noRd
.ls_n_ridges <- function(k) if (k == 2L) 1L else k

.ls_occupancy <- function(n) {
  k <- nrow(n)
  out_n <- rowSums(n)
  n_out <- k + .ls_n_ridges(k)
  if (any(out_n == 0)) return(rep(NA_real_, n_out))
  P <- n / out_n
  pi <- .ls_stationary(P)
  if (is.null(pi)) return(rep(NA_real_, n_out))
  nxt <- c(seq_len(k)[-1L], 1L)
  sym <- (pi * P[cbind(seq_len(k), nxt)] + pi[nxt] * P[cbind(nxt, seq_len(k))]) / 2
  # with two states the last-first ridge is the one pair already counted
  sym <- sym[seq_len(.ls_n_ridges(k))]
  c(-log(pi), ifelse(sym > 0, -log(sym), NA_real_))
}

# Smooth join through a sequence of extrema (cups and ridges): a cosine ease,
# monotone and flat at each extremum. Only the extrema carry data.
#' @noRd
.ls_profile <- function(ext_x, ext_u, n = 8L) {
  s <- seq(0, 1, length.out = n)
  out <- do.call(rbind, lapply(seq_len(length(ext_x) - 1L), \(i) data.frame(
    x = ext_x[i] + s * (ext_x[i + 1L] - ext_x[i]),
    u = ext_u[i] + (ext_u[i + 1L] - ext_u[i]) * (1 - cos(pi * s)) / 2)))
  out[!duplicated(out$x), ]
}

# The window of time steps along "phase". A whole number is used as given;
# a share of the sequence length is rounded half up (R's round() goes to the
# even number) and kept within `limits` and below the length, so that at
# least two windows remain (one, when the sequences have two positions).
# The share travels as an attribute for print().
#' @noRd
.ls_resolve_window <- function(window, limits, n_pos) {
  if (window >= 1) return(structure(as.integer(window), share = NA_real_))
  w <- min(max(floor(window * n_pos + 0.5), limits[1L]), limits[2L], n_pos - 1)
  structure(as.integer(max(w, 2)), share = window)
}

#' @noRd
.ls_trend_slices <- function(states_mat, covariate, states, along, window, k,
                             n_grid, sequence_weights = NULL) {
  kk <- length(states)
  if (identical(along, "phase")) {
    n_pos <- ncol(states_mat)
    if (window > n_pos) {
      .ls_bad(sprintf("`window` (%d) is longer than the sequences (%d).",
                      window, n_pos))
    }
    starts <- seq_len(n_pos - window + 1L)
    counts <- lapply(starts, \(t) .ls_counts(
      states_mat[, t:(t + window - 1L), drop = FALSE], states,
      sequence_weights))
    return(list(
      value = starts + (window - 1) / 2,
      label = sprintf("%d-%d", starts, starts + window - 1L),
      pooled_of = function(idx) lapply(counts, \(cn)
        .ls_pool(cn[idx, , drop = FALSE], 1, kk)),
      n_used = nrow(states_mat)))
  }
  keep <- which(!is.na(covariate) & rowSums(!is.na(states_mat)) >= 2L)
  if (length(keep) < 5L) {
    .ls_bad("Fewer than 5 sequences with the covariate and two or more observed states.",
            class = "nestimate_landscape_unestimable")
  }
  m <- covariate[keep]
  counts <- .ls_counts(states_mat[keep, , drop = FALSE], states,
                        sequence_weights[keep])
  if (diff(range(m)) == 0) {
    .ls_bad(sprintf("`%s` is the same for every sequence, so there is no axis to trace.",
                    along))
  }
  endpoints <- stats::quantile(m, c(0.05, 0.95), names = FALSE)
  if (diff(endpoints) == 0) endpoints <- range(m)
  grid <- seq(endpoints[1L], endpoints[2L], length.out = n_grid)
  floor_h <- diff(range(m)) / 50
  weights_at <- function(mm, y) {
    .ls_kernel_weights(abs(mm - y), min(k, length(mm)), floor_h)
  }
  list(
    value = grid, label = format(round(grid, 2)),
    pooled_of = function(idx) lapply(grid, \(y)
      .ls_pool(counts[idx, , drop = FALSE], weights_at(m[idx], y), kk)),
    n_used = length(keep))
}

# The sequences of one network for landscape_trend(periods = ), each within
# one period, with the `period` and the `actor` of each. A network split by
# the column (`session =`) has such sequences already. In any other, the
# metadata holds one aggregated value per sequence (the most frequent day, the
# mean day number), so its sequences are split by the value at every event.
#' @noRd
.ls_period_sequences <- function(part, seqs, periods, build_args) {
  net <- if (inherits(part, "netobject")) part
  args <- net$build_args
  if (is.null(args$actor)) args <- build_args
  if (is.null(args$actor) || !all(args$actor %in% names(seqs$units))) {
    .ls_bad(sprintf(
      "`periods = \"%s\"` needs a network built from an event log with `actor =`.",
      periods))
  }
  if (periods %in% args$session && periods %in% names(seqs$units)) {
    seqs$period <- seqs$units[[periods]]
  } else {
    events <- net$event_metadata
    if (!periods %in% setdiff(names(events), c(".row", ".position"))) {
      .ls_bad(sprintf(paste(
        "The network does not hold `%s` for every record (found: %s). Build it",
        "again from data with that column, or with `session = \"%s\"`."),
        periods, paste(setdiff(names(events), c(".row", ".position")),
                       collapse = ", "), periods))
    }
    if (nrow(seqs$states) != nrow(net$data)) {
      .ls_bad("`periods` cannot split concatenated sequences (`params$concat`).")
    }
    if (anyNA(events[[periods]])) {
      .ls_bad(sprintf("`%s` has missing values.", periods))
    }
    parts <- .split_by_period(seqs$states, events, periods,
                              begin = !is.null(.param_get(net$params, "begin_state")))
    seqs$states <- parts$states
    seqs$units <- seqs$units[parts$row, , drop = FALSE]
    seqs$sequence_weights <- seqs$sequence_weights[parts$row]
    seqs$period <- parts$period
  }
  if (anyNA(seqs$period)) .ls_bad(sprintf("`%s` has missing values.", periods))
  seqs$actor <- do.call(paste, c(unname(as.list(seqs$units[args$actor])),
                                 sep = "\r"))
  seqs
}

# The periods of all networks in order, with their place on the axis: the
# value itself for numbers and dates, otherwise 1, 2, ... in level order.
#' @noRd
.ls_period_axis <- function(period) {
  observed <- unique(as.character(period))
  if (is.numeric(period) || inherits(period, "Date")) {
    v <- sort(unique(period))
    return(data.frame(label = as.character(v), value = as.numeric(v)))
  }
  labels <- if (is.factor(period)) intersect(levels(period), observed) else
    .sort_labels(period)
  data.frame(label = labels, value = as.numeric(seq_along(labels)))
}

# One slice per period that occurs in the network. The resampling units are
# the actors, who bring all their periods along: the same people act in every
# period, so the sequences are not independent.
#' @noRd
.ls_period_slices <- function(seqs, axis, states) {
  kk <- length(states)
  counts <- .ls_counts(seqs$states, states, seqs$sequence_weights)
  actors <- unique(seqs$actor)
  who  <- factor(seqs$actor, levels = actors)
  axis <- axis[axis$label %in% as.character(seqs$period), ]
  by_actor <- lapply(axis$label, \(p) {
    out  <- matrix(0, length(actors), kk * kk)
    rows <- which(as.character(seqs$period) == p)
    sums <- rowsum(counts[rows, , drop = FALSE], as.integer(who)[rows])
    out[as.integer(rownames(sums)), ] <- sums
    out
  })
  list(value = axis$value, label = axis$label,
       pooled_of = function(idx) lapply(by_actor, \(m)
         .ls_pool(m[idx, , drop = FALSE], 1, kk)),
       n_used = length(actors))
}

#' Trace a stability landscape along time, periods or a covariate
#'
#' @description
#' `landscape_trend()` traces the landscape of [stability_landscape()] along
#' a second axis and returns the height of every state, with a bootstrap
#' interval, at each point of that axis. The axis is either time,
#' `along = "phase"`: the landscape is estimated from the transitions
#' inside a window of time steps that slides one step at a time, by default
#' 20% of the sequence length (`window = 0.2`); or
#' a numeric per-sequence covariate such as a grade, `along = "grade"`: at
#' each value of the covariate it comes from the `k` nearest sequences,
#' weighted by a tricube kernel (Cleveland 1979). `periods = "day"` uses the
#' periods in the data instead: one landscape per day (week, session, ...),
#' from the transitions inside it. Intervals come from
#' resampling whole sequences (whole actors with `periods`), and the same
#' resamples serve every window, slice or period. A grouped network gives one
#' trend per group.
#'
#' Two heights are available. `depth = "stay"` (default) is the depth of
#' [stability_landscape()], the log of each state's expected stay,
#' \eqn{-\log(1 - P_{ii})}; a window as long as the sequences gives that
#' function's values. `depth = "occupancy"` is the quasi-potential
#' \eqn{-\log \pi_i} of the stationary distribution, with ridges at
#' \eqn{-\log} of the symmetrised probability flux
#' \eqn{(\pi_i P_{ij} + \pi_j P_{ji}) / 2} between neighbouring states
#' (Wang et al. 2008): a low cup is a state the process spends much of its
#' time in, a high ridge a switch it rarely makes.
#'
#' Consecutive windows share all but one step and neighbouring slices most
#' of their sequences, so neighbouring points are not independent. Along a
#' covariate, each point describes the sequences with values near it; the
#' trend is an association with the covariate, not its effect.
#'
#' @details
#' Network input replays the network's per-sequence weighting, concatenation
#' and boundary markers, and the concatenated sequences are the resampling
#' units. With a covariate, its value must be constant within each
#' concatenated unit. Scaled, thresholded or otherwise modified networks
#' whose weights do not match their stored sequences are refused; pass the
#' original sequences to estimate a new landscape. In a network built with
#' `params = list(weighted = TRUE)`, the transitions of a phase window keep
#' the weight of their whole sequence.
#'
#' With `depth = "stay"`, a window or slice in which a state is never left
#' gives an infinite depth, and one in which it does not occur gives `NA`.
#' With `depth = "occupancy"`, ridges join the states next to each other in
#' `states` order and the last state to the first (one ridge with two
#' states); a window whose chain has no unique stationary distribution
#' (more than one closed class of states) is `NA` throughout, a state
#' outside the closed class (transient) has an infinite potential, and a
#' ridge never crossed is `NA`. Such points are kept
#' in `summary()`, left out of the lines and the surface, and counted in a
#' note under the plot. Interval bands are clipped at the panel edge, which is set
#' by the estimates.
#'
#' Along a covariate, sequences without its value or with fewer than two
#' observed positions are left out, and the kernel's half-width is the distance
#' to the `k`-th nearest sequence, but at least 1/50 of the covariate's
#' range; when the `k` nearest all lie at that distance (a covariate with
#' few distinct values), they weigh equally.
#'
#' @param x The network or sequences: a transition network from
#'   [build_network()] with method `"relative"` or `"frequency"` (or a bare
#'   `cograph_network` of one), a grouped one (`netobject_group`), a `tna`
#'   model or a `group_tna` (one landscape per group), or a wide sequence data frame. A covariate is read from the
#'   network's metadata, which [build_network()] fills with the numeric
#'   columns of a wide data frame, or from a data frame's columns beside the
#'   positions. A network must count one-step transitions (a
#'   window wider than one position raises an error) and carry its sequences; a network of another
#'   method (for example `"glasso"`) raises an error of class
#'   `nestimate_not_markov`. For the `print()` and `plot()` methods: a
#'   `net_landscape_trend` object.
#' @param object For the `summary()` method: a `net_landscape_trend` object.
#' @param table For the `summary()` method: `"heights"` (default), the
#'   heights described under Value; `"flows"`, the net movements between
#'   states; `"circulation"`, the net flux of the stationary chain.
#' @param along The axis: `"phase"` (default), or the name of a numeric
#'   per-sequence covariate. A name that is not a numeric covariate of the
#'   sequences, a covariate that is the same for every sequence, or one that
#'   varies within a concatenated sequence raises an error of class
#'   `nestimate_bad_input`.
#' @param periods The column that holds the periods (days, weeks, semesters),
#'   for a network built from an event log with `actor`. The column need not
#'   be in `session`: each sequence is split by the period of every event,
#'   and a transition from one period to the next is in neither. A column
#'   the network does not hold raises an error of class
#'   `nestimate_bad_input`. Each period
#'   in the data is one point and one tick, labelled as in the data: numbers
#'   and dates at their own place on the axis, factors in level order, labels
#'   such as `"day 1"`, `"day 10"` by their number, other text sorted. An
#'   actor's sequences in several periods are resampled together. It replaces
#'   `along`; giving both raises an error. Default `NULL`.
#' @param depth The height: `"stay"` (default) or `"occupancy"`, as described
#'   above.
#' @param states Every state, each named once, in drawing order; with
#'   `depth = "occupancy"` it also sets which states share a ridge. Default
#'   `NULL`, the alphabetical order. A vector that leaves out, adds or
#'   repeats a state raises an error of class `nestimate_bad_input`.
#' @param window With `along = "phase"`: the time steps per window. A number
#'   between 0 and 1 is a share of the sequence length (of the shortest
#'   group's, for a grouped network, so that every group has the same
#'   windows), rounded half up and kept within `window_limits` and below the
#'   length, so that at least two windows remain. A whole number of at least
#'   2 is the number of time steps itself, used as given. Default `0.2`: 3
#'   steps for 15, 10 for 50. A window longer than the sequences raises an
#'   error of class `nestimate_bad_input`. Not used with a covariate, but
#'   still checked.
#' @param window_limits With a share `window`: the smallest and the largest
#'   window, in time steps. Default `c(3, Inf)`: at least two transitions per
#'   sequence in each window, and no upper limit beyond the length minus 1.
#'   The smallest must be a whole number of at least 2. Not used with a
#'   whole-number `window`.
#' @param k With a covariate: the number of nearest sequences each slice is
#'   weighted over, at least 5. Default `30`, capped at the number of usable
#'   sequences. Not used with `along = "phase"`, but still checked.
#' @param n_grid With a covariate: the number of slices, at least 2, between
#'   its 5th and 95th percentile, with the full range used if these coincide.
#'   Default `20`. Not used with `along = "phase"`, but still checked.
#' @param iter The number of bootstrap resamples of sequences, a non-negative
#'   whole number. Default `500`; `0` leaves the intervals `NA`.
#' @param ci_level The interval level, a number between 0 and 1. Default
#'   `0.95`.
#' @param cols For a wide data frame: the columns holding the positions.
#'   Needed when they are not a numbered run (`T1`, `T2`, ...) or one of them
#'   is called `action`; such a frame without `cols` raises an error of class
#'   `nestimate_bad_input`. Default `NULL`.
#' @param seed A seed for the resampling. It applies to this call only: the
#'   session's random state is restored afterwards. Default `NULL`.
#' @param type For the `plot()` method: `"lines"` (default) draws one line
#'   per state with its interval band, the states told apart by colour,
#'   line type and a label at the right (a point with no estimable neighbour
#'   is a dot);
#'   `"surface"` draws a 3D [graphics::persp()] landscape with the states
#'   across and the second axis in depth, one panel per network on a shared
#'   height scale, ridges included with `depth = "occupancy"`.
#'   Four views add the net movements between states (the `"flows"` table
#'   of `summary()`), as straight arrows that are thick where they start and
#'   thin at the tip, blue towards the last state of `states`, red towards
#'   the first. An arrow's width at its start is the size of the net
#'   movement, as a share of the transitions. `"timeline"` draws one row of blocks per state (the first
#'   state at the bottom), a block per window or slice as thick as the
#'   state's height, with the first and last value in a cap at each end;
#'   `"rings"` draws the same on concentric rings, the first state inside,
#'   clockwise from the top; `"wheel"` is a circular index plot, each wedge a
#'   stack of touching blocks in which a block takes its state's share of
#'   the wedge, with end caps beside the gap; `"circulation"` (an
#'   occupancy trend only) draws the occupancy surface in grey with each
#'   cup's floor traced over the second axis and the net circulation (the
#'   `"circulation"` table) as arrows over the ridges between neighbouring
#'   states. The block size is the cup depth for `depth = "stay"` and the
#'   stationary share of time, \eqn{\pi = e^{-\mathrm{potential}}}, for
#'   `depth = "occupancy"`. With more than 20 windows along time, the
#'   timeline, rings and wheel draw at most 12 evenly spaced ones, windows
#'   that do not overlap when that leaves at least 6, and a note under the
#'   figure says so.
#' @param theta,phi For `plot(type = "surface")` and
#'   `plot(type = "circulation")`: the viewing angles. Defaults `10`
#'   (`-35` for `"circulation"`) and `30`.
#' @param arrows For the flow views (`"timeline"`, `"rings"`, `"wheel"`,
#'   `"circulation"`): `"supported"` (default) draws the movements whose
#'   interval excludes 0, none when `iter = 0`; `"all"` draws every
#'   movement; `"none"` draws none.
#' @param min_share For the `plot()` method with `along = "phase"`: windows at
#'   the start or the end with fewer transitions than this share of the
#'   fullest window's (within each network) are not drawn, and the figure
#'   says how many. When sequences differ in length, the last windows rest on
#'   the few longest ones. Default `0.1`; `0` draws every window. `summary()`
#'   always returns them all. A value outside \[0, 1) raises an error of class
#'   `nestimate_bad_input`.
#' @param digits For the `print()` method: decimal places. Default `2`.
#' @param ... Ignored.
#'
#' @return A `net_landscape_trend` object. `print()` shows each state's
#'   height at the first and the last window or slice and its range, and
#'   counts the points that could not be estimated; `summary()` returns the
#'   table below, or with `table =` the flows or circulation table;
#'   `plot()` returns a `ggplot` with `type = "lines"`, `"timeline"`,
#'   `"rings"` and `"wheel"`, and with `type = "surface"` or
#'   `"circulation"` draws the landscape and returns its input invisibly.
#'   `print()` returns its input invisibly.
#'
#'   `summary()` returns a data frame with one row per network, position and
#'   feature: `group`, `along` (with `periods`, its column), `value` (window
#'   centre, covariate value, or the period's place on the axis),
#'   `label` (window steps, value or period), `feature` (`"well"`, or `"ridge"` with
#'   `depth = "occupancy"`), `state` (a state, or two for a ridge), the height
#'   (`depth` for `"stay"`, `potential` for `"occupancy"`), `ci_lower`,
#'   `ci_upper`, `n_from` (transitions out of the state in the window, or
#'   their weighted sum in the slice; wells only) and `dwell` (`"stay"`
#'   only).
#'
#'   The object's fields:
#'   \describe{
#'     \item{table}{The table `summary()` returns.}
#'     \item{states, groups}{The states in drawing order and the network
#'       names (`"network"` for a single one).}
#'     \item{along, periods, depth, window, k, iter, ci_level}{The settings
#'       used (`periods` is `NULL` without periods, and `along` its column with);
#'       `window` is the number of time steps the windows had.}
#'     \item{window_share, n_positions}{The share `window` was given as
#'       (`NA` for a whole number) and the sequence length it was taken of.}
#'     \item{flows}{One row per network, position and pair of states, `from`
#'       before `to` in `states`: `group`, `along`, `value`, `label`, `from`,
#'       `to`, `net` (the share of the position's transitions that is net
#'       movement from `from` to `to`, \eqn{(n_{ij} - n_{ji}) / N}; negative
#'       when the movement runs the other way), `ci_lower`, `ci_upper` and
#'       `excludes_zero` (`NA` when there is no interval, as with `iter = 0`)
#'       and `resamples` (the resamples the interval rests on).
#'       `summary(x, table = "flows")` returns it.}
#'     \item{circulation}{The same columns for the net probability flux of
#'       the stationary chain, \eqn{\pi_i P_{ij} - \pi_j P_{ji}} (Wang et
#'       al. 2008), between neighbouring states in `states` order and the
#'       last and the first: equal on every pair with three states, `NA` when
#'       the chain has no unique stationary distribution or a state is
#'       never left; `resamples` counts the resamples with a value, so an
#'       interval resting on few of them shows. `summary(x, table =
#'       "circulation")` returns it.}
#'   }
#'
#' @section Errors:
#' `nestimate_latency_resampling` for a latency network (or a group holding
#' one); `nestimate_single_sequence` along `"phase"` for a network or data
#' resting on one sequence, and with `periods` for one resting on one actor,
#' when `iter > 0`;
#' `nestimate_not_markov` for a network that is not a transition network;
#' `nestimate_bad_input` for an unknown, non-numeric or constant covariate,
#' a covariate that varies within a concatenated sequence, bad `states`, a
#' `window` longer than the sequences, input without sequences, or a network
#' whose weights cannot be rebuilt from its sequences (a scaled or
#' thresholded one included); `nestimate_landscape_unestimable` for fewer
#' than five usable sequences along a covariate.
#'
#' @examples
#' net <- build_network(trajectories, method = "relative")
#' trend <- landscape_trend(net, along = "phase",
#'   states = c("Disengaged", "Average", "Active"), iter = 20, seed = 1)
#' trend
#' \donttest{
#' plot(trend)
#' occupancy <- landscape_trend(net, depth = "occupancy",
#'   states = c("Disengaged", "Average", "Active"), iter = 20, seed = 1)
#' plot(occupancy, type = "surface")
#' summary(trend, table = "flows")
#' plot(trend, type = "timeline")
#'
#' # One landscape per day, resampling students.
#' daily <- build_network(daily_actions, method = "relative",
#'   actor = "student", action = "action", session = "day")
#' plot(landscape_trend(daily, periods = "day", iter = 20, seed = 1))
#' }
#'
#' @seealso \code{\link{stability_landscape}}, \code{\link{landscape_surface}}
#'
#' @references
#' Cleveland, W. S. (1979). Robust locally weighted regression and smoothing
#' scatterplots. \emph{Journal of the American Statistical Association}, 74,
#' 829--836.
#'
#' Kramers, H. A. (1940). Brownian motion in a field of force and the
#' diffusion model of chemical reactions. \emph{Physica}, 7, 284--304.
#'
#' Wang, J., Xu, L., & Wang, E. (2008). Potential landscape and flux
#' framework of nonequilibrium networks. \emph{PNAS}, 105, 12271--12276.
#'
#' @export
landscape_trend <- function(x, along = "phase",
                            depth = c("stay", "occupancy"), states = NULL,
                            window = 0.2, window_limits = c(3, Inf), k = 30L,
                            n_grid = 20L, iter = 500L, ci_level = 0.95,
                            seed = NULL, cols = NULL, periods = NULL) {
  depth <- match.arg(depth)
  if (!is.null(periods) && !missing(along)) {
    .ls_bad("Give `periods` or `along`, not both.")
  }
  .assert(
    "`periods` must be a single column name" = is.null(periods) ||
      (is.character(periods) && length(periods) == 1L && !is.na(periods)),
    "`along` must be a single string" =
      is.character(along) && length(along) == 1L,
    "`window` must be a share between 0 and 1 or a whole number >= 2" =
      length(window) == 1L && is.numeric(window) && is.finite(window) &&
      ((window > 0 && window < 1) || (window >= 2 && window %% 1 == 0)),
    "`window_limits` must be two numbers: a whole number >= 2, then one at least as large" =
      length(window_limits) == 2L && is.numeric(window_limits) &&
      !anyNA(window_limits) && is.finite(window_limits[1L]) &&
      window_limits[1L] >= 2 && window_limits[1L] %% 1 == 0 &&
      window_limits[2L] >= window_limits[1L],
    "`k` must be a single integer >= 5" =
      length(k) == 1L && is.numeric(k) && k >= 5,
    "`n_grid` must be a single integer >= 2" =
      length(n_grid) == 1L && is.numeric(n_grid) && n_grid >= 2,
    "`iter` must be a single non-negative integer" =
      length(iter) == 1L && is.numeric(iter) && is.finite(iter) && iter >= 0,
    "`ci_level` must be a single number in (0, 1)" =
      length(ci_level) == 1L && is.numeric(ci_level) && ci_level > 0 &&
      ci_level < 1
  )
  # latency networks are never resampled; checked before .ls_sequences(),
  # which would call one not a chain
  .stop_latency_resampling(list(x), "landscape_trend()")
  parts <- .ls_parts(x, "landscape_trend()")
  seqs <- lapply(parts, .ls_sequences, cols = cols)
  alphabet <- sort(unique(unlist(lapply(seqs, \(s) s$alphabet))))
  if (length(alphabet) < 2L) .ls_bad("A landscape needs at least two states.")
  states <- .ls_states(states, alphabet)
  if (!is.null(periods)) {
    along <- periods
    shared_args <- attr(x, "clustering")$build_args
    seqs <- Map(.ls_period_sequences, parts, seqs, periods, list(shared_args))
    axis <- .ls_period_axis(do.call(c, unname(lapply(seqs, `[[`, "period"))))
    one_actor <- vapply(seqs, \(u) length(unique(u$actor)) == 1L, logical(1))
    if (iter > 0 && any(one_actor)) {
      .ls_bad(paste("With `periods` the actors are resampled, and this network",
                    "has one. Pass `iter = 0` for the estimates alone."),
              class = c("nestimate_single_sequence", "nestimate_bad_input"))
    }
  }
  covariates <- lapply(seqs, \(s) {
    if (!is.null(periods) || identical(along, "phase")) return(NULL)
    if (along %in% s$ambiguous_covariates) {
      .ls_bad(sprintf("`%s` must be constant within each concatenated sequence.",
                      along))
    }
    v <- s$units[[along]]
    if (is.null(v) || !is.numeric(v)) {
      .ls_bad(sprintf(paste(
        "`along` must be \"phase\" or a numeric covariate of the sequences;",
        "found: %s."), paste(c(names(s$units), "phase"), collapse = ", ")))
    }
    v
  })
  # along a covariate a slice needs five sequences, which refuses one already
  if (is.null(periods) && identical(along, "phase")) {
    .ls_refuse_single(seqs, iter)
  }
  if (!is.null(seed)) .local_seed(seed)
  n_positions <- min(vapply(seqs, \(s) ncol(s$states), integer(1)))
  window <- .ls_resolve_window(window, window_limits, n_positions)
  kk <- length(states)
  nxt <- c(seq_len(kk)[-1L], 1L)
  metric <- if (depth == "stay") .ls_depth else .ls_occupancy
  n_metric <- if (depth == "stay") kk else kk + .ls_n_ridges(kk)
  tabs <- Map(\(s, cv, g) {
    sl <- if (!is.null(periods)) .ls_period_slices(s, axis, states) else
      .ls_trend_slices(s$states, cv, states, along, as.integer(window),
                           as.integer(k), as.integer(n_grid),
                           s$sequence_weights)
    pooled <- sl$pooled_of(seq_len(sl$n_used))
    est <- vapply(pooled, metric, numeric(n_metric))
    # the pooled counts of every resample serve the heights, the net
    # movements and the circulation alike
    boot_pooled <- lapply(seq_len(iter), \(b)
      sl$pooled_of(sample.int(sl$n_used, replace = TRUE)))
    boot <- lapply(boot_pooled, \(pl) vapply(pl, metric, numeric(n_metric)))
    n_pos <- length(sl$value)
    ci <- vapply(seq_len(n_metric * n_pos), \(cell) .ls_interval(
      vapply(boot, \(bm) bm[cell], numeric(1)), ci_level), numeric(2))
    extra <- lapply(list(flows = .ls_net_flows, circulation = .ls_circulation),
                    \(fn) .ls_pair_table(fn, pooled, boot_pooled, states,
                                          ci_level, g, along, sl))
    n_from <- vapply(pooled, rowSums, numeric(kk))
    out <- data.frame(
      group = g, along = along,
      value = rep(sl$value, each = n_metric),
      label = rep(sl$label, each = n_metric),
      feature = rep(c(rep("well", kk), rep("ridge", n_metric - kk)),
                    times = n_pos),
      state = rep(c(states, if (n_metric > kk)
        paste(states, states[nxt], sep = " | ")[seq_len(n_metric - kk)]),
        times = n_pos),
      height = as.vector(est), ci_lower = ci[1, ], ci_upper = ci[2, ],
      n_from = as.vector(rbind(n_from, matrix(NA_real_, n_metric - kk,
                                              n_pos))))
    if (depth == "stay") {
      out$dwell <- exp(out$height)
      names(out)[names(out) == "height"] <- "depth"
    } else {
      names(out)[names(out) == "height"] <- "potential"
    }
    c(list(table = out), extra)
  }, seqs, covariates, names(parts))
  stack <- \(what) do.call(rbind, c(lapply(tabs, `[[`, what), make.row.names = FALSE))
  structure(list(table = stack("table"), flows = stack("flows"),
                 circulation = stack("circulation"),
                 states = states, along = along, periods = periods,
                 depth = depth,
                 window = as.integer(window), window_share = attr(window, "share"),
                 n_positions = n_positions, k = as.integer(k),
                 iter = as.integer(iter), ci_level = ci_level,
                 groups = names(parts)),
            class = "net_landscape_trend") |>
    .carry_state_colors(x)
}

# Net movement between every pair of states, i before j in `states`: the
# share of the pooled transitions that is net movement from i to j,
# (n_ij - n_ji) / N. Antisymmetric, so one row per pair carries it.
#' @noRd
.ls_net_flows <- function(n) {
  k <- nrow(n)
  pairs <- which(upper.tri(diag(k)), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1L], pairs[, 2L]), , drop = FALSE]
  total <- sum(n)
  value <- if (total > 0) (n[pairs] - n[pairs[, 2:1, drop = FALSE]]) / total else
    rep(NA_real_, nrow(pairs))
  list(from = pairs[, 1L], to = pairs[, 2L], value = value)
}

# Net probability flux of the stationary chain, pi_i P_ij - pi_j P_ji
# (Wang, Xu & Wang 2008), between neighbouring states in `states` order and
# the last and the first: the pairs whose ridges the occupancy landscape
# draws. With three states it is the same on every pair (the circulation).
# NA when a state is never left or the chain has no unique stationary
# distribution.
#' @noRd
.ls_circulation <- function(n) {
  k <- nrow(n)
  nxt <- c(seq_len(k)[-1L], 1L)
  m <- .ls_n_ridges(k)
  from <- seq_len(k)[seq_len(m)]
  to <- nxt[seq_len(m)]
  out_n <- rowSums(n)
  pi <- if (all(out_n > 0)) .ls_stationary(n / out_n) else NULL
  value <- if (is.null(pi)) rep(NA_real_, m) else {
    P <- n / out_n
    pi[from] * P[cbind(from, to)] - pi[to] * P[cbind(to, from)]
  }
  # a balanced pair gives a flux of 0 only up to rounding (1e-17), which would
  # put a whole interval on one side of 0
  value[abs(value) < sqrt(.Machine$double.eps)] <- 0
  list(from = from, to = to, value = value)
}

# One table of a pair statistic over the windows or slices of one network:
# the estimate from the pooled counts and its percentile interval over the
# resamples.
#' @noRd
.ls_pair_table <- function(fn, pooled, boot_pooled, states, ci_level, g, along, sl) {
  first <- fn(pooled[[1L]])
  n_pair <- length(first$from)
  est <- vapply(pooled, \(n) fn(n)$value, numeric(n_pair))
  boot <- lapply(boot_pooled, \(pl) vapply(pl, \(n) fn(n)$value, numeric(n_pair)))
  n_pos <- length(sl$value)
  # the interval and the number of resamples it rests on (a resample whose
  # chain has no stationary distribution gives no circulation)
  ci <- vapply(seq_len(n_pair * n_pos), \(cell) {
    draws <- vapply(boot, \(bm) bm[cell], numeric(1))
    c(.ls_interval(draws, ci_level), sum(!is.na(draws)))
  }, numeric(3))
  value <- as.vector(est)
  data.frame(group = g, along = along,
             value = rep(sl$value, each = n_pair),
             label = rep(sl$label, each = n_pair),
             from = rep(states[first$from], times = n_pos),
             to = rep(states[first$to], times = n_pos),
             net = value, ci_lower = ci[1, ], ci_upper = ci[2, ],
             excludes_zero = (ci[1, ] > 0 | ci[2, ] < 0) & is.finite(value),
             resamples = as.integer(ci[3, ]))
}

# Whether a trend runs over sliding windows of time steps; a period column
# may itself be called "phase".
#' @noRd
.ls_is_phase <- function(x) is.null(x$periods) && identical(x$along, "phase")

#' @noRd
.ls_height_col <- function(x) if (x$depth == "stay") "depth" else "potential"

#' @rdname landscape_trend
#' @export
summary.net_landscape_trend <- function(object,
                                        table = c("heights", "flows", "circulation"),
                                        ...) {
  table <- match.arg(table)
  switch(table, heights = object$table,
         flows = object$flows %||% .ls_bad("This object predates the flows table; refit it."),
         circulation = object$circulation %||%
           .ls_bad("This object predates the circulation table; refit it."))
}

#' @rdname landscape_trend
#' @export
print.net_landscape_trend <- function(x, digits = 2, ...) {
  axis <- if (.ls_is_phase(x)) {
    share <- x$window_share %||% NA_real_
    if (is.na(share)) sprintf("time (%d-step windows)", x$window) else
      sprintf("time (%d-step windows, %s%% of %d steps)", x$window,
              format(100 * share), x$n_positions)
  } else if (!is.null(x$periods)) {
    sprintf("%s (%d periods)", x$along, length(unique(x$table$label)))
  } else
    sprintf("%s (%d nearest sequences per slice)", x$along, x$k)
  cat(sprintf("Stability landscape along %s: %d states, %d network%s, %d resamples\n\n",
              axis, length(x$states), length(x$groups),
              if (length(x$groups) == 1L) "" else "s", x$iter))
  hc <- .ls_height_col(x)
  tab <- x$table[x$table$feature == "well", ]
  ends <- do.call(rbind, lapply(split(tab, list(tab$group, tab$state),
                                      drop = TRUE), \(r) {
    r <- r[order(r$value), ]
    h <- r[[hc]]
    fin <- h[is.finite(h)]
    data.frame(group = r$group[1], state = r$state[1],
               first = r$label[1], at_first = h[1],
               last = r$label[nrow(r)], at_last = h[nrow(r)],
               min = if (length(fin)) min(fin) else NA_real_,
               max = if (length(fin)) max(fin) else NA_real_)
  }))
  ends <- ends[order(match(ends$group, x$groups),
                     match(ends$state, x$states)), ]
  num <- vapply(ends, is.numeric, logical(1))
  ends[num] <- lapply(ends[num], round, digits = digits)
  if (length(x$groups) == 1L) ends$group <- NULL
  cat(if (x$depth == "stay")
    "Cup depth (log of the expected stay; higher = more stable) at the two ends and its range:\n" else
    "Cup potential (-log pi; lower = more time in the state) at the two ends and its range:\n")
  print(ends, row.names = FALSE)
  bad <- sum(!is.finite(x$table[[hc]]))
  if (bad > 0L) {
    cat(sprintf("\n%d value%s not estimable (state never left, absent, or no stationary distribution).\n",
                bad, if (bad == 1L) "" else "s"))
  }
  invisible(x)
}

#' @param state_colors For the `plot()` method: colours for the states, for
#'   this figure only. Named, `c(state = "#0072B2")`, it overrides the states
#'   it names; unnamed, it gives one colour per state in `states` order.
#'   Default `NULL`: the colours of the network the result came from (set
#'   with [set_state_colors()]), Okabe-Ito for the rest, as every figure of
#'   that network draws them.
#' @rdname landscape_trend
#' @export
plot.net_landscape_trend <- function(x, type = c("lines", "surface", "circulation",
                                                  "timeline", "rings", "wheel"),
                                     theta = NULL, phi = 30,
                                     arrows = c("supported", "all", "none"),
                                     state_colors = NULL, min_share = 0.1,
                                     ...) {
  type <- match.arg(type)
  arrows <- match.arg(arrows)
  .assert("`min_share` must be a single number from 0 up to, but not including, 1" =
            is.numeric(min_share) && length(min_share) == 1L &&
            !is.na(min_share) && min_share >= 0 && min_share < 1)
  # the base-graphics views return their input, not the cut copy they draw
  input <- x
  x <- .ls_drop_sparse(x, min_share)
  if (type == "surface") {
    .ls_trend_surface(x, theta %||% 10, phi)
    return(invisible(input))
  }
  if (type == "circulation") {
    .ls_plot_circulation(x, theta %||% -35, phi, arrows,
                         .figure_palette(x, x$states, state_colors))
    return(invisible(input))
  }
  if (type %in% c("timeline", "rings", "wheel")) {
    x <- .ls_thin_windows(x)
    pal <- .figure_palette(x, x$states, state_colors)
    return(switch(type,
      timeline = .ls_plot_timeline(x, arrows, pal),
      rings = .ls_plot_rings(x, arrows, pal),
      wheel = .ls_plot_wheel(x, arrows, pal)))
  }
  hc <- .ls_height_col(x)
  tab <- x$table[x$table$feature == "well", ]
  tab$h <- tab[[hc]]
  bad <- sum(!is.finite(tab$h))
  # A line does not bridge a point that is not estimable: each state's line
  # is split into runs, a new one after every such point.
  tab <- tab[order(tab$group, tab$state, tab$value), ]
  tab$run <- stats::ave(as.numeric(!is.finite(tab$h)), tab$group, tab$state,
                        FUN = cumsum)
  tab <- tab[is.finite(tab$h), ]
  tab$ci_upper[!is.finite(tab$ci_upper)] <- NA_real_
  tab$state <- factor(tab$state, levels = x$states)
  tab$group <- factor(tab$group, levels = x$groups)
  kk <- length(x$states)
  pal <- .figure_palette(x, x$states, state_colors)
  # the panel follows the estimates; bands wider than that are clipped
  lims <- range(tab$h)
  lims <- lims + c(-0.15, 0.15) * max(diff(lims), 0.5)
  if (x$depth == "stay") lims[1] <- max(lims[1], 0)
  last <- do.call(rbind, lapply(split(tab, list(tab$group, tab$state),
                                      drop = TRUE), \(r) r[which.max(r$value), ]))
  # one column of labels right of the longest line, moved apart where lines
  # end at the same height
  last$x_label <- max(tab$value)
  last$y_label <- stats::ave(last$h, last$group, FUN = \(h) .ls_spread(
    h, 0.05 * length(x$groups) * diff(lims), lims))
  # no ticks under the labels, where there are no data
  x_breaks <- pretty(tab$value)
  x_breaks <- x_breaks[x_breaks <= max(tab$value)]
  x_labels <- ggplot2::waiver()
  if (!is.null(x$periods)) {
    # a tick for every period in the data, thinned to about 15 labels
    ticks <- unique(x$table[c("value", "label")])
    ticks <- ticks[order(ticks$value), ]
    ticks <- ticks[seq(1L, nrow(ticks), by = ceiling(nrow(ticks) / 15)), ]
    x_breaks <- ticks$value
    x_labels <- ticks$label
  }
  label_share <- min(0.02 + 0.011 * max(nchar(x$states)), 0.4)
  xlab <- if (.ls_is_phase(x))
    sprintf("Time step (centre of a %d-step window)", x$window) else
    x$along
  y_scale <- if (x$depth == "stay") {
    ggplot2::scale_y_continuous(
      name = "Cup depth, log of the expected stay",
      sec.axis = ggplot2::sec_axis(~ exp(.), name = "Expected stay (steps)",
                                   breaks = c(1, 2, 5, 10, 20, 50)))
  } else {
    ggplot2::scale_y_continuous(
      name = "Cup potential, -log pi (lower = more time in the state)")
  }
  p <- ggplot2::ggplot(tab, ggplot2::aes(value, h, colour = state,
                                         fill = state, linetype = state)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_lower, ymax = ci_upper,
                                      group = interaction(state, run)),
                         alpha = 0.15, colour = NA, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(group = interaction(state, run)),
                       linewidth = 0.9) +
    ggplot2::geom_point(data = tab[.ls_alone(tab), ], size = 1.6,
                        show.legend = FALSE) +
    ggplot2::geom_text(data = last, ggplot2::aes(x_label, y_label,
                                                 label = paste0("  ", state)),
                       colour = .ls_text_colors(pal)[as.character(last$state)],
                       hjust = 0, size = 3.4, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_linetype_manual(
      values = rep_len(c("solid", "dashed", "dotdash", "longdash", "twodash"),
                       kk)) +
    ggplot2::scale_x_continuous(breaks = x_breaks, labels = x_labels, expand = ggplot2::expansion(
      mult = c(0.02, 1.02 * label_share / (1 - label_share)))) +
    y_scale +
    ggplot2::coord_cartesian(ylim = lims) +
    ggplot2::labs(x = xlab, colour = NULL, fill = NULL, linetype = NULL,
                  caption = .ls_caption(
                    if (bad > 0L) sprintf("%d point%s not estimable, not drawn.",
                                          bad, if (bad == 1L) "" else "s"),
                    .ls_sparse_text(x))) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   panel.grid.minor = ggplot2::element_blank())
  if (length(x$groups) > 1L) p <- p + ggplot2::facet_wrap(~ group, ncol = 1L)
  p
}

# Windows along time rest on the sequences still running, so a few long ones
# leave a tail of windows that hold almost no transitions. Every table of the
# trend is cut, network by network, to the stretch between the first and the
# last window with at least `min_share` of the transitions of that network's
# fullest window. Slices along a covariate are all `k` sequences wide and stay.
#' @noRd
.ls_drop_sparse <- function(x, min_share) {
  if (!.ls_is_phase(x) || min_share == 0) return(x)
  wells <- x$table[x$table$feature == "well", ]
  size <- stats::aggregate(n_from ~ value + group, data = wells, FUN = sum)
  full <- size[size$n_from >= min_share *
                 stats::ave(size$n_from, size$group, FUN = max), ]
  from <- tapply(full$value, full$group, min)
  to   <- tapply(full$value, full$group, max)
  cut_table <- function(tab) {
    if (is.null(tab)) return(NULL)
    tab[tab$value >= from[tab$group] & tab$value <= to[tab$group], ]
  }
  x$sparse <- nrow(size) - nrow(cut_table(size))
  x$min_share <- min_share
  x$table <- cut_table(x$table)
  x$flows <- cut_table(x$flows)
  x$circulation <- cut_table(x$circulation)
  x
}

# The block views give every position a block, an axis label and its arrows,
# which holds up to about 20. Windows along time slide by one step, so
# neighbours repeat each other: a longer trend keeps every `by`-th window, at
# most 12, and windows that do not overlap when that leaves at least 6.
#' @noRd
.ls_thin_windows <- function(x, most = 20L, keep = 12L, least = 6L) {
  if (!.ls_is_phase(x)) return(x)
  n <- max(.ls_positions(x$table$group, x$table$value))
  if (n <= most) return(x)
  by <- ceiling(n / keep)
  if (ceiling(n / x$window) >= least) by <- max(by, x$window)
  thin <- function(tab) {
    if (is.null(tab)) return(NULL)
    tab[(.ls_positions(tab$group, tab$value) - 1L) %% by == 0, ]
  }
  x$table <- thin(x$table)
  x$flows <- thin(x$flows)
  x$circulation <- thin(x$circulation)
  x$drawn_every <- by
  x
}

# A landscape figure explains itself on the help page; its caption only says
# what was not drawn, one note a line, and is NULL when nothing is missing.
#' @noRd
.ls_caption <- function(...) {
  notes <- c(...)
  if (length(notes)) paste(notes, collapse = "\n")
}

# The note for the windows .ls_drop_sparse() left out, or NULL.
#' @noRd
.ls_sparse_text <- function(x) {
  n <- x$sparse %||% 0L
  if (n == 0L) return(NULL)
  sprintf("%d window%s with under %s%% of the fullest window's transitions not drawn (min_share).",
          n, if (n == 1L) "" else "s", format(100 * x$min_share))
}

# Points with no neighbour in their run: no line shows them, so they are the
# only ones drawn as a dot.
#' @noRd
.ls_alone <- function(tab) {
  stats::ave(tab$value, tab$group, tab$state, tab$run, FUN = length) == 1
}

# Heights at least `gap` apart and inside `lims`, as close to `y` as possible:
# least squares under the spacing is an isotonic regression of y - rank * gap.
#' @noRd
.ls_spread <- function(y, gap, lims) {
  n <- length(y)
  if (n < 2L) return(y)
  gap <- min(gap, diff(lims) / (n - 1L))
  o <- order(y)
  shift <- (seq_len(n) - 1L) * gap
  base <- stats::isoreg(y[o] - shift)$yf
  out <- numeric(n)
  out[o] <- pmin(pmax(base, lims[1L]), lims[2L] - (n - 1L) * gap) + shift
  out
}

# The surface of one network as persp() takes it: the states across (x),
# the windows or slices in depth (y) and the height profile (z), cups and
# ridges joined by .ls_cup_profile() or .ls_profile().
#' @noRd
.ls_trend_grid <- function(x, g) {
  hc <- .ls_height_col(x)
  kk <- length(x$states)
  s <- x$table[x$table$group == g, ]
  values <- sort(unique(s$value))
  profs <- lapply(values, \(v) {
    r <- s[s$value == v, ]
    well <- r[[hc]][r$feature == "well"]
    if (x$depth == "stay") {
      d <- ifelse(is.finite(well), well, NA_real_)
      p <- .ls_cup_profile(d, n = 16L)
      p$u[is.na(d[pmin(floor(p$x + 0.5) + 1, kk)])] <- NA_real_
      return(p)
    }
    ridge <- rep_len(r[[hc]][r$feature == "ridge"], kk)
    .ls_profile(seq(-0.5, kk - 0.5, by = 0.5),
                c(ridge[kk], c(rbind(well, ridge))))
  })
  list(x = profs[[1]]$x, y = values,
       z = vapply(profs, \(p) p$u, numeric(nrow(profs[[1]]))))
}

# A persp() panel whose box is wider than deep: the states axis spans
# `width` times the second axis (persp(scale = TRUE) draws a cube, so five or
# more cups were squeezed side by side). It draws on rescaled coordinates and
# returns the projection for the original ones (S %*% pm, S the affine map in
# trans3d()'s row-vector convention), so every label placed with trans3d()
# stays where it was. At width 1 it equals persp()'s own scaling exactly.
#' @noRd
.ls_persp <- function(x, y, z, zlim, width, expand = 0.7, ...) {
  map <- \(lim, half) {
    span <- diff(lim)
    if (span == 0) span <- 1
    c(b = 2 * half / span, c = -half - 2 * half / span * lim[1L])
  }
  mx <- map(range(x), width)
  my <- map(range(y), 1)
  mz <- map(zlim, expand)
  pm <- graphics::persp(mx[["c"]] + mx[["b"]] * x, my[["c"]] + my[["b"]] * y,
                        mz[["c"]] + mz[["b"]] * z, scale = FALSE,
                        xlim = c(-width, width), ylim = c(-1, 1),
                        zlim = c(-expand, expand), ...)
  S <- diag(c(mx[["b"]], my[["b"]], mz[["b"]], 1))
  S[4L, 1:3] <- c(mx[["c"]], my[["c"]], mz[["c"]])
  S %*% pm
}

# The colour key of a surface figure, once in the right outer margin (the
# panels share one height scale). The bar runs as the heights do, low at the
# bottom; `label_of` turns a height into the value printed (stay surfaces
# draw -depth, the key prints depth).
#' @noRd
.ls_colour_key <- function(ramp, zlim, title, label_of = identity) {
  x <- graphics::grconvertX(c(0.93, 0.945), from = "ndc", to = "user")
  y <- graphics::grconvertY(c(0.3, 0.7), from = "ndc", to = "user")
  steps <- seq(y[1L], y[2L], length.out = length(ramp) + 1L)
  graphics::rect(x[1L], utils::head(steps, -1L), x[2L], steps[-1L],
                 col = ramp, border = NA, xpd = NA)
  graphics::rect(x[1L], y[1L], x[2L], y[2L], border = "grey40", lwd = 0.5,
                 xpd = NA)
  at <- pretty(zlim, 4L)
  at <- at[at >= zlim[1L] & at <= zlim[2L]]
  graphics::text(x[2L], y[1L] + (at - zlim[1L]) / diff(zlim) * diff(y),
                 labels = format(label_of(at), trim = TRUE), pos = 4,
                 cex = 0.7, xpd = NA)
  graphics::text(mean(x), y[2L], labels = title, pos = 3, offset = 0.8,
                 cex = 0.75, font = 3, xpd = NA)
}

# How much wider than deep the box of a surface is: a third of the number of
# states, within 1 and 2.5, so each cup keeps about the same width.
#' @noRd
.ls_box_width <- function(k) min(max(k / 3, 1), 2.5)

# The second axis and the height axis of a persp() panel. persp()'s own axes
# number the states 0, 1, 2 across their names and the periods 1, 2, 3. The
# second axis runs along the bottom edge that has nothing beside it: the left
# one when it recedes to the left, otherwise the right one. The height is at
# the leftmost corner.
#' @noRd
.ls_persp_axes <- function(x, s, zlim, pm, ylab, zlab) {
  at <- pretty(s$y, 4L)
  at <- at[at >= min(s$y) & at <= max(s$y)]
  labels <- format(at, trim = TRUE)
  if (!is.null(x$periods)) {
    at <- s$y[seq(1L, length(s$y), by = ceiling(length(s$y) / 8))]
    labels <- x$table$label[match(at, x$table$value)]
  }
  ends <- range(s$x)
  left_edge <- grDevices::trans3d(ends[1L], range(s$y), zlim[1L], pm)$x
  recedes_left <- left_edge[2L] < left_edge[1L]
  edge <- ends[if (recedes_left) 1L else 2L]
  side <- if (recedes_left) 2L else 4L
  tick <- grDevices::trans3d(edge, at, zlim[1L], pm)
  # seen almost end-on, the edge lies under the side wall of the surface: its
  # labels move out to the top of the box
  run <- grDevices::trans3d(edge, range(s$y), zlim[1L], pm)
  if (abs(diff(run$x)) < 0.5 * abs(diff(run$y))) {
    top_x <- grDevices::trans3d(edge, at, zlim[2L], pm)$x
    tick$x <- if (recedes_left) pmin(tick$x, top_x) else pmax(tick$x, top_x)
  }
  graphics::text(tick, labels = labels, cex = 0.75, pos = side, xpd = NA)
  # the axis title under its first label
  graphics::text(tick$x[1L], tick$y[1L] - 1.6 * graphics::strheight("M", cex = 0.85),
                 labels = ylab, cex = 0.85, font = 3, pos = side, xpd = NA)
  corners <- expand.grid(x = ends, y = range(s$y))
  left <- corners[which.min(grDevices::trans3d(corners$x, corners$y, zlim[1L], pm)$x), ]
  heights <- pretty(zlim, 4L)
  heights <- heights[heights >= zlim[1L] & heights <= zlim[2L]]
  graphics::text(grDevices::trans3d(left$x, left$y, heights, pm),
                 labels = format(heights, trim = TRUE), cex = 0.75, pos = 2, xpd = NA)
  top <- grDevices::trans3d(left$x, left$y, zlim[2L], pm)
  graphics::text(top, labels = zlab, cex = 0.85, pos = 3, offset = 0.8, xpd = NA)
  invisible(NULL)
}

# 3D landscape: states across (each once; with occupancy the last-first
# ridge is the outer wall at both ends), the second axis in depth.
#' @noRd
.ls_trend_surface <- function(x, theta, phi) {
  hc <- .ls_height_col(x)
  kk <- length(x$states)
  surfs <- lapply(x$groups, \(g) .ls_trend_grid(x, g))
  zlim <- range(unlist(lapply(surfs, \(s) s$z)), finite = TRUE)
  if (x$depth == "stay") zlim[2] <- max(zlim[2], 0)
  if (diff(zlim) == 0) zlim <- zlim + c(-0.5, 0.5)   # a flat surface
  ramp <- grDevices::colorRampPalette(c("#009E73", "#F0E442", "#E69F00"))(100L)
  old_par <- graphics::par(mfrow = c(1L, length(surfs)), mar = c(3, 3, 3, 3),
                           oma = c(0, 0, 0, 4))
  on.exit(graphics::par(old_par), add = TRUE)
  ylab <- if (.ls_is_phase(x)) "Time step" else
    x$along
  zlab <- if (x$depth == "stay") "-depth (log stay)" else "Potential"
  invisible(Map(\(s, g) {
    z <- s$z
    zf <- (z[-1, -1] + z[-1, -ncol(z)] + z[-nrow(z), -1] +
             z[-nrow(z), -ncol(z)]) / 4
    if (all(is.na(zf))) {
      # fewer than two neighbouring estimable positions: nothing to draw
      graphics::plot.new()
      graphics::title(main = if (length(x$groups) > 1L) g else "")
      graphics::text(0.5, 0.5, cex = 0.9, labels = sprintf(
        "Not estimable:\nfewer than two neighbouring %s\nwith a value for every state.",
        if (.ls_is_phase(x)) "windows" else "slices"))
      return(invisible(NULL))
    }
    col <- ramp[cut(zf, breaks = seq(zlim[1], zlim[2], length.out = 101L),
                    include.lowest = TRUE)]
    pm <- .ls_persp(s$x, s$y, z, zlim, width = .ls_box_width(kk),
                    theta = theta, phi = phi, col = col, border = "grey25",
                    lwd = 0.3, shade = 0.35, axes = FALSE,
                    main = if (length(x$groups) > 1L) g else "")
    .ls_persp_axes(x, s, zlim, pm, ylab, zlab)
    graphics::text(grDevices::trans3d(seq(0, kk - 1), min(s$y), zlim[1], pm),
                   labels = .ls_wrap(x$states), font = 2,
                   cex = if (length(x$groups) > 1L) 0.62 else 0.8,
                   adj = c(0.5, 1.4), xpd = NA)
  }, surfs, x$groups))
  if (x$depth == "stay") {
    .ls_colour_key(ramp, zlim, "Depth", \(z) -z)
  } else {
    .ls_colour_key(ramp, zlim, "Potential")
  }
  graphics::mtext(.ls_sparse_text(x) %||% "", side = 1, line = 0.5,
                  cex = 0.7, adj = 1)
  invisible(x)
}
