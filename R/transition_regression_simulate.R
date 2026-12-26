# Sequences drawn from a fitted transition regression.

#' Simulate sequences from a transition regression
#'
#' @description
#' `simulate()` draws new sequences from a fitted transition regression model.
#' Researchers use it to check whether the fitted model reproduces observed
#' sequence patterns and to run simulation studies. Each simulated sequence
#' keeps the first state, length, and covariate values of an observed sequence,
#' while later states are drawn from the fitted probabilities for the current
#' state and step covariates.
#'
#' @details
#' ## Stopping and gaps
#'
#' A simulated sequence stops early when it reaches a state the model cannot
#' leave, such as a state never left in the data or a categorical covariate
#' level never seen among departures from that state. Its remaining steps are
#' not returned. Where the observed data contain a gap from a missing state or
#' an omitted transition, simulation starts again from the observed state after
#' the gap.
#'
#' @param object A fitted transition regression model, either a fit from
#'   [transition_regression()] without random intercepts or a mixed fit created
#'   with `mixed = TRUE`. For a mixed fit, each copy draws new random intercepts
#'   for every actor, unit, and next state from their fitted normal
#'   distributions, so copies vary across actors as the model specifies. This is
#'   also what `simulate()` does for an lme4 model by default. When a covariate
#'   is split with `within_between`, in either fit, the between part uses the
#'   actor's mean over departures from the current state, and a sequence stops in
#'   a state its actor never left in the data. The fitted table must include the
#'   `position` column from [transition_data()].
#' @param nsim An integer giving how many simulated copies of the data to
#'   generate. The default is `1`.
#' @param seed Either `NULL` (the default) or an integer passed to `set.seed()`
#'   before drawing. With an integer, the session's previous random state is
#'   restored when the function finishes.
#' @param ... Unused extra arguments.
#' @return
#' A data frame with one row per simulated transition and the columns `sim`
#' (copy index), `sequence`, `position`, the actor column, `from`, `to`, and
#' the model's covariates. The `seed` attribute stores the random state from
#' which the draws started.
#' @seealso
#' [transition_regression()], [transition_cv()]
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "progress", actor = "Group")
#' drawn <- simulate(fit, nsim = 2, seed = 1)
#' head(drawn)
#'
#' @importFrom stats simulate
#' @export
simulate.net_transition_regression <- function(object, nsim = 1, seed = NULL, ...) {
  if (!inherits(object, "net_transition_mixed")) .tr_check_fit(object)
  stopifnot("`nsim` must be a single positive integer" =
              length(nsim) == 1L && is.finite(nsim) && nsim >= 1 && nsim == floor(nsim))
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
  if (!is.null(seed)) {
    saved <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  started <- get(".Random.seed", envir = globalenv())
  trans <- object$transitions
  if (!"position" %in% names(trans)) {
    stop(errorCondition(paste(
      "simulate() needs the `position` of every transition within its sequence, as transition_data() gives it;",
      "the fitted table has no `position` column."), class = "nestimate_bad_input", call = NULL))
  }
  trans <- trans[order(trans$sequence, trans$position), , drop = FALSE]
  states <- levels(trans$from)
  mixed <- inherits(object, "net_transition_mixed")
  if (mixed) {
    # new random intercepts for every copy, actor and unit (a unit is nested in its actor)
    actor_id <- match(as.character(trans[[object$actor]]), unique(as.character(trans[[object$actor]])))
    nested <- paste(trans[[object$actor]], trans[[object$unit]], sep = "\r")
    unit_id <- match(nested, unique(nested))
  }
  split <- .tm_split_means(object)
  if (!mixed) {
    fixed <- lapply(states, function(s)
      .tr_cumulative(object$fits[[s]], .tr_resplit(trans, s, object, split), states,
                     trans[trans$from == s, , drop = FALSE], object$covariates))
  }
  # a run is a stretch of consecutive transitions: a new one starts with every sequence and
  # after every gap in the positions
  n <- nrow(trans)
  follows <- c(FALSE, trans$sequence[-1L] == trans$sequence[-n] & trans$position[-1L] == trans$position[-n] + 1)
  step <- stats::ave(seq_len(n), cumsum(!follows), FUN = seq_along)
  keep <- unique(c("sequence", "position", object$actor, object$covariates))
  copies <- lapply(seq_len(nsim), function(i) {
    cumulative <- if (mixed) lapply(states, function(s)
      .tm_cumulative(object$fits[[s]], trans, s, states, actor_id, unit_id, object, split)) else fixed
    path <- .tr_simulate_paths(trans, step, cumulative, states)
    if (length(split)) trans <- .tr_resplit(trans, states[path$from], object, split)
    out <- data.frame(sim = i, trans[keep], from = factor(states[path$from], levels = states),
                      to = factor(states[path$to], levels = states), check.names = FALSE)
    out <- out[!is.na(path$to), c("sim", setdiff(keep, object$covariates), "from", "to", object$covariates),
               drop = FALSE]
    rownames(out) <- NULL
    out
  })
  out <- do.call(rbind, copies)
  attr(out, "seed") <- started
  out
}

# The transitions with the covariates split by `within_between` split again, for origin
# state(s) `s` (one, or one per row): the between part is the actor's mean over its
# departures from that state (`split`), missing when the actor never left it.
.tr_resplit <- function(trans, s, object, split) {
  for (v in names(split)) {
    between <- unname(split[[v]][paste(trans[[object$actor]], s, sep = "\r")])
    trans[[paste0(v, "_between")]] <- between
    trans[[paste0(v, "_within")]] <- trans[[v]] - between
  }
  trans
}

# Cumulative fitted probabilities of every destination, for every transition row, were the
# sequence in the state this row model belongs to. Rows the model cannot predict (a
# categorical value never seen among the departures from that state, a state never left)
# are missing.
.tr_cumulative <- function(fit, trans, states, departures, covariates) {
  out <- matrix(NA_real_, nrow(trans), length(states))
  if (isTRUE(fit$empty)) return(out)
  known <- .tm_supported(trans, departures, covariates) & stats::complete.cases(trans[covariates])
  if (!any(known)) return(out)
  p <- .tr_predict_row(fit, trans[known, , drop = FALSE], states)
  out[known, ] <- t(apply(p, 1L, cumsum))
  out
}

# One simulated copy: the state before and after every transition row, as state indices.
.tr_simulate_paths <- function(trans, step, cumulative, states) {
  n <- nrow(trans)
  from <- rep(NA_integer_, n)
  to <- rep(NA_integer_, n)
  first <- step == 1L
  from[first] <- as.integer(trans$from)[first]
  draws <- stats::runif(n)
  # sequential by construction: the state at one step is the origin of the next
  for (k in seq_len(max(step))) {
    rows <- which(step == k)
    if (k > 1L) from[rows] <- to[rows - 1L]
    live <- rows[!is.na(from[rows])]
    reached <- vapply(live, function(r) {
      cum <- cumulative[[from[r]]][r, ]
      if (anyNA(cum)) NA_integer_ else min(length(states), sum(draws[r] >= cum) + 1L)
    }, integer(1))
    to[live] <- reached
  }
  list(from = from, to = to)
}

#' @rdname simulate.net_transition_regression
#' @export
simulate.net_transition_mixed <- function(object, nsim = 1, seed = NULL, ...) {
  simulate.net_transition_regression(object, nsim = nsim, seed = seed, ...)
}
