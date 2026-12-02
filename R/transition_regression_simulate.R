# Sequences drawn from a fitted transition regression.

#' Simulate sequences from a transition regression
#'
#' Draws new sequences from the fitted model. Every simulated sequence keeps
#' the first state, the length and the covariate values of an observed
#' sequence; each following state is drawn from the fitted probabilities of the
#' state the simulated sequence is in, at the covariates of that step. The
#' result is what the model says the data would look like, for comparing
#' simulated with observed sequences and for simulation studies.
#'
#' A sequence stops early when it reaches a state the model cannot leave: a
#' state that was never left in the data, or a level of a categorical covariate
#' that never occurred among the departures from that state. Its remaining
#' steps are not returned.
#'
#' @param object A `net_transition_regression` from [transition_regression()].
#' @param nsim Integer. Number of simulated copies of the data. Default `1`.
#' @param seed `NULL` (default) or an integer passed to `set.seed()`; the
#'   session's random state is restored afterwards.
#' @param ... Unused.
#'
#' @return A data frame with one row per simulated transition: `sim` (the
#'   copy), `sequence` and `position` (as in the fit), the actor column, `from`,
#'   `to` and the model's covariates. The attribute `seed` holds the random
#'   state the draws started from.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "progress", actor = "Group")
#' drawn <- simulate(fit, nsim = 2, seed = 1)
#' head(drawn)
#'
#' @seealso [transition_regression()], [transition_cv()]
#' @importFrom stats simulate
#' @export
simulate.net_transition_regression <- function(object, nsim = 1, seed = NULL, ...) {
  .tr_check_fit(object)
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
  trans <- trans[order(trans$sequence, trans$position), , drop = FALSE]
  states <- levels(trans$from)
  cumulative <- lapply(states, function(s) .tr_cumulative(object$fits[[s]], trans, states))
  step <- stats::ave(seq_len(nrow(trans)), trans$sequence, FUN = seq_along)
  keep <- unique(c("sequence", "position", object$actor, object$covariates))
  copies <- lapply(seq_len(nsim), function(i) {
    path <- .tr_simulate_paths(trans, step, cumulative, states)
    out <- data.frame(sim = i, trans[keep], from = factor(states[path$from], levels = states),
                      to = factor(states[path$to], levels = states))
    out <- out[!is.na(path$to), c("sim", setdiff(keep, object$covariates), "from", "to", object$covariates),
               drop = FALSE]
    rownames(out) <- NULL
    out
  })
  out <- do.call(rbind, copies)
  attr(out, "seed") <- started
  out
}

# Cumulative fitted probabilities of every destination, for every transition row, were the
# sequence in the state this row model belongs to. Rows the model cannot predict (a factor
# level it never saw, a state never left) are missing.
.tr_cumulative <- function(fit, trans, states) {
  out <- matrix(NA_real_, nrow(trans), length(states))
  if (isTRUE(fit$empty)) return(out)
  seen <- if (is.null(fit$single)) fit$xlevels else list()
  known <- Reduce(`&`, lapply(names(seen), function(v) as.character(trans[[v]]) %in% seen[[v]]),
                  rep(TRUE, nrow(trans)))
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
