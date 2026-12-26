# chain_structure() -- qualitative analysis of a discrete-time Markov chain.
#
# Computes properties that are independent of any starting distribution:
# state classification (absorbing / recurrent / transient), communicating
# classes (SCCs of the support graph), per-state period, hitting probability
# matrix H[i,j] = P(ever reach j | start at i), and absorption analysis when
# absorbing states exist. Used as a diagnostic before trusting passage_time()
# / markov_stability(): if a chain is not regular, the stationary distribution
# those report can mix multiple behavioural phases.
#
# All linear algebra; no new dependencies.

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

#' Reachability matrix of a directed adjacency matrix.
#'
#' `R[i, j] = 1` iff there is a path of any positive length from i to j (note:
#' a self-loop or a cycle through i marks `R[i, i] = 1`; a state with no
#' outgoing edges has `R[i, ]` all zero except itself which is also zero).
#' Computed via repeated boolean multiplication; O(n^4) but n is small for
#' Markov chains in this package.
#' @noRd
.cs_reachability <- function(A) {
  n <- nrow(A)
  R <- A > 0
  # Loop: a fixpoint iteration, each step needs the previous one and it stops
  # as soon as nothing new is reached.
  for (k in seq_len(n - 1L)) {
    R_new <- (R | (R %*% A) > 0)
    if (identical(R_new, R)) break
    R <- R_new
  }
  R * 1L
}

#' Strongly connected components (communicating classes) of A.
#'
#' Two states are in the same SCC iff each is reachable from the other.
#' Returns a list of integer index vectors. Self-loop is counted as
#' "reachable from self".
#' @noRd
.cs_scc <- function(A) {
  n <- nrow(A)
  if (n == 0L) return(list())
  R <- .cs_reachability(A)
  diag(R) <- 1L
  M <- R & t(R)
  keys <- apply(M, 1L, function(row) paste(which(row), collapse = ","))
  unique_keys <- unique(keys)
  lapply(unique_keys, function(k) which(keys == k))
}

#' GCD of a non-empty integer vector via Euclid (no external deps).
#' @noRd
.cs_gcd <- function(x) {
  x <- x[x > 0L]
  if (length(x) == 0L) return(NA_integer_)
  out <- x[1L]
  # Loop: Euclid's algorithm is iterative, each step uses the running gcd.
  for (v in x[-1L]) {
    while (v != 0L) { tmp <- out %% v; out <- v; v <- tmp }
  }
  as.integer(out)
}

#' Period of a recurrent class given its support submatrix.
#'
#' Period of state i = gcd{n >= 1 : P^n\eqn{[i, i]} > 0}. For an irreducible
#' aperiodic class on a self-looped state, returns 1. Returns NA if no
#' return is possible (which shouldn't happen for a recurrent class).
#' @noRd
.cs_class_period <- function(A_sub) {
  n <- nrow(A_sub)
  if (n == 0L) return(NA_integer_)
  if (n == 1L) return(if (A_sub[1L, 1L] > 0) 1L else NA_integer_)
  An <- A_sub > 0
  An_running <- An
  cycle_lengths <- integer()
  if (any(diag(An_running))) cycle_lengths <- c(cycle_lengths, 1L)
  # Loop: successive matrix powers, each from the previous one, stopping
  # early once the gcd of the cycle lengths is 1.
  for (k in seq_len(2L * n)) {
    An_running <- ((An_running %*% An) > 0)
    if (any(diag(An_running))) {
      cycle_lengths <- c(cycle_lengths, k + 1L)
      if (length(cycle_lengths) >= 3L && .cs_gcd(cycle_lengths) == 1L) break
    }
  }
  .cs_gcd(cycle_lengths)
}

#' Hitting probability matrix `H[i, j] = P(T_j < infty | X_0 = i)`.
#'
#' For i != j: T_j = inf{n >= 0 : X_n = j}, so the off-diagonal hitting
#' probability is the standard "eventually reach j" probability. For i == j:
#' uses T_j = inf{n >= 1 : X_n = j} (return-time convention, matching
#' `markovchain::hittingProbabilities`), so `H[j, j] = sum_k P[j, k] H[k, j]`.
#'
#' For each column j, the off-diagonal system is solved over the states from
#' which j is reachable; states that cannot reach j get `H[i, j] = 0` (the
#' standard *minimal non-negative solution*; cf. Norris, *Markov Chains*,
#' Theorem 1.3.2). Without the reachability restriction the system is
#' rank-deficient whenever a closed class disjoint from j exists.
#' @noRd
.cs_hitting <- function(P, reach = NULL) {
  n <- nrow(P)
  state_names <- rownames(P)
  H <- matrix(0, n, n, dimnames = list(state_names, state_names))
  if (is.null(reach)) {
    A <- (P > 0) * 1L
    reach <- .cs_reachability(A)
    diag(reach) <- 1L
  }
  # Loop: one linear system per target state, written into its column of H.
  for (j in seq_len(n)) {
    if (n == 1L) {
      H[j, j] <- if (P[1L, 1L] > 0) 1 else 0
      next
    }
    can_reach <- setdiff(which(reach[, j] > 0), j)
    if (length(can_reach) > 0L) {
      P_sub <- P[can_reach, can_reach, drop = FALSE]
      rhs   <- P[can_reach, j]
      I_sub <- diag(length(can_reach))
      h <- tryCatch(
        drop(solve(I_sub - P_sub, rhs)),
        error = function(e) {
          warning(warningCondition(sprintf(paste0(
            "The hitting probabilities into state '%s' could not be solved ",
            "(%s); they are NA."), state_names[j], conditionMessage(e)),
            class = "nestimate_singular_system", call = NULL))
          rep(NA_real_, length(can_reach))
        }
      )
      H[can_reach, j] <- h
    }
  }
  # Diagonal via return-time recursion. H[j, j] is the probability of
  # returning to j in >= 1 steps: the self-loop contributes P[j, j],
  # and any path leaving j must eventually hit j again with probability
  # H[k, j] (already computed off-diagonal).
  diag(H) <- vapply(seq_len(n), function(j) {
    off_idx <- setdiff(seq_len(n), j)
    P[j, j] + sum(P[j, off_idx] * H[off_idx, j])
  }, numeric(1))
  H[!is.na(H)] <- pmin(pmax(H[!is.na(H)], 0), 1)
  H
}

#' The transition matrix of the support graph
#'
#' `P` with the transitions the support graph `A` drops (at or below `tol`)
#' set to 0 and each row rescaled to sum to 1, so hitting and absorption
#' probabilities describe the same chain as the classification. A state
#' left with no transition at all (every one at or below `tol`) is a closed
#' class of its own in the support graph; it keeps its mass (self-loop 1).
#' @noRd
.cs_support_chain <- function(P, A) {
  P_support <- P * A
  row_mass <- rowSums(P_support)
  stranded <- !(row_mass > 0)
  P_support[!stranded, ] <- P_support[!stranded, , drop = FALSE] /
    row_mass[!stranded]
  P_support[cbind(which(stranded), which(stranded))] <- 1
  P_support
}

#' Absorption analysis (transient -> closed classes) via fundamental matrix.
#'
#' Kemeny & Snell (1976, ch. III): lump every closed (recurrent) class into
#' one absorbing state. With Q the transient-to-transient block and R the
#' transient-to-class block (row sums of P over each class), N = (I - Q)^-1,
#' B = N R gives the probability of ending in each closed class (rows sum to
#' 1) and t = N 1 the expected steps to enter one. A singleton absorbing
#' state is its own class, labelled by its name; a class of several states is
#' labelled by its states joined with "+". Using only the absorbing states as
#' columns (as before) dropped the mass that flows into non-absorbing closed
#' classes, so rows did not sum to 1. I - Q is non-singular because Q holds
#' only transient states.
#'
#' Returns NULL fields when there is no transient state.
#' @noRd
.cs_absorption <- function(P, transient_idx, closed_classes, state_names) {
  if (length(transient_idx) == 0L || length(closed_classes) == 0L) {
    return(list(probabilities = NULL, mean_time = NULL))
  }
  closed_classes <- closed_classes[order(vapply(closed_classes, min,
                                                integer(1)))]
  Q <- P[transient_idx, transient_idx, drop = FALSE]
  R <- vapply(closed_classes, function(cl) {
    rowSums(P[transient_idx, cl, drop = FALSE])
  }, numeric(length(transient_idx)))
  R <- matrix(R, nrow = length(transient_idx))
  N <- solve(diag(nrow(Q)) - Q)
  abs_probs <- N %*% R
  rownames(abs_probs) <- state_names[transient_idx]
  colnames(abs_probs) <- vapply(closed_classes, function(cl) {
    paste(state_names[sort(cl)], collapse = "+")
  }, character(1))
  abs_time <- as.numeric(N %*% rep(1, nrow(N)))
  names(abs_time) <- state_names[transient_idx]
  list(probabilities = abs_probs, mean_time = abs_time)
}

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

#' Classify the states and structure of a Markov chain
#'
#' @description
#' `chain_structure()` describes the qualitative structure of a discrete-time
#' Markov chain. These properties depend only on which transitions are
#' possible, not on any starting distribution. The function classifies every
#' state as absorbing, recurrent, or transient. It finds the communicating
#' classes and the period of each recurrent state. It also reports whether the
#' chain is irreducible, aperiodic, regular, and reversible. It computes the
#' hitting probabilities and, when transient states exist, the probability that
#' each ends in each closed class and the expected number of steps to enter
#' one.
#'
#' Run this diagnostic before trusting [passage_time()] or
#' [markov_stability()]. Those functions give finite passage times between all
#' states only for an irreducible chain, including periodic ones. In any other
#' chain, passage times into states not reached with certainty are `Inf`. The
#' stationary distribution is unique only when the chain has one closed class.
#' Because structure follows the estimated matrix, a transition never observed
#' in the data counts as impossible, so a chain from few sequences can look
#' reducible.
#'
#' @details
#' A **communicating class** is a set of states that can all reach one another
#' along allowed transitions. A class is **closed** when no transition leaves
#' it. A **recurrent** state belongs to a closed class and returns to itself
#' with probability `1`. An **absorbing** state is a single-state closed class
#' that stays in itself on every step. A **transient** state can leave its
#' class and has a positive chance of never returning. The **period** of a
#' recurrent state is the greatest common divisor of the lengths of all return
#' paths back to it.
#'
#' The absorption analysis follows Kemeny and Snell (1976), lumping every
#' closed class into one absorbing state so each transient state's absorption
#' probabilities sum to `1`. Hitting probabilities are the minimal non-negative
#' solution of the linear system in Norris (1997) over states that can reach
#' the target. Diagonal entries use the return-time convention, giving the
#' probability of returning in one or more steps, as
#' `markovchain::hittingProbabilities()` does.
#'
#' ## Plot colours
#'
#' The `plot()` method draws the hitting-probability matrix as a heatmap. Rows
#' and columns are ordered by communicating class, with closed classes first
#' and larger classes before smaller ones, so block structure stands out. Cell
#' fill runs from white (`0`) to dark blue (`1`) for the probability of
#' reaching the column state from the row state, with the diagonal showing
#' return probability. Axis labels include each state's class in parentheses,
#' and the subtitle lists the chain-level flags. A chain that is not
#' irreducible shows zero probabilities between classes that cannot reach each
#' other; when every state ends in one absorbing state, that state's column is
#' all `1`s.
#'
#' ## Summary columns
#'
#' * `summary()` for a single chain with `table = "states"` returns one row per
#'   state:
#'   * `state`: State name.
#'   * `classification`: State class (`"absorbing"`, `"recurrent"`, or
#'     `"transient"`).
#'   * `period`: Period for recurrent states, or `NA` for transient states.
#'   * `persistence`: Diagonal entry of the transition matrix, rounded to 4
#'     decimals.
#'   * `return_probability`: Diagonal entry of the hitting matrix, rounded to 4
#'     decimals.
#'   * `sojourn_steps`: Expected steps `1 / (1 - persistence)` before leaving,
#'     or `Inf` for absorbing states, rounded to 2 decimals.
#'   * `stationary_probability`: Stationary probability, present only for an
#'     irreducible chain, rounded to 4 decimals.
#'   * `mean_absorption_time`: Expected steps to enter a closed class for
#'     transient states, or `NA` otherwise, rounded to 2 decimals; present only
#'     for a chain with transient states.
#' * `summary()` with `table = "absorption"` returns one row per transient
#'   state and closed class:
#'   * `state`: Transient state name.
#'   * `class`: Closed-class states joined with `+`.
#'   * `probability`: Unrounded probability of ending in that class; no rows
#'     exist when there are no transient states.
#' * `summary()` for a grouped object stacks these tables with a `group` column
#'   first, one row per group and state or per group, state, and class. Columns
#'   present in only some groups are `NA` in the others.
#'
#' @param x The chain to inspect, or a fitted result for `print()` and
#'   `plot()`. For `chain_structure()`, pass a network object, a bare network or
#'   `tna` model with transition weights, a numeric transition matrix, or a wide
#'   sequence data frame or character matrix (estimated with
#'   `build_network(method = "relative")`). A grouped network object is analysed
#'   one network at a time. An association network (`cor`, `pcor`, `glasso`,
#'   `ising`, `mgm`) or a matrix with negative entries is rejected. For `plot()`,
#'   pass a single-chain result. For `print()`, pass a single-chain result, a
#'   grouped result, or a summary table.
#' @param normalize Controls whether rows that do not sum to `1` are rescaled
#'   with a warning, matching [passage_time()]. The default is `TRUE`. When set
#'   to `FALSE`, a matrix with rows not summing to `1` is rejected, and a row of
#'   zeros is always rejected.
#' @param tol Sets the probability threshold below which a transition counts as
#'   zero when building the support graph and checking reversibility. The default
#'   is `1e-10`. Every structural result and absorption calculation uses the
#'   thresholded graph with rows rescaled to sum to `1`. It does not control the
#'   absorbing-state check, which tests whether the diagonal entry equals `1`
#'   within about `1.5e-8`, so raising `tol` never turns a near-deterministic
#'   state into an absorbing one.
#' @param ... Additional arguments are ignored, except in two print methods.
#'   The grouped-result print method passes them to each network's print method,
#'   and the summary print method passes them to data-frame printing.
#' @param show_values Controls whether `plot()` prints each cell's probability
#'   inside the heatmap. The default is `TRUE`. A probability of `0` is left
#'   blank. Values are never printed when the matrix has more than 20 states, and
#'   setting `FALSE` earlier helps avoid overlapping labels from about 10 states.
#' @param digits Sets how many decimal places `plot()` formats inside each
#'   heatmap cell. The default is `2`.
#' @param object The result object passed to `summary()`, either a single-chain
#'   structure or a grouped structure.
#' @param table Chooses which table `summary()` returns. Use `"states"` (the
#'   default) for one row per state, or `"absorption"` for one row per transient
#'   state and closed class.
#' @return
#' Returns a single-chain result, or a named list of single-chain results for a
#' grouped network. `print()` displays the chain-level properties and returns
#' its input invisibly. `summary()` returns a data frame with identifiers
#' first, classification second, and per-state results last; for a single chain
#' with `table = "states"`, chain-level flags are attached as attributes shown
#' above the table when printed. `plot()` returns a `ggplot` heatmap of hitting
#' probabilities.
#'
#' A single-chain result contains these fields:
#'
#' * `states`: Character vector of state names.
#' * `classification`: Named character vector with `"absorbing"`,
#'   `"recurrent"`, or `"transient"` for each state.
#' * `communicating_classes`: List of state-name vectors for each strongly
#'   connected component of the support graph.
#' * `recurrent_classes`: Communicating classes that are closed.
#' * `transient_classes`: Communicating classes that are not closed.
#' * `absorbing_states`: Character vector of states whose diagonal entry equals
#'   `1` within about `1.5e-8`.
#' * `period`: Named integer vector of periods for recurrent states, and `NA`
#'   for transient states.
#' * `is_irreducible`: `TRUE` when there is exactly one communicating class.
#' * `is_aperiodic`: `TRUE` when every recurrent state has period `1`.
#' * `is_regular`: Logical `is_irreducible && is_aperiodic`.
#' * `is_reversible`: `TRUE` when detailed balance holds against the stationary
#'   distribution, or `NA` when the chain is not irreducible.
#' * `hitting_probabilities`: Square matrix of probabilities of reaching column
#'   state `j` from row state `i` on the thresholded support graph, so a state
#'   in a closed class has probability `0` for every state outside it.
#' * `absorption_probabilities`: Matrix of probabilities that transient state
#'   `i` ends in closed class `j`, with rows summing to `1`, multi-state
#'   classes named by their states joined with `+` (such as `B+C`), or `NULL`
#'   when no transient states exist.
#' * `mean_absorption_time`: Named numeric vector of expected steps from each
#'   transient state to any closed class, or `NULL` when
#'   `absorption_probabilities` is `NULL`.
#' * `P`: The transition matrix analysed after any row normalisation.
#' @references
#' Kemeny, J. G. and Snell, J. L. (1976). _Finite Markov Chains_.
#' Springer-Verlag.
#'
#' Norris, J. R. (1997). _Markov Chains_. Cambridge University Press.
#' @seealso
#' [passage_time()], [markov_stability()], [build_network()]
#' @examples
#' net <- build_network(as.data.frame(trajectories), method = "relative")
#' cs  <- chain_structure(net)
#' print(cs)
#' \donttest{
#' summary(cs)
#' }
#'
#' @export
chain_structure <- function(x, normalize = TRUE, tol = 1e-10) {
  if (inherits(x, "netobject_group")) {
    out <- lapply(x, function(net) {
      chain_structure(net, normalize = normalize, tol = tol)
    })
    class(out) <- c("chain_structure_group", "list")
    return(out)
  }
  P <- .mpt_extract_P(x)
  state_names <- colnames(P)
  if (is.null(state_names)) {
    state_names <- paste0("S", seq_len(nrow(P)))
    colnames(P) <- rownames(P) <- state_names
  }
  P <- .mpt_normalize_rows(P, state_names, normalize = normalize)
  n <- nrow(P)

  # ---- Support graph and SCCs ----
  A <- (P > tol) * 1L
  classes <- .cs_scc(A)

  # A class is closed (recurrent) iff no outgoing edges leave it.
  is_closed <- vapply(classes, function(cl) {
    if (n == length(cl)) return(TRUE)
    out_rows <- A[cl, , drop = FALSE]
    !any(out_rows[, setdiff(seq_len(n), cl), drop = FALSE] > 0)
  }, logical(1))
  recurrent_classes <- classes[is_closed]
  transient_classes <- classes[!is_closed]

  recurrent_idx <- if (length(recurrent_classes) > 0L)
    sort(unlist(recurrent_classes)) else integer(0)
  transient_idx <- if (length(transient_classes) > 0L)
    sort(unlist(transient_classes)) else integer(0)
  # A state is absorbing iff P[i, i] == 1 exactly. The @return contract
  # promises P[i, i] = 1, so this test must NOT use the user-facing `tol`
  # (which is documented only for the support graph + reversibility);
  # otherwise raising `tol` would silently relabel a near-deterministic
  # recurrent state (e.g. P[a,a] = 0.99) as "absorbing". Use a fixed,
  # tiny machine-precision tolerance independent of `tol`.
  absorbing_tol <- .Machine$double.eps^0.5
  absorbing_mask <- vapply(seq_len(n), function(i)
    abs(P[i, i] - 1) < absorbing_tol, logical(1))
  absorbing_idx <- which(absorbing_mask)

  classification <- character(n)
  classification[recurrent_idx] <- "recurrent"
  classification[transient_idx] <- "transient"
  classification[absorbing_idx] <- "absorbing"
  names(classification) <- state_names

  # ---- Period per state (only meaningful for recurrent states) ----
  period <- rep(NA_integer_, n)
  cl_periods <- vapply(recurrent_classes, function(cl) {
    .cs_class_period(A[cl, cl, drop = FALSE])
  }, integer(1))
  period[unlist(recurrent_classes)] <- rep(cl_periods,
                                           lengths(recurrent_classes))
  names(period) <- state_names

  # ---- Chain-level properties ----
  is_irreducible <- length(classes) == 1L
  is_aperiodic <- length(recurrent_classes) > 0L &&
                  all(period[recurrent_idx] == 1L, na.rm = TRUE)
  is_regular <- is_irreducible && is_aperiodic

  is_reversible <- if (is_irreducible) {
    pi <- tryCatch(.mpt_stationary(P), error = function(e) NULL)
    if (is.null(pi)) NA else {
      flux <- pi * P
      max_dev <- max(abs(flux - t(flux)))
      max_dev < tol * max(abs(flux), 1)
    }
  } else NA

  # ---- Hitting probabilities and absorption analysis ----
  # Drive hitting probabilities off the SAME tol-thresholded support graph
  # `A` that classification uses, so the returned object is internally
  # consistent. Without this, .cs_hitting() would rebuild its own support
  # with a hard-coded `P > 0`, and a state classified "absorbing" via a
  # sub-`tol` escape edge could still show hitting probability 1 to other
  # states (a self-contradictory object).
  # Both are computed on the chain the support graph describes (sub-`tol`
  # transitions removed, rows rescaled), not on the raw P: with the raw P a
  # transient state reached a closed class through a sub-`tol` edge in
  # `absorption_probabilities` while `hitting_probabilities` said 0.
  reach <- .cs_reachability(A)
  diag(reach) <- 1L
  P_support <- .cs_support_chain(P, A)
  H <- .cs_hitting(P_support, reach = reach)
  abs_info <- .cs_absorption(P_support, transient_idx, recurrent_classes,
                             state_names)

  structure(list(
    states                   = state_names,
    classification           = classification,
    communicating_classes    = lapply(classes, function(cl) state_names[cl]),
    recurrent_classes        = lapply(recurrent_classes, function(cl) state_names[cl]),
    transient_classes        = lapply(transient_classes, function(cl) state_names[cl]),
    absorbing_states         = state_names[absorbing_idx],
    period                   = period,
    is_irreducible           = is_irreducible,
    is_aperiodic             = is_aperiodic,
    is_regular               = is_regular,
    is_reversible            = is_reversible,
    hitting_probabilities    = H,
    absorption_probabilities = abs_info$probabilities,
    mean_absorption_time     = abs_info$mean_time,
    P                        = P
  ), class = "chain_structure")
}

# ---------------------------------------------------------------------------
# S3 methods
# ---------------------------------------------------------------------------

#' @rdname chain_structure
#' @export
print.chain_structure <- function(x, ...) {
  rev <- x$is_reversible
  cat(sprintf("Chain structure  [%d states, %d communicating classes]\n",
              length(x$states), length(x$communicating_classes)))
  cat(sprintf(
    "  irreducible: %s   aperiodic: %s   regular: %s   reversible: %s\n",
    x$is_irreducible, x$is_aperiodic, x$is_regular,
    if (is.na(rev)) "NA" else rev))
  cat(sprintf("  recurrent classes: %d   transient classes: %d\n",
              length(x$recurrent_classes), length(x$transient_classes)))
  if (length(x$absorbing_states) > 0L) {
    cat(sprintf("  absorbing states: %s\n",
                paste(x$absorbing_states, collapse = ", ")))
  }
  cat("\nUse summary(x) for the per-state table, plot(x) for the heatmap.\n")
  invisible(x)
}

#' @rdname chain_structure
#' @export
plot.chain_structure <- function(x, show_values = TRUE, digits = 2L, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' required for plotting.", call. = FALSE)
  }
  .assert(
    "`show_values` must be TRUE or FALSE" =
      (is.logical(show_values) || is.numeric(show_values)) &&
      length(show_values) == 1L && !is.na(show_values),
    "`digits` must be numeric" = is.numeric(digits)
  )

  # Order states: members of each communicating class kept contiguous,
  # classes ordered by [recurrent first, then transient], and within each
  # group classes ordered by size (descending) for stable layout.
  classes <- x$communicating_classes
  is_rec  <- vapply(classes, function(cl) {
    any(x$classification[cl] %in% c("recurrent", "absorbing"))
  }, logical(1))
  rec_classes <- classes[is_rec]
  tra_classes <- classes[!is_rec]
  rec_classes <- rec_classes[order(-vapply(rec_classes, length, integer(1)))]
  tra_classes <- tra_classes[order(-vapply(tra_classes, length, integer(1)))]
  ordered_states <- unlist(c(rec_classes, tra_classes), use.names = FALSE)
  if (length(ordered_states) != length(x$states)) {
    ordered_states <- x$states  # fallback
  }

  H <- x$hitting_probabilities[ordered_states, ordered_states, drop = FALSE]
  cls <- x$classification[ordered_states]

  # Long form for ggplot
  df <- expand.grid(from = ordered_states, to = ordered_states,
                    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  df$prob <- as.numeric(H)
  df$from <- factor(df$from, levels = ordered_states)
  df$to   <- factor(df$to,   levels = ordered_states)

  # Each axis label names the state's class in text: ggplot2 does not
  # support one colour per tick label, and a colour alone would be the only
  # cue for the class.
  class_labels <- stats::setNames(sprintf("%s (%s)", ordered_states, cls),
                                  ordered_states)

  subtitle <- sprintf(
    "irreducible: %s   aperiodic: %s   regular: %s   reversible: %s   classes: %d",
    x$is_irreducible, x$is_aperiodic, x$is_regular,
    if (is.na(x$is_reversible)) "NA" else x$is_reversible,
    length(x$communicating_classes)
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$to, y = .data$from,
                                         fill = .data$prob)) +
    ggplot2::geom_tile(colour = "grey85", linewidth = 0.4) +
    ggplot2::scale_fill_gradient(low = "white", high = "#08306B",
                                  limits = c(0, 1),
                                  name = "P(reach)",
                                  na.value = "grey90") +
    ggplot2::scale_x_discrete(position = "top", labels = class_labels) +
    ggplot2::scale_y_discrete(limits = rev(ordered_states),
                              labels = class_labels) +
    ggplot2::labs(
      title = "Hitting probabilities",
      subtitle = subtitle,
      x = "to (target state)",
      y = "from (source state)"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid       = ggplot2::element_blank(),
      axis.text.x.top  = ggplot2::element_text(angle = 45, hjust = 0,
                                                vjust = 0),
      plot.subtitle    = ggplot2::element_text(size = 10, colour = "grey30")
    )

  if (show_values && nrow(df) <= 400L) {
    df$label <- ifelse(df$prob > 0,
                       formatC(df$prob, digits = digits, format = "f"),
                       "")
    p <- p + ggplot2::geom_text(
      data = df,
      ggplot2::aes(label = .data$label,
                    colour = .data$prob > 0.5),
      size = 3, show.legend = FALSE
    ) +
      ggplot2::scale_colour_manual(
        values = c(`TRUE` = "white", `FALSE` = "black")
      )
  }

  p
}

#' @rdname chain_structure
#' @export
summary.chain_structure <- function(object,
                                    table = c("states", "absorption"), ...) {
  table <- match.arg(table)
  state_names <- object$states
  if (identical(table, "absorption")) return(.cs_absorption_table(object))
  P <- object$P
  H <- object$hitting_probabilities

  persistence <- diag(P)
  sojourn <- ifelse(persistence < 1 - .Machine$double.eps,
                    1 / (1 - persistence), Inf)

  out <- data.frame(
    state              = state_names,
    classification     = unname(object$classification),
    period             = unname(object$period),
    persistence        = round(unname(persistence), 4),
    return_probability = round(unname(diag(H)), 4),
    sojourn_steps      = round(unname(sojourn), 2),
    stringsAsFactors   = FALSE
  )

  if (object$is_irreducible) {
    pi <- tryCatch(.mpt_stationary(P), error = function(e) NULL)
    if (!is.null(pi)) {
      out$stationary_probability <- round(unname(pi), 4)
    }
  }

  if (!is.null(object$absorption_probabilities)) {
    # the probabilities of ending in each closed class are their own table,
    # summary(table = "absorption"), one row per transient state and class
    abs_time <- rep(NA_real_, length(state_names))
    abs_time[match(names(object$mean_absorption_time), state_names)] <-
      round(object$mean_absorption_time, 2)
    out$mean_absorption_time <- abs_time
  }

  rownames(out) <- NULL
  class(out) <- c("summary_chain_structure", "data.frame")
  attr(out, "is_regular") <- object$is_regular
  attr(out, "is_irreducible") <- object$is_irreducible
  attr(out, "is_aperiodic") <- object$is_aperiodic
  attr(out, "is_reversible") <- object$is_reversible
  attr(out, "n_classes") <- length(object$communicating_classes)
  attr(out, "absorbing_states") <- object$absorbing_states
  out
}

#' One row per transient state and closed class: the absorption probability
#'
#' @param object A `chain_structure`.
#' @return `state`, `class`, `probability` (unrounded); no rows when the
#'   chain has no transient state.
#' @noRd
.cs_absorption_table <- function(object) {
  ap <- object$absorption_probabilities
  if (is.null(ap) || nrow(ap) == 0L) {
    return(data.frame(state = character(0), class = character(0),
                      probability = numeric(0), stringsAsFactors = FALSE))
  }
  out <- data.frame(state = rep(rownames(ap), times = ncol(ap)),
                    class = rep(colnames(ap), each = nrow(ap)),
                    probability = as.vector(ap), stringsAsFactors = FALSE)
  # states in the chain's order, classes in theirs within each state
  out <- out[order(match(out$state, object$states),
                   match(out$class, colnames(ap))), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @rdname chain_structure
#' @export
print.chain_structure_group <- function(x, ...) {
  cat(sprintf("Chain structure -- %d groups: %s\n\n",
              length(x), paste(names(x), collapse = ", ")))
  invisible(lapply(names(x), function(nm) {
    cat(sprintf("--- %s ---\n", nm))
    print(x[[nm]], ...)
    cat("\n")
  }))
  invisible(x)
}

#' @rdname chain_structure
#' @export
summary.chain_structure_group <- function(object,
                                          table = c("states", "absorption"),
                                          ...) {
  table <- match.arg(table)
  parts <- lapply(names(object), function(nm) {
    s <- summary(object[[nm]], table = table)
    # a chain with no transient state has no absorption rows
    s$group <- rep(nm, nrow(s))
    s
  })
  # Union of columns across groups, preserving order
  all_cols <- unique(unlist(lapply(parts, colnames)))
  parts <- lapply(parts, function(d) {
    miss <- setdiff(all_cols, colnames(d))
    d[miss] <- NA
    d[, all_cols, drop = FALSE]
  })
  out <- do.call(rbind, parts)
  out <- out[, c("group", setdiff(all_cols, "group")), drop = FALSE]
  rownames(out) <- NULL
  # The merged frame is a plain comparison table -- drop the
  # per-chain `summary_chain_structure` class (and its attributes) so
  # `print.data.frame` is dispatched, not the per-chain pretty-printer.
  class(out) <- "data.frame"
  out
}

#' @rdname chain_structure
#' @export
print.summary_chain_structure <- function(x, ...) {
  rev <- attr(x, "is_reversible")
  cat(sprintf(
    "Chain structure summary  [%d states, %d classes]\n",
    nrow(x), attr(x, "n_classes")))
  cat(sprintf(
    "  irreducible: %s   aperiodic: %s   regular: %s   reversible: %s\n",
    attr(x, "is_irreducible"), attr(x, "is_aperiodic"),
    attr(x, "is_regular"), if (is.na(rev)) "NA" else rev))
  abs_states <- attr(x, "absorbing_states")
  if (length(abs_states) > 0L) {
    cat(sprintf("  absorbing states: %s\n",
                paste(abs_states, collapse = ", ")))
  }
  cat("\n")
  print.data.frame(x, row.names = FALSE, ...)
  invisible(x)
}
