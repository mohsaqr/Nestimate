# ---- Transition Entropy ----

#' @noRd
# A chain with a zero stationary probability is not ergodic; the entropy
# verbs report it the same way.
# A logarithm base for an entropy: a finite number above 1. A base in (0, 1)
# has a negative logarithm, which turns every entropy negative and inverts
# its normalised forms.
.te_check_base <- function(base) {
  .assert("`base` must be a single finite number greater than 1" =
            is.numeric(base) && length(base) == 1L && is.finite(base) &&
            base > 1)
}

# Name of the unit for a logarithm base: bits, nats, hartleys, or log_b.
.te_unit <- function(base) {
  if (isTRUE(all.equal(base, 2))) return("bits")
  if (isTRUE(all.equal(base, exp(1)))) return("nats")
  if (isTRUE(all.equal(base, 10))) return("hartleys")
  sprintf("log_%g", base)
}

.te_warn_not_ergodic <- function() {
  warning(warningCondition(
    "Non-positive stationary probabilities; chain may not be ergodic.",
    class = "nestimate_not_ergodic", call = NULL))
}

.te_row_entropy <- function(P, base) {
  ## 0 * log 0 := 0; vectorised, no loops
  L      <- ifelse(P > 0, log(P, base = base), 0)
  -rowSums(P * L)
}

# ---- transition_entropy() ----

#' Compute the transition entropy of a Markov chain
#'
#' @description
#' `transition_entropy()` measures how uncertain the next step of a Markov
#' chain is. It reports three levels: the branching entropy of each state (how
#' evenly its outgoing transitions spread), the entropy of the stationary
#' distribution, and the chain's entropy rate (the average uncertainty per
#' step).
#'
#' The function accepts a transition network, a `tna` model, a transition
#' matrix, or wide sequence data. A grouped network returns one result per
#' group. The entropy rate is
#' `h(P) = -sum_i pi_i * sum_j P_{ij} * log_b(P_{ij})`, where `pi` is the
#' stationary distribution (Cover & Thomas, 2006, ch. 4). Behavioural research
#' introduced this measure as gaze transition entropy (Krejtz et al., 2015) and
#' later tracked it in real time as mobile transition matrix entropy (Krejtz et
#' al., 2025). Normalised values divide by `log_b(n)`, the entropy of uniform
#' branching among `n` states, matching the scale-free measures in those
#' studies.
#'
#' An entropy rate near `0` means the current state almost fixes the next one.
#' A value near `log_b(n)` (normalised `1`) means every next state is about
#' equally likely. Redundancy, `H(pi) - h(P)`, measures the uncertainty that
#' knowing the current state removes; it is `0` when successive states are
#' independent. All outputs are point estimates from one transition matrix. For
#' credible intervals, use [entropy_bayes()]. For edge-level decomposition, use
#' [entropy_network()]. For changes over time, use [entropy_trajectory()]. A
#' chain with more than one closed class has more than one stationary
#' distribution; check classes with [chain_structure()].
#'
#' @details
#' ## Zero weights and stationarity
#'
#' The convention `0 * log(0) = 0` is used, so an absorbing or deterministic
#' row has zero branching entropy. The chain does not need to be irreducible.
#' The stationary distribution `pi` is computed from the eigenvector of the
#' transposed matrix closest to eigenvalue `1`. When a chain has more than one
#' closed class, this yields one stationary distribution among several. If any
#' entry of `pi` is zero, a warning is issued, those entries are set to machine
#' epsilon, and `pi` is renormalised before computing entropies.
#'
#' ## Memory and redundancy
#'
#' The inequality `h(P) <= H(pi)` always holds, with equality if and only if
#' successive states are independent. The difference `H(pi) - h(P)` is reported
#' as `redundancy`, which reflects first-order serial dependence.
#'
#' @param x Supply the chain to `transition_entropy()` as a transition network
#'   or a cograph network with non-negative weights, a `tna` model, a numeric
#'   transition matrix, or wide sequence data (a data frame or character matrix
#'   with one row per sequence and numbered position columns `T1`, `T2`, ...).
#'   For wide sequence data, a relative transition network is built and other
#'   columns are set aside with a message; if the data have no such numbered run,
#'   build the network first with `build_network(state_cols = )` or
#'   `build_network(action = )`. A grouped network or a `group_tna` model returns
#'   one result per group. Association networks (`cor`, `pcor`, `glasso`,
#'   `ising`, `mgm`) and matrices with negative entries are rejected. For
#'   `print()` and `plot()`, pass a `transition_entropy()` result, and for
#'   `print()` you may also pass a grouped result.
#' @param base Sets the logarithm base and measurement unit. The default is `2`
#'   (bits); `exp(1)` gives nats and `10` gives hartleys. Any finite number
#'   greater than `1` is accepted.
#' @param normalize Controls whether rows that do not sum to `1` (such as
#'   frequency networks or count matrices) are divided by their row sums. The
#'   default is `TRUE`, which rescales rows with a warning; setting `FALSE`
#'   rejects unnormalised rows. A row summing to `0` is rejected either way.
#' @param digits Sets the number of decimal places shown by `print()` for raw
#'   values. The default is `3`. Normalised values are always printed with three
#'   decimal places. The print of a grouped result ignores `digits` and shows the
#'   entropy rates with four.
#' @param ... Additional arguments passed to `print()`, `summary()`, or
#'   `plot()` are ignored.
#' @param object Supply a `transition_entropy()` result to `summary()`.
#' @param table Chooses which table `summary()` returns. The default is
#'   `"states"` for the per-state table, or `"chain"` for chain-level quantities.
#' @param title Sets the title of the plot drawn by `plot()`. The default is
#'   `"Transition Entropy"`.
#' @param fill Sets the bar fill colour in `plot()`. The default is `"#0072B2"`
#'   (Okabe-Ito blue).
#' @return
#' `transition_entropy()` returns a result object for a single chain, or a
#' named list of results for a grouped input. `print()` prints the entropy
#' rate, stationary entropy, and redundancy (raw and normalised), or only the
#' entropy rate of each group for a grouped input, and returns its input
#' invisibly. `summary()` returns a data frame:
#'
#' * With `table = "states"` (ungrouped): one row per state, sorted by
#'   `contribution_pct` descending, with columns `state`, `stationary`,
#'   `row_entropy`, `row_entropy_norm`, `contribution`, and `contribution_pct`
#'   (summing to `100`, or `0` throughout when the entropy rate is `0`). The
#'   `contribution` is `stationary * row_entropy`, the additive share of the
#'   state in the entropy rate, in `base` units. The `contribution_pct` is the
#'   same share as a percentage of the entropy rate.
#' * With `table = "states"` (grouped): the same columns with `group` first.
#' * With `table = "chain"` (ungrouped): four rows (`entropy_rate h(P)`,
#'   `stationary H(pi)`, `redundancy H(pi)-h(P)`, and `ceiling log_b(n)`) with
#'   columns `quantity`, `raw`, `normalised`, and `unit`. The `normalised`
#'   value is the raw value divided by the ceiling. For `redundancy`, it is
#'   `redundancy_norm` instead; for the ceiling, it is `1`.
#' * With `table = "chain"` (grouped): one row per group with columns `group`,
#'   `n_states`, `entropy_rate`, `entropy_rate_norm`, `stationary_entropy`,
#'   `stationary_entropy_norm`, `redundancy`, and `unit`.
#'
#' `plot()` returns a `ggplot` bar chart of each state's branching entropy. Bar
#' widths are proportional to stationary probability, so the area of a bar is
#' proportional to the contribution of the state, with a dashed line at `h(P)`
#' and a dotted line at `log_b(n)`. Grouped inputs facet by group.
#'
#' Object fields:
#'
#' * `row_entropy`: Named numeric vector of per-state branching entropies
#'   `H(P_{i.}) = -sum_j P_{ij} * log_b(P_{ij})`.
#' * `row_entropy_norm`: `row_entropy` divided by `log_b(n)` in `[0, 1]`, or
#'   `0` for all states when `n = 1`.
#' * `stationary`: Named numeric vector giving the stationary distribution
#'   `pi`.
#' * `stationary_entropy`: `H(pi) = -sum_i pi_i * log_b(pi_i)`, the entropy of
#'   `pi` read as an independent draw at each step, and an upper bound on the
#'   entropy rate.
#' * `stationary_entropy_norm`: `stationary_entropy` divided by `log_b(n)`.
#' * `entropy_rate`: `h(P) = sum_i pi_i * row_entropy`, the per-step entropy
#'   rate.
#' * `entropy_rate_norm`: `entropy_rate` divided by `log_b(n)`.
#' * `redundancy`: `H(pi) - h(P)`, the entropy deficit from serial dependence.
#'   It is `0` for an independent chain, in which every row of `P` equals `pi`.
#' * `redundancy_norm`: `(H(pi) - h(P)) / H(pi)` when `H(pi) > 0`, otherwise
#'   `0` (not divided by `log_b(n)`). It is the share of the stationary entropy
#'   that first-order memory removes.
#' * `max_entropy`: The ceiling `log_b(n)`.
#' * `base`: The logarithm base used.
#' * `states`: Character vector of state names.
#' @references
#' Cover, T.M. & Thomas, J.A. (2006). _Elements of Information Theory_, 2nd
#' ed., chapter 4. Wiley.
#'
#' Krejtz, K., Duchowski, A., Szmidt, T., Krejtz, I., Gonzalez Perilli, F.,
#' Pires, A., Vilaro, A., & Villalobos, N. (2015). Gaze transition entropy.
#' _ACM Transactions on Applied Perception_, 13(1), 4:1-4:20.
#' \doi{10.1145/2834121}
#'
#' Krejtz, K., Hughes, C.J., Stasiak, I., Duchowski, A., & Krejtz, I. (2025).
#' Real-time mobile transition matrix entropy based on eye and head movements.
#' _Proceedings of ETRA '25_. \doi{10.1145/3715669.3723128}
#'
#' Shannon, C.E. (1948). A mathematical theory of communication. _Bell System
#' Technical Journal_, 27, 379-423.
#' @seealso
#' `entropy_network` for the edge-level decomposition, `entropy_trajectory` for
#' the sliding-window version, `entropy_bayes` for credible intervals;
#' `markov_stability`, `passage_time`, `markov_order_test`, `chain_structure`
#' @examples
#' net <- build_network(as.data.frame(trajectories), method = "relative")
#' te  <- transition_entropy(net)
#' print(te)
#' summary(te)
#' plot(te)
#'
#' @export
transition_entropy <- function(x, base = 2, normalize = TRUE) {
  # a single tna model is read by .mpt_extract_P(); a group needs networks
  if (inherits(x, "group_tna")) x <- .tna_input(x, "transition_entropy()")
  if (inherits(x, "netobject_group")) {
    out <- lapply(x, function(net) {
      transition_entropy(net, base = base, normalize = normalize)
    })
    class(out) <- c("net_transition_entropy_group", "list")
    return(out)
  }

  .te_check_base(base)

  P           <- .mpt_extract_P(x)
  state_names <- colnames(P)
  if (is.null(state_names)) {
    state_names <- paste0("S", seq_len(nrow(P)))
    colnames(P) <- rownames(P) <- state_names
  }

  P <- .mpt_normalize_rows(P, state_names, normalize = normalize)

  pi <- .mpt_stationary(P)
  names(pi) <- state_names
  if (any(pi <= 0)) {
    .te_warn_not_ergodic()
    pi <- pmax(pi, .Machine$double.eps)
    pi <- pi / sum(pi)
  }

  H_row <- .te_row_entropy(P, base = base)
  names(H_row) <- state_names

  H_pi  <- {
    p     <- pi[pi > 0]
    -sum(p * log(p, base = base))
  }
  h_P   <- sum(pi * H_row)
  H_max <- log(length(state_names), base = base)

  ## Normalised forms (unit-free, in [0, 1]); H_max == 0 only when n == 1
  norm <- function(x) if (H_max > 0) x / H_max else x * 0
  H_row_norm <- norm(H_row)
  H_pi_norm  <- norm(H_pi)
  h_P_norm   <- norm(h_P)
  redund_norm <- if (H_pi > 0) (H_pi - h_P) / H_pi else 0

  structure(
    list(
      row_entropy             = H_row,
      row_entropy_norm        = H_row_norm,
      stationary              = pi,
      stationary_entropy      = H_pi,
      stationary_entropy_norm = H_pi_norm,
      entropy_rate            = h_P,
      entropy_rate_norm       = h_P_norm,
      redundancy              = H_pi - h_P,
      redundancy_norm         = redund_norm,
      max_entropy             = H_max,
      base                    = base,
      states                  = state_names
    ),
    class = "net_transition_entropy"
  )
}

# ---- entropy_network() ----

#' Decompose the entropy rate into a network of transitions
#'
#' @description
#' `entropy_network()` splits a Markov chain's entropy rate into one term per
#' transition and returns those terms as a network. The entropy rate
#' `h(P) = -sum_ij(pi_i * P_ij * log_b(P_ij))` (see [transition_entropy()];
#' Krejtz et al., 2015, 2025) is a sum over transitions, so each directed edge
#' from state `i` to state `j` carries the exact term
#' `pi_i * P_ij * log_b(1 / P_ij)` of the chain-level uncertainty. The function
#' estimates no new quantity; instead, it places the terms of the entropy-rate
#' equation on the transition graph so you can see where uncertainty sits in
#' the process.
#'
#' Two alternative edge weights are available: each transition's surprisal and
#' its contribution to the entropy production rate (irreversibility). Under the
#' default weight, a heavy edge is a transition that is both frequent and
#' unpredictable; under `"surprisal"`, a heavy edge is a rare one, a transition
#' seldom taken from its state, however often that state is visited. Because
#' the weights come from a single estimated transition matrix, an edge
#' supported by few observations can appear heavy by chance. Use
#' [entropy_bayes()] for credible intervals on each contribution and to keep
#' only edges that credibly hold a share of the entropy rate.
#'
#' @details
#' An impossible transition (`P_ij = 0`) receives weight `0` under every option
#' (using `0 * log(0) = 0`), so no new edges appear beyond the transition
#' network. Self-loops remain in the network like other edges and always have
#' production weight `0`. A deterministic transition (`P_ij = 1`) receives
#' contribution and surprisal `0` because an inevitable outcome carries no
#' information.
#'
#' @param x Supplies the chain to decompose. It accepts a network object with
#'   non-negative transition weights, a `tna` model, a numeric transition matrix,
#'   or wide sequence data (a data frame or a character or logical matrix with
#'   one row per sequence). A data frame or matrix is converted into a relative
#'   transition network; a data frame must hold a numbered run of positions
#'   (`T1`, `T2`, ...), and its other columns are set aside with a message. For a
#'   frame without such a run, build the network first with [build_network()]
#'   (`state_cols` or `action`). Association networks (`cor`, `pcor`, `glasso`,
#'   `ising`, `mgm`) and matrices with negative entries are rejected, and group
#'   network objects are not accepted.
#' @param base Sets the logarithm base and therefore the measurement unit of
#'   the entropy quantities. The default is `2` (bits); `exp(1)` gives nats and
#'   `10` gives hartleys. Any finite number greater than `1` is accepted.
#' @param weight Chooses what each edge's weight measures. The default is
#'   `"contribution"`, which computes `pi_i * P_ij * log_b(1 / P_ij)` so edge
#'   weights sum to `h(P)` and highlight transitions that are both frequent and
#'   unpredictable.
#'   * `"contribution"`: Computes `pi_i * P_ij * log_b(1 / P_ij)`, the additive
#'     share of the entropy rate.
#'   * `"surprisal"`: Computes `log_b(1 / P_ij)`, the information content of
#'     observing the transition without weighting by frequency; low values mark
#'     expected transitions.
#'   * `"production"`: Computes `F_ij * log_b(F_ij / F_ji)` with
#'     `F_ij = pi_i * P_ij`, measuring each edge's contribution to the entropy
#'     production rate (irreversibility). It is positive on the dominant
#'     direction of a pair and negative on the reverse, and the two sum to
#'     `(F_ij - F_ji) * log_b(F_ij / F_ji) >= 0`. One-way pairs have infinite
#'     production and receive weight `0`; their count is stored in the network
#'     parameters. The sum over included pairs gives the production rate, which
#'     is `0` for a reversible chain (detailed balance), though a total of `0`
#'     after omitting one-way pairs does not show reversibility, because such
#'     pairs mean that the chain is not reversible.
#' @param scaling Controls how edge weights are expressed. The default is
#'   `"none"`, which leaves weights in the units set by `base`.
#'   * `"none"`: Keeps weights in `base` units.
#'   * `"share"`: Allowed only with `weight = "contribution"`; expresses each
#'     edge as a percentage of the entropy rate so weights sum to `100` and
#'     compare across networks regardless of state count or `base`.
#'   * `"chance"`: Allowed only with `weight = "surprisal"`; divides by
#'     `log_b(n)` for `n` states so `1` marks chance level, values below `1` mark
#'     expected transitions, and values above `1` mark transitions rarer than
#'     chance.
#' @param normalize Controls whether rows that do not sum to `1` are divided by
#'   their row sums. The default is `TRUE`, which rescales non-unit rows (such as
#'   frequency networks or count matrices) and warns; `FALSE` rejects them. A
#'   state with no outgoing transitions (a row summing to `0`) is rejected under
#'   either setting.
#' @return
#' Returns a network object with method `"entropy"` whose edge weights hold the
#' selected entropy quantities. Printing it gives an overview, `summary()` (see
#' [build_network()]) reports network metrics, [extract_edges()] returns one
#' row per edge, and `cograph::splot()` draws it. When `x` is a network or
#' sequence data, the returned object keeps the source network's initial
#' probabilities, metadata, node groups, and node coordinates so it plots with
#' the same styling and layout. When `x` is a network made by the `cograph`
#' package, conversion to a network object keeps nodes, data, metadata, node
#' groups, and parameters, while dropping other fields such as initial
#' probabilities.
#'
#' Stored parameters include:
#'
#' * `base`: The logarithm base used.
#' * `weight`: The selected edge-weight definition.
#' * `scaling`: The selected scaling rule.
#' * `entropy_rate`: The chain's entropy rate, regardless of `weight`.
#' * `stationary`: The stationary distribution vector.
#' * `production_rate`: Included when `weight = "production"`, equal to the sum
#'   of the edge weights.
#' * `n_oneway_pairs`: Included when `weight = "production"`, counting directed
#'   pairs with flow in only one direction.
#'
#' The object also declares a plotting contract in `meta$splot` (honoured by
#' `cograph` version `2.4.4` or later). It turns off minimum-weight pruning,
#' formats edge labels to `2` decimal places (`1` for `"share"`), uses
#' vermilion edges for non-production weights, draws node rings from the
#' stationary distribution, and requests `tna` styling rather than psychometric
#' styling. Production weights keep signed positive and negative edge colours.
#' For `weight = "surprisal"` and `scaling = "chance"`, edges are drawn and
#' sized by transition probabilities, with transitions more likely than chance
#' in blues (darker for higher probability) and transitions at or below chance
#' as dashed grey. Calling `cograph::splot(ent)` without extra arguments uses
#' this contract, and explicit arguments override it.
#' @references
#' Cover, T.M. & Thomas, J.A. (2006). _Elements of Information Theory_, 2nd
#' ed., chapter 4. Wiley.
#'
#' Krejtz, K., Duchowski, A., Szmidt, T., Krejtz, I., Gonzalez Perilli, F.,
#' Pires, A., Vilaro, A., & Villalobos, N. (2015). Gaze transition entropy.
#' _ACM Transactions on Applied Perception_, 13(1), 4:1-4:20.
#' \doi{10.1145/2834121}
#'
#' Krejtz, K., Hughes, C.J., Stasiak, I., Duchowski, A., & Krejtz, I. (2025).
#' Real-time mobile transition matrix entropy based on eye and head movements.
#' _Proceedings of ETRA '25_. \doi{10.1145/3715669.3723128}
#' @seealso
#' `transition_entropy` for the chain- and state-level summary, `entropy_bayes`
#' for credible intervals on the decomposition, `build_network`.
#' @examples
#' net <- build_network(group_regulation_long,
#'                      method = "relative",
#'                      actor = "Actor", action = "Action", time = "Time")
#' ent <- entropy_network(net)
#' ent
#' \donttest{
#' if (requireNamespace("cograph", quietly = TRUE)) {
#'   cograph::splot(ent)
#' }
#' }
#'
#' @export
entropy_network <- function(x, base = 2,
                            weight = c("contribution", "surprisal",
                                       "production"),
                            scaling = c("none", "share", "chance"),
                            normalize = TRUE) {
  weight  <- match.arg(weight)
  scaling <- match.arg(scaling)
  .te_check_base(base)
  if (scaling == "chance" && weight != "surprisal") {
    stop(errorCondition(
      "scaling = 'chance' applies to weight = 'surprisal' only.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (scaling == "share" && weight != "contribution") {
    stop(errorCondition(
      "scaling = 'share' applies to weight = 'contribution' only.",
      class = "nestimate_bad_input", call = NULL))
  }

  ## Resolve a source netobject so the result inherits its styling metadata
  ## (inits, meta, node_groups, coordinates) and renders identically to the
  ## transition network it decomposes.
  src <- NULL
  if (inherits(x, "netobject")) {
    src <- x
  } else if (inherits(x, "cograph_network")) {
    src <- .as_netobject(x)
  } else if (is.data.frame(x) ||
             (is.matrix(x) && (is.character(x) || is.logical(x)))) {
    if (is.data.frame(x)) {
      .refuse_undeclared_roles(x, "Reading sequences", via_network = TRUE,
                               reads_onehot = TRUE)
    }
    src <- build_network(as.data.frame(x, stringsAsFactors = FALSE),
                         method = "relative")
  }

  P           <- .mpt_extract_P(if (is.null(src)) x else src)
  state_names <- colnames(P)
  if (is.null(state_names)) {
    state_names <- paste0("S", seq_len(nrow(P)))
    colnames(P) <- rownames(P) <- state_names
  }

  P <- .mpt_normalize_rows(P, state_names, normalize = normalize)

  pi <- .mpt_stationary(P)
  names(pi) <- state_names
  if (any(pi <= 0)) .te_warn_not_ergodic()

  ## surprisal -log P, with 0 log 0 := 0; pi * (...) scales row i by pi[i]
  S <- ifelse(P > 0, -log(P, base = base), 0)
  n_oneway <- NULL
  W <- switch(weight,
    surprisal    = S,
    contribution = pi * P * S,
    production   = {
      Fm <- pi * P
      Rv <- t(Fm)
      two_way  <- Fm > 0 & Rv > 0
      n_oneway <- sum(Fm > 0 & Rv == 0)
      ifelse(two_way, Fm * log(ifelse(two_way, Fm / Rv, 1), base = base), 0)
    }
  )
  if (scaling == "chance") {
    if (length(state_names) < 2L) {
      stop(errorCondition(paste0(
        "scaling = 'chance' needs at least 2 states: with one, chance is ",
        "log(1) = 0."),
        class = "nestimate_bad_input", call = NULL))
    }
    W <- W / log(length(state_names), base = base)
  }
  if (scaling == "share") {
    if (!(sum(W) > 0)) {
      stop(errorCondition(paste0(
        "scaling = 'share' needs a positive entropy rate; this chain is ",
        "deterministic (entropy rate 0), so there is no total to share."),
        class = "nestimate_bad_input", call = NULL))
    }
    W <- 100 * W / sum(W)
  }
  dimnames(W) <- list(state_names, state_names)

  if (is.null(src)) {
    inits <- if (inherits(x, "tna")) x$inits else NULL
    net   <- .wrap_netobject(W, data = NULL, method = "entropy",
                             directed = TRUE, inits = inits)
  } else {
    net           <- src
    net$weights   <- W
    net$edges     <- .extract_edges_from_matrix(W, directed = TRUE)
    net$n_edges   <- nrow(net$edges)
    net$directed  <- TRUE
    net$method    <- "entropy"
    net$scaling   <- NULL
    net$threshold <- 0
  }
  net$params <- list(
    base         = base,
    weight       = weight,
    scaling      = scaling,
    entropy_rate = sum(pi * P * S),
    stationary   = pi
  )
  if (!identical(scaling, "none")) net$scaling <- scaling
  if (identical(weight, "production")) {
    net$params$production_rate <- sum(W)
    net$params$n_oneway_pairs  <- n_oneway
  }

  ## Producer-side styling contract (honoured by cograph >= 2.4.4, silently
  ## ignored by older versions): the entropy house style. TNA geometry is
  ## requested explicitly -- `splot.netobject` picks tna vs psych styling from
  ## a method-name whitelist that predates "entropy", and its else branch sets
  ## `psych_styling <- TRUE` only when the argument is still NULL. Declaring
  ## both flags here fills them in before that branch runs, so cograph needs
  ## no knowledge of the "entropy" method at all. Otherwise, bit-valued weights
  ## are never pruned by the probability-calibrated minimum, edge labels get
  ## 2 digits, node rings show the stationary distribution (the row weight
  ## mu_i of the decomposition), and edges use Okabe-Ito vermilion so bits
  ## are not misread as transition probabilities. The production variant has
  ## signed weights, so it keeps cograph's positive/negative edge colouring
  ## instead of the flat vermilion.
  style <- list(
    minimum           = 0,
    edge_label_digits = if (identical(scaling, "share")) 1 else 2,
    donut_fill        = as.numeric(pi),
    donut_empty       = FALSE,
    tna_styling       = TRUE,
    psych_styling     = FALSE
  )
  if (!identical(weight, "production")) style$edge_color <- "#D55E00"
  net$meta$splot <- list(defaults = style)

  ## Chance-scaled surprisal ships a fully-styled rendering: the drawn edge
  ## set and widths come from the familiar transition probabilities (the
  ## contract's `weight` override), while surprisal is encoded visually -
  ## sequential blues for transitions likelier than chance (darker =
  ## stronger), dashed grey for those at or below chance (P <= 1/n).
  if (identical(weight, "surprisal") && identical(scaling, "chance")) {
    ramp     <- grDevices::colorRampPalette(c("#C6DBEF", "#08306B"))(100)
    strength <- pmin(pmax(1 - W, 0), 1)
    colm     <- matrix(ramp[1L + floor(99 * strength)], nrow(W), ncol(W),
                       dimnames = dimnames(W))
    colm[W >= 1] <- "grey72"
    ltym     <- ifelse(W >= 1, 2, 1)
    net$prob <- P
    net$meta$splot <- list(
      weight   = "prob",
      defaults = list(
        minimum           = 0,
        edge_label_digits = 2,
        edge_color        = colm,
        edge_style        = ltym,
        donut_fill        = as.numeric(pi),
        donut_empty       = FALSE,
        tna_styling       = TRUE,
        psych_styling     = FALSE
      )
    )
  }
  # the entropy styling replaced the contract: restore the source's colours
  .stamp_node_fill(net)
}

# ---- entropy_trajectory() ----

#' Track transition entropy over time in sliding windows
#'
#' @description
#' `entropy_trajectory()` tracks transition entropy over time in sliding
#' windows. It forms transitions within each actor's sequence in an event log,
#' pools those transitions in time order, and slides a window of fixed
#' transition count across the stream. Each window yields one entropy estimate,
#' and a `group` column produces one trajectory per group. This turns
#' transition entropy from a snapshot into a process measure, as Krejtz et al.
#' (2025) do when tracking gaze transition entropy across task phases.
#'
#' A falling trajectory means transitions become more predictable
#' (routinisation), while a rising trajectory means they become less
#' predictable (exploration). A level shift marks a change of phase. Because
#' each window uses `window` transitions and consecutive windows overlap by
#' four fifths under the default `step`, neighbouring estimates are not
#' independent. Read the smoothed trend from `plot()` rather than single
#' windows. For a whole-process estimate with credible intervals, use
#' [transition_entropy()] and [entropy_bayes()].
#'
#' @details
#' ## Windowed conditional entropy
#'
#' To see how a window is scored, suppose a window contains `N` transitions
#' with counts `n_ij` from state `i` to state `j` and row totals `n_i`. Its
#' empirical conditional entropy is `-sum((n_ij / N) * log(n_ij / n_i))`, with
#' the logarithm in `base`, which weights each row by observed occupancy rather
#' than by the stationary distribution from the eigenvector. Short windows are
#' often non-ergodic and may contain absorbing fragments or unvisited states
#' where that eigenvector is undefined or misleading. This empirical estimator
#' is the standard windowed choice and approaches the stationary entropy rate
#' over long stationary stretches.
#'
#' ## Pooling and windowing
#'
#' Within each group, transitions are ordered by time, with ties broken by
#' actor and then by input order. A trailing partial window shorter than
#' `window` is dropped. If an entire group's stream is shorter than `window`,
#' the function keeps one window covering all transitions in that group and
#' emits a warning. Fewer than two transitions overall cannot form a
#' trajectory.
#'
#' ## Bootstrap confidence bands in `plot()`
#'
#' `plot()` estimates uncertainty by resampling whole actors with replacement
#' (Davison & Hinkley, 1997). Each resample rebuilds windows from the drawn
#' actors' transitions in time order and fits the same loess curve. The band is
#' a basic bootstrap interval: it reflects the central `ci_level` of resampled
#' trends around the observed trend so a systematic shift in resamples is
#' mirrored to the opposite side.
#'
#' Plug-in transition entropy has a downward bias (Miller, 1955), roughly
#' `(c - r) / (2 * N * ln(b))` for `c` observed transition types from `r`
#' states in `N` transitions, where `b` is `base`. Resampling actors repeats
#' transitions and pulls the resampled entropies further down, so percentile
#' limits tend to sit below the trend. In a simulation of 40 datasets (100
#' actors, 20 steps, stationary 4-state chain, `window = 300`, `step = 100`),
#' the 95% band covered the true mid-study entropy rate in 38 datasets, missing
#' once on each side.
#'
#' Whole actors are resampled because overlapping windows (about
#' `window / step` windows per transition) and within-actor dependence make
#' loess standard errors too narrow. Resamples that cannot fit a trend are
#' excluded from the band and counted in a warning; a time reached by fewer
#' than half of `iter` resamples receives no band. A group with one actor
#' receives no band.
#'
#' @param data Supplies either an event log (one row per event, paired with
#'   `action`) or sequence data. Sequence inputs include a network built from
#'   sequences, a grouped network, a tna model, prepared data, or a wide table or
#'   character matrix with one row per sequence and one column per position.
#'   Sequence inputs are read in position order, treating each row as one actor
#'   and each position as time, with the groups of a grouped network mapped to
#'   `group`. Networks without state sequences, such as association or one-hot
#'   networks, are rejected.
#' @param action Names the event-log column that holds each event's state. The
#'   default is `NULL`, which treats `data` as sequence input.
#' @param actor Names the event-log column that identifies sequences so
#'   transitions connect only consecutive events of the same actor within the
#'   same group. The default is `NULL`, which treats the entire log as one
#'   sequence. For sequence input (`action = NULL`), this argument is ignored and
#'   each sequence is its own actor.
#' @param time Names the timestamp column that orders events within each actor
#'   and supplies the horizontal axis for windows. The default is `NULL`, which
#'   preserves row order and uses the row index of the event ending each
#'   transition. Values must be numeric, `Date`, or `POSIXct` without missing
#'   entries, so parse character timestamps and handle missing times first. For
#'   sequence input (`action = NULL`), this argument is ignored and position
#'   serves as time.
#' @param group Names a column that splits the data into parallel trajectories,
#'   such as study conditions or achievement levels, each with its own windows.
#'   The default is `NULL`, which produces one trajectory labelled `"all"`.
#'   Missing values in this column are not allowed.
#' @param window Sets the number of transitions in each window and must be at
#'   least `10`. The default is `500L`.
#' @param step Sets the number of transitions between the starts of consecutive
#'   windows. The default is `NULL`, which uses `max(1L, window %/% 5L)`.
#' @param base Sets the logarithm base and therefore the entropy unit; the
#'   default is `2` for bits. Any finite number greater than `1` is accepted.
#' @param x Supplies the `entropy_trajectory()` result to `print()` and
#'   `plot()`.
#' @param digits Sets how many decimal places `print()` displays for entropies.
#'   The default is `3`.
#' @param ... Unused extra arguments passed to `print()`, `summary()`, or
#'   `plot()`.
#' @param object Supplies the `entropy_trajectory()` result to `summary()`.
#' @param normalized Controls whether `plot()` draws `entropy_norm` instead of
#'   raw `entropy`. The default is `FALSE`.
#' @param span Controls the loess smoothing span of the trend line in `plot()`,
#'   with default `0.4`. A group receives a loess trend when `span * windows` is
#'   at least `5` (`13` windows at the default); shorter groups or fits that
#'   trigger a loess warning fall back to connecting their windows with a line,
#'   and a warning names them.
#' @param title Sets the plot title in `plot()`. The default is
#'   `"Transition entropy over time"`.
#' @param iter Sets the number of actor bootstrap resamples used for each
#'   trend's confidence band in `plot()`. The default is `200L`, and `0` omits
#'   the band.
#' @param ci_level Sets the coverage level of the bootstrap confidence band in
#'   `plot()`, strictly between `0` and `1`. The default is `0.95`.
#' @param seed Sets a random seed for `plot()`'s bootstrap resampling without
#'   altering the session's random state afterward. The default is `NULL`.
#' @return
#' Returns a trajectory result. `print()` displays each group's window count
#' along with the mean and range of entropy, and returns `x` invisibly.
#' `summary()` returns a data frame with one row per group containing `group`,
#' `windows`, `mean`, `sd`, `min`, `max`, `first`, `last`, and `change`
#' (negative when transitions become more predictable). `plot()` returns a
#' `ggplot` object showing each group's loess trend and bootstrap band in an
#' Okabe-Ito colour not used by any state, with end labels; if more groups
#' exist than available colours, groups are faceted into separate panels.
#'
#' The object contains these fields:
#'
#' * `trajectory`: Data frame with one row per window.
#'   * `group`: Group label for the window.
#'   * `window`: Window index within the group.
#'   * `time`: Midpoint time of the window, or row index when no `time` column
#'     is used.
#'   * `time_start`: Time or row index of the window's first transition.
#'   * `time_end`: Time or row index of the window's last transition.
#'   * `n_transitions`: Number of transitions in the window.
#'   * `n_states`: Number of distinct states in the window.
#'   * `entropy`: Conditional entropy in `base` units per transition.
#'   * `entropy_norm`: `entropy` divided by the logarithm (in `base`) of the
#'     window's state count, floored at `2` states so the ceiling is never
#'     zero, in `[0, 1]`.
#' * `window`: Integer window size used.
#' * `step`: Integer step size used.
#' * `base`: Logarithm base used.
#' * `time_col`: Name of the `time` column for event logs (`NULL` when row
#'   order was used), or `"time"` for sequence input. `plot()` labels its axis
#'   with it when the times are numbers, and with "Time" or "Date" for
#'   date-times and dates.
#' * `states`: Sorted vector of unique states across the log.
#' * `stream`: List of time-ordered transitions (`from`, `to`, `time`, `group`,
#'   `actor`, `n_states`) used by `plot()` for actor resampling.
#' * `state_palette`: Named vector of state colours from the input network or
#'   Okabe-Ito colours over sorted states. `plot()` draws the groups in the
#'   Okabe-Ito colours these leave.
#' @references
#' Krejtz, K., Hughes, C.J., Stasiak, I., Duchowski, A., & Krejtz, I. (2025).
#' Real-Time Mobile Transition Matrix Entropy Based on Eye and Head Movements.
#' _ETRA '25_. doi:10.1145/3715669.3723128
#'
#' Cover, T.M. & Thomas, J.A. (2006). _Elements of Information Theory_, 2nd ed.
#' Wiley.
#'
#' Davison, A.C. & Hinkley, D.V. (1997). _Bootstrap Methods and Their
#' Application_. Cambridge University Press.
#'
#' Miller, G.A. (1955). Note on the bias of information estimates. In H.
#' Quastler (Ed.), _Information Theory in Psychology_ (pp. 95-100). Free Press.
#' @seealso
#' [transition_entropy()] for the whole-process snapshot, [entropy_bayes()] for
#' credible intervals on it.
#' @examples
#' tr <- entropy_trajectory(group_regulation_long,
#'                          action = "Action", actor = "Actor",
#'                          time = "Time", group = "Achiever")
#' tr
#' summary(tr)
#' plot(tr)
#'
#' # sequences: the network of the engagement trajectories, by course
#' net <- build_network(trajectories, method = "relative")
#' entropy_trajectory(net, window = 300, step = 50)
#'
#' @export
entropy_trajectory <- function(data, action = NULL, actor = NULL, time = NULL,
                               group = NULL, window = 500L, step = NULL,
                               base = 2) {
  input <- data
  # sequences (a network, prepared data, a wide table) are turned into the
  # event log the windows are built from: one actor per sequence, the
  # position as the time
  if (is.null(action)) {
    log <- .te_sequence_log(data, group)
    data <- log$data
    action <- "action"
    actor <- "actor"
    time <- "time"
    group <- log$group
  }
  .assert(
    is.data.frame(data),
    is.character(action), length(action) == 1L, action %in% names(data),
    is.null(actor) || (is.character(actor) && length(actor) == 1L &&
                         actor %in% names(data)),
    is.null(time) || (is.character(time) && length(time) == 1L &&
                        time %in% names(data)),
    is.null(group) || (is.character(group) && length(group) == 1L &&
                         group %in% names(data)),
    is.numeric(window), length(window) == 1L, window >= 10
  )
  .te_check_base(base)
  if (!is.null(group) && anyNA(data[[group]])) {
    stop(errorCondition(sprintf(paste0(
      "`group` column '%s' has %d missing values; drop or relabel these ",
      "rows first."), group, sum(is.na(data[[group]]))),
      class = "nestimate_bad_input", call = NULL))
  }
  if (!is.null(time) && !(is.numeric(data[[time]]) ||
                           inherits(data[[time]], c("Date", "POSIXt")))) {
    stop(errorCondition(sprintf(paste0(
      "`time` column '%s' must be numeric, a Date or a POSIXct, not %s; ",
      "parse it first (for example with prepare())."),
      time, class(data[[time]])[1L]),
      class = "nestimate_bad_input", call = NULL))
  }
  # A missing time cannot be placed in the stream (it would sort last and
  # end a transition at no time), so it is refused like a missing group.
  if (!is.null(time) && anyNA(data[[time]])) {
    stop(errorCondition(sprintf(paste0(
      "`time` column '%s' has %d missing values; drop these rows or give ",
      "them a time first."), time, sum(is.na(data[[time]]))),
      class = "nestimate_bad_input", call = NULL))
  }
  window <- as.integer(window)
  if (is.null(step)) step <- max(1L, window %/% 5L)
  step <- as.integer(step)
  .assert(step >= 1L)

  ## Order events within actor (and group) by time, then build transitions
  ## between consecutive events of the same actor.
  grp_vals   <- if (is.null(group)) rep("all", nrow(data)) else
    as.character(data[[group]])
  actor_vals <- if (is.null(actor)) rep(1L, nrow(data)) else
    .observed_group_id(data[, c(if (!is.null(group)) group else NULL,
                                actor), drop = FALSE])
  time_vals  <- if (is.null(time)) seq_len(nrow(data)) else data[[time]]

  ord <- order(grp_vals, actor_vals, time_vals)
  a   <- as.character(data[[action]])[ord]
  g   <- grp_vals[ord]
  act <- actor_vals[ord]
  tv  <- time_vals[ord]

  states <- sort(unique(a[!is.na(a)]))
  S      <- length(states)
  ai     <- match(a, states)

  n    <- length(ai)
  keep <- act[-n] == act[-1] & g[-n] == g[-1] &
    !is.na(ai[-n]) & !is.na(ai[-1])
  from_i <- ai[-n][keep]
  to_i   <- ai[-1][keep]
  tr_t   <- tv[-1][keep]
  tr_g   <- g[-1][keep]
  tr_a   <- act[-1][keep]

  ## Transitions were built actor by actor; the trajectory runs through
  ## time, so pool them in time order within each group (ties: actor, then
  ## input order).
  by_time <- order(tr_g, tr_t, tr_a, seq_along(tr_t))
  from_i <- from_i[by_time]
  to_i   <- to_i[by_time]
  tr_t   <- tr_t[by_time]
  tr_g   <- tr_g[by_time]
  tr_a   <- tr_a[by_time]

  if (length(from_i) < 2L) {
    stop(errorCondition(
      "Fewer than two transitions; cannot build a trajectory.",
      class = "nestimate_bad_input", call = NULL))
  }

  # The time-ordered stream is kept with the result: plot() resamples its
  # actors for the confidence band of the trend.
  stream <- list(from = from_i, to = to_i, time = tr_t, group = tr_g,
                 actor = tr_a, n_states = S)
  # The colours of the states, as every figure of the input draws them (a
  # network's own palette, or Okabe-Ito dealt over the sorted states):
  # plot() gives the groups the colours the states leave.
  state_palette <- if (inherits(input, c("netobject", "netobject_group",
                                         "mcml"))) {
    .resolve_state_colors(input)
  } else {
    dealt <- .order_keys(states)
    stats::setNames(.fill_state_colors(dealt, character(0)), dealt)
  }
  per_group <- lapply(split(seq_along(from_i), tr_g), function(gi) {
    .te_windows(stream, gi, window, step, base, warn = TRUE)
  })
  trajectory <- do.call(rbind, per_group)
  rownames(trajectory) <- NULL

  structure(
    list(
      trajectory = trajectory,
      window     = window,
      step       = step,
      base       = base,
      states     = states,
      time_col   = time,
      stream     = stream,
      state_palette = state_palette
    ),
    class = "net_entropy_trajectory"
  )
}

# The windows of one group's transitions. `gi` indexes the stream in time
# order (an index may repeat, as in a bootstrap draw); each window's entropy
# is the empirical conditional entropy of its transitions.
#' @noRd
.te_windows <- function(stream, gi, window, step, base, warn = TRUE) {
  S <- stream$n_states
  from_i <- stream$from
  to_i <- stream$to
  tr_t <- stream$time
  pair_enc <- (from_i - 1L) * S + to_i
  win_stats <- function(idx) {
    cnt <- tabulate(pair_enc[idx], nbins = S * S)
    ni  <- tabulate(from_i[idx],   nbins = S)
    nz  <- which(cnt > 0)
    fi  <- ((nz - 1L) %/% S) + 1L
    N   <- length(idx)
    h   <- -sum(cnt[nz] / N * log(cnt[nz] / ni[fi], base = base))
    n_states <- length(unique(c(from_i[idx], to_i[idx])))
    ceiling_ <- log(max(n_states, 2L), base = base)
    c(h, h / ceiling_, N, n_states)
  }
  n_tr <- length(gi)
  if (n_tr < window) {
    if (warn) {
      warning(warningCondition(sprintf(
        "Group stream (%d transitions) shorter than window (%d); using one window.",
        n_tr, window), class = "nestimate_short_stream", call = NULL))
    }
    starts <- 1L
    w_len  <- n_tr
  } else {
    starts <- seq.int(1L, n_tr - window + 1L, by = step)
    w_len  <- window
  }
  stats <- vapply(starts, function(s) win_stats(gi[s:(s + w_len - 1L)]),
                  numeric(4))
  t_start <- tr_t[gi[starts]]
  t_end   <- tr_t[gi[starts + w_len - 1L]]
  data.frame(
    group         = stream$group[gi[1L]],
    window        = seq_along(starts),
    time          = t_start + (t_end - t_start) / 2,
    time_start    = t_start,
    time_end      = t_end,
    n_transitions = as.integer(stats[3, ]),
    n_states      = as.integer(stats[4, ]),
    entropy       = stats[1, ],
    entropy_norm  = stats[2, ],
    stringsAsFactors = FALSE
  )
}

# The stream rows of the drawn actors (`picks` indexes `by_actor`, the rows
# of each actor). The stream is stored in time order (ties: actor, then
# input order), so sorting the rows restores that order: a draw of every
# actor once is the data whatever the order of the picks, and the copies of
# an actor drawn twice sit side by side.
#' @noRd
.te_draw_rows <- function(by_actor, picks) {
  sort(unlist(by_actor[picks], use.names = FALSE))
}

# The band of one group from its fitted bootstrap trends (`draws`, a list
# of numeric vectors on `grid`; the unfitted draws are already left out).
# At each time the band uses the draws whose windows reach it (a draw's
# windows span a slightly different range); a time reached by fewer than
# half of all `iter` draws, at the edges or when many draws were left out,
# has no band. NULL when no time has one.
#' @noRd
.te_band <- function(g, draws, iter, grid, estimate, ci_level, colour_key) {
  if (!length(draws)) return(NULL)
  draws <- matrix(unlist(draws, use.names = FALSE), nrow = length(grid))
  probs <- c((1 - ci_level) / 2, 1 - (1 - ci_level) / 2)
  covered <- rowSums(!is.na(draws)) >= iter / 2
  if (!any(covered)) return(NULL)
  quantiles <- apply(draws[covered, , drop = FALSE], 1L, function(values) {
    stats::quantile(values[!is.na(values)], probs = probs, names = FALSE)
  })
  # The basic bootstrap interval: the plug-in entropy of a window is biased
  # downward, and each resample adds that bias again, so the resampled
  # trends sit below the trend; reflecting their quantiles about the trend
  # corrects for it, where percentile limits would not.
  estimate <- estimate[covered]
  data.frame(group = g, colour_key = colour_key, time = grid[covered],
             lower = 2 * estimate - quantiles[2L, ],
             upper = 2 * estimate - quantiles[1L, ],
             stringsAsFactors = FALSE)
}

#' Sequences as the event log of entropy_trajectory()
#'
#' @param x Anything `.as_sequences()` reads.
#' @param group `NULL` or a covariate column of the sequences.
#' @return A list: `data`, a data frame with columns `actor`, `time`,
#'   `action` (and `group`), one row per position; `group`, the group column
#'   name or `NULL`.
#' @noRd
.te_sequence_log <- function(x, group = NULL) {
  seqs <- .as_sequences(x, exclude = group)
  states <- seqs$states
  units <- seqs$units
  # a grouped network carries its groups as a covariate of its sequences
  if (is.null(group) && inherits(x, "netobject_group")) {
    group <- .group_col_name(x)
  }
  if (!is.null(group) && !group %in% names(units)) {
    stop(errorCondition(sprintf(
      "`group` column '%s' is not a covariate of the sequences.", group),
      class = "nestimate_bad_input", call = NULL))
  }
  n <- nrow(states)
  n_pos <- ncol(states)
  out <- data.frame(actor = rep(seq_len(n), times = n_pos),
                    time = rep(seq_len(n_pos), each = n),
                    action = as.vector(states),
                    stringsAsFactors = FALSE)
  if (!is.null(group)) {
    out$group <- rep(as.character(units[[group]]), times = n_pos)
    group <- "group"
  }
  stopifnot("one row per sequence and position" = nrow(out) == n * n_pos)
  list(data = out, group = group)
}

#' @rdname entropy_trajectory
#' @export
print.net_entropy_trajectory <- function(x, digits = 3, ...) {
  tr <- x$trajectory
  cat(sprintf(
    "Entropy Trajectory (%d states; window %d transitions, step %d)\n\n",
    length(x$states), x$window, x$step))
  agg <- vapply(split(tr$entropy, tr$group), function(v) {
    c(length(v), mean(v), min(v), max(v))
  }, numeric(4))
  cat(sprintf("  %-12s %3.0f windows   mean %.*f   range [%.*f, %.*f]\n",
              paste0(colnames(agg), ":"), agg[1, ],
              digits, agg[2, ], digits, agg[3, ], digits, agg[4, ]),
      sep = "")
  cat("\nUse plot() for the trajectory, summary() for per-group statistics.\n")
  invisible(x)
}

#' @rdname entropy_trajectory
#' @export
summary.net_entropy_trajectory <- function(object, ...) {
  tr <- object$trajectory
  agg <- lapply(split(tr, tr$group), function(d) {
    data.frame(
      group     = d$group[1L],
      windows   = nrow(d),
      mean      = mean(d$entropy),
      sd        = stats::sd(d$entropy),
      min       = min(d$entropy),
      max       = max(d$entropy),
      first     = d$entropy[1L],
      last      = d$entropy[nrow(d)],
      change    = d$entropy[nrow(d)] - d$entropy[1L],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, agg)
  rownames(out) <- NULL
  out
}

#' @rdname entropy_trajectory
#' @export
plot.net_entropy_trajectory <- function(x, normalized = FALSE, span = 0.4,
                                        title = "Transition entropy over time",
                                        iter = 200L, ci_level = 0.95,
                                        seed = NULL, ...) {
  .assert(
    "`iter` must be a single whole number of 0 or more" =
      is.numeric(iter) && length(iter) == 1L && is.finite(iter) &&
      iter >= 0 && iter == round(iter) && iter <= .Machine$integer.max,
    "`ci_level` must be a single number between 0 and 1" =
      is.numeric(ci_level) && length(ci_level) == 1L && ci_level > 0 &&
      ci_level < 1)
  iter <- as.integer(iter)
  tr <- x$trajectory
  measure <- if (normalized) "entropy_norm" else "entropy"
  tr$y <- tr[[measure]]
  ylab <- if (normalized) "Normalised entropy" else
    sprintf("Entropy (%s per transition)", .te_unit(x$base))
  xlab <- if (inherits(tr$time, "POSIXct")) "Time" else
    if (inherits(tr$time, "Date")) "Date" else
      if (is.null(x$time_col)) "Row of the event ending the transition" else
        x$time_col

  n_groups <- length(unique(tr$group))
  single <- n_groups == 1L
  # The groups (clusters, conditions) take the Okabe-Ito colours the states
  # leave, as the clusters of an mcml do, so a group is never drawn in the
  # colour of a state.
  # Yellow comes last: a thin line in it is hard to see on white.
  group_colours <- setdiff(.okabe_ito[c(1:3, 5:9, 4)],
                           unname(x$state_palette))
  # More groups than those colours: one panel per group, all in one colour,
  # instead of a colour scale that cannot cover them. When the states take
  # every colour, the groups are told apart by their panels alone, drawn in
  # black.
  faceted <- n_groups > max(length(group_colours), 1L)
  if (!length(group_colours)) group_colours <- "#000000"
  tr$colour_key <- if (faceted) tr$group[1L] else tr$group
  keys <- sort(unique(tr$colour_key))
  group_colours <- stats::setNames(group_colours[seq_along(keys)], keys)

  # The trend of each group is a loess curve on a grid of 80 times. Each local
  # quadratic uses floor(span x windows) neighbours, and the farthest gets
  # tricube weight 0: with 4 neighbours the fit interpolates (residual df 0,
  # residual scale Inf or NaN depending on the platform's rounding), so a
  # trend needs span x windows of at least 5; a group with
  # fewer windows, or whose fit still warns, keeps its windows as points and
  # a plain line, and is named, rather than losing its curve (and, with one
  # window, everything) silently.
  groups <- unique(tr$group)
  # Lists over the groups are looked up by position: a group label can be
  # "", which `[[` cannot find by name.
  at <- function(g) match(g, groups)
  grids <- lapply(groups, function(g) {
    times <- as.numeric(tr$time[tr$group == g])
    seq(min(times), max(times), length.out = 80L)
  })
  # `partial = TRUE` (a bootstrap draw) keeps NA where the grid runs past
  # the draw's own windows; the observed trend covers its whole grid.
  # A fitted trend is a numeric vector; a trend that is not fitted is the
  # reason, a string: "few" (too few windows), or loess's own warning (a
  # near-singular neighbourhood). The fit stops at that warning, since loess
  # can go on to fail outright (degenerate times), and the warning is
  # reported by the plot rather than passed on raw: the observed group is
  # drawn as its windows and named, a bootstrap draw is left out of the band
  # and counted.
  trend_of <- function(times, values, grid, partial = FALSE) {
    if (length(values) * span < 5 - 1e-8) return("few")
    fitted <- tryCatch(
      stats::predict(stats::loess(values ~ times, span = span),
                     newdata = data.frame(times = grid)),
      warning = function(w) sprintf("loess warned: %s", conditionMessage(w)))
    if (is.character(fitted)) return(fitted)
    if (!partial && anyNA(fitted)) return("the fit does not span the windows")
    as.numeric(fitted)
  }
  trends <- lapply(groups, function(g) {
    own <- tr$group == g
    trend_of(as.numeric(tr$time[own]), tr$y[own], grids[[at(g)]])
  })
  fitted_trend <- vapply(trends, is.numeric, logical(1))
  smoothed <- groups[fitted_trend]
  sparse <- groups[!fitted_trend & vapply(trends, identical, logical(1),
                                          "few")]
  unfit <- setdiff(groups, c(smoothed, sparse))
  windows <- table(factor(tr$group, levels = groups))
  if (length(unfit) > 0L) {
    warning(warningCondition(sprintf(paste(
      "loess could not fit a trend line to %s, so %s drawn as windows only.",
      "A larger `span`, or a smaller `window` in entropy_trajectory(), may",
      "give a curve."),
      paste(sprintf("%s (%d windows; %s)", unfit,
                    as.integer(windows[at(unfit)]),
                    unlist(trends[at(unfit)])), collapse = ", "),
      if (length(unfit) == 1L) "it is" else "they are"),
      class = "nestimate_trend_not_fitted", call = NULL))
  }
  if (length(sparse) > 0L) {
    counts <- as.integer(windows[at(sparse)])
    named <- sprintf("%s (%d window%s)", sparse, counts,
                     ifelse(counts == 1L, "", "s"))
    listed <- if (length(named) == 1L) named else
      paste(paste(named[-length(named)], collapse = ", "), "and",
            named[length(named)])
    warning(warningCondition(sprintf(paste(
      "%s %s too few windows for a trend line at span = %s (it needs %d);",
      "%s drawn as %s windows only. A smaller `window` in",
      "entropy_trajectory() or a larger `span` gives a curve."),
      listed, if (length(sparse) == 1L) "has" else "have", format(span),
      as.integer(ceiling(5 / span - 1e-8)),
      if (length(sparse) == 1L) "it is" else "they are",
      if (length(sparse) == 1L) "its" else "their"),
      class = "nestimate_sparse_trajectory", call = NULL))
  }

  as_time <- function(values) {
    if (inherits(tr$time, "POSIXct")) {
      as.POSIXct(values, origin = "1970-01-01", tz = attr(tr$time, "tzone"))
    } else if (inherits(tr$time, "Date")) {
      as.Date(values, origin = "1970-01-01")
    } else {
      values
    }
  }
  key_of <- function(g) tr$colour_key[match(g, tr$group)]
  trend <- do.call(rbind, lapply(smoothed, function(g) {
    data.frame(group = g, colour_key = key_of(g), time = grids[[at(g)]],
               y = trends[[at(g)]], stringsAsFactors = FALSE)
  }))

  # The band: the actors of each group are resampled with replacement, the
  # windows rebuilt from their transitions in time order, and the same loess
  # trend fitted; the band holds the central `ci_level` of those trends at
  # each time. Resampling whole actors keeps the dependence that overlapping
  # windows and an actor's own transitions carry, which a band from the loess
  # standard error ignores.
  band <- NULL
  if (iter > 0L && length(smoothed) > 0L && !is.null(x$stream)) {
    # with or without `seed`, the session's random stream is left as it was
    .local_seed(seed)
    stream <- x$stream
    by_actor_of <- lapply(smoothed, function(g) {
      split(which(stream$group == g), stream$actor[stream$group == g])
    })
    # Resampling actors measures how the trend varies between actors; a
    # group with one actor has no such variation (every resample is the
    # data), so it gets no band rather than one of zero width.
    lone <- smoothed[lengths(by_actor_of) < 2L]
    if (length(lone) > 0L) {
      warning(warningCondition(sprintf(paste(
        "%s %s one actor, so %s no confidence band: the band resamples",
        "actors."), paste(lone, collapse = ", "),
        if (length(lone) == 1L) "has" else "have",
        if (length(lone) == 1L) "it has" else "they have"),
        class = "nestimate_single_actor_band", call = NULL))
    }
    banded <- which(lengths(by_actor_of) >= 2L)
    per_group <- lapply(banded, function(k) {
      g <- smoothed[[k]]
      by_actor <- by_actor_of[[k]]
      draws <- lapply(seq_len(iter), function(r) {
        gi <- .te_draw_rows(by_actor, sample.int(length(by_actor),
                                                 length(by_actor),
                                                 replace = TRUE))
        windows_r <- .te_windows(stream, gi, x$window, x$step, x$base,
                                 warn = FALSE)
        trend_of(as.numeric(windows_r$time), windows_r[[measure]],
                 grids[[at(g)]], partial = TRUE)
      })
      # A draw whose trend could not be fitted is left out and counted.
      kept <- vapply(draws, is.numeric, logical(1))
      list(band = .te_band(g, draws[kept], iter, grids[[at(g)]],
                           trends[[at(g)]], ci_level, key_of(g)),
           dropped = sum(!kept))
    })
    band <- do.call(rbind, lapply(per_group, `[[`, "band"))
    dropped <- stats::setNames(
      vapply(per_group, `[[`, integer(1), "dropped"), smoothed[banded])
    if (any(dropped > 0L)) {
      warning(warningCondition(sprintf(paste(
        "The band leaves out the resamples whose trend could not be fitted",
        "(too few windows in the resample, or a loess warning): %s. At each",
        "time it uses the resamples that reach it, and it is drawn only where",
        "at least half of the %d do."),
        paste(sprintf("%s %d of %d", names(dropped)[dropped > 0L],
                      dropped[dropped > 0L], iter), collapse = ", "), iter),
        class = "nestimate_dropped_resamples", call = NULL))
    }
  }
  if (!is.null(trend)) trend$time <- as_time(trend$time)
  if (!is.null(band)) band$time <- as_time(band$time)

  in_smooth <- tr$group %in% smoothed
  # A line needs two windows; a one-window group is its point.
  joined <- tr$group %in% names(windows)[as.numeric(windows) >= 2]
  p <- ggplot2::ggplot(tr, ggplot2::aes(x = .data$time, y = .data$y,
                                        colour = .data$colour_key))
  if (!is.null(band)) {
    p <- p + ggplot2::geom_ribbon(
      data = band, ggplot2::aes(x = .data$time, ymin = .data$lower,
                                ymax = .data$upper, fill = .data$colour_key),
      inherit.aes = FALSE, alpha = 0.2, show.legend = FALSE)
  }
  if (!is.null(trend)) {
    p <- p + ggplot2::geom_line(data = trend, linewidth = 0.9)
  }
  p <- p +
    ggplot2::geom_line(data = tr[joined & !in_smooth, , drop = FALSE],
                       linewidth = 0.9) +
    # A dark outline keeps the pale palette colours (yellow) visible on white.
    ggplot2::geom_point(data = tr[!in_smooth, , drop = FALSE],
                        ggplot2::aes(fill = .data$colour_key), shape = 21,
                        size = 2, stroke = 0.4, colour = "grey20",
                        show.legend = length(sparse) > 0L) +
    # Colours are dealt over every group, including one drawn only as a
    # point, and the line and point keys share one legend.
    ggplot2::scale_colour_manual(values = group_colours, limits = keys,
                                 name = NULL) +
    ggplot2::scale_fill_manual(values = group_colours, limits = keys,
                               name = NULL) +
    ggplot2::labs(x = xlab,
      y = ylab, title = title,
      subtitle = sprintf("Sliding window: %d transitions, step %d%s",
                         x$window, x$step,
                         if (is.null(band)) "" else sprintf(
                           "; band: %.0f%% of %d resamples of the actors",
                           100 * ci_level, iter))) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = if (single || faceted) "none" else
                     "bottom")
  if (faceted) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$group))
  # With several groups in one panel, each is named at its last window, so a
  # group is found by its label and not by its colour alone.
  if (!single && !faceted) {
    room_for_labels <- if (inherits(tr$time, "POSIXct")) {
      function(e) ggplot2::scale_x_datetime(expand = e)
    } else if (inherits(tr$time, "Date")) {
      function(e) ggplot2::scale_x_date(expand = e)
    } else {
      function(e) ggplot2::scale_x_continuous(expand = e)
    }
    ends <- do.call(rbind, lapply(groups, function(g) {
      if (g %in% smoothed) {
        own <- trend[trend$group == g, , drop = FALSE]
      } else {
        own <- tr[tr$group == g, c("group", "colour_key", "time", "y")]
      }
      own[which.max(as.numeric(own$time)), c("group", "time", "y"),
          drop = FALSE]
    }))
    # Labels that would print over each other are moved apart vertically, by
    # at least 4% of the drawn range, keeping their order.
    gap <- 0.04 * diff(range(c(tr$y, band$lower, band$upper)))
    ends <- ends[order(ends$y), , drop = FALSE]
    ends$y <- Reduce(function(previous, y) max(y, previous + gap), ends$y,
                     accumulate = TRUE)
    p <- p +
      ggplot2::geom_text(data = ends, ggplot2::aes(x = .data$time,
                                                   y = .data$y,
                                                   label = .data$group),
                         inherit.aes = FALSE, colour = "grey20",
                         hjust = -0.15, size = 3.5) +
      room_for_labels(ggplot2::expansion(mult = c(0.03, 0.14)))
  }
  p
}

# ---- entropy_bayes() ----

#' @noRd
.te_extract_counts <- function(x) {
  if (is.matrix(x) && is.numeric(x)) {
    if (any(x < 0) || any(x != floor(x))) {
      stop(errorCondition(
        paste0(
          "Bayesian entropy estimation needs transition COUNTS ",
          "(non-negative whole numbers), not probabilities. Supply a ",
          "count matrix, a frequency network ",
          "(build_network(method = 'frequency')), or sequence data."),
        class = "nestimate_bad_input", call = NULL))
    }
    if (is.null(rownames(x))) {
      dimnames(x) <- list(paste0("S", seq_len(nrow(x))),
                          paste0("S", seq_len(nrow(x))))
    }
    return(x)
  }
  if (inherits(x, "tna")) return(.te_tna_counts(x))
  if (inherits(x, "netobject") || inherits(x, "cograph_network")) {
    return(.te_network_counts(x))
  }
  if (is.data.frame(x) ||
      (is.matrix(x) && (is.character(x) || is.logical(x)))) {
    if (is.data.frame(x)) {
      .refuse_undeclared_roles(x, "Reading sequences", via_network = TRUE,
                               reads_onehot = TRUE)
    }
    return(build_network(as.data.frame(x, stringsAsFactors = FALSE),
                         method = "frequency")$weights)
  }
  stop(errorCondition(
    paste0(
      "'x' must be a count matrix, a netobject / cograph_network / tna ",
      "object, or a sequence data.frame."),
    class = "nestimate_bad_input", call = NULL))
}

# Counts of a network, decided by its declared method, never by its values:
# whole-number weights can be probabilities (a deterministic chain) or scaled
# counts. A sequence network with its data is recounted by the estimator's own
# per-sequence counting, which honours start/end states, concatenation, windows
# and one-hot units. Weights are read as counts only from an unscaled count
# network without data, or a network with no declared method.
#' @noRd
.te_network_counts <- function(x) {
  w <- x$weights
  method <- x$method %||% x$meta$tna$method
  if (isTRUE(method %in% .association_methods)) {
    stop(errorCondition(sprintf(paste(
      "This \"%s\" network holds associations between variables, not",
      "transitions. Pass sequence data or a frequency network."), method),
      class = "nestimate_bad_input", call = NULL))
  }
  declared <- is.character(method) && length(method) == 1L
  if (!declared && identical(x$meta$source, "tna")) {
    # a cograph conversion of a tna model: its sequences count only when they
    # reproduce its weights (windows and settings are not kept)
    counts <- .tna_conversion_counts(x)
    if (is.null(counts)) {
      stop(errorCondition(paste(
        "This network was converted from a tna model, and its sequences do not",
        "reproduce its weights (windows, scaling or other settings were lost).",
        "Pass the tna model itself or the sequences."),
        class = "nestimate_bad_input", call = NULL))
    }
    return(counts)
  }
  params <- x$params
  count_method <- if (declared) {
    .resampling_method(.resolve_method_alias(method), params)
  }
  states <- rownames(w)
  if (isTRUE(count_method %in% c("relative", "frequency", "co_occurrence")) &&
      is.data.frame(x$data) && nrow(x$data) > 0L && !is.null(states)) {
    # raw counts: neither row normalisation nor 1 / length weighting
    params$weighted <- NULL
    counting <- if (count_method == "co_occurrence") "co_occurrence" else
      "frequency"
    data <- .resampling_transition_data(x$data, x$metadata, params)
    per <- .precompute_per_sequence(data, counting, params, states)
    return(matrix(colSums(per), nrow = length(states), byrow = TRUE,
                  dimnames = list(states, states)))
  }
  unscaled <- is.null(x$scaling) || identical(x$scaling, "none")
  counts_held <- !declared ||
    (isTRUE(count_method %in% c("frequency", "co_occurrence", "reverse")) &&
       !.counts_are_relative(count_method, params) &&
       !isTRUE(.param_get(params, "weighted", FALSE)))
  if (counts_held && unscaled && is.matrix(w) && is.numeric(w) &&
      all(w >= 0) && all(w == floor(w)) && sum(w) > 0) {
    return(w)
  }
  stop(errorCondition(paste0(
    "Cannot recover transition counts from this ",
    if (declared) sprintf("\"%s\" ", method) else "",
    "network: its weights are not counts, and only a relative or frequency ",
    "network is recounted from its sequences. Supply a frequency network (build_network(method = 'frequency')), ",
    "a count matrix, or the sequence data."),
    class = "nestimate_bad_input", call = NULL))
}

# A tna model declares its type. An unscaled model of a counting type holds
# its counts. A relative or scaled model with no other settings is recounted
# from its sequences, decoded through its labels; one with windows or other
# settings cannot be replayed here and is refused, as is attention or gap.
#' @noRd
.te_tna_counts <- function(x) {
  w <- x$weights
  type <- attr(x, "type") %||% "relative"
  scaling <- attr(x, "scaling")
  unscaled <- length(scaling) == 0L || identical(scaling, "none")
  params <- attr(x, "params")
  # weighted models divide each sequence's counts by its length
  weighted <- isTRUE(params$weighted)
  if (unscaled && !weighted &&
      type %in% c("frequency", "co-occurrence", "reverse", "n-gram") &&
      is.matrix(w) && all(w >= 0) && all(w == floor(w)) && sum(w) > 0) {
    return(w)
  }
  # weighting changes the estimate, not the sequences, so a weighted model is
  # recounted from them like a relative one
  plain <- !isTRUE(params$windowed) &&
    length(setdiff(names(params), c("windowed", "weighted"))) == 0L
  labels <- x$labels %||% rownames(w)
  if (!type %in% c("relative", "frequency") || !plain || is.null(x$data) ||
      is.null(labels)) {
    stop(errorCondition(sprintf(paste(
      "Cannot recover transition counts from this tna model (type \"%s\"%s):",
      "its weights are not counts and its settings cannot be replayed. Supply",
      "an unscaled frequency model (tna::ftna()) or the sequence data."),
      type, if (plain) "" else ", windowed or with settings"),
      class = "nestimate_bad_input", call = NULL))
  }
  data <- unclass(x$data)
  decoded <- matrix(labels[data], nrow = nrow(data),
                    dimnames = list(NULL, colnames(data) %||%
                                      paste0("T", seq_len(ncol(data)))))
  decoded <- as.data.frame(decoded, stringsAsFactors = FALSE)
  cw <- build_network(decoded, method = "frequency",
                      state_cols = names(decoded))$weights
  missing <- setdiff(labels, rownames(cw))
  if (length(missing) > 0L) {
    out <- matrix(0, length(labels), length(labels),
                  dimnames = list(labels, labels))
    out[rownames(cw), colnames(cw)] <- cw
    cw <- out
  }
  cw[labels, labels, drop = FALSE]
}

#' Estimate transition entropy with Bayesian credible intervals
#'
#' @description
#' `entropy_bayes()` adds credible intervals to the entropy measures from
#' [transition_entropy()] and the edge decomposition from [entropy_network()].
#' Each row of the transition count matrix receives an independent Dirichlet
#' posterior built from observed counts plus `prior`. Monte Carlo draws from
#' these posteriors propagate count uncertainty into the entropy rate,
#' stationary entropy, redundancy, each state's branching entropy and
#' stationary probability, and each edge's entropy contribution. Each quantity
#' is summarized by its posterior mean and an equal-tailed credible interval.
#'
#' The function recovers counts from a network, a `tna` model, a count matrix,
#' or sequence data, and it returns one result per group for grouped inputs. In
#' practice, it filters out unstable estimates whose contributions rest on
#' sparse observations and flags an edge as credible only when its share of the
#' entropy rate credibly exceeds `min_share`. The pruned network retains only
#' those credible edges. The model assumes transitions are independent draws
#' from each row of a first-order Markov chain, whereas testing whether a
#' first-order chain fits the data is a separate task handled by
#' [markov_order_test()].
#'
#' @details
#' A simple example clarifies the credibility rule before looking at the full
#' posterior. Suppose a transition has an observed count of `0`, so it receives
#' only prior mass. With `prior > 0`, every posterior draw has strictly
#' positive transition probabilities, so edge contributions are strictly
#' positive and an interval excluding zero would mark every edge as credible.
#'
#' Using `share_lower > min_share` avoids that artifact by testing whether an
#' edge credibly carries more than `min_share` of the entropy rate `h(P)`.
#' Unobserved transitions are omitted from the edge table and from both
#' returned networks, yet their prior mass still enters each draw's entropy
#' rate in the denominator of `share`. As a result, the posterior mean shares
#' of reported edges sum to less than `1`, and more so when counts are sparse.
#' For example, on the first 300 events of `group_regulation_long` (49 observed
#' transitions, `prior = 0.5`), the posterior mean shares sum to about `0.90`.
#'
#' ## Comparison with plug-in estimates
#'
#' The posterior mean entropy rate differs from the plug-in estimate of
#' [transition_entropy()] for two opposing reasons. Adding `prior` pulls each
#' row toward a uniform distribution, which raises the entropy, whereas
#' averaging over the posterior lowers it. Which effect dominates depends on
#' the data; on the first 200 events of `group_regulation_long`, the posterior
#' mean exceeds the plug-in value. Differences are largest for sparse counts
#' and vanish as counts grow.
#'
#' @param x Transition counts or a fitted object to supply them. Supported
#'   inputs include a frequency network; a relative, frequency, or co-occurrence
#'   network carrying its underlying data (recounted with the network's start and
#'   end states, concatenation, windows, and one-hot units); a one-hot network
#'   from [build_network()] with its data recounted the same way; an unscaled
#'   frequency, co-occurrence, or reverse network without data whose weights are
#'   counts; a network without a declared method whose weights are non-negative
#'   whole numbers; a `tna` model; a count matrix of non-negative whole numbers;
#'   or wide sequence data (data frame or character matrix) with a numbered run
#'   of positions (`T1`, `T2`, ...), where other columns are set aside with a
#'   message. A [wtna()] result is read in the same way, except one built with
#'   `method = "both"`. For wide data without such a run, pass a network from
#'   [build_network()]. When a network declares its method, the counts are read
#'   from that method and never guessed from the values, so a scaled or relative
#'   network is recounted from its data. Association networks, probability
#'   matrices, single-state networks, networks with no observed transitions, and
#'   networks whose counts cannot be recovered are rejected. Networks built with
#'   `actor_weight` are rejected because the posterior requires pooled counts
#'   rather than reweighted ones. A grouped network or `group_tna` object (read
#'   as the networks it converts to) returns one result per group. For `print()`
#'   and `plot()`, pass a result from `entropy_bayes()`, with `print()` also
#'   accepting a grouped result.
#' @param prior Positive Dirichlet concentration added to every cell of the
#'   count matrix. The default is `0.5` (Jeffreys prior). It sets how strongly
#'   sparse rows are pulled toward uniform transition probabilities.
#' @param draws Number of Monte Carlo posterior draws, at least `100`. The
#'   default is `4000`. Larger values reduce Monte Carlo noise in the means,
#'   standard deviations, and quantiles at higher runtime.
#' @param ci Credible interval mass strictly between `0` and `1`. The default
#'   is `0.95`. Raising it widens the reported intervals; lowering it narrows
#'   them.
#' @param min_share Credibility threshold as a proportion in `[0, 1)`. An edge
#'   is credible when the lower bound of its share of the entropy rate
#'   (`share_lower`) is greater than `min_share`. The default is `0.01`,
#'   requiring the edge to credibly account for more than 1% of the entropy rate.
#' @param base Logarithm base that sets the measurement unit, given as any
#'   finite number greater than `1`. The default is `2` for bits. Changing `base`
#'   rescales entropies and edge contributions without changing credibility
#'   decisions.
#' @param seed Optional integer seed for reproducible draws. The default is
#'   `NULL`. When supplied, the session's own random stream is restored to its
#'   prior state, and each group in a grouped object uses the same seed.
#' @param digits Decimal places used for chain-level estimates in `print()` for
#'   an ungrouped result. The default is `3`. Grouped results always print with
#'   three decimal places.
#' @param ... Unused extra arguments passed to `print()`, `summary()`, or
#'   `plot()`.
#' @param object A result from `entropy_bayes()` passed to `summary()`.
#' @param table Which table `summary()` returns: `"edges"` (default) for one
#'   row per edge, or `"chain"` for one row per chain-level quantity
#'   (`entropy_rate`, `stationary_entropy`, `redundancy`).
#' @param top The most edges that `plot()` shows, those with the largest
#'   posterior mean contributions. The default is `25`.
#' @param title Plot title used by `plot()`. The default is
#'   `"Bayesian edge entropy contributions"`.
#' @return
#' A result object, or a named list of such objects with one entry per group
#' for grouped inputs. Calling `print()` displays the posterior mean and
#' credible interval for entropy rate, stationary entropy, and redundancy,
#' along with the count of credible edges (or each group's entropy rate for a
#' grouped result), and returns its input invisibly. Calling `summary()`
#' returns a data frame of edges (`table = "edges"`) or chain-level quantities
#' (`table = "chain"`), with grouped results stacked under a `group` column.
#' Calling `plot()` returns a `ggplot` forest plot of the top edges by
#' posterior mean contribution (faceted by group for grouped results), coloring
#' credible edges in Okabe-Ito blue and unstable edges in grey with a dashed
#' reference line at `min_share` times the posterior mean entropy rate. Because
#' `credible` is evaluated on each draw's share while the dashed line plots
#' that threshold on the contribution scale, the line serves as a visual guide
#' rather than the decision rule.
#'
#' ## Object fields
#'
#' * `summary`: Data frame with one row per chain-level quantity
#'   (`entropy_rate`, `stationary_entropy`, `redundancy`) and columns `mean`,
#'   `sd`, `ci_lower`, and `ci_upper`.
#' * `states`: Data frame with one row per state containing `state`, branching
#'   entropy columns for the posterior mean, standard deviation, and interval
#'   limits (`row_entropy`, `row_entropy_sd`, `row_entropy_lower`,
#'   `row_entropy_upper`), and stationary probability columns (`stationary`,
#'   `stationary_lower`, `stationary_upper`).
#' * `edges`: Data frame with one row per observed transition, ordered from
#'   largest to smallest `contribution`, containing `from`, `to`, `count`,
#'   contribution summary columns (`contribution`, `sd`, `ci_lower`,
#'   `ci_upper`), share summary columns (`share`, `share_lower`,
#'   `share_upper`), and logical `credible` (`share_lower > min_share`). The
#'   share is the contribution divided by the entropy rate of the same draw, a
#'   proportion. Each edge's contribution is
#'   `pi_i * P_{ij} * log_b(1 / P_{ij})` in `base` units.
#' * `network`: Network object containing all observed edges at their posterior
#'   mean contributions, styled with vermilion edges, two-digit labels, no
#'   minimum-weight pruning, and node rings showing posterior mean stationary
#'   probabilities.
#' * `model`: Pruned network object holding posterior mean contributions where
#'   `credible` is `TRUE` and `0` elsewhere, using the same styling as
#'   `network`.
#' * `draws_entropy_rate`: Numeric vector of posterior draws of the entropy
#'   rate for further analysis or plotting.
#' * `prior`, `draws`, `ci`, `min_share`, `base`: Settings used to fit the
#'   model.
#' * `states_names`: Character vector of state names.
#' @references
#' Cover, T.M. & Thomas, J.A. (2006). _Elements of Information Theory_, 2nd ed.
#' Wiley.
#' @seealso
#' `transition_entropy`, `entropy_network`, `bayes_compare`
#' @examples
#' net <- build_network(group_regulation_long, method = "relative",
#'                      actor = "Actor", action = "Action", time = "Time")
#' eb <- entropy_bayes(net, draws = 200, seed = 1)
#' eb
#' summary(eb)
#' plot(eb)
#'
#' @export
entropy_bayes <- function(x, prior = 0.5, draws = 4000, ci = 0.95,
                          min_share = 0.01, base = 2, seed = NULL) {
  # a group_tna is read as the netobject_group it converts to, as the
  # siblings read it; a single tna model keeps its own count reader
  if (inherits(x, "group_tna")) x <- .tna_input(x, "entropy_bayes()")
  # the posterior rests on the pooled counts, not reweighted ones
  .refuse_shaped_network(x, "entropy_bayes()", what = "actor_weight")
  if (inherits(x, "netobject_group")) {
    out <- lapply(x, function(net) {
      entropy_bayes(net, prior = prior, draws = draws, ci = ci,
                    min_share = min_share, base = base, seed = seed)
    })
    class(out) <- c("net_entropy_bayes_group", "list")
    return(out)
  }

  .assert(
    is.numeric(prior), length(prior) == 1L, prior > 0,
    is.numeric(draws), length(draws) == 1L, draws >= 100,
    is.numeric(ci), length(ci) == 1L, ci > 0, ci < 1,
    is.numeric(min_share), length(min_share) == 1L,
    min_share >= 0, min_share < 1
  )
  .te_check_base(base)
  if (!is.null(seed)) .local_seed(seed)

  counts <- .te_extract_counts(x)
  states <- rownames(counts)
  n      <- nrow(counts)
  if (n < 2L) {
    stop(errorCondition(paste0(
      "entropy_bayes() needs at least two states: a one-state chain has ",
      "entropy rate 0 with certainty, and no edge has a share of it."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (sum(counts) == 0) {
    stop(errorCondition(paste0(
      "entropy_bayes() found no observed transition (no sequence has two ",
      "adjacent observed states), so there is no edge to estimate."),
      class = "nestimate_bad_input", call = NULL))
  }
  draws  <- as.integer(draws)

  ## Posterior: independent Dirichlet(counts + prior) per row, sampled via
  ## normalized Gamma draws; array is n x n x draws, filled column-major so
  ## rep(alpha, draws) lays one full matrix per slice.
  alpha <- counts + prior
  A  <- array(stats::rgamma(n * n * draws, shape = rep(as.vector(alpha), draws)),
              dim = c(n, n, draws))
  rs <- apply(A, c(1, 3), sum)                                # n x draws
  P  <- A / aperm(array(rs, c(n, draws, n)), c(1, 3, 2))
  S  <- -log(P, base = base)                                  # P > 0 a.s.
  H  <- apply(P * S, c(1, 3), sum)                            # row entropy
  pi_mat <- vapply(seq_len(draws),
                   function(d) .mpt_stationary(P[, , d]), numeric(n))
  h    <- colSums(pi_mat * H)                                 # entropy rate
  H_pi <- colSums(-pi_mat * log(pi_mat, base = base))
  red  <- H_pi - h
  Cn   <- P * S * aperm(array(pi_mat, c(n, draws, n)), c(1, 3, 2))
  Shr  <- Cn / aperm(array(matrix(h, n, draws, byrow = TRUE),
                           c(n, draws, n)), c(1, 3, 2))       # share of h

  lo <- (1 - ci) / 2
  hi <- 1 - lo
  qs <- function(v) c(mean(v), stats::sd(v),
                      stats::quantile(v, c(lo, hi), names = FALSE))

  chain <- t(vapply(list(entropy_rate = h, stationary_entropy = H_pi,
                         redundancy = red), qs, numeric(4)))
  chain_df <- data.frame(
    quantity = rownames(chain),
    mean = chain[, 1], sd = chain[, 2],
    ci_lower = chain[, 3], ci_upper = chain[, 4],
    row.names = NULL, stringsAsFactors = FALSE
  )

  Hq  <- apply(H, 1, qs)                                      # 4 x n
  piq <- apply(pi_mat, 1, qs)
  states_df <- data.frame(
    state = states,
    row_entropy = Hq[1, ], row_entropy_sd = Hq[2, ],
    row_entropy_lower = Hq[3, ], row_entropy_upper = Hq[4, ],
    stationary = piq[1, ],
    stationary_lower = piq[3, ], stationary_upper = piq[4, ],
    row.names = NULL, stringsAsFactors = FALSE
  )

  ## Edge table restricted to observed transitions - unobserved cells carry
  ## only prior mass and are reported nowhere.
  obs <- which(counts > 0, arr.ind = TRUE)
  edge_draws  <- matrix(Cn[cbind(rep(obs[, 1], draws), rep(obs[, 2], draws),
                                 rep(seq_len(draws), each = nrow(obs)))],
                        nrow = nrow(obs))
  share_draws <- matrix(Shr[cbind(rep(obs[, 1], draws), rep(obs[, 2], draws),
                                  rep(seq_len(draws), each = nrow(obs)))],
                        nrow = nrow(obs))
  eq <- apply(edge_draws, 1, qs)
  sq <- apply(share_draws, 1, qs)
  edges_df <- data.frame(
    from = states[obs[, 1]],
    to   = states[obs[, 2]],
    count = counts[obs],
    contribution = eq[1, ], sd = eq[2, ],
    ci_lower = eq[3, ], ci_upper = eq[4, ],
    share = sq[1, ], share_lower = sq[3, ], share_upper = sq[4, ],
    row.names = NULL, stringsAsFactors = FALSE
  )
  edges_df$credible <- edges_df$share_lower > min_share
  edges_df <- edges_df[order(-edges_df$contribution), ]
  rownames(edges_df) <- NULL

  ## Posterior-mean entropy network (all observed edges) and the pruned
  ## stable model, both carrying the entropy house style.
  M <- apply(Cn, c(1, 2), mean)
  M[counts == 0] <- 0
  dimnames(M) <- list(states, states)
  network <- .wrap_netobject(M, data = NULL, method = "entropy",
                             directed = TRUE)
  cred_mat <- matrix(FALSE, n, n, dimnames = dimnames(M))
  cred_mat[cbind(match(edges_df$from, states),
                 match(edges_df$to, states))] <- edges_df$credible
  Mp <- M * cred_mat
  model <- .wrap_netobject(Mp, data = NULL, method = "entropy",
                           directed = TRUE)
  pi_mean <- rowMeans(pi_mat)
  style <- list(minimum = 0, edge_label_digits = 2, edge_color = "#D55E00",
                donut_fill = as.numeric(pi_mean), donut_empty = FALSE,
                tna_styling = TRUE, psych_styling = FALSE)
  ep <- list(base = base, weight = "contribution",
             entropy_rate = mean(h), stationary = stats::setNames(pi_mean, states))
  network$params <- ep
  model$params   <- ep
  network$meta$splot <- list(defaults = style)
  model$meta$splot   <- list(defaults = style)
  # the styling replaced the contract: restore the source network's colours
  network <- .stamp_node_fill(.carry_state_colors(network, x))
  model   <- .stamp_node_fill(.carry_state_colors(model, x))

  structure(
    list(
      summary            = chain_df,
      states             = states_df,
      edges              = edges_df,
      network            = network,
      model              = model,
      draws_entropy_rate = h,
      prior              = prior,
      draws              = draws,
      ci                 = ci,
      min_share          = min_share,
      base               = base,
      states_names       = states
    ),
    class = "net_entropy_bayes"
  )
}

#' @rdname entropy_bayes
#' @export
print.net_entropy_bayes <- function(x, digits = 3, ...) {
  unit <- .te_unit(x$base)

  cat(sprintf(
    "Bayesian Transition Entropy (%d states, %s; Dirichlet prior %.2g, %d draws)\n\n",
    length(x$states_names), unit, x$prior, x$draws))
  s <- x$summary
  cat(sprintf("  %-19s %.*f [%.*f, %.*f]\n",
              paste0(s$quantity, ":"),
              digits, s$mean, digits, s$ci_lower, digits, s$ci_upper),
      sep = "")
  n_cred <- sum(x$edges$credible)
  cat(sprintf(
    "\nEdges: %d observed; %d credible (share of h(P) credibly > %g%%).\n",
    nrow(x$edges), n_cred, 100 * x$min_share))
  cat("Use summary() for the edge table and plot() for the posterior.\n")
  invisible(x)
}

#' @rdname entropy_bayes
#' @export
print.net_entropy_bayes_group <- function(x, ...) {
  cat(sprintf("Bayesian Transition Entropy - %d groups: %s\n\n",
              length(x), paste(names(x), collapse = ", ")))
  hs <- vapply(x, function(o) {
    s <- o$summary
    sprintf("%.3f [%.3f, %.3f]",
            s$mean[1], s$ci_lower[1], s$ci_upper[1])
  }, character(1))
  cat("Entropy rate per group (posterior mean [CI]):\n")
  cat(sprintf("  %-12s %s\n", paste0(names(hs), ":"), hs), sep = "")
  invisible(x)
}

#' @rdname entropy_bayes
#' @export
summary.net_entropy_bayes_group <- function(object, table = c("edges", "chain"), ...) {
  table <- match.arg(table)
  rows <- Map(function(o, g) {
    cbind(group = g, summary(o, table = table), stringsAsFactors = FALSE)
  }, object, names(object))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @rdname entropy_bayes
#' @export
plot.net_entropy_bayes_group <- function(x, top = 25,
                                         title = paste(
                                           "Bayesian edge entropy",
                                           "contributions"),
                                         ...) {
  first <- x[[1L]]
  df <- do.call(rbind, Map(function(o, g) {
    e <- utils::head(o$edges, top)
    data.frame(group = g, edge = paste(e$from, "->", e$to),
               contribution = e$contribution, ci_lower = e$ci_lower,
               ci_upper = e$ci_upper, credible = e$credible,
               stringsAsFactors = FALSE)
  }, x, names(x)))
  # one y order per panel: prefix each edge with its group, strip it on the
  # axis (assigning duplicate levels instead would merge the panels' orders)
  key <- paste0(df$group, "\r", df$edge)
  df$row <- factor(key, levels = rev(unique(key)))
  thresholds <- do.call(rbind, Map(function(o, g) {
    h <- o$summary$mean[o$summary$quantity == "entropy_rate"]
    data.frame(group = g, cut = o$min_share * h, stringsAsFactors = FALSE)
  }, x, names(x)))

  ggplot2::ggplot(df, ggplot2::aes(x = .data$contribution, y = .data$row,
                                   colour = .data$credible,
                                   shape = .data$credible)) +
    ggplot2::geom_vline(data = thresholds,
                        ggplot2::aes(xintercept = .data$cut),
                        linetype = "dashed", colour = "grey40",
                        linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$ci_lower,
                                        xmax = .data$ci_upper),
                           orientation = "y", width = 0.25, linewidth = 0.5) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::scale_y_discrete(labels = function(l) sub("^.*\r", "", l)) +
    ggplot2::scale_colour_manual(
      values = c("TRUE" = "#0072B2", "FALSE" = "grey60"),
      labels = c("TRUE" = "credible", "FALSE" = "unstable"), name = NULL) +
    ggplot2::scale_shape_manual(
      values = c("TRUE" = 16, "FALSE" = 1),
      labels = c("TRUE" = "credible", "FALSE" = "unstable"), name = NULL) +
    ggplot2::facet_wrap(ggplot2::vars(.data$group), scales = "free_y") +
    ggplot2::labs(
      x = sprintf("Contribution to h(P) (%s)", .te_unit(first$base)),
      y = NULL, title = title,
      subtitle = sprintf(
        "Posterior mean and %g%% CI; dashed line = %g%% of h(P)",
        100 * first$ci, 100 * first$min_share)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = "bottom")
}

#' @rdname entropy_bayes
#' @export
summary.net_entropy_bayes <- function(object, table = c("edges", "chain"), ...) {
  table <- match.arg(table)
  out <- if (identical(table, "edges")) object$edges else object$summary
  rownames(out) <- NULL
  out
}

#' @rdname entropy_bayes
#' @export
plot.net_entropy_bayes <- function(x, top = 25,
                                   title = "Bayesian edge entropy contributions",
                                   ...) {
  unit <- .te_unit(x$base)

  df <- utils::head(x$edges, top)
  ## ASCII arrow: a graphics device in a non-UTF8 locale cannot convert
  ## U+2192 and errors outright in grid's text measurement (mbcsToSbcs),
  ## rather than degrading. Matches the "A -> B" arrow notation the HON
  ## family already uses. Console-only arrows elsewhere are unaffected.
  df$edge <- factor(paste(df$from, "->", df$to),
                    levels = rev(paste(df$from, "->", df$to)))
  h_mean <- x$summary$mean[x$summary$quantity == "entropy_rate"]

  ggplot2::ggplot(df, ggplot2::aes(x = .data$contribution, y = .data$edge,
                                   colour = .data$credible)) +
    ggplot2::geom_vline(xintercept = x$min_share * h_mean,
                        linetype = "dashed", colour = "grey40",
                        linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$ci_lower,
                                        xmax = .data$ci_upper),
                           orientation = "y", width = 0.25, linewidth = 0.5) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::scale_colour_manual(
      values = c("TRUE" = "#0072B2", "FALSE" = "grey60"),
      labels = c("TRUE" = "credible", "FALSE" = "unstable"),
      name = NULL
    ) +
    ggplot2::labs(
      x = sprintf("Contribution to h(P) (%s)", unit),
      y = NULL, title = title,
      subtitle = sprintf(
        "Posterior mean and %g%% CI; dashed line = %g%% of h(P)",
        100 * x$ci, 100 * x$min_share)
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = "bottom")
}

#' @rdname transition_entropy
#' @export
print.net_transition_entropy <- function(x, digits = 3, ...) {
  unit <- .te_unit(x$base)

  cat(sprintf("Transition Entropy (%d states, %s; ceiling = %.3f)\n\n",
              length(x$states), unit, x$max_entropy))
  cat(sprintf("                          raw            normalised\n"))
  cat(sprintf("  Entropy rate    h(P)  = %.*f %-6s  %.3f\n",
              digits, round(x$entropy_rate, digits) + 0, unit,
              round(x$entropy_rate_norm, 3) + 0))
  cat(sprintf("  Stationary    H(pi)  = %.*f %-6s  %.3f\n",
              digits, round(x$stationary_entropy, digits) + 0, unit,
              round(x$stationary_entropy_norm, 3) + 0))
  cat(sprintf("  Redundancy   H(pi)-h = %.*f %-6s  %.3f\n",
              digits, round(x$redundancy, digits) + 0, unit,
              round(x$redundancy_norm, 3) + 0))
  cat(sprintf(paste0(
    "\nNormalised: h(P) and H(pi) are raw / log_%g(n_states) ",
    "(0 = deterministic, 1 = uniform);\n",
    "  redundancy is the relative redundancy (H(pi) - h(P)) / H(pi), ",
    "not raw / log_%g(n_states).\n"),
    x$base, x$base))
  invisible(x)
}

#' @rdname transition_entropy
#' @export
print.net_transition_entropy_group <- function(x, ...) {
  cat(sprintf("Transition Entropy - %d groups: %s\n\n",
              length(x), paste(names(x), collapse = ", ")))
  rates <- vapply(x, function(o) o$entropy_rate, numeric(1))
  cat("Entropy rate per group:\n")
  print(round(rates, 4))
  invisible(x)
}

#' @rdname transition_entropy
#' @export
summary.net_transition_entropy_group <- function(object,
                                                 table = c("states", "chain"),
                                                 ...) {
  table <- match.arg(table)
  if (identical(table, "states")) {
    per_state <- do.call(rbind, Map(function(o, g) {
      cbind(data.frame(group = g, stringsAsFactors = FALSE), summary(o))
    }, object, names(object)))
    rownames(per_state) <- NULL
    return(per_state)
  }
  rows <- Map(function(o, g) {
    data.frame(
      group                   = g,
      n_states                = length(o$states),
      entropy_rate            = o$entropy_rate,
      entropy_rate_norm       = o$entropy_rate_norm,
      stationary_entropy      = o$stationary_entropy,
      stationary_entropy_norm = o$stationary_entropy_norm,
      redundancy              = o$redundancy,
      unit                    = .te_unit(o$base),
      stringsAsFactors = FALSE
    )
  }, object, names(object))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @rdname transition_entropy
#' @export
plot.net_transition_entropy_group <- function(x,
                                              title = "Transition Entropy",
                                              fill  = "#0072B2",
                                              ...) {
  base <- x[[1L]]$base
  bars <- do.call(rbind, Map(function(o, g) {
    data.frame(group = g, state = o$states, row_entropy = o$row_entropy,
               width = o$stationary / max(o$stationary),
               stringsAsFactors = FALSE)
  }, x, names(x)))
  bars$state <- factor(bars$state, levels = unique(bars$state))
  lines <- do.call(rbind, Map(function(o, g) {
    data.frame(group = g, entropy_rate = o$entropy_rate,
               ceiling = log(length(o$states), base = o$base),
               stringsAsFactors = FALSE)
  }, x, names(x)))
  lines$rate_label <- sprintf("h(P) = %.3f", lines$entropy_rate)

  ggplot2::ggplot(bars, ggplot2::aes(x = .data$state, y = .data$row_entropy,
                                     width = .data$width)) +
    ggplot2::geom_col(fill = fill, alpha = 0.85) +
    ggplot2::geom_hline(data = lines,
                        ggplot2::aes(yintercept = .data$entropy_rate),
                        linetype = "dashed", colour = "#D55E00",
                        linewidth = 0.6) +
    ggplot2::geom_hline(data = lines,
                        ggplot2::aes(yintercept = .data$ceiling),
                        linetype = "dotted", colour = "grey30",
                        linewidth = 0.4) +
    ggplot2::geom_text(data = lines,
                       ggplot2::aes(x = -Inf, y = .data$entropy_rate,
                                    label = .data$rate_label),
                       inherit.aes = FALSE, hjust = -0.05, vjust = -0.4,
                       colour = "#D55E00", size = 3.4) +
    ggplot2::facet_wrap(ggplot2::vars(.data$group)) +
    ggplot2::labs(x = "State",
                  y = sprintf("Row entropy (%s)", .te_unit(base)),
                  title = title,
                  subtitle = paste0(
                    "Bar width proportional to stationary probability; ",
                    "dotted line = ceiling log(n)")) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      axis.text.x        = ggplot2::element_text(angle = 30, hjust = 1),
      plot.title         = ggplot2::element_text(face = "bold")
    )
}

#' @rdname transition_entropy
#' @export
summary.net_transition_entropy <- function(object,
                                           table = c("states", "chain"),
                                           ...) {
  table <- match.arg(table)
  contrib  <- object$stationary * object$row_entropy
  total    <- object$entropy_rate
  pct      <- if (total > 0) 100 * contrib / total else contrib * 0

  per_state <- data.frame(
    state            = object$states,
    stationary       = unname(object$stationary),
    row_entropy      = unname(object$row_entropy),
    row_entropy_norm = unname(object$row_entropy_norm),
    contribution     = unname(contrib),
    contribution_pct = unname(pct),
    stringsAsFactors = FALSE
  )
  per_state <- per_state[order(-per_state$contribution_pct), ]
  rownames(per_state) <- NULL

  unit <- .te_unit(object$base)

  chain <- data.frame(
    quantity = c("entropy_rate h(P)",
                 "stationary H(pi)",
                 "redundancy H(pi)-h(P)",
                 sprintf("ceiling log_%g(n)", object$base)),
    raw        = c(object$entropy_rate,
                   object$stationary_entropy,
                   object$redundancy,
                   object$max_entropy),
    normalised = c(object$entropy_rate_norm,
                   object$stationary_entropy_norm,
                   object$redundancy_norm,
                   1),
    unit       = unit,
    stringsAsFactors = FALSE
  )

  if (identical(table, "chain")) chain else per_state
}


#' @rdname transition_entropy
#' @export
plot.net_transition_entropy <- function(x,
                                        title = "Transition Entropy",
                                        fill  = "#0072B2",
                                        ...) {
  unit <- .te_unit(x$base)

  n      <- length(x$states)
  H_max  <- log(n, base = x$base)

  df <- data.frame(
    state       = factor(x$states, levels = x$states),
    row_entropy = x$row_entropy,
    stationary  = x$stationary,
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(df, ggplot2::aes(x = .data$state,
                                   y = .data$row_entropy,
                                   width = .data$stationary /
                                     max(.data$stationary))) +
    ggplot2::geom_col(fill = fill, alpha = 0.85) +
    ggplot2::geom_hline(yintercept = x$entropy_rate,
                        linetype = "dashed", colour = "#D55E00",
                        linewidth = 0.6) +
    ggplot2::geom_hline(yintercept = H_max,
                        linetype = "dotted", colour = "grey30",
                        linewidth = 0.4) +
    ggplot2::annotate("text",
                      x = 0.6, y = x$entropy_rate,
                      label = sprintf("h(P) = %.3f", x$entropy_rate),
                      hjust = 0, vjust = -0.4,
                      colour = "#D55E00", size = 3.4) +
    ggplot2::annotate("text",
                      x = 0.6, y = H_max,
                      label = sprintf("log_%g(n) = %.3f", x$base, H_max),
                      hjust = 0, vjust = -0.4,
                      colour = "grey30", size = 3.2) +
    ggplot2::labs(x = "State",
                  y = sprintf("Row entropy (%s)", unit),
                  title    = title,
                  subtitle = "Bar width proportional to stationary probability") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      axis.text.x        = ggplot2::element_text(angle = 30, hjust = 1),
      plot.title         = ggplot2::element_text(face = "bold")
    )
}
