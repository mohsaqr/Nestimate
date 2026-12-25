#' Compute descriptive indices for each sequence
#'
#' @description
#' `sequence_metrics()` computes descriptive indices for each sequence in a
#' dataset: length and missingness, state composition and diversity, spell
#' durations, transitions, the fate of the initial state, the dominant and
#' emergent states, periodic recurrence, and structural complexity, plus the
#' integrative potential of favourable states when `favorable` is given. It
#' accepts a sequence network or grouped network from [build_network()], a
#' `tna` model, a wide table of positions, or the output of [prepare()] or
#' [extract_sequences()]. The indices follow `codyna::sequence_indices()`
#' (Saqr, Tikka, & L\enc{ó}{o}pez-Pernas, 2026).
#'
#' Each index describes a sequence as observed. Because spell, transition, and
#' recurrence indices rest on few positions in a short sequence, read them
#' beside `valid_n`. By default the function returns one row per sequence for
#' summarising, plotting, or modelling; when groups are compared, it tests
#' every numeric index across the groups by permutation. To study recurring
#' subsequences and how they relate to an outcome, see [sequence_patterns()]
#' and [pattern_outcome()].
#'
#' @details
#' Consider a single sequence recorded over six places:
#'
#' | Position | 1 | 2 | 3 | 4 | 5 | 6 |
#' |---|---|---|---|---|---|---|
#' | **State** | Read | Read | *missing* | Write | Write | Read |
#'
#' A **position** is one place in the sequence, corresponding to one state
#' column of the input data; there are `6` positions here. A position is
#' observed when it holds a state, and `5` are observed in this sequence, so
#' `valid_n` is `5`. A **spell** is an unbroken stretch of consecutive
#' observed positions in which the same state continues: the missing position
#' breaks the sequence into `3` spells, `Read` (`2` positions), `Write` (`2`),
#' and `Read` (`1`), giving a mean spell duration of `5/3` and a longest spell
#' of `2`. A **transition** is a move from one observed position to the
#' immediately adjacent observed position, even when the state stays the same.
#' This sequence has `3` transitions (`Read` to `Read` at positions `1-2`,
#' `Write` to `Write` at `4-5`, and `Write` to `Read` at `5-6`), of which one
#' changes the state, so `transition_rate` is `1/3`; because position `3` is
#' missing, it separates the first `Read` spell from `Write`, and that pair is
#' not a transition.
#'
#' Each sequence extends up to `p`, the position of its last observed state;
#' any positions after `p` are trailing padding and are ignored. Throughout,
#' `a` denotes the number of distinct states across the entire dataset rather
#' than within one sequence. Ties between states go to whichever comes first
#' in [sort()] order, unless noted otherwise. For a sequence with no observed
#' states, `valid_n` and `unique_states` are `0` and every other index is
#' `NA`. Unless another sequence is shown, worked examples below refer to
#' `A A B A`.
#'
#' ### Length
#'
#' * `valid_n`: Counts the observed positions in the sequence.
#' * `valid_proportion`: Gives `valid_n / p`, the share of positions up to the
#'   last observed state that are not missing.
#' * `unique_states`: Counts how many distinct states appear in the sequence.
#'
#' ### Spells
#'
#' * `mean_spell_duration`, `max_spell_duration`: Give the mean length and the
#'   greatest length among the sequence's spells, measured in positions. In
#'   `A A B A` the spells have lengths `2`, `1`, and `1`, giving a mean of
#'   `4/3` and a maximum of `2`.
#'
#' ### Composition
#'
#' * `longitudinal_entropy`: Measures how evenly the sequence is spread across
#'   the states of the dataset, from `0` (a single state throughout) to `1`
#'   (all `a` states visited equally often). It equals the Shannon entropy of
#'   the sequence's state shares divided by `log(a)`, or `0` when `a = 1`. A
#'   sequence that leaves out any state occurring in the data cannot reach
#'   `1`.
#' * `simpson_diversity`: Equals one minus the sum of squared state shares,
#'   which is the probability that two observed positions drawn at random with
#'   replacement hold different states.
#' * `dominant_state`, `dominant_proportion`, `dominant_max_spell`: Identify
#'   the most frequent state in the sequence, its share of the observed
#'   positions, and the length of its longest spell in positions.
#'
#' ### Transitions
#'
#' * `self_loop_tendency`, `transition_rate`: Give the share of transitions
#'   that remain in the same state and the share that switch to another state.
#'   The two sum to `1` and are `NA` when the sequence has no two adjacent
#'   observed positions.
#' * `transition_complexity`: Counts how many distinct state-changing
#'   transitions occur in the sequence (`A -> B` and `B -> A` count as two) as
#'   a share of the `a(a - 1)` possible directed switches. It is `0` when no
#'   transition changes state (including when no transition exists) and `NA`
#'   when the dataset holds only one state.
#'
#' ### Start and end
#'
#' * `first_state`, `last_state`: Record the first and the last observed state
#'   of the sequence.
#' * `initial_state_persistence`: Measures how far the opening spell extends
#'   across the sequence span, as the length of that first spell divided by
#'   `p` (`2/4` in `A A B A`).
#' * `initial_state_proportion`: Gives the share of all observed positions
#'   that hold the first state, including later returns after leaving it
#'   (`3/4` in `A A B A`).
#' * `initial_state_influence_decay`: Contrasts the presence of the first
#'   state near the start and near the end of the sequence, subtracting its
#'   share in the last third (positions `ceiling(2 * p / 3)` to `p`) from its
#'   share in the first third (positions `1` to `ceiling(p / 3)`). Missing
#'   positions count toward the length of each third (`-1` is possible only
#'   when leading positions are missing), and positive values indicate that
#'   the first state fades while negative values indicate that it grows
#'   (`2/2 - 1/2 = 0.5` in `A A B A`).
#'
#' ### Patterns
#'
#' * `emergent_state`: Names the state with the longest qualifying spell of at
#'   least `3` positions, or `NA` when none qualifies. Three kinds of spell of
#'   length `3` or more can qualify, with ties in length broken in this order:
#'   (1) any spell strictly longer than `dominant_max_spell` (if several tie,
#'   the earliest in the sequence wins); (2) the longest spell of the dominant
#'   state, provided the dominant state is not the first state; and (3) a
#'   later spell of the first state that is strictly more than half as long as
#'   the opening spell. Because rule (1) places no restriction on where the
#'   spell occurs, even the opening spell can win: in `A A A B B C B B`, the
#'   emergent state is `A`.
#' * `emergent_state_persistence`, `emergent_state_proportion`: Report the
#'   length in positions of the spell that qualified `emergent_state`,
#'   together with the share of all observed positions in the sequence that
#'   hold `emergent_state` across every one of its spells. In `B B A A A B B`,
#'   `A` qualifies with persistence `3` and proportion `3/7`.
#' * `cyclic_feedback_strength`: Measures how strongly states repeat at a
#'   regular lag. For every lag `l` from `2` to the width of the data minus
#'   `1`, it divides the number of observed positions whose state recurs `l`
#'   positions later by `p - l` (for `p > l`), and reports the maximum across
#'   lags (`0` when `p < 3` or the data have fewer than `3` state columns). A
#'   score of `1` does not always imply genuine oscillation: `A B A B` scores
#'   `1` at lag `2`, as do `A A A` and `A A B A`, whose first and last
#'   positions match at lag `3`.
#'
#' ### Composites
#'
#' * `integrative_potential`: Returned when `favorable` is supplied; gives the
#'   weighted share of observed positions holding a favourable state when each
#'   observed position index is raised to `omega` (Brzinsky-Fay, 2018).
#' * `complexity_index`: Combines diversity, switching, and variation in spell
#'   length as
#'   `0.4 * longitudinal_entropy + 0.4 * transition_rate + 0.2 * min(CV, 1)`,
#'   where `CV` is the standard deviation of the spell lengths divided by
#'   their mean. It lies between `0` and `1` (`0` for a sequence of a single
#'   spell, and `NA` when missing positions create multiple spells without
#'   leaving any transition) and differs from the geometric index of
#'   `TraMineR::seqici()` (Gabadinho et al., 2011).
#'
#' `emergent_state`, `cyclic_feedback_strength`, and the one-third windows of
#' `initial_state_influence_decay` follow `codyna`'s descriptive rules rather
#' than estimating a population parameter. On sequences without internal
#' missing gaps, the indices shared with `TraMineR` (`seqindic()`,
#' `seqistatd()`, `seqdur()`, and `seqintegr()`) match exactly; at an internal
#' gap TraMineR joins the states on either side into one sequence, so spell
#' lengths and transition counts differ there.
#'
#' @param x A sequence network or grouped network from [build_network()], a
#'   `tna` model, a wide table of positions, or the output of [prepare()] or
#'   [extract_sequences()]. For an event log, build the network with
#'   [build_network()] first.
#' @param favorable States treated as favourable; supplying them adds
#'   `integrative_potential`. States absent from the data are ignored, and an
#'   error is raised when none of the given states occur. Default `NULL`.
#' @param omega A single finite number giving the exponent of the position
#'   weights in `integrative_potential`. Positive values weight later
#'   positions more heavily, `0` weights all positions equally, and negative
#'   values weight earlier positions more heavily. Ignored without
#'   `favorable`. Default `1`.
#' @param cols The state columns of a wide data frame, as in
#'   [extract_sequences()]. Default `NULL`.
#' @param group Name of a sequence covariate holding each sequence's group
#'   (for example `"phase"` after [mark_phases()], or a non-state column of a
#'   wide table). With `group`, the indices are compared across groups instead
#'   of listed per sequence. A grouped network is compared across its own
#'   groups by default; `summary(x, table = "raw")` or `x$raw` returns its
#'   per-sequence table. An unknown column name or fewer than two non-missing
#'   groups raises an error. Default `NULL`.
#' @param indices Names of the indices to return (for example
#'   `c("valid_n", "transition_rate")`; `"initial_state"` is also available
#'   with `burn_in`, and `"integrative_potential"` with `favorable`). An
#'   unknown name raises an error. Default `NULL` returns all available
#'   indices.
#' @param iter Number of permutations for a group comparison, a whole number
#'   of at least `1`. Ignored without a group comparison. Default `1000`.
#' @param adjust Multiple-testing method passed to [stats::p.adjust()] for a
#'   group comparison. Ignored without a group comparison. Default `"BH"`.
#' @param format Layout of a group comparison: `"long"` (default), one row per
#'   index and group, or `"wide"`, one row per index with columns for each
#'   group. Ignored without a group comparison.
#' @param burn_in Opening positions used to define the initial state: a whole
#'   number of positions at least `1` (`3`) or a share strictly between `0`
#'   and `1` of each sequence's length `p` (`0.3`, rounded half up to at least
#'   `1` position). See *Burn-in*. Default `NULL`.
#' @param burn_in_for Scope of `burn_in`: `"comparison"` (default) applies it
#'   only to the indices that compare against the initial state, whereas
#'   `"all"` also computes every other index (except `first_state`) on the
#'   post-burn-in positions. Ignored without `burn_in`.
#' @param ... Not used. The columns of an event log (`actor`, `action`,
#'   `time`, `session`) raise an error because they belong in
#'   [build_network()].
#'
#' @return
#' When sequences are not compared by group, a data frame with one row per
#' sequence in the order of [extract_sequences()]. Any covariate columns from
#' the input come first (excluding, with a message, any covariate that shares
#' a name with an index), followed by the index columns
#' (`integrative_potential` only with `favorable`, and `initial_state` right
#' after `first_state` with `burn_in`).
#'
#' When groups are compared, a table comparing every numeric index across the
#' sorted non-missing groups (character state columns are omitted). In
#' `"long"` format there is one row per numeric index and group with `index`,
#' `group`, `n` (non-missing values in that group), `mean`, and `sd`, followed
#' by index-level statistics repeated across that index's rows: for two
#' groups, `difference` (second sorted group minus first), `hedges_g`,
#' `g_lower`, and `g_upper`; for any number of groups, `eta_squared`, the
#' one-way `F` `statistic`, the permutation `p_value`, and the adjusted
#' `p_adj`. In `"wide"` format there is one row per index, with `n_<group>`,
#' `mean_<group>`, and `sd_<group>` replacing `group`, `n`, `mean`, and `sd`.
#'
#' The comparison stores its settings as attributes (`groups`, `group`,
#' `iter`, `adjust`, `format`, `n_indices`, plus `burn_in` and `burn_in_for`
#' when `burn_in` is set). `print()` previews the first `n` indices rounded to
#' `digits`. `summary()` returns plain data frames for `"comparison"`
#' (default), `"raw"` (also `x$raw`: covariates and per-sequence indices), or
#' `"meta"` (also `x$meta`: covariates alone), and `[` subsets to a plain data
#' frame. `plot()` draws one facet per index showing each group's mean and 95%
#' `t` interval (treating sequences as independent, and placing `"burn-in"`
#' first if present).
#'
#' @section Burn-in:
#' With `burn_in`, an opening window of `burn_in` positions (or `burn_in * p`
#' rounded half up, at least `1` position, when `0 < burn_in < 1`) defines
#' each sequence's baseline `initial_state` as the most frequent observed
#' state in that window, breaking ties by earliest appearance in the window.
#' `initial_state` is inserted right after `first_state`, which still records
#' the very first observed state. Let `q` be the position of the last observed
#' state after the burn-in, counted from the first post-burn-in position:
#'
#' * `initial_state_proportion`: Share of observed post-burn-in positions
#'   holding `initial_state`.
#' * `initial_state_persistence`: `0` if the last observed position of the
#'   burn-in window already holds another state; otherwise, starting from the
#'   first observed post-burn-in position, the number of consecutive positions
#'   in `initial_state` before a state change or missing position, divided by
#'   `q`.
#' * `initial_state_influence_decay`: Share of the burn-in window holding
#'   `initial_state` minus its share in the last third of the post-burn-in
#'   span (positions `ceiling(2 * q / 3)` to `q`), with missing positions
#'   counted in both denominators. Because `initial_state` is always present
#'   in the burn-in window, this index cannot reach `-1` and is usually
#'   positive.
#' * `emergent_state`, `emergent_state_persistence`,
#'   `emergent_state_proportion`: Evaluated on the post-burn-in positions with
#'   `initial_state` in place of `first_state` (the opening post-burn-in spell
#'   of `initial_state` has length `0` if the burn-in ended in another state
#'   or the first observed post-burn-in position is another state).
#'
#' All six indices above are `NA` if either the burn-in window or the
#' positions after it contain no observed states. Under
#' `burn_in_for = "comparison"` (default), all remaining indices use the full
#' sequence; under `burn_in_for = "all"`, every index except `first_state` is
#' computed on the post-burn-in positions alone.
#'
#' @section Comparing groups:
#' Sequences with `NA` on the grouping variable are excluded, and sequences
#' with `NA` on a given index are omitted only from that index (for example, a
#' sequence with no two adjacent observed positions has no `transition_rate`).
#' Group differences on each numeric index are measured by the one-way `F`
#' statistic, which equals the squared pooled `t` statistic for two groups.
#' Its permutation p-value is `(b + 1) / (iter + 1)`, where `b` is the number
#' of random shuffles of the group labels whose `F` is at least as large as
#' observed (Good, 2005); call [base::set.seed()] beforehand for reproducible
#' p-values, and set `adjust` for `p_adj`. `eta_squared` gives the
#' between-group share of variance for any number of groups, and for two
#' groups `hedges_g` gives the small-sample bias-corrected standardised mean
#' difference with its 95% normal-approximation interval `g_lower`, `g_upper`
#' (Hedges, 1981).
#'
#' @references
#' Saqr, M., Tikka, S., & L\enc{ó}{o}pez-Pernas, S. (2026). codyna: Complex Dynamic
#' Systems. R package version 1.0.0.
#'
#' Brzinsky-Fay, C. (2018). Unused resources: Sequence and trajectory
#' indicators. International Symposium on Sequence Analysis and Related
#' Methods, Monte Verit\enc{à}{a}.
#'
#' Good, P. (2005). \emph{Permutation, parametric and bootstrap tests of
#' hypotheses}. Springer. \doi{10.1007/b138696}
#'
#' Hedges, L. V. (1981). Distribution theory for Glass's estimator of effect
#' size and related estimators. \emph{Journal of Educational Statistics},
#' 6(2), 107-128. \doi{10.3102/10769986006002107}
#'
#' Gabadinho, A., Ritschard, G., M\enc{ü}{u}ller, N. S., & Studer, M. (2011).
#' Analyzing and visualizing state sequences in R with TraMineR. Journal of
#' Statistical Software, 40(4), 1-37. \doi{10.18637/jss.v040.i04}
#'
#' @examples
#' head(sequence_metrics(trajectories))
#'
#' head(sequence_metrics(trajectories, favorable = "Active"))
#'
#' # the initial state is the most frequent one of the first three steps
#' head(sequence_metrics(trajectories, burn_in = 3))
#'
#' # compare the indices of the first and second halves of each session
#' halves <- mark_phases(human_long, actor = "session_id",
#'                       time = "order_in_session",
#'                       labels = c("early", "late"))
#' net <- build_network(halves, actor = "session_id", action = "cluster",
#'                      group = "phase", method = "relative")
#' set.seed(1)
#' by_phase <- sequence_metrics(net, iter = 19)
#' by_phase
#' plot(by_phase)
#'
#' @seealso \code{\link{sequence_patterns}}, \code{\link{extract_sequences}}
#' @export
sequence_metrics <- function(x, favorable = NULL, omega = 1,
                             cols = NULL, group = NULL, indices = NULL,
                             iter = 1000L, adjust = "BH",
                             format = c("long", "wide"), burn_in = NULL,
                             burn_in_for = c("comparison", "all"), ...) {
  # an event log becomes sequences in build_network(), not here
  roles <- intersect(...names(), setdiff(names(formals(prepare)), "data"))
  if (length(roles) > 0L) {
    stop(errorCondition(sprintf(paste(
      "sequence_metrics() has no argument %s. For an event log, set the",
      "columns in build_network() and pass the network."),
      paste(sprintf("`%s`", roles), collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }
  if (is.data.frame(x) && !inherits(x, "nestimate_data") && is.null(cols)) {
    .refuse_undeclared_roles(x, "Reading sequences", taken = group, advice = paste(
      "For an event log, build the network with build_network(action = ) and",
      "pass it; for a wide table, set `cols`."))
  }
  .sequence_metrics(x, favorable = favorable, omega = omega, cols = cols,
                    group = group, indices = indices, iter = iter,
                    adjust = adjust, format = format, burn_in = burn_in,
                    burn_in_for = burn_in_for, ...)
}

# The computation. compare_metrics() also reads event logs, so the columns of
# a log are arguments here.
#' @noRd
.sequence_metrics <- function(x, favorable = NULL, omega = 1,
                              cols = NULL, actor = NULL, action = NULL,
                              time = NULL, group = NULL, indices = NULL,
                              iter = 1000L, adjust = "BH",
                              format = c("long", "wide"), burn_in = NULL,
                              burn_in_for = c("comparison", "all"), ...) {
  format <- match.arg(format)
  burn_in_for <- match.arg(burn_in_for)
  # `meta` was an argument: TRUE lists the sequences of a grouped network,
  # FALSE leaves the covariates out. Calls that give it work as before.
  meta <- list(...)[["meta"]]
  listed <- isTRUE(meta)
  read <- \(..., meta) .as_sequences(...)
  .check_burn_in(burn_in)
  .assert(
    "`favorable` must be NULL or character" = is.null(favorable) ||
      is.character(favorable),
    "`omega` must be a single finite number" = is.numeric(omega) &&
      length(omega) == 1L && is.finite(omega),
    "`meta` must be TRUE or FALSE" = is.null(meta) || isTRUE(meta) ||
      isFALSE(meta),
    "`group` must be NULL or one column name" = is.null(group) ||
      (is.character(group) && length(group) == 1L && !is.na(group)),
    "`iter` must be a single whole number of at least 1" = is.numeric(iter) &&
      length(iter) == 1L && is.finite(iter) && iter >= 1 && iter == round(iter),
    "`adjust` must be one of p.adjust.methods" = is.character(adjust) &&
      length(adjust) == 1L && adjust %in% stats::p.adjust.methods,
    "`indices` must be NULL or index names" = is.null(indices) ||
      (is.character(indices) && length(indices) > 0L && !anyNA(indices))
  )
  # an event log's actor defines its sequences; for other input it is a
  # covariate, so it is kept out of the states like `group`
  is_log <- !is.null(action)
  seqs <- read(x, cols = cols, actor = if (is_log) actor,
               action = action, time = time,
               exclude = c(group, if (!is_log) actor), ...)
  alphabet <- seqs$alphabet
  a <- length(alphabet)
  codes <- matrix(match(seqs$states, alphabet), nrow = nrow(seqs$states))
  fav <- if (is.null(favorable)) integer(0) else which(alphabet %in% favorable)
  if (!is.null(favorable) && length(fav) == 0L) {
    stop(errorCondition(
      sprintf("none of `favorable` (%s) occur among the states (%s).",
              paste(favorable, collapse = ", "), paste(alphabet, collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }

  observed <- !is.na(codes)
  last_obs <- max.col(observed, ties.method = "last")
  if (!is.null(burn_in)) {
    steps <- .burn_in_steps(burn_in, last_obs)
    after <- .sm_after(codes, steps)
    start <- lapply(seq_len(nrow(codes)), \(i) {
      .sm_start(codes[i, seq_len(min(steps[i], ncol(codes)))], after[i, ], a)
    })
    first_observed <- alphabet[apply(codes, 1L, \(r) r[!is.na(r)][1L])]
    if (burn_in_for == "all") {
      codes <- after
      observed <- !is.na(codes)
      last_obs <- max.col(observed, ties.method = "last")
    }
  }
  rows <- lapply(seq_len(nrow(codes)), \(i) {
    .sm_row(codes[i, ], last_obs[i], a, fav, omega)
  })
  num <- \(field) vapply(rows, \(r) as.numeric(r[[field]]), numeric(1))
  state <- \(field) alphabet[vapply(rows, \(r) r[[field]], integer(1))]

  out <- data.frame(
    valid_n = vapply(rows, \(r) r$valid, integer(1)),
    valid_proportion = num("valid") / last_obs,
    unique_states = vapply(rows, \(r) r$unique_states, integer(1)),
    mean_spell_duration = num("mean_spell"),
    max_spell_duration = num("max_spell"),
    longitudinal_entropy = num("entropy"),
    simpson_diversity = num("simpson"),
    self_loop_tendency = num("loops"),
    transition_rate = num("rate"),
    transition_complexity = num("trans_complexity"),
    initial_state_persistence = num("init_persistence"),
    initial_state_proportion = num("init_proportion"),
    initial_state_influence_decay = num("init_decay"),
    cyclic_feedback_strength = .sm_cyclic(codes, last_obs),
    first_state = state("first"),
    last_state = state("last"),
    dominant_state = state("dominant"),
    dominant_proportion = num("dominant_proportion"),
    dominant_max_spell = num("dominant_spell"),
    emergent_state = state("emergent"),
    emergent_state_persistence = num("emergent_spell"),
    emergent_state_proportion = num("emergent_proportion"),
    integrative_potential = num("integrative"),
    complexity_index = num("complexity"),
    stringsAsFactors = FALSE
  )
  # a row with no observed state: max.col() still returns the last column,
  # so the two indices computed outside .sm_row() must be set to NA here
  empty <- rowSums(observed) == 0L
  out$valid_proportion[empty] <- NA_real_
  out$cyclic_feedback_strength[empty] <- NA_real_
  if (length(fav) == 0L) out$integrative_potential <- NULL
  if (!is.null(burn_in)) {
    out$first_state <- first_observed
    out <- .sm_use_start(out, start, alphabet)
  }
  if (!is.null(indices)) {
    unknown <- setdiff(indices, names(out))
    if (length(unknown) > 0L) {
      stop(errorCondition(sprintf(
        "unknown index(es) in `indices`: %s. Available: %s.",
        paste(unknown, collapse = ", "), paste(names(out), collapse = ", ")),
        class = "nestimate_bad_input", call = NULL))
    }
    out <- out[unique(indices)]
  }
  if (is.null(group) && !listed && inherits(x, "netobject_group")) {
    group <- .group_col_name(x)
  }
  if (!is.null(group)) {
    compared <- .sm_compare(out, seqs$units, group = group,
                            iter = as.integer(iter), adjust = adjust,
                            format = format)
    if (!is.null(burn_in)) {
      attr(compared, "burn_in") <- burn_in
      attr(compared, "burn_in_for") <- burn_in_for
    }
    # the tables behind the comparison, for `$` and summary()
    attr(compared, "raw") <- .sm_with_units(out, seqs$units)
    attr(compared, "meta") <- seqs$units
    return(compared)
  }
  if (listed && ncol(seqs$units) > 0L) out <- cbind(seqs$units, out)
  if (is.null(meta)) out <- .sm_with_units(out, seqs$units)
  rownames(out) <- NULL
  out
}

# The sequences' covariates before their indices. A covariate named like an
# index is left out: `$` would return it instead of the index.
#' @noRd
.sm_with_units <- function(out, units, quiet = FALSE) {
  taken <- intersect(names(units), names(out))
  if (length(taken)) {
    if (!quiet) message(structure(
      class = c("nestimate_set_aside", "message", "condition"),
      list(message = sprintf(paste0(
        "sequence_metrics(): the data's own column(s) %s are left out, because ",
        "an index has the same name.\n"),
        paste(sprintf("`%s`", taken), collapse = ", ")), call = NULL)))
    units <- units[setdiff(names(units), taken)]
  }
  if (ncol(units) > 0L) out <- cbind(units, out)
  rownames(out) <- NULL
  out
}


# ---- Burn-in ---------------------------------------------------------------

# `burn_in` as given: a whole number of steps, or a share between 0 and 1.
# Shared by sequence_metrics() and mark_phases().
#' @noRd
.check_burn_in <- function(burn_in) {
  .assert(
    "`burn_in` must be NULL, a whole number of steps (3) or a share between 0 and 1 (0.3)" =
      is.null(burn_in) ||
      (is.numeric(burn_in) && length(burn_in) == 1L && is.finite(burn_in) &&
         burn_in > 0 && (burn_in < 1 || burn_in == round(burn_in))))
}

# Burn-in steps of sequences of these lengths: the number given, or the share
# of each length rounded half up, at least one step.
#' @noRd
.burn_in_steps <- function(burn_in, lengths) {
  if (burn_in >= 1) return(rep(as.integer(burn_in), length(lengths)))
  # the small term keeps 0.3 * 15 = 4.5 from falling below the half
  as.integer(pmax(1, floor(burn_in * lengths + 0.5 + 1e-9)))
}

# Every sequence without its first `steps` positions, moved to the left.
#' @noRd
.sm_after <- function(codes, steps) {
  out <- matrix(NA_integer_, nrow(codes), ncol(codes))
  from <- col(codes) + steps
  kept <- from <= ncol(codes)
  out[kept] <- codes[cbind(row(codes)[kept], from[kept])]
  out
}

# The metrics that compare a sequence with its initial state, when a burn-in
# defines that state: `window` holds the burn-in's states, `rest` those after.
# The initial state is the most frequent one of the burn-in; of tied states,
# the one that appears first.
#' @noRd
.sm_start <- function(window, rest, a) {
  freq <- tabulate(window, nbins = a)
  initial <- if (any(freq > 0L)) {
    window[!is.na(window) & window %in% which(freq == max(freq))][1L]
  } else NA_integer_
  none <- list(initial = initial, persistence = NA_real_,
               proportion = NA_real_, decay = NA_real_,
               emergent = NA_integer_, spell = NA_real_,
               emergent_proportion = NA_real_)
  if (is.na(initial) || all(is.na(rest))) return(none)
  q <- max(which(!is.na(rest)))
  r <- rest[seq_len(q)]
  counts <- tabulate(r, nbins = a)
  prop <- counts / sum(counts)

  # left by the end of the burn-in: what follows can only be a return
  gone <- window[max(which(!is.na(window)))] != initial
  opening <- r[seq(which(!is.na(r))[1L], q)]
  left <- which(is.na(opening) | opening != initial)[1L]
  stayed <- if (gone) 0L else if (is.na(left)) length(opening) else left - 1L
  last_third <- r[seq(ceiling(2 * q / 3), q)]

  runs <- rle(r)
  values <- runs$values[!is.na(runs$values)]
  spells <- runs$lengths[!is.na(runs$values)]
  dominant <- which.max(counts)
  dominant_spell <- max(spells[values == dominant])
  # .sm_emergent() takes the first spell as the opening one; a sequence that
  # has left its initial state by the end of the burn-in opens with none
  if (gone || values[1L] != initial) {
    values <- c(initial, values)
    spells <- c(0L, spells)
  }
  emergent <- .sm_emergent(values, spells, dominant, dominant_spell, initial,
                           prop)
  list(
    initial = initial,
    persistence = stayed / q,
    proportion = prop[initial],
    decay = sum(window == initial, na.rm = TRUE) / length(window) -
      sum(last_third == initial, na.rm = TRUE) / length(last_third),
    emergent = emergent$state,
    spell = emergent$spell,
    emergent_proportion = emergent$proportion
  )
}

# Put the burn-in's initial state and the metrics compared with it into the
# index table; `initial_state` goes beside `first_state`.
#' @noRd
.sm_use_start <- function(out, start, alphabet) {
  num <- \(field) vapply(start, \(s) as.numeric(s[[field]]), numeric(1))
  state <- \(field) alphabet[vapply(start, \(s) as.integer(s[[field]]),
                                    integer(1))]
  out$initial_state_persistence <- num("persistence")
  out$initial_state_proportion <- num("proportion")
  out$initial_state_influence_decay <- num("decay")
  out$emergent_state <- state("emergent")
  out$emergent_state_persistence <- num("spell")
  out$emergent_state_proportion <- num("emergent_proportion")
  at <- match("first_state", names(out))
  cbind(out[seq_len(at)], initial_state = state("initial"),
        out[seq(at + 1L, ncol(out))], stringsAsFactors = FALSE)
}


#' Compare sequence indices between groups
#'
#' @param metrics The per-sequence index table of `sequence_metrics()`.
#' @param units The sequences' covariates, aligned with `metrics`.
#' @param group The name of the group covariate.
#' @param iter,adjust Permutations and p-value adjustment.
#' @return One row per numeric index; see `sequence_metrics()`.
#' @noRd
.sm_compare <- function(metrics, units, group, iter, adjust,
                        format = "long") {
  if (!group %in% names(units)) {
    stop(errorCondition(sprintf(paste0(
      "`group` column '%s' is not a covariate of the sequences; available: %s."),
      group, paste(names(units), collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }
  labels <- as.character(units[[group]])
  groups <- sort(unique(labels[!is.na(labels)]))
  if (length(groups) < 2L) {
    stop(errorCondition(
      sprintf("`group` column '%s' has fewer than two groups.", group),
      class = "nestimate_bad_input", call = NULL))
  }
  index_cols <- names(metrics)[vapply(metrics, is.numeric, logical(1))]
  values <- as.matrix(metrics[index_cols])

  f_stats <- function(lab) {
    vapply(seq_along(index_cols), function(j) {
      .sm_f_statistic(values[, j], lab, groups)
    }, numeric(1))
  }
  observed <- f_stats(labels)
  permute_once <- function() {
    shuffled <- labels
    used <- which(!is.na(labels))
    shuffled[used] <- labels[used[sample.int(length(used))]]
    shuffled
  }
  permuted <- vapply(seq_len(iter), function(i) f_stats(permute_once()),
                     numeric(length(index_cols)))
  permuted <- matrix(permuted, nrow = length(index_cols))
  # ties within floating-point noise count as at least as large
  tol <- sqrt(.Machine$double.eps) * pmax(abs(observed), 1)
  exceed <- rowSums(permuted >= observed - tol, na.rm = TRUE)
  p_value <- ifelse(is.na(observed), NA_real_, (exceed + 1) / (iter + 1))

  per_group <- lapply(groups, function(g) {
    in_g <- !is.na(labels) & labels == g
    stats <- vapply(seq_along(index_cols), function(j) {
      v <- values[in_g, j]
      v <- v[!is.na(v)]
      c(length(v), if (length(v)) mean(v) else NA_real_,
        if (length(v) > 1L) stats::sd(v) else NA_real_)
    }, numeric(3))
    stats::setNames(as.data.frame(t(stats)),
                    paste0(c("n_", "mean_", "sd_"), g))
  })
  out <- cbind(data.frame(index = index_cols, stringsAsFactors = FALSE),
               do.call(cbind, per_group))
  if (length(groups) == 2L) {
    g <- .sm_hedges_g(out[[paste0("n_", groups[1])]],
                      out[[paste0("mean_", groups[1])]],
                      out[[paste0("sd_", groups[1])]],
                      out[[paste0("n_", groups[2])]],
                      out[[paste0("mean_", groups[2])]],
                      out[[paste0("sd_", groups[2])]])
    out$difference <- out[[paste0("mean_", groups[2])]] -
      out[[paste0("mean_", groups[1])]]
    out <- cbind(out, g)
  }
  out$eta_squared <- vapply(seq_along(index_cols), function(j) {
    .sm_eta_squared(values[, j], labels, groups)
  }, numeric(1))
  out$statistic <- observed
  out$p_value <- p_value
  out$p_adj <- stats::p.adjust(p_value, method = adjust)
  count_cols <- paste0("n_", groups)
  out[count_cols] <- lapply(out[count_cols], as.integer)
  rownames(out) <- NULL
  table <- if (identical(format, "wide")) out else .sm_long(out, groups)
  .result_df(table, "net_sequence_metrics", groups = groups, group = group,
             iter = iter, adjust = adjust, format = format,
             n_indices = nrow(out))
}

#' One row per index and group
#'
#' @param wide The wide comparison: `index`, per group `n_`, `mean_`,
#'   `sd_<group>`, then the index-level columns.
#' @param groups The group names, in the order of the columns.
#' @return `index`, `group`, `n`, `mean`, `sd`, then the index-level
#'   columns, which repeat on each group's row; indices in the order of
#'   `wide`, groups in `groups` order within each.
#' @noRd
.sm_long <- function(wide, groups) {
  n_idx <- nrow(wide)
  n_grp <- length(groups)
  row_id <- rep(seq_len(n_idx), each = n_grp)
  group_id <- rep(seq_len(n_grp), times = n_idx)
  pick <- function(prefix) {
    columns <- lapply(paste0(prefix, groups), function(cn) wide[[cn]])
    vapply(seq_along(row_id), function(k) {
      columns[[group_id[k]]][row_id[k]]
    }, if (identical(prefix, "n_")) integer(1L) else numeric(1L))
  }
  long <- data.frame(index = wide$index[row_id], group = groups[group_id],
                     n = pick("n_"), mean = pick("mean_"), sd = pick("sd_"),
                     stringsAsFactors = FALSE)
  per_index <- setdiff(names(wide),
                       c("index", paste0(c("n_", "mean_", "sd_"),
                                         rep(groups, each = 3L))))
  long[per_index] <- lapply(wide[per_index], `[`, row_id)
  stopifnot(nrow(long) == n_idx * n_grp)
  long
}


#' @rdname sequence_metrics
#' @param n For `print()` of a group comparison: number of indices shown.
#'   Default `10`.
#' @param digits For `print()` of a group comparison: decimal places for
#'   means, standard deviations, and effect sizes (p-values show `3`
#'   significant digits). Default `2`.
#' @export
print.net_sequence_metrics <- function(x, n = 10L, digits = 2L, ...) {
  .check_print_args(n, digits)
  groups <- attr(x, "groups", exact = TRUE)
  if (is.null(groups)) {
    # a subset made with `[` keeps the class but not the settings
    print(.plain_df(x), ...)
    return(invisible(x))
  }
  n_indices <- attr(x, "n_indices", exact = TRUE)
  cat(sprintf("Sequence metrics by %s  [%d indices | %d groups: %s]\n",
              attr(x, "group", exact = TRUE), n_indices, length(groups),
              paste(groups, collapse = ", ")))
  cat(sprintf("  permutation of the one-way F: %d iter (%s)\n",
              attr(x, "iter", exact = TRUE), attr(x, "adjust", exact = TRUE)))
  burn_in <- attr(x, "burn_in", exact = TRUE)
  if (!is.null(burn_in)) {
    cat(sprintf("  burn-in: %s, used for %s\n",
                if (burn_in < 1) sprintf("%s%% of each sequence",
                                         format(100 * burn_in)) else
                  sprintf("%d step%s", as.integer(burn_in),
                          if (burn_in == 1) "" else "s"),
                if (attr(x, "burn_in_for", exact = TRUE) == "all") "all indices"
                else "the comparisons with the initial state"))
  }
  table <- summary(x)
  shown <- utils::head(unique(table$index), n)
  top <- table[table$index %in% shown, , drop = FALSE]
  # display only: short headers fit the console; summary() keeps the names
  short <- c(difference = "diff", hedges_g = "g", g_lower = "g_lo",
             g_upper = "g_hi", eta_squared = "eta_sq", statistic = "F",
             p_value = "p")
  hit <- names(top) %in% names(short)
  names(top)[hit] <- short[names(top)[hit]]
  cat("\n")
  .print_result_rows(top, digits, p_cols = c("p", "p_adj"))
  if (n_indices > n) {
    cat(sprintf("  ... and %d more indices (%d rows); summary() returns them all\n",
                n_indices - n,
                nrow(table) - sum(table$index %in% shown)))
  }
  invisible(x)
}


#' @rdname sequence_metrics
#' @param object For `summary()`: a group-comparison result from
#'   `sequence_metrics()`.
#' @param table For `summary()`: `"comparison"` (default) for the group
#'   comparison, `"raw"` for the per-sequence covariates and indices, or
#'   `"meta"` for the covariates alone.
#' @export
summary.net_sequence_metrics <- function(object,
                                         table = c("comparison", "raw",
                                                   "meta"),
                                         ...) {
  table <- match.arg(table)
  if (table == "comparison") return(.plain_df(object))
  attr(object, table, exact = TRUE)
}

# The comparison is a data frame, so its other tables are attributes; `$`
# reads them by name, after the columns.
#' @noRd
#' @export
`$.net_sequence_metrics` <- function(x, name) {
  column <- .subset2(x, name)
  if (is.null(column) && name %in% c("raw", "meta")) {
    attr(x, name, exact = TRUE)
  } else column
}


#' @rdname sequence_metrics
#' @param ncol For `plot()` of a group comparison: number of panel columns, a
#'   whole number of at least `1`. Default `3`.
#' @export
plot.net_sequence_metrics <- function(x, ncol = 3L, ...) {
  .assert("`ncol` must be a single whole number of at least 1" =
            is.numeric(ncol) && length(ncol) == 1L && is.finite(ncol) &&
            ncol >= 1 && ncol == round(ncol))
  groups <- attr(x, "groups", exact = TRUE)
  table <- summary(x)
  if (identical(attr(x, "format", exact = TRUE), "wide")) {
    table <- .sm_long(table, groups)
  }
  half <- ifelse(table$n > 1L, stats::qt(0.975, pmax(table$n - 1, 1)) *
                   table$sd / sqrt(table$n), NA_real_)
  # the burn-in of mark_phases() comes before its phases, which go by number
  order_of <- c(intersect("burn-in", groups),
                .sort_labels(setdiff(groups, "burn-in")))
  titles <- gsub("_", " ", unique(table$index), fixed = TRUE)
  d <- data.frame(
    index = factor(gsub("_", " ", table$index, fixed = TRUE), levels = titles),
    group = factor(table$group, levels = order_of),
    mean = table$mean, lower = table$mean - half, upper = table$mean + half)
  tilt <- sum(nchar(order_of)) > 24L
  ggplot2::ggplot(d[!is.na(d$mean), ],
                  ggplot2::aes(x = .data$group, y = .data$mean)) +
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      linewidth = 0.9, colour = "#4A6FE3", na.rm = TRUE) +
    ggplot2::geom_point(size = 2.6, colour = "#4A6FE3") +
    ggplot2::facet_wrap(~ index, ncol = ncol, scales = "free_y",
                        labeller = ggplot2::label_wrap_gen(24)) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::labs(x = NULL, y = "Mean and 95% interval") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.spacing = ggplot2::unit(1.2, "lines"),
      axis.text.x = if (tilt) ggplot2::element_text(angle = 45, hjust = 1)
                    else ggplot2::element_text())
}


#' @rdname sequence_metrics
#' @param i,j For `[`: row and column indices of a group comparison, returning
#'   a plain data frame when two-dimensional.
#' @export
`[.net_sequence_metrics` <- function(x, i, j, ...) {
  out <- NextMethod()
  if (is.data.frame(out)) .plain_df(out) else out
}

#' One-way F statistic of one index across the groups
#' @noRd
.sm_f_statistic <- function(y, lab, groups) {
  keep <- !is.na(y) & !is.na(lab)
  y <- y[keep]; lab <- factor(lab[keep], levels = groups)
  n_k <- tabulate(lab, nbins = length(groups))
  present <- n_k > 0L
  if (sum(present) < 2L || length(y) <= sum(present)) return(NA_real_)
  means <- rowsum(y, lab, reorder = TRUE)[, 1] / pmax(n_k, 1L)
  grand <- mean(y)
  ss_between <- sum(n_k[present] * (means[present] - grand)^2)
  ss_within <- sum((y - means[as.integer(lab)])^2)
  df_between <- sum(present) - 1L
  df_within <- length(y) - sum(present)
  if (ss_within <= 0) return(if (ss_between > 0) Inf else NA_real_)
  (ss_between / df_between) / (ss_within / df_within)
}

#' Share of one index's variance between the groups
#' @noRd
.sm_eta_squared <- function(y, lab, groups) {
  keep <- !is.na(y) & !is.na(lab)
  y <- y[keep]; lab <- factor(lab[keep], levels = groups)
  if (length(y) < 2L) return(NA_real_)
  total <- sum((y - mean(y))^2)
  if (total <= 0) return(NA_real_)
  means <- tapply(y, lab, mean)
  n_k <- tabulate(lab, nbins = length(groups))
  sum(n_k * (means - mean(y))^2, na.rm = TRUE) / total
}

#' Hedges' g of the second group against the first, with a 95% interval
#' @noRd
.sm_hedges_g <- function(n1, m1, s1, n2, m2, s2) {
  df <- n1 + n2 - 2
  pooled <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / df)
  d <- ifelse(pooled > 0, (m2 - m1) / pooled, NA_real_)
  correction <- 1 - 3 / (4 * (n1 + n2) - 9)
  g <- correction * d
  se <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2)))
  z <- stats::qnorm(0.975)
  data.frame(hedges_g = g, g_lower = g - z * se, g_upper = g + z * se)
}


#' Indices of one integer-coded sequence
#'
#' @param r Integer state codes, NA after the end or at gaps.
#' @param p Position of the last observed state.
#' @param a Alphabet size.
#' @param fav Codes of favourable states (possibly empty).
#' @param omega Position-weight exponent.
#' @return Named list of scalars (state fields are integer codes).
#' @noRd
.sm_row <- function(r, p, a, fav, omega) {
  valid <- sum(!is.na(r))
  if (valid == 0L) return(.sm_empty_row())
  first <- r[!is.na(r)][1L]
  freq <- tabulate(r, nbins = a)
  prop <- freq / valid
  runs <- rle(r)
  values <- runs$values[!is.na(runs$values)]
  spells <- runs$lengths[!is.na(runs$values)]

  from <- r[-length(r)]
  to <- r[-1L]
  ok <- !is.na(from) & !is.na(to)
  n_trans <- sum(ok)
  n_self <- sum(from[ok] == to[ok])
  # distinct state-changing transitions, each pair encoded as one integer
  pairs <- (from[ok] - 1L) * a + to[ok]
  n_change_types <- length(unique(pairs[from[ok] != to[ok]]))
  shares <- prop[freq > 0]

  # opening spell: from the first observed state until the state changes or
  # a position is missing
  opening <- r[seq(which(!is.na(r))[1L], p)]
  first_change <- which(is.na(opening) | opening != first)[1L]
  persistence <- (if (is.na(first_change)) length(opening) else
    first_change - 1L) / p
  first_third <- r[seq_len(ceiling(p / 3))]
  last_third <- r[seq(ceiling(2 * p / 3), p)]
  decay <- sum(first_third == first, na.rm = TRUE) / length(first_third) -
    sum(last_third == first, na.rm = TRUE) / length(last_third)

  dominant <- which.max(freq)
  dominant_spell <- max(spells[values == dominant])
  emergent <- .sm_emergent(values, spells, dominant, dominant_spell, first,
                           prop)

  entropy <- if (a > 1L) -sum(shares * log(shares)) / log(a) else 0
  # transitions are pairs of adjacent observed states, so loops + rate = 1
  rate <- if (n_trans > 0L) (n_trans - n_self) / n_trans else NA_real_
  # one spell: one state, no change, no spread of durations -> 0, as in
  # TraMineR's seqici() (codyna: NA, the CV of a single duration)
  complexity <- if (length(spells) == 1L) {
    0
  } else {
    0.4 * entropy + 0.4 * rate +
      0.2 * min(stats::sd(spells) / mean(spells), 1)
  }
  # position weights over observed positions only (Brzinsky-Fay; TraMineR's
  # seqintegr): a missing position is not an unfavourable one
  integrative <- if (length(fav) > 0L) {
    seen <- which(!is.na(r))
    # in log space, scaled by the largest weight: seen^omega overflows to
    # Inf for a large omega and Inf / Inf gave NaN
    log_w <- omega * log(seen)
    w <- exp(log_w - max(log_w))
    sum((r[seen] %in% fav) * w) / sum(w)
  } else {
    NA_real_
  }

  list(
    valid = valid,
    unique_states = sum(freq > 0),
    mean_spell = mean(spells),
    max_spell = max(spells),
    entropy = entropy,
    simpson = 1 - sum(prop^2),
    loops = if (n_trans > 0L) n_self / n_trans else NA_real_,
    rate = rate,
    trans_complexity = if (a > 1L) n_change_types / (a * (a - 1)) else NA_real_,
    init_persistence = persistence,
    init_proportion = prop[first],
    init_decay = decay,
    first = first,
    last = r[p],
    dominant = dominant,
    dominant_proportion = prop[dominant],
    dominant_spell = dominant_spell,
    emergent = emergent$state,
    emergent_spell = emergent$spell,
    emergent_proportion = emergent$proportion,
    integrative = integrative,
    complexity = complexity
  )
}


#' Indices of a sequence with no observed state: all undefined
#' @noRd
.sm_empty_row <- function() {
  num <- c("mean_spell", "max_spell", "entropy", "simpson", "loops", "rate",
           "trans_complexity", "init_persistence", "init_proportion",
           "init_decay", "dominant_proportion", "dominant_spell",
           "emergent_spell", "emergent_proportion", "integrative",
           "complexity")
  state <- c("first", "last", "dominant", "emergent")
  c(list(valid = 0L, unique_states = 0L),
    stats::setNames(rep(list(NA_real_), length(num)), num),
    stats::setNames(rep(list(NA_integer_), length(state)), state))
}


#' Emergent state of one sequence (codyna's rule)
#'
#' Candidates, in order: a spell of at least 3 that outlasts the dominant
#' spell; the dominant state when it is not the first and has a spell of at
#' least 3; the first state when it returns in a spell of at least 3 and
#' more than half the opening spell (codyna's \code{2 * return > opening}).
#' The candidate with the longest spell wins.
#' @noRd
.sm_emergent <- function(values, spells, dominant, dominant_spell, first,
                         prop) {
  none <- list(state = NA_integer_, spell = NA_real_, proportion = NA_real_)
  persisting <- spells >= 3L
  if (!any(persisting)) return(none)
  outlasting <- persisting & spells > dominant_spell
  true_state <- 0L
  true_spell <- 0
  if (any(outlasting)) {
    longest <- which.max(spells[outlasting])
    true_state <- values[outlasting][longest]
    true_spell <- spells[outlasting][longest]
  }
  dominant_emergent <- dominant_spell >= 3L && dominant != first
  returns <- spells[-1L][values[-1L] == first]
  max_return <- if (length(returns) > 0L) max(returns) else 0
  return_emergent <- max_return * 2 > spells[1L] && max_return >= 3L
  candidates <- c(true_state, dominant, first)
  candidate_spells <- c(true_spell, dominant_spell * dominant_emergent,
                        max_return * return_emergent)
  if (!any(candidate_spells > 0)) return(none)
  best <- which.max(candidate_spells)
  list(state = as.integer(candidates[best]), spell = candidate_spells[best],
       proportion = prop[candidates[best]])
}


#' Cyclic feedback strength for all sequences at once
#'
#' For each lag of 2 to k - 1: positions whose state recurs that many steps
#' later, divided by the number of comparable positions (p - lag). The
#' largest value over lags, 0 when no lag applies.
#' @noRd
.sm_cyclic <- function(codes, last_obs) {
  n <- nrow(codes)
  k <- ncol(codes)
  if (k < 3L) return(numeric(n))
  lags <- seq(2L, k - 1L)
  strength <- matrix(vapply(lags, \(lag) {
    span <- seq_len(k - lag)
    recurs <- rowSums(codes[, span, drop = FALSE] ==
                        codes[, span + lag, drop = FALSE], na.rm = TRUE)
    ifelse(last_obs > lag, recurs / (last_obs - lag), recurs)
  }, numeric(n)), nrow = n)
  pmax(0, apply(strength, 1L, max))
}
