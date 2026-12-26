# ---- The aliases of build_network(), one per method ----
#
# Each alias is build_network() with its method fixed. It names the arguments
# of its method's kind of network, in one order for every alias of that kind
# (the leading positions kept from earlier releases, so positional calls still
# bind as they did), and passes on only the arguments its caller set
# (.forward_to_build_network()).

# ---- Sequences and event logs ----

#' Estimate a transition network analysis (TNA) model
#'
#' @description
#' `build_tna()` is a short way to call `build_network(method = "relative")`.
#' It estimates a transition network analysis model from sequences of states.
#' Each directed edge from state A to state B gives the probability that B
#' comes next after A, computed as the count of transitions from A to B divided
#' by all transitions leaving A (Saqr et al., 2025).
#'
#' The edge weights for a given state compare transitions within that state's
#' row, not across rows. The returned weights are point estimates. Check how
#' far they move under resampling with [bootstrap_network()], and compare
#' groups with [permutation()].
#'
#' @param data Supplies the sequences or transition weights to model. Accepted
#'   forms are:
#'   * A wide data frame with one row per sequence and one column per position.
#'   * An event log with one row per event when `action` is supplied.
#'   * One-hot indicator columns declared through `codes`.
#'   * A square matrix of transition counts or weights, which is row-normalised
#'     and requires a positive sum in every row.
#' @param start Controls whether a start state is placed before each sequence
#'   so the network shows entry points. The default `FALSE` adds no start state,
#'   `TRUE` adds one labelled `"Start"`, and a single string uses that label. It
#'   cannot be used with one-hot data, whose rows represent time points rather
#'   than sequences.
#' @param end Controls whether an end state is inserted after each sequence's
#'   last observed state to show exit points. It has no outgoing edges and no
#'   self-loop, unlike [mark_terminal_state()], which fills trailing missing
#'   cells with an absorbing state. Values follow `start`: `FALSE` (default),
#'   `TRUE` (`"End"`), or a single string.
#' @param actor Names the column identifying who owns each row, such as a
#'   person or team. In an event log, each actor's events form a sequence that
#'   `session` or `time_threshold` can split further; in one-hot data, rows are
#'   grouped by actor. The default is `NULL`.
#' @param action Names the column holding each event's state and marks `data`
#'   as an event log. Column names alone do not assign roles, because `action`,
#'   `actor`, `time`, and `session` are read only when named here. A column
#'   called `Action` with nothing declared is therefore refused, and an
#'   undeclared time or session column beside `action` is named in a message. The
#'   default is `NULL`.
#' @param time Names the timestamp column of an event log. Events are sorted by
#'   this column, and gaps longer than `time_threshold` start a new sequence. The
#'   default is `NULL`.
#' @param session Names the session identifier column in an event log. Each
#'   session forms its own sequence, even when `actor` is omitted. The default is
#'   `NULL`.
#' @param ... Passes additional arguments to [build_network()], such as
#'   `format` (`"auto"`, `"wide"`, `"long"`, or `"onehot"`) and the event-log
#'   time options `unix_time_unit`, `is_unix_time`, and `custom_format`. Do not
#'   supply `method`, because each alias fixes its own method.
#' @param order Names a tie-breaking column for events that share the same
#'   timestamp. When `NULL` (the default), tied events keep their original row
#'   order.
#' @param time_threshold Sets the maximum gap, in seconds, allowed between
#'   consecutive events in the same event-log sequence. Longer gaps start a new
#'   sequence, and `FALSE` disables gap splitting so each actor or actor-session
#'   stays one sequence. The default is `900`.
#' @param timezone Sets the Olson time zone for timestamps that lack an offset.
#'   Timestamps carrying an offset (such as `...Z` or `+02:00`) are converted
#'   from that offset instead. The default is `"UTC"`.
#' @param state_cols Names the wide-table columns that represent sequence
#'   positions; all other columns become network metadata. Declared columns stay
#'   positions even when they contain only `0` and `1`. When `NULL` (the
#'   default), the table must have one column or a numbered run of position
#'   columns (such as `T1`, `T2` or `1`, `2`), with extra numeric columns treated
#'   as covariates and outside character or factor columns treated as covariates.
#'   Any other table, and columns of only `0` and `1`, must be declared, because
#'   nothing says whether they are positions or one-hot codes.
#' @param metadata_cols Names columns to retain as network metadata
#'   (covariates) rather than sequence positions, with no overlap with
#'   `state_cols`. A column left out of a numbered run is named in a message, and
#'   listing it here or in `state_cols` settles its role. The default is `NULL`.
#' @param codes Names the one-hot indicator columns (one per state, `1` when
#'   active) and marks `data` as one-hot data. The default is `NULL`.
#' @param window_size Sets how many consecutive rows form one window for
#'   one-hot data, defaulting to `3L`. For sequence data, windowing is configured
#'   inside `params` instead.
#' @param mode Chooses `"non-overlapping"` (the default) or `"overlapping"`
#'   windows for one-hot data. See [build_wtna()] for how overlapping window
#'   counts are computed.
#' @param group Names a column used to split the data into separate networks,
#'   returning a grouped network object. The default is `NULL`.
#' @param scaling Applies post-estimation rescaling to edge weights in the
#'   order given, while keeping zero weights at zero. Options are:
#'   * `"minmax"`: Rescales weights to `[0, 1]` across all cells for transition
#'     methods (so with no zero cell the smallest weight becomes `0`) or across
#'     non-zero weights into `(0, 1]` for other methods.
#'   * `"max"`: Divides weights by the largest absolute weight while preserving
#'     signs.
#'   * `"rank"`: Replaces non-zero weights with their ranks (`1` for the
#'     smallest; ties receive the average rank).
#'   * `"normalize"`: Scales each row so absolute weights sum to `1`, preserving
#'     signs; an undirected matrix that becomes asymmetric is kept as directed
#'     edges for both directions.
#'
#'   Both `"minmax"` and `"rank"` read the signed weight, so on a network with
#'   negative edges (`cor`, `pcor`, `glasso`, `ising`, `mgm`) every weight comes
#'   out positive and the most negative edge gets the lowest value. A partial
#'   correlation of `-0.10` among positive ones becomes a small positive weight.
#'   Options can be combined, such as `c("rank", "minmax")`. The default is
#'   `NULL`.
#' @param threshold Sets a cutoff on scaled edge weights after `scaling`;
#'   weights with absolute value below this number become zero. For example,
#'   `scaling = "max"` with `threshold = 0.5` drops edges below half the largest
#'   weight. The default is `0`.
#' @param labels Supplies replacement display labels applied after estimation
#'   as a two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list. It updates node display labels,
#'   weight-matrix dimnames, states in `data`, and names of `initial`, while
#'   leaving underlying node names and unlisted nodes unchanged. The default is
#'   `NULL`.
#' @param params Supplies estimator settings as a named list, defaulting to
#'   `list()`. It carries transition-counting options (`weighted`, `concat`) and
#'   windowing options (`window_size` with `window_span`, or `windowed = TRUE`
#'   for size `2`). With a window, transitions are counted between consecutive
#'   non-overlapping blocks of that many positions, as `tna::tna()` does, and
#'   `mode = "overlapping"` has no effect and gives a warning. The network keeps
#'   these settings, and the resampling verbs such as [bootstrap_network()]
#'   estimate again with them.
#' @return
#' Returns a network object (or a grouped network object when `group` is set),
#' matching [build_network()]. Printing the object gives an overview,
#' [extract_edges()] returns the edges, [extract_transition_matrix()] returns
#' the weights, and `cograph::splot()` draws the network.
#' @references
#' Saqr, M., L\enc{ó}{o}pez-Pernas, S., T\enc{ö}{o}rm\enc{ä}{a}nen, T.,
#' Kaliisa, R., Misiejuk, K., & Tikka, S. (2025). Transition network analysis:
#' A novel framework for modeling, visualizing, and identifying the temporal
#' patterns of learners and learning processes. In _Proceedings of the 15th
#' International Learning Analytics and Knowledge Conference (LAK25)_ (pp.
#' 351-361). ACM. \doi{10.1145/3706468.3706513}
#'
#' Tikka, S., L\enc{ó}{o}pez-Pernas, S., & Saqr, M. (2025). tna: An R package
#' for transition network analysis. _Applied Psychological Measurement_.
#' \doi{10.1177/01466216251348840}
#' @seealso
#' [build_network()] for every method; [build_ftna()], [build_atna()], and
#' [build_cna()] for the other transition networks; [bootstrap_network()] and
#' [permutation()] for inference.
#' @examples
#' build_network(trajectories, method = "relative")
#' build_tna(trajectories)
#'
#' build_tna(group_regulation_long, actor = "Actor", action = "Action",
#'           time = "Time", group = "Course", threshold = 0.05)
#' @export
build_tna <- function(data, start = FALSE, end = FALSE,
                      actor = NULL, action = NULL, time = NULL,
                      session = NULL, ..., order = NULL, time_threshold = 900,
                      timezone = "UTC", state_cols = NULL,
                      metadata_cols = NULL, codes = NULL, window_size = 3L,
                      mode = c("non-overlapping", "overlapping"),
                      group = NULL, scaling = NULL, threshold = 0,
                      labels = NULL, params = list()) {
  .forward_to_build_network("build_tna", "relative", ...names())
}

#' Estimate a frequency transition network analysis (FTNA) model
#'
#' @description
#' `build_ftna()` is a short form of `build_network(method = "frequency")`, and
#' it estimates a frequency transition network analysis model from sequences of
#' states. The edge from state A to state B equals the number of times B comes
#' immediately after A (Saqr et al., 2025).
#'
#' Counts grow with the number and length of sequences, so they are comparable
#' within one network. When you want transition probabilities instead, use
#' [build_tna()]. A matrix passed to `data` must hold non-negative whole
#' counts, and you can check how far the counts move under resampling with
#' [bootstrap_network()].
#'
#' @details
#' ## Scaling rules
#'
#' * `"minmax"`: Rescales weights to `[0, 1]`. For transition methods, it
#'   scales over every cell (so with no zero cell, the smallest weight becomes
#'   `0`). For other methods, it scales non-zero weights into `(0, 1]`.
#' * `"max"`: Divides weights by the largest absolute weight while keeping
#'   their signs.
#' * `"rank"`: Replaces non-zero weights with their ranks (`1` for the
#'   smallest; ties share the average rank).
#' * `"normalize"`: Scales each row so its absolute weights sum to `1` while
#'   keeping their signs. If this makes an undirected network's matrix
#'   asymmetric, the result becomes directed and keeps both values of a pair as
#'   edges.
#'
#' ## Windowed estimation in `params`
#'
#' When `window_size` is passed inside `params` (with `window_span`, or
#' `windowed = TRUE` for size `2`), transitions are counted between consecutive
#' non-overlapping blocks of that many positions, as `tna::tna()` does. Setting
#' `mode = "overlapping"` then has no effect and gives a warning.
#'
#' @param data Supplies the sequences as a wide data frame, an event log,
#'   one-hot code columns, or a square matrix of transition counts. A wide data
#'   frame has one row per sequence and one column per position, and an event log
#'   has one row per event and needs `action`. One-hot columns are declared with
#'   `codes`. A square matrix must hold non-negative whole numbers and is used as
#'   it is.
#' @param start Adds a start state before every sequence so the network shows
#'   where sequences begin, with an edge from it to each first state. The default
#'   is `FALSE` (no start state); `TRUE` adds `"Start"`, and a single string sets
#'   a custom label. One-hot data cannot use this option because its rows
#'   represent time points rather than sequences.
#' @param end Adds an end state in the cell after each sequence's last observed
#'   state so the network shows where sequences stop. It has no outgoing edges
#'   and no self-loop, unlike [mark_terminal_state()], which fills all trailing
#'   missing cells with an absorbing state. The default is `FALSE`, `TRUE` uses
#'   `"End"`, and a single string sets a custom label.
#' @param actor Names the column that identifies who each row belongs to, such
#'   as a person or a team. In an event log, each actor's events form a sequence
#'   that `session` or `time_threshold` can split further; in one-hot data, each
#'   actor's rows form the sequence. The default is `NULL`.
#' @param action Names the column holding each event's state and declares the
#'   data to be an event log. Column names carry no automatic role, so `action`,
#'   `actor`, `time`, and `session` are read only when set. A column called
#'   `Action` with nothing declared is therefore refused, and an undeclared time
#'   or session column beside `action` is named in a message. The default is
#'   `NULL`.
#' @param time Names the timestamp column of an event log. Events are ordered
#'   by this column, and a gap longer than `time_threshold` starts a new
#'   sequence. The default is `NULL`.
#' @param session Names the column that identifies sessions in an event log,
#'   where each session forms its own sequence even without `actor`. The default
#'   is `NULL`.
#' @param ... Passes further arguments to [build_network()], including `format`
#'   (`"auto"`, `"wide"`, `"long"`, or `"onehot"`) and the event-log time options
#'   `unix_time_unit`, `is_unix_time`, and `custom_format`. You cannot pass
#'   `method` here because each alias fixes its own method.
#' @param order Names the column that orders events sharing the same timestamp.
#'   Without it, tied events keep their original row order. The default is
#'   `NULL`.
#' @param time_threshold Sets the longest allowed gap, in seconds, between two
#'   events in the same event-log sequence before a new sequence starts. Setting
#'   `FALSE` disables this split so each actor or actor-session stays one
#'   sequence. The default is `900`.
#' @param timezone Sets the Olson time zone for timestamps without an offset.
#'   Timestamps that already include an offset, such as `...Z` or `+02:00`, are
#'   converted from that offset. The default is `"UTC"`.
#' @param state_cols Names the columns of a wide table that represent sequence
#'   positions, sending all other columns to network metadata. Declared columns
#'   count as positions even when they contain only `0` and `1`. With `NULL` (the
#'   default), the table must have one column or a numbered run of position
#'   columns such as `T1`, `T2` or `1`, `2`, with other numeric, character, or
#'   factor columns treated as covariates. Any other table, and columns of only
#'   `0` and `1`, must be declared, because nothing says whether they are
#'   positions or one-hot codes.
#' @param metadata_cols Names columns to keep as network metadata (covariates)
#'   rather than sequence positions, and they cannot overlap `state_cols`. A
#'   column left out of a numbered run is named in a message, and listing it here
#'   or in `state_cols` settles its role. The default is `NULL`.
#' @param codes Names the one-hot code columns, one per state with `1` when
#'   active, which declares the input as one-hot data. The default is `NULL`.
#' @param window_size Sets how many consecutive rows form one window for
#'   one-hot data. The default is `3L` (`3`). Windows on sequence data are
#'   controlled through `params` instead.
#' @param mode Chooses `"non-overlapping"` (the default) or `"overlapping"`
#'   windows for one-hot data. See [build_wtna()] for how overlapping windows are
#'   counted.
#' @param group Names a column used to split the data into separate networks,
#'   one per group value, returned together as a group of networks. The default
#'   is `NULL`.
#' @param scaling Applies post-estimation weight rescaling in the order given,
#'   leaving zero weights at zero. Options are `"minmax"`, `"max"`, `"rank"`, and
#'   `"normalize"`, which can be combined as in `c("rank", "minmax")`. The
#'   default is `NULL`.
#' @param threshold Sets a cutoff on absolute weights after `scaling`,
#'   replacing values below it with zero. For example, `scaling = "max"` with
#'   `threshold = 0.5` removes every edge below half the largest weight. The
#'   default is `0`.
#' @param labels Supplies replacement display labels after estimation as a
#'   two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list. It updates `nodes$label`,
#'   weight-matrix dimnames, states in `data`, and names of `initial`, while
#'   `nodes$name` and unlisted nodes keep their original names. The default is
#'   `NULL`.
#' @param params Supplies a named list of estimator settings, including
#'   `weighted`, `concat`, and `window_size` (with `window_span`, or
#'   `windowed = TRUE` for size `2`). The network stores these settings so
#'   resampling verbs such as [bootstrap_network()] can re-estimate with them.
#'   The default is `list()`.
#' @return
#' Returns a network (or a group of networks when `group` is set), matching
#' [build_network()]. Print it for an overview, read edges with
#' [extract_edges()], read counts with [extract_transition_matrix()], and plot
#' it with `cograph::splot()`.
#' @references
#' Saqr, M., L\enc{ó}{o}pez-Pernas, S., T\enc{ö}{o}rm\enc{ä}{a}nen, T.,
#' Kaliisa, R., Misiejuk, K., & Tikka, S. (2025). Transition network analysis:
#' A novel framework for modeling, visualizing, and identifying the temporal
#' patterns of learners and learning processes. In _Proceedings of the 15th
#' International Learning Analytics and Knowledge Conference (LAK25)_ (pp.
#' 351-361). ACM. \doi{10.1145/3706468.3706513}
#' @seealso
#' [build_network()] for every method; [build_tna()], [build_atna()] and
#' [build_cna()] for the other transition networks.
#' @examples
#' build_network(trajectories, method = "frequency")
#' build_ftna(trajectories)
#'
#' build_ftna(group_regulation_long, actor = "Actor", action = "Action",
#'            time = "Time", group = "Achiever")
#' @export
build_ftna <- function(data, start = FALSE, end = FALSE,
                       actor = NULL, action = NULL, time = NULL,
                       session = NULL, ..., order = NULL, time_threshold = 900,
                       timezone = "UTC", state_cols = NULL,
                       metadata_cols = NULL, codes = NULL, window_size = 3L,
                       mode = c("non-overlapping", "overlapping"),
                       group = NULL, scaling = NULL, threshold = 0,
                       labels = NULL, params = list()) {
  .forward_to_build_network("build_ftna", "frequency", ...names())
}

#' Estimate an attention transition network analysis (ATNA) model
#'
#' @description
#' `build_atna()` estimates an attention transition network analysis (ATNA)
#' model, which is a shorthand call to `build_network(method = "attention")`.
#' In this model, every later state in a sequence contributes to the network,
#' not only the immediately following state. A pair of positions `d` steps
#' apart adds `exp(-d / lambda)` to the edge from the earlier state to the
#' later one, so nearby successors carry the largest weight (Saqr et al.,
#' 2025).
#'
#' The resulting weights are summed decay weights rather than counts or
#' probabilities. They are comparable within one network, and you can set
#' `scaling = "normalize"` to make rows sum to `1`. Attention networks read
#' sequences and event logs, not one-hot data.
#'
#' @details
#' ## Scaling options
#'
#' * `"minmax"`: Rescales weights to `[0, 1]` across every cell for transition
#'   methods (following `tna`, so with no zero cell the smallest weight becomes
#'   `0`), or into `(0, 1]` over non-zero weights for other methods.
#' * `"max"`: Divides weights by the largest absolute weight while preserving
#'   signs.
#' * `"rank"`: Replaces non-zero weights with their ranks (`1` for the
#'   smallest, with ties sharing the average rank).
#' * `"normalize"`: Scales each row so its absolute weights sum to `1` while
#'   preserving signs. An undirected network whose matrix becomes asymmetric
#'   becomes directed, so both of a pair's values are kept.
#'
#' Zero weights remain zero under every scaling option.
#'
#' @param data Supplies the sequences as a data frame with one row per sequence
#'   and one column per position, or as an event log with one row per event when
#'   `action` is set.
#' @param start Controls whether a start state is inserted before every
#'   sequence so the network shows where sequences begin. It is linked to every
#'   state of the sequence, most strongly to the first. The default is `FALSE`,
#'   which adds no start state; `TRUE` adds one labelled `"Start"`, and a single
#'   string uses that label.
#' @param end Controls whether an end state is placed after each sequence's
#'   last observed state to show where sequences stop. The default is `FALSE`,
#'   while `TRUE` uses `"End"` and a single string sets a custom label. Unlike
#'   [mark_terminal_state()], which fills all trailing missing cells with an
#'   absorbing state, this end state fills one cell and has no self-loop. With
#'   the default `direction` it has no outgoing edges.
#' @param actor Names the column that identifies who each row belongs to, such
#'   as a person or a team. The default is `NULL`. In an event log, each actor's
#'   events form a sequence that can be split further by `session` or
#'   `time_threshold`.
#' @param action Names the column holding each event's state and marks the
#'   input as an event log. The default is `NULL`. Column names alone do not
#'   assign roles, so `action`, `actor`, `time`, and `session` are read only when
#'   explicitly set. A column called `Action` with nothing declared is therefore
#'   refused, and an undeclared time or session column beside `action` is named
#'   in a message.
#' @param time Names the timestamp column of an event log. The default is
#'   `NULL`. Events are ordered by this column, and any gap longer than
#'   `time_threshold` starts a new sequence.
#' @param session Names the column that identifies sessions in an event log.
#'   The default is `NULL`. Each session forms its own sequence, even when
#'   `actor` is not supplied.
#' @param ... Passes additional arguments to [build_network()], including
#'   `format` (`"auto"`, `"wide"`, or `"long"`, to force a reading of `data`) and
#'   the event-log time options `unix_time_unit`, `is_unix_time`, and
#'   `custom_format` from [prepare()]. Supplying `method` is not allowed because
#'   this alias fixes the method to attention.
#' @param order Names the column that breaks ties among events sharing the same
#'   timestamp. The default is `NULL`, which leaves tied events in their original
#'   row order.
#' @param time_threshold Sets the longest allowed gap, in seconds, between two
#'   events in the same sequence of an event log. The default is `900`, and a
#'   longer gap starts a new sequence. Setting `FALSE` disables the split so each
#'   actor or actor-session stays one sequence.
#' @param timezone Sets the Olson time zone for timestamps that do not include
#'   an offset, passed to [prepare()]. The default is `"UTC"`. Timestamps that
#'   already carry an offset, such as `...Z` or `+02:00`, are converted from that
#'   offset.
#' @param state_cols Identifies which columns of a wide table are sequence
#'   positions, sending all other columns to network metadata. The default is
#'   `NULL`. Declared columns are treated as positions even if they contain only
#'   `0` and `1`, whereas leaving it unset requires a single column or a numbered
#'   run such as `T1`, `T2` or `1`, `2`. Numeric columns beside the run and
#'   character or factor columns outside it are then covariates. Any other table
#'   must have its columns declared, and so must a table of only `0` and `1`
#'   columns, because nothing says whether those are positions or one-hot codes.
#' @param metadata_cols Identifies columns to keep as network metadata rather
#'   than sequence positions. The default is `NULL`. These columns cannot overlap
#'   `state_cols`, and a column left out of a numbered run is named in a message,
#'   which listing it here or in `state_cols` settles.
#' @param lambda Sets the decay length that controls how far along a sequence
#'   attention reaches. The default is `1`. Larger values let more distant states
#'   contribute more strongly to the edge weights.
#' @param direction Controls which pairs of positions are linked in the
#'   network. The default is `"forward"`, which links each state to later states;
#'   `"backward"` links to earlier states, and `"both"` links in both directions.
#' @param decay Supplies a custom function of `(ti, tj, lambda)` that returns
#'   one weight per pair of positions. The default is `NULL`, which uses
#'   exponential decay.
#' @param group Names a column used to split the data and estimate one network
#'   per group value. The default is `NULL`.
#' @param scaling Specifies post-estimation weight rescaling applied in the
#'   order given. The default is `NULL` (no rescaling), and options can be
#'   combined such as `c("rank", "minmax")`.
#' @param threshold Sets a cutoff below which scaled weights are replaced by
#'   zero. The default is `0` (no thresholding). Filtering happens after
#'   `scaling`, so `scaling = "max"` with `threshold = 0.5` removes edges below
#'   half the largest weight.
#' @param labels Supplies replacement display labels applied after estimation
#'   as a two-column data frame (`name`, `label`), a named character vector, or a
#'   named list. The default is `NULL`. It updates `nodes$label`, matrix
#'   dimnames, states in `data`, and names of `initial`, while leaving
#'   `nodes$name` and unlisted nodes unchanged.
#' @param params Supplies estimator settings as a named list, as in
#'   [build_tna()], although the window settings described there are not
#'   available for this method and `weighted` has no effect. The default is
#'   `list()`. It also accepts `duration` (one value per position, accumulated
#'   into times) or `time_matrix` (one row per sequence, one column per
#'   position), which measure the distance in time instead of positions.
#' @return
#' A network object (or a grouped network object when `group` is supplied), as
#' returned by [build_network()].
#' @references
#' Saqr, M., L\enc{ó}{o}pez-Pernas, S., T\enc{ö}{o}rm\enc{ä}{a}nen, T.,
#' Kaliisa, R., Misiejuk, K., & Tikka, S. (2025). Transition network analysis:
#' A novel framework for modeling, visualizing, and identifying the temporal
#' patterns of learners and learning processes. In _Proceedings of the 15th
#' International Learning Analytics and Knowledge Conference (LAK25)_ (pp.
#' 351-361). ACM. \doi{10.1145/3706468.3706513}
#' @seealso
#' [build_network()] for every method; [build_tna()] for the transitions to the
#' next state only.
#' @examples
#' build_network(trajectories, method = "attention")
#' build_atna(trajectories)
#'
#' build_atna(trajectories, lambda = 2, direction = "both")
#' @export
build_atna <- function(data, start = FALSE, end = FALSE,
                       actor = NULL, action = NULL, time = NULL,
                       session = NULL, ..., order = NULL, time_threshold = 900,
                       timezone = "UTC", state_cols = NULL,
                       metadata_cols = NULL, lambda = 1,
                       direction = c("forward", "backward", "both"),
                       decay = NULL, group = NULL, scaling = NULL,
                       threshold = 0, labels = NULL, params = list()) {
  .forward_to_build_network("build_atna", "attention", ...names())
}

#' Estimate a co-occurrence network analysis (CNA) model
#'
#' @description
#' `build_cna()` estimates a co-occurrence network analysis (CNA) model. It is
#' a shorthand call to `build_network(method = "co_occurrence")`. The result is
#' an undirected network of states that appear in the same sequence. An edge
#' between state A and state B counts pairs of positions in one sequence that
#' hold A and B in either order (Saqr et al., 2025).
#'
#' The network shows how often two states occur together, not which state came
#' first. Use [build_tna()] when you need transition order. For one-hot coded
#' data, co-occurrences are counted inside windows, as in [build_wtna()].
#'
#' @details
#' Use `build_cna()` when your research question asks which states co-occur
#' within the same learner trajectory, session, or window. In a wide table
#' without `state_cols`, a single column or a numbered prefix run such as `T1`,
#' `T2` is read as positions; extra numeric columns act as covariates, and
#' character or factor columns outside the run are covariates. Any other frame,
#' and a frame of only `0` and `1`, needs its columns declared.
#'
#' ## Scaling weights
#'
#' Zero weights remain zero under every `scaling` option.
#'
#' * `"minmax"`: Rescales weights to `[0, 1]` over all cells, so with no zero
#'   cell the smallest weight becomes `0`.
#' * `"max"`: Divides weights by the largest absolute weight while keeping
#'   signs.
#' * `"rank"`: Replaces non-zero weights with their ranks, starting at `1` with
#'   average ranks for ties.
#' * `"normalize"`: Divides each row so its absolute weights sum to `1`, which
#'   can turn an undirected matrix asymmetric and make the network directed.
#'
#' ## Estimator parameters
#'
#' `params` accepts the `weighted` and `concat` options of `tna`. Windowed
#' sequence estimation uses `window_size` (with `window_span`, or
#' `windowed = TRUE` for a size of `2`) and counts the pairs of positions
#' inside each non-overlapping block, including each position with itself.
#' `mode = "overlapping"` is then ignored with a warning. Resampling functions
#' such as [bootstrap_network()] re-estimate with these settings.
#'
#' @param data Supplies the sequences to analyze. It can be a wide data frame
#'   with one row per sequence and one column per position, an event log with
#'   `action` set, one-hot columns named in `codes`, or a square matrix of counts
#'   or weights. A square matrix must hold non-negative whole numbers, and its
#'   counts are used as they are.
#' @param start Adds a start state before each sequence. The network is
#'   undirected, so this state is linked to every state of the sequence, not only
#'   to the first. The default is `FALSE` (no start state); `TRUE` adds
#'   `"Start"`, and a single string uses that label. It cannot be used with
#'   one-hot data, because those rows represent time points rather than
#'   sequences.
#' @param end Places an end state in the cell after the last observed state of
#'   each sequence. The default is `FALSE` (no end state); `TRUE` uses `"End"`,
#'   and a single string sets a custom label. It is linked to every state of the
#'   sequence and has no self-loop. [mark_terminal_state()] instead fills all
#'   trailing missing cells with an absorbing state. Like `start`, it cannot be
#'   used with one-hot data.
#' @param actor Names the column that identifies who owns each row, such as a
#'   person or team. The default is `NULL`. In event logs, events are grouped by
#'   actor and split further by `session` or `time_threshold`; in one-hot data,
#'   rows are grouped by actor.
#' @param action Names the column holding each event's state and marks `data`
#'   as an event log. The default is `NULL`. Column names alone do not assign
#'   roles, so `action`, `actor`, `time`, and `session` are read only when
#'   declared. A column called `Action` that is not declared is refused, and a
#'   message names a time or session column left undeclared beside `action`.
#' @param time Names the timestamp column in an event log. The default is
#'   `NULL`. Events are sorted by this column, and gaps longer than
#'   `time_threshold` start a new sequence.
#' @param session Names the column that groups events into sessions within an
#'   event log. The default is `NULL`. Each session forms its own sequence, even
#'   when `actor` is omitted.
#' @param ... Passes extra arguments to the underlying network builder. You can
#'   supply `format` (`"auto"`, `"wide"`, `"long"`, or `"onehot"`) to force how
#'   `data` is read. For event logs, you can also pass time-parsing options
#'   (`unix_time_unit`, `is_unix_time`, `custom_format`). `method` cannot be
#'   given.
#' @param order Names the column that breaks ties among events with identical
#'   timestamps. The default is `NULL`, which keeps tied events in their original
#'   row order.
#' @param time_threshold Sets the maximum gap in seconds between two events in
#'   the same sequence of an event log. The default is `900`. Setting `FALSE`
#'   disables gap splitting so each actor or actor-session stays one sequence.
#' @param timezone Sets the Olson time zone for timestamps that lack an offset.
#'   The default is `"UTC"`. Timestamps that already include an offset, such as
#'   `...Z` or `+02:00`, are converted from that offset.
#' @param state_cols Names the columns of a wide table that hold sequence
#'   positions. The default is `NULL`. Declared columns are treated as positions
#'   even if they contain only `0` and `1`, while all other columns move to
#'   metadata.
#' @param metadata_cols Names columns to retain as network metadata rather than
#'   sequence positions. The default is `NULL`. These columns cannot overlap
#'   `state_cols`. A message names a column left out of a numbered run of
#'   positions, and listing it here or in `state_cols` settles its role.
#' @param codes Names the one-hot indicator columns, one per state, where `1`
#'   marks an active state. The default is `NULL`. Setting `codes` declares the
#'   input as one-hot data.
#' @param window_size Sets how many consecutive rows form one window for
#'   one-hot data. The default is `3L`. Windows on sequence data are configured
#'   through `params` instead.
#' @param mode Chooses `"non-overlapping"` (default) or `"overlapping"` windows
#'   for one-hot data. Overlapping window counts follow the rules described for
#'   [build_wtna()].
#' @param type Chooses whether edge weights stay as counts (`"frequency"`,
#'   default) or divide each row by its sum (`"relative"`). Relative scaling
#'   makes the resulting network directed.
#' @param group Names a column used to split `data` and estimate one network
#'   per group. The default is `NULL`.
#' @param scaling Applies post-estimation rescaling to weights in the order
#'   listed. The default is `NULL`. Combining options such as
#'   `c("rank", "minmax")` runs them sequentially.
#' @param threshold Sets weights whose absolute value falls below this cutoff
#'   to zero. The default is `0`. The cutoff is applied after `scaling`, so
#'   `scaling = "max"` with `threshold = 0.5` drops edges below half the largest
#'   weight.
#' @param labels Replaces node display labels after estimation using a
#'   two-column data frame (`name`, `label`), a named character vector, or a
#'   named list. The default is `NULL`. It updates displayed labels, matrix
#'   dimension names, states in `data`, and `initial` names while keeping
#'   original identifiers and unlisted nodes unchanged.
#' @param params Supplies estimator settings as a named list, defaulting to
#'   `list()`. It carries transition-counting options, window settings for
#'   sequence data, and settings reused by resampling functions.
#' @return
#' A network object, or a grouped collection of network objects when `group` is
#' supplied, matching the return value of [build_network()].
#' @references
#' Saqr, M., L\enc{ó}{o}pez-Pernas, S., T\enc{ö}{o}rm\enc{ä}{a}nen, T.,
#' Kaliisa, R., Misiejuk, K., & Tikka, S. (2025). Transition network analysis:
#' A novel framework for modeling, visualizing, and identifying the temporal
#' patterns of learners and learning processes. In _Proceedings of the 15th
#' International Learning Analytics and Knowledge Conference (LAK25)_ (pp.
#' 351-361). ACM. \doi{10.1145/3706468.3706513}
#' @seealso
#' [build_network()] for all available methods, and [build_tna()] for directed
#' state order.
#' @examples
#' build_network(trajectories, method = "co_occurrence")
#' build_cna(trajectories)
#'
#' build_cna(trajectories, scaling = "max", threshold = 0.1)
#' @export
build_cna <- function(data, start = FALSE, end = FALSE,
                      actor = NULL, action = NULL, time = NULL,
                      session = NULL, ..., order = NULL, time_threshold = 900,
                      timezone = "UTC", state_cols = NULL,
                      metadata_cols = NULL, codes = NULL, window_size = 3L,
                      mode = c("non-overlapping", "overlapping"),
                      type = c("frequency", "relative"), group = NULL,
                      scaling = NULL, threshold = 0, labels = NULL,
                      params = list()) {
  .forward_to_build_network("build_cna", "co_occurrence", ...names())
}

#' Estimate an n-gram transition network analysis model
#'
#' @description
#' `build_ngram()` estimates an n-gram transition network analysis model from
#' windows of `n_gram` consecutive states. It is a short call for
#' `build_network(method = "ngram")`. Each window adds each of its adjacent
#' pairs once, so a pair inside a sequence is counted up to `n_gram - 1` times,
#' as `tna::build_model(type = "n-gram")` counts it.
#'
#' Windows run over every position of the row, including missing cells. Because
#' of this rule, a pair near the end of a sequence followed by missing cells
#' can be counted more often than the same pair at the end of a full row. With
#' `n_gram = 3`, the row `A, B, C` gives `B -> C` a count of `1`, and the row
#' `A, B, C, NA, NA` gives a count of `2` from the windows `A B C` and
#' `B C NA`.
#'
#' The returned weights are raw counts by default. Set `scaling = "normalize"`
#' to obtain row probabilities. When `n_gram = 2`, the network matches
#' [build_ftna()].
#'
#' @details
#' ## How to read the result
#'
#' Start with the edge weights and node labels in the returned object. Raw
#' counts show how often each transition appeared inside overlapping windows of
#' length `n_gram`. Use `scaling = "normalize"` when you want row-wise
#' transition shares.
#'
#' ## Window counting and missing values
#'
#' Each window of `n_gram` consecutive cells contributes each adjacent pair
#' once. Because trailing missing values stay inside the sliding window, short
#' sequences with `NA` padding can accumulate higher counts on late pairs than
#' complete rows of the same length.
#'
#' @param data Supplies the sequences as a data frame with one row per sequence
#'   and one column per position, or as an event log with one row per event when
#'   `action` is set. One-hot data cannot be used with this method.
#' @param start Controls whether a start state is placed before every sequence
#'   so the network shows where sequences begin. The default is `FALSE` for no
#'   start state; `TRUE` adds `"Start"`, and a single string uses that label,
#'   creating an edge from the start state to each sequence's first state.
#' @param end Controls whether an end state is placed in the cell after each
#'   sequence's last observed state to show where sequences stop. The default is
#'   `FALSE`; `TRUE` uses `"End"`, and a single string uses that label. Unlike
#'   [mark_terminal_state()], which fills all trailing missing cells with an
#'   absorbing state, this state has no outgoing edges and no self-loop.
#' @param actor Names the column that identifies who owns each row, such as a
#'   person or team. The default is `NULL`. Setting it groups event logs by actor
#'   before any `session` or `time_threshold` split.
#' @param action Names the column holding each event's state and marks the data
#'   as an event log. The default is `NULL`, and column names alone do not assign
#'   roles. `actor`, `time`, and `session` are read only when declared. A column
#'   called `Action` that is not declared is refused, and a message names a time
#'   or session column left undeclared beside `action`.
#' @param time Names the timestamp column of an event log. The default is
#'   `NULL`. When supplied, events are ordered by time and gaps longer than
#'   `time_threshold` start a new sequence.
#' @param session Names the column that identifies sessions in an event log.
#'   The default is `NULL`. Each session forms its own sequence, even when
#'   `actor` is not set.
#' @param order Names the column that breaks ties among events sharing a
#'   timestamp. The default is `NULL`, which leaves tied events in their original
#'   row order.
#' @param time_threshold Sets the longest allowed gap in seconds between two
#'   events of the same sequence in an event log. The default is `900`. Longer
#'   gaps start a new sequence, while `FALSE` disables the split so each actor or
#'   actor-session stays one sequence.
#' @param timezone Sets the Olson time zone used for timestamps without an
#'   offset. The default is `"UTC"`. Timestamps that already include an offset,
#'   such as `...Z` or `+02:00`, are converted from that offset.
#' @param state_cols Names the columns of a wide table that hold sequence
#'   positions, sending all other columns to network metadata. The default is
#'   `NULL`. Declared columns count as positions even if they contain only `0`
#'   and `1`, whereas leaving it `NULL` expects one column or a numbered run such
#'   as `T1, T2` or `1, 2`. Numeric columns beside the run, and character or
#'   factor columns outside it, are then covariates. Any other frame, and a frame
#'   of only `0` and `1`, needs its columns declared.
#' @param metadata_cols Names columns to retain as network metadata rather than
#'   sequence positions. The default is `NULL`. These columns cannot overlap
#'   `state_cols`, and a message names a column left out of a numbered run of
#'   positions. Listing it here or in `state_cols` settles its role.
#' @param n_gram Sets the window length as a whole number of at least `2`. The
#'   default is `2L`. Larger values allow an adjacent pair inside a sequence to
#'   be counted across more overlapping windows.
#' @param group Names a column used to split the data and estimate one network
#'   per value. The default is `NULL`. Setting it changes the return object to a
#'   grouped network collection.
#' @param scaling Controls post-estimation rescaling of edge weights in the
#'   order listed. The default is `NULL`.
#'   * `"minmax"`: Rescales weights to `[0, 1]` across all cells, so with no zero
#'     cell the smallest weight becomes `0`.
#'   * `"max"`: Divides weights by the largest absolute weight while keeping
#'     signs.
#'   * `"rank"`: Replaces non-zero weights with their ranks, starting at `1` for
#'     the smallest and averaging ties.
#'   * `"normalize"`: Scales each row so its absolute weights sum to `1`, keeping
#'     signs.
#'   * Zero weights remain zero under every option, `"minmax"` and `"rank"` read
#'     signed weights so negative edges can become positive, and options can be
#'     combined such as `c("rank", "minmax")`.
#' @param threshold Sets the cutoff below which scaled weights are set to zero
#'   by absolute value. The default is `0`. Applying it after `scaling` removes
#'   edges below the cutoff on the rescaled weights. With `scaling = "max"` and
#'   `threshold = 0.5`, every edge under half the largest weight is removed.
#' @param labels Supplies replacement display labels after estimation as a
#'   two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list. The default is `NULL`. It updates node
#'   display labels, weight matrix dimension names, states in `data`, and names
#'   of `initial`, while keeping original node names and leaving unlisted nodes
#'   unchanged.
#' @param params Supplies estimator settings as a named list, such as the
#'   `concat` option of `tna`. The default is `list()`. The windows of this
#'   method are set with `n_gram`, not with `window_size` in `params`.
#' @param ... Passes extra arguments to the underlying network builder,
#'   including `format` (`"auto"`, `"wide"`, or `"long"`) and event-log time
#'   options (`unix_time_unit`, `is_unix_time`, `custom_format`). A separate
#'   method argument cannot be supplied here.
#' @return
#' Returns a network object representing the estimated n-gram model, or a
#' grouped network object when `group` is supplied, as [build_network()]
#' returns it.
#' @references
#' Tikka, S., L\enc{ó}{o}pez-Pernas, S., & Saqr, M. (2025). tna: An R package
#' for transition network analysis. _Applied Psychological Measurement_.
#' \doi{10.1177/01466216251348840}
#' @seealso
#' [build_network()] for every method; [build_gap()] and [build_reverse()] for
#' the other tna model types.
#' @examples
#' build_network(trajectories, method = "ngram", n_gram = 3)
#' build_ngram(trajectories, n_gram = 3)
#' @export
build_ngram <- function(data, start = FALSE, end = FALSE,
                        actor = NULL, action = NULL, time = NULL,
                        session = NULL, order = NULL, time_threshold = 900,
                        timezone = "UTC", state_cols = NULL,
                        metadata_cols = NULL, n_gram = 2L, group = NULL,
                        scaling = NULL, threshold = 0, labels = NULL,
                        params = list(), ...) {
  .forward_to_build_network("build_ngram", "ngram", ...names())
}

#' Estimate a gap transition network analysis model
#'
#' @description
#' `build_gap()` estimates a gap transition network analysis model. It is a
#' shorthand for `build_network(method = "gap")`. The model links each state to
#' states that appear up to `max_gap + 1` positions later, weighting each pair
#' by one over its distance, as `tna::build_model(type = "gap")` does. The
#' resulting weights are raw weighted counts. Set `scaling = "normalize"` to
#' obtain row probabilities.
#'
#' @details
#' Setting `max_gap = 0` restricts pairs to adjacent positions, while larger
#' values also link states up to `max_gap + 1` positions away.
#'
#' @param data Provides the sequences as a data frame with one row per sequence
#'   and one column per position, or as an event log with one row per event and
#'   `action` set. This method does not read one-hot data.
#' @param start Adds a start state before every sequence so the network shows
#'   where sequences begin, with an edge to each sequence's first state and, as
#'   for any other state, weaker edges to later states up to `max_gap + 1`
#'   positions away. The default is `FALSE` (no start state). `TRUE` adds a state
#'   labelled `"Start"`, and a single string uses that label.
#' @param end Places an end state in the cell after each sequence's last
#'   observed state so the network shows where sequences stop. The default is
#'   `FALSE` (no end state). `TRUE` uses `"End"`, and a single string uses that
#'   label. Unlike [mark_terminal_state()], which fills all trailing missing
#'   cells with an absorbing state, an end state has no outgoing edges and no
#'   self-loop.
#' @param actor Names the column that identifies who each row belongs to, such
#'   as a person or a team. The default is `NULL`. In an event log, each actor's
#'   events form a sequence that `session` or `time_threshold` can split further.
#' @param action Names the column holding each event's state, and setting it
#'   marks the data as an event log. The default is `NULL`. Column names alone
#'   assign no role, so `action`, `actor`, `time`, and `session` are read only
#'   when declared. A column called `Action` with nothing declared is therefore
#'   refused, and an undeclared time or session column beside `action` is named
#'   in a message.
#' @param time Names the timestamp column of an event log. The default is
#'   `NULL`. Events are ordered by this column, and a gap longer than
#'   `time_threshold` starts a new sequence.
#' @param session Names the column that identifies sessions in an event log.
#'   The default is `NULL`. Each session forms its own sequence, even when
#'   `actor` is not set.
#' @param order Names the column that orders events sharing a timestamp. The
#'   default is `NULL`. Without it, tied events keep their original row order.
#' @param time_threshold Sets the longest allowed gap, in seconds, between two
#'   events in the same sequence of an event log. The default is `900`. A longer
#'   gap starts a new sequence, whereas `FALSE` disables the split so each actor
#'   or actor-session stays one sequence.
#' @param timezone Sets the Olson time zone for timestamps that have no offset.
#'   The default is `"UTC"`. Timestamps that carry an offset, such as `...Z` or
#'   `+02:00`, are converted from it.
#' @param state_cols Names the columns of a wide table that represent sequence
#'   positions. The default is `NULL`. Any other column moves to the network's
#'   metadata, and declared columns stay positions even when they contain only
#'   `0` and `1`. When left `NULL`, the table must have one column or a numbered
#'   run of position columns such as `T1`, `T2`, or `1`, `2`; numeric columns
#'   beside the run and character or factor columns outside it act as covariates.
#'   Any other table must have its columns declared, and so must a table of only
#'   `0` and `1` columns, because nothing says whether those are positions or
#'   one-hot codes.
#' @param metadata_cols Names columns to keep as network metadata (covariates)
#'   rather than positions. The default is `NULL`. These columns cannot overlap
#'   `state_cols`, and a column left out of a numbered run is named in a message,
#'   which listing it here or in `state_cols` settles.
#' @param max_gap Sets how many states may lie between the two states of a
#'   pair, as a whole number of at least `0`. The default is `1`.
#' @param group Names a column used to split the data into one network per
#'   value. The default is `NULL`.
#' @param scaling Applies post-estimation rescaling to the weights in the order
#'   listed. The default is `NULL` (no rescaling). Options are:
#'   * `"minmax"`: Rescales weights to `[0, 1]` across every cell for transition
#'     methods (following `tna`'s rule, so with no zero cell the smallest weight
#'     becomes `0`), or across non-zero weights into `(0, 1]` for other methods.
#'   * `"max"`: Divides weights by the largest absolute weight while keeping
#'     signs.
#'   * `"rank"`: Replaces non-zero weights with their ranks (starting at `1`,
#'     with ties sharing the average rank).
#'   * `"normalize"`: Scales each row so absolute weights sum to `1`; an
#'     undirected network made asymmetric becomes directed so both values remain
#'     as edges.
#'   * Zero weights stay zero under every option, and options can be combined
#'     such as `c("rank", "minmax")`.
#' @param threshold Sets weights whose absolute value falls below this number
#'   to zero. The default is `0` (no thresholding). The cutoff applies after
#'   `scaling`, so `scaling = "max"` with `threshold = 0.5` removes every edge
#'   below half the largest weight.
#' @param labels Supplies replacement display labels for nodes after
#'   estimation, as a two-column data frame (`name`, `label`), a named character
#'   vector `c(name = "label")`, or a named list. The default is `NULL`. It
#'   updates node labels, weight matrix dimension names, data states, and initial
#'   names while keeping original names as node names and leaving unlisted nodes
#'   unchanged.
#' @param params Supplies estimator settings as a named list, as in
#'   [build_tna()]. The default is `list()`. The window settings described there
#'   are not available for this method, and `weighted` has no effect.
#' @param ... Passes additional arguments to [build_network()], including
#'   `format` (`"auto"`, `"wide"`, or `"long"`, to force a reading of `data`) and
#'   the event-log time options `unix_time_unit`, `is_unix_time`, and
#'   `custom_format`. `method` cannot be supplied because each alias fixes its
#'   own method.
#' @return
#' A network object, or a grouped collection of network objects when `group` is
#' supplied, matching what [build_network()] returns.
#' @references
#' Tikka, S., L\enc{ó}{o}pez-Pernas, S., & Saqr, M. (2025). tna: An R package
#' for transition network analysis. _Applied Psychological Measurement_.
#' \doi{10.1177/01466216251348840}
#' @seealso
#' [build_network()] for every method; [build_ngram()] and [build_reverse()]
#' for the other tna model types.
#' @examples
#' build_network(trajectories, method = "gap", max_gap = 2)
#' build_gap(trajectories, max_gap = 2)
#' @export
build_gap <- function(data, start = FALSE, end = FALSE,
                      actor = NULL, action = NULL, time = NULL,
                      session = NULL, order = NULL, time_threshold = 900,
                      timezone = "UTC", state_cols = NULL,
                      metadata_cols = NULL, max_gap = 1L, group = NULL,
                      scaling = NULL, threshold = 0, labels = NULL,
                      params = list(), ...) {
  .forward_to_build_network("build_gap", "gap", ...names())
}

#' Estimate a reverse transition network analysis model
#'
#' @description
#' `build_reverse()` estimates a reverse, or reply, transition network analysis
#' model. It is a shortcut for `build_network(method = "reverse")`. In this
#' network, an edge from state A to state B counts how often A appears
#' immediately after B, so each state points to the state it answers. The
#' result is the transpose of the frequency network, as
#' `tna::build_model(type = "reverse")` computes it.
#'
#' By default, edge weights are raw counts. Set `scaling = "normalize"` to
#' obtain row probabilities. To weight the same replies by speed instead, use
#' [build_latency()].
#'
#' @details
#' A column named `Action` with nothing declared is refused. An undeclared time
#' or session column beside `action` is named in a message.
#'
#' ## Scaling
#'
#' Options can be combined in order, such as `c("rank", "minmax")`.
#'
#' @param data Supplies the sequences as a data frame with one row per sequence
#'   and one column per position, or as an event log with one row per event when
#'   `action` is set. This method does not read one-hot data.
#' @param start Adds a start state before every sequence so the network shows
#'   where sequences begin. Because reply edges point backward, the edge runs
#'   from each sequence's first state to the start state. The default `FALSE`
#'   adds no start state, `TRUE` adds one labelled `"Start"`, and a single string
#'   uses that label.
#' @param end Places an end state in the cell after each sequence's last
#'   observed state to show where sequences stop. In a reverse network its only
#'   edges go from it to those last states. The default `FALSE` adds none, `TRUE`
#'   uses `"End"`, and a single string sets a custom label. Unlike
#'   [mark_terminal_state()], which fills all trailing missing cells with an
#'   absorbing state, this end state fills one cell and has no self-loop.
#' @param actor Names the column that identifies who each row belongs to, such
#'   as a person or team. In an event log, each actor's events form a sequence,
#'   split further by `session` or `time_threshold`. The default is `NULL`.
#' @param action Names the column holding each event's state, which marks
#'   `data` as an event log. Column names do not assign roles on their own
#'   because `action`, `actor`, `time`, and `session` are read only when named.
#'   The default is `NULL`.
#' @param time Names the timestamp column of an event log used to order events.
#'   Gaps longer than `time_threshold` start a new sequence. The default is
#'   `NULL`.
#' @param session Names the column identifying sessions in an event log so each
#'   session forms its own sequence, even without `actor`. The default is `NULL`.
#' @param order Names the column that breaks ties among events sharing a
#'   timestamp. Without it, tied events keep their original row order. The
#'   default is `NULL`.
#' @param time_threshold Sets the longest allowed gap, in seconds, between two
#'   events in the same sequence of an event log before a new sequence starts.
#'   Passing `FALSE` disables gap splitting so each actor or actor-session forms
#'   one sequence. The default is `900`.
#' @param timezone Sets the Olson time zone for timestamps that lack an offset,
#'   passed to [prepare()]. Timestamps that include an offset, such as `...Z` or
#'   `+02:00`, are converted from it. The default is `"UTC"`.
#' @param state_cols Names the wide-table columns that hold sequence positions,
#'   while all other columns become metadata. Declared columns act as positions
#'   even when they contain only `0` and `1`. When left as `NULL` (the default),
#'   the table must have one column or a numbered run of position columns such as
#'   `T1`, `T2`, or `1`, `2`; extra numeric columns are then covariates, and
#'   character or factor columns outside the run are covariates. Any other table
#'   must have its columns declared, and so must a table of only `0` and `1`
#'   columns, because nothing says whether those are positions or one-hot codes.
#' @param metadata_cols Names columns to keep as network metadata (covariates)
#'   rather than sequence positions, and they cannot overlap `state_cols`. A
#'   column left out of a numbered run of positions is named in a message, and
#'   listing it here or in `state_cols` settles its role. The default is `NULL`.
#' @param weighted Controls whether each pair is weighted by `1 / length` of
#'   its sequence. The default is `FALSE`.
#' @param group Names a column used to split the data and estimate one network
#'   per group value. The default is `NULL`.
#' @param scaling Applies post-estimation rescaling to weights in the order
#'   given, keeping zero weights at zero under every option. The default is
#'   `NULL` (no rescaling).
#'   * `"minmax"`: Rescales weights to `[0, 1]` across every cell for transition
#'     methods (following `tna`, so with no zero cell the smallest weight becomes
#'     `0`), or across non-zero weights into `(0, 1]` for other methods.
#'   * `"max"`: Divides weights by the largest absolute weight while preserving
#'     signs.
#'   * `"rank"`: Replaces non-zero weights with their ranks, starting at `1` for
#'     the smallest with ties averaged.
#'   * `"normalize"`: Scales each row so absolute weights sum to `1` while
#'     preserving signs. An undirected network whose matrix becomes asymmetric
#'     becomes directed, so both of a pair's values are kept.
#' @param threshold Sets the cutoff below which weights (by absolute value) are
#'   set to zero after `scaling`. For example, `scaling = "max"` with
#'   `threshold = 0.5` removes edges below half the largest weight. The default
#'   is `0` (no thresholding).
#' @param labels Supplies replacement display labels after estimation as a
#'   two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list. It updates `nodes$label`, weight
#'   matrix dimnames, states in `data`, and names of `initial`, while
#'   `nodes$name` keeps original names and unlisted nodes stay unchanged. The
#'   default is `NULL`.
#' @param params Supplies estimator settings as a named list, as in
#'   [build_tna()], except that the window settings described there are not
#'   available for this method. The default is `list()`.
#' @param ... Passes additional arguments to [build_network()], including
#'   `format` (`"auto"`, `"wide"`, or `"long"`, to force a reading of `data`)
#'   and, for event logs, [prepare()] options `unix_time_unit`, `is_unix_time`,
#'   and `custom_format`. Passing `method` is not allowed because each alias
#'   fixes its own method.
#' @return
#' Returns a network object, or a grouped network object when `group` is
#' supplied, matching the output of [build_network()].
#' @references
#' Tikka, S., L\enc{ó}{o}pez-Pernas, S., & Saqr, M. (2025). tna: An R package
#' for transition network analysis. _Applied Psychological Measurement_.
#' \doi{10.1177/01466216251348840}
#' @seealso
#' [build_network()] for every method; [build_latency()] for replies weighted
#' by speed.
#' @examples
#' build_network(trajectories, method = "reverse")
#' build_reverse(trajectories)
#' @export
build_reverse <- function(data, start = FALSE, end = FALSE,
                          actor = NULL, action = NULL, time = NULL,
                          session = NULL, order = NULL, time_threshold = 900,
                          timezone = "UTC", state_cols = NULL,
                          metadata_cols = NULL, weighted = FALSE,
                          group = NULL, scaling = NULL, threshold = 0,
                          labels = NULL, params = list(), ...) {
  .forward_to_build_network("build_reverse", "reverse", ...names())
}

# ---- Message logs ----

#' Estimate a latency network analysis model
#'
#' @description
#' `build_latency()`, which is shorthand for
#' `build_network(method = "latency")`, estimates a latency network analysis
#' model from a message log. It helps researchers measure how quickly senders
#' respond to one another in sequences of messages. In the resulting network,
#' the edge from sender A to sender B holds the average weight of A's replies
#' to B, where faster replies receive higher weights. An immediate reply weighs
#' `1`, and the weight falls linearly to `floor` at `cap` (Templeton et al.,
#' 2022).
#'
#' In [build_network()], the four latency settings are named `latency_floor`,
#' `latency_cap`, `latency_aggregate`, and `latency_scope`.
#'
#' @details
#' ## Reply weights and sequences
#'
#' The edges come from the directed replies of [build_reverse()]. Within each
#' sequence, an event points from its sender (the responder) to the sender of
#' the preceding event. A sender who posts twice in a row produces a self-loop
#' on the diagonal using the same rule.
#'
#' For a reply taking `t` seconds, the weight is `1 - (1 - f) * min(t / c, 1)`,
#' where `f` is `floor` and `c` is `cap` in seconds. Shifting all timestamps by
#' a constant leaves weights unchanged. Changing the time unit also leaves
#' weights unchanged when `cap` is a percentile.
#'
#' ## Scaling options
#'
#' * `"minmax"`: Rescales weights to `[0, 1]` over every cell, so with no zero
#'   cell the smallest weight becomes `0`.
#' * `"max"`: Divides weights by the largest absolute weight while keeping
#'   signs.
#' * `"rank"`: Replaces non-zero weights with their ranks (`1` for the
#'   smallest; ties share the average rank).
#' * `"normalize"`: Scales each row so absolute weights sum to `1`, which can
#'   turn an undirected symmetric matrix into a directed one and keep both
#'   directions as edges.
#'
#' @param data A message log with one row per message, where `action` names the
#'   sender. It has no default and must be supplied. Changing it changes the
#'   events used to build the network.
#' @param action The column in `data` that holds each message's sender. It has
#'   no default and must be supplied. Changing it changes which senders form the
#'   nodes and edges.
#' @param time The timestamp column used to order events. It has no default and
#'   must be supplied. Every message needs a timestamp. A gap longer than
#'   `time_threshold` between consecutive events starts a new sequence.
#' @param actor The column naming who owns each row, such as a person or a
#'   team. The default is `NULL`. Each actor's events form a sequence that
#'   `session` or `time_threshold` can split further.
#' @param session The column identifying sessions in an event log. The default
#'   is `NULL`. Each session forms its own sequence, even when `actor` is
#'   omitted.
#' @param order The column that breaks ties when events share the same
#'   timestamp. The default is `NULL`, which keeps tied events in their original
#'   row order.
#' @param time_threshold The longest gap, in seconds, allowed between two
#'   events in the same event-log sequence. The default is `900`. Setting it to
#'   `FALSE` disables gap splitting, so each actor or actor-session stays one
#'   sequence.
#' @param timezone The Olson time zone applied to timestamps that lack an
#'   offset, passed to [prepare()]. The default is `"UTC"`. Timestamps that
#'   already include an offset, such as `...Z` or `+02:00`, are converted from
#'   that offset instead.
#' @param floor The weight assigned to a reply whose latency is at or above
#'   `cap`, given as a single number from `0` to `1`. The default is `0.5`.
#'   Setting `floor` to `1` ignores response time, matching [build_reverse()]
#'   counts under `aggregate = "sum"`, while `0` gives replies at or past the cap
#'   zero weight.
#' @param cap The response time at which a reply's weight reaches `floor`. The
#'   default is `0.95`. A number in `(0, 1]` sets a percentile of reply latencies
#'   to another sender across `data` (or across every group when `group` is set,
#'   sharing one cap); a string such as `"120s"` sets a fixed cap in seconds, and
#'   the resolved cap in seconds is stored on the network. A percentile needs at
#'   least one reply to another sender and must not come out as 0 seconds;
#'   otherwise give the cap in seconds.
#' @param aggregate Controls how reply weights for a sender pair are combined
#'   into one edge weight. The default is `"mean"`, which averages weights to
#'   reflect typical reply speed. Choosing `"sum"` adds weights so edges grow
#'   with both speed and reply count.
#' @param scope Controls which units receive their own percentile `cap`. The
#'   default is `"global"`, which uses one cap for all of `data`. Other options
#'   are `"actor"` (one cap per `actor` value, which needs `actor`), `"session"`
#'   (one cap per sequence), and `"responder"` (one cap per responding sender);
#'   units with fewer than 5 replies to another sender fall back to the global
#'   cap, and a fixed-second `cap` ignores non-global scopes. A message reports
#'   both cases.
#' @param group A column used to split the data before estimation. The default
#'   is `NULL`. Supplying it produces one network per group value as a grouped
#'   network object.
#' @param scaling Rescaling steps applied to weights after estimation, in the
#'   order listed. The default is `NULL` (no rescaling), and options can be
#'   combined such as `c("rank", "minmax")`. Zero weights remain zero under every
#'   option, and details of each rule appear below.
#' @param threshold A cutoff below which scaled weights are set to zero by
#'   absolute value. The default is `0` (no thresholding). For example,
#'   `scaling = "max"` with `threshold = 0.5` removes every edge below half the
#'   largest weight.
#' @param labels Replacement display labels for nodes, applied after estimation
#'   as a two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list. The default is `NULL`. It updates node
#'   display labels, weight-matrix dimension names, states in `data`, and names
#'   of `initial`, while keeping original names in `nodes$name` and leaving
#'   unlisted nodes unchanged.
#' @param ... Extra arguments forwarded to [build_network()], including the
#'   time options `unix_time_unit`, `is_unix_time`, and `custom_format` from
#'   [prepare()]. `method`, `start`, `end`, and `params = list(weighted = TRUE)`
#'   cannot be used.
#' @return
#' The function returns a network object, or a grouped network object when
#' `group` is supplied, matching [build_network()]. Alongside the weights, it
#' stores the following components:
#'
#' * `initial`: The initial probabilities.
#' * `n_replies`: Matrix of reply counts laid out like the weights.
#' * `median_latency`: Matrix of median reply latencies in seconds laid out
#'   like the weights.
#' * `latency_cap_seconds`: The resolved global cap in seconds.
#' * `latency_unit_caps`: The per-unit caps when `scope` is not `"global"`.
#' * `latency_time`: Event times in seconds.
#'
#' [extract_edges()] adds each edge's reply count (`n_replies`) and median
#' latency in seconds (`median_latency`). [bootstrap_network()] resamples
#' latency networks by sequence and evaluates stability using the speed score.
#' The other resampling functions, such as [permutation()], refuse a latency
#' network.
#' @references
#' Templeton, E. M., Chang, L. J., Reynolds, E. A., Cone LeBeaumont, M. D., &
#' Wheatley, T. (2022). Fast response times signal social connection in
#' conversation. _Proceedings of the National Academy of Sciences_, 119(4),
#' e2116915119. \doi{10.1073/pnas.2116915119}
#' @seealso
#' [build_network()] for every method; [build_reverse()] for the unweighted
#' replies.
#' @examples
#' build_network(group_regulation_long, method = "latency", actor = "Actor",
#'               action = "Action", time = "Time")
#' build_latency(group_regulation_long, action = "Action", time = "Time",
#'               actor = "Actor")
#' @export
build_latency <- function(data, action, time, actor = NULL, session = NULL,
                          order = NULL, time_threshold = 900,
                          timezone = "UTC", floor = 0.5, cap = 0.95,
                          aggregate = c("mean", "sum"),
                          scope = c("global", "actor", "session",
                                    "responder"),
                          group = NULL, scaling = NULL, threshold = 0,
                          labels = NULL, ...) {
  .forward_to_build_network("build_latency", "latency", ...names(),
                            rename = c(floor = "latency_floor",
                                       cap = "latency_cap",
                                       aggregate = "latency_aggregate",
                                       scope = "latency_scope"))
}

# ---- One-hot codes ----

#' Estimate a window transition network analysis (WTNA) model
#'
#' @description
#' `build_wtna()` estimates a window transition network analysis model from
#' one-hot encoded event data. It is a shorthand call for
#' `build_network(method = "wtna")`.
#'
#' The function divides the rows into windows of `window_size` rows. An edge
#' from code A to code B counts pairs of rows where A is active in one window
#' and B is active in the next window. Specifically, it multiplies A's active
#' rows in a window by B's active rows in the following window, then sums those
#' products across consecutive windows.
#'
#' With `window_size = 2`, the rows A, A, B, B form two windows and yield an
#' A-to-B weight of `2 * 2 = 4`, not `1`. A shorter final window counts as the
#' successor of the last full window. Windows never cross actors or sessions.
#'
#' For co-occurrence within the same window instead of lagged transitions, use
#' `build_network(method = "wtna_cooccurrence")`. Use [wtna()] when you want
#' both the transition network and the co-occurrence network together.
#'
#' @details
#' ## Scaling options
#'
#' * `"minmax"`: Rescales the non-zero weights of this network into `(0, 1]`.
#' * `"max"`: Divides weights by the largest absolute weight while keeping
#'   signs.
#' * `"rank"`: Replaces non-zero weights with their ranks starting at `1` for
#'   the smallest, sharing average ranks on ties.
#' * `"normalize"`: Scales each row so its absolute weights sum to `1`, keeping
#'   their signs.
#'
#' Zero weights remain `0` under every scaling option. `"minmax"` and `"rank"`
#' read the signed weight, so on a network with negative edges (`cor`, `pcor`,
#' `glasso`, `ising`, `mgm`) every weight comes out positive and the most
#' negative edge gets the lowest value. A partial correlation of `-0.10` among
#' positive ones becomes a small positive weight.
#'
#' ## Labels and filtering
#'
#' With `scaling = "max"` and `threshold = 0.5`, any edge below half the
#' largest weight becomes `0`. Applying `labels` updates node labels, matrix
#' dimension names, and the code columns of the stored data while keeping
#' original identifiers in `nodes$name`.
#'
#' @param data Provides one-hot data, with one row per time point and one
#'   column of `0` and `1` per code.
#' @param codes Names the columns that act as one-hot state indicators,
#'   defaulting to `NULL`. When `NULL`, all columns outside `actor`, `session`,
#'   `metadata_cols`, and `group` must contain only `0`, `1`, or missing values.
#'   If any of those columns contains other values, the table is not read as
#'   one-hot data. It is then either refused or read as a sequence, where every
#'   column is a position and its values become states. For example,
#'   `data.frame(A = c(1, 0, 1, 1), B = c(0, 1, 1, 0), s = c("a", "b", "c", "d"))`
#'   gives the nodes `"0"`, `"1"`, `"a"`, and so on. Supply `codes` or declare
#'   the non-code columns whenever extra columns are present.
#' @param window_size Sets how many consecutive rows make up one window,
#'   defaulting to `3L`. Changing it alters the span over which counts are
#'   accumulated before moving to the next window.
#' @param mode Chooses `"non-overlapping"` (the default) or `"overlapping"`
#'   windows. Overlapping windows slide by one row, as
#'   `tna::import_onehot(window_type = "sliding")` does, and are counted in
#'   blocks of `window_size`.
#' @param type Chooses `"frequency"` (the default) to keep raw counts or
#'   `"relative"` to divide each row by its row sum.
#' @param actor Names the column identifying each actor so windows do not cross
#'   actors, defaulting to `NULL`.
#' @param session Names the column identifying each session so windows do not
#'   cross sessions, defaulting to `NULL`.
#' @param metadata_cols Names columns to retain as network metadata rather than
#'   codes, defaulting to `NULL`.
#' @param group Names a column used to split the data and estimate one network
#'   per value, defaulting to `NULL`.
#' @param scaling Applies post-estimation rescaling to edge weights in the
#'   order given, defaulting to `NULL` for no rescaling. Options can be combined,
#'   such as `c("rank", "minmax")`.
#' @param threshold Sets a cutoff below which weights are replaced with `0`,
#'   defaulting to `0`. The comparison runs after `scaling` on the scaled
#'   weights.
#' @param labels Supplies replacement display labels after estimation as a
#'   two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list, defaulting to `NULL`. Unlisted nodes
#'   keep their original names.
#' @param params Passes estimator-specific settings as a named list that the
#'   network retains, defaulting to `list()`.
#' @param ... Forwards additional arguments to [build_network()], excluding
#'   `method`.
#' @return
#' Returns a network object, or a grouped network object when `group` is
#' supplied, matching [build_network()].
#' @seealso
#' [build_network()] for all estimation methods, [wtna()] for transition and
#' co-occurrence networks together and for the details of the windows, and
#' [action_to_onehot()] for converting event logs to one-hot indicators.
#' @examples
#' codes <- c("Reading", "Video", "Forum", "Quiz", "Coding", "Review")
#' build_network(learning_activities, method = "wtna", codes = codes,
#'               actor = "student")
#' build_wtna(learning_activities, codes = codes, actor = "student")
#' @export
build_wtna <- function(data, codes = NULL, window_size = 3L,
                       mode = c("non-overlapping", "overlapping"),
                       type = c("frequency", "relative"), actor = NULL,
                       session = NULL, metadata_cols = NULL, group = NULL,
                       scaling = NULL, threshold = 0, labels = NULL,
                       params = list(), ...) {
  .forward_to_build_network("build_wtna", "wtna", ...names())
}

# ---- Numeric variables ----

#' Estimate a correlation network
#'
#' @description
#' `build_cor()` estimates a correlation network of numeric variables. It is a
#' shorthand for `build_network(method = "cor")`. An edge between two variables
#' represents their correlation (Epskamp & Fried, 2018).
#'
#' Because a correlation edge is a marginal association, it can arise from a
#' shared link with a third variable. Use [build_pcor()] or [build_glasso()] to
#' separate direct from indirect links. Check edge stability with
#' [bootstrap_network()].
#'
#' @param data Supplies the variables as a data frame with one row per
#'   observation and one column per variable. It can also take a square symmetric
#'   correlation or covariance matrix, which requires a sample size in `params`,
#'   such as `params = list(n = 250)`. Non-numeric columns and a column named
#'   `rid` are excluded from the variables and dropped because the network keeps
#'   no metadata. A data frame with at least two character or factor columns and
#'   fewer than two numeric columns is treated as sequences and converted to
#'   per-row state counts first. Columns with non-syntactic names, all-missing
#'   columns, constant columns, and rows with missing values are dropped with a
#'   message. At least 2 variables and 3 complete rows must remain. A numeric
#'   identifier column that is not listed in `actor` or `metadata_cols` is
#'   treated as a variable.
#' @param actor Names the identifier column indicating which person produced
#'   each row. When paired with `level`, decomposition groups by this column.
#'   Without `level`, the column is excluded from the variables and dropped
#'   rather than modelled. The default is `NULL`.
#' @param level Controls multilevel decomposition using `actor`. Setting
#'   `"between"` estimates the network of person means, `"within"` estimates the
#'   network of deviations from those means, and `"both"` returns both networks
#'   together. Persons with a single row are left out of the within network, with
#'   a message. The default is `NULL`, which performs no decomposition.
#' @param ... Passes additional arguments to [build_network()]. Supplying
#'   `method` is not allowed.
#' @param cor_method Sets the correlation estimator passed to `stats::cor()`.
#'   Accepted values are `"pearson"` (the default), `"spearman"`, and
#'   `"kendall"`.
#' @param predictability Controls whether each node's predictability, defined
#'   as its R-squared on its neighbours, is calculated and stored on the network.
#'   When enabled, `cograph::splot()` draws this value as a ring around each
#'   node. The default is `TRUE`.
#' @param metadata_cols Lists columns to exclude from the variables. Because
#'   association networks keep no metadata, these columns are dropped and the
#'   network metadata remains `NULL`. The default is `NULL`.
#' @param group Names a column used to split the data into subsets, fitting one
#'   network per value. The default is `NULL`.
#' @param scaling Applies post-estimation weight rescaling in the order listed.
#'   Accepted options are:
#'   * `"minmax"`: rescales weights to `[0, 1]`, over every cell for transition
#'     methods or over non-zero weights into `(0, 1]` for other methods.
#'   * `"max"`: divides weights by the largest absolute weight while keeping
#'     signs.
#'   * `"rank"`: replaces non-zero weights with their ranks, starting at `1` for
#'     the smallest and averaging ties.
#'   * `"normalize"`: scales each row so absolute weights sum to `1`, while
#'     keeping signs. When the matrix becomes asymmetric, the network becomes
#'     directed, so both of a pair's values are kept as edges.
#'
#'   Zero weights stay zero under every option. Both `"minmax"` and `"rank"` read
#'   signed weights, so on a network with negative edges (`cor`, `pcor`,
#'   `glasso`, `ising`, `mgm`) every weight comes out positive and the most
#'   negative edge gets the lowest value. A partial correlation of `-0.10` among
#'   positive ones becomes a small positive weight. Options can be combined, as
#'   in `c("rank", "minmax")`. The default is `NULL`.
#' @param threshold Sets weights whose absolute value falls below this cutoff
#'   to zero after `scaling`. With `scaling = "max"` and `threshold = 0.5`, any
#'   edge below half the largest weight is removed. The default is `0`.
#' @param labels Supplies replacement display labels after estimation as a
#'   two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list. It updates node display labels, weight
#'   matrix dimension names, states in `data`, and names of `initial`, while
#'   leaving original node names intact and unlisted nodes unchanged. The default
#'   is `NULL`.
#' @param params Supplies estimator settings as a named list, such as `n` for
#'   the sample size of a matrix input. The network stores these settings so
#'   [bootstrap_network()] can re-estimate with them. The default is `list()`.
#' @return
#' Returns the network object produced by [build_network()], including a
#' grouped object when `group` is set or a multilevel object when
#' `level = "both"`. Print it for an overview, read edges with
#' [extract_edges()], and plot it with `cograph::splot()`.
#' @references
#' Epskamp, S., & Fried, E. I. (2018). A tutorial on regularized partial
#' correlation networks. _Psychological Methods_, 23(4), 617-634.
#' \doi{10.1037/met0000167}
#'
#' Saqr, M., Beck, E., & L\enc{ó}{o}pez-Pernas, S. (2024). Psychological
#' networks: A modern approach to analysis of learning and complex learning
#' processes. In M. Saqr & S. L\enc{ó}{o}pez-Pernas (Eds.), _Learning Analytics
#' Methods and Tutorials: A Practical Guide Using R_. Springer.
#' \doi{10.1007/978-3-031-54464-4_19}
#' @seealso
#' [build_network()] for every method; [build_pcor()], [build_glasso()], and
#' [build_ising()] for the other association networks; [bootstrap_network()]
#' and [nct()] for inference.
#' @examples
#' build_network(srl_strategies, method = "cor")
#' build_cor(srl_strategies)
#'
#' build_cor(srl_strategies, cor_method = "spearman", threshold = 0.2)
#' @export
build_cor <- function(data, actor = NULL, level = NULL, ...,
                      cor_method = c("pearson", "spearman", "kendall"),
                      predictability = TRUE, metadata_cols = NULL,
                      group = NULL, scaling = NULL, threshold = 0,
                      labels = NULL, params = list()) {
  .forward_to_build_network("build_cor", "cor", ...names())
}

#' Estimate a partial correlation network
#'
#' @description
#' `build_pcor()`, a shorthand for `build_network(method = "pcor")`, estimates
#' an unregularised partial correlation network from numeric variables. Each
#' edge shows the partial correlation between two variables after controlling
#' for all other variables, read from the inverse of the correlation matrix
#' (Epskamp & Fried, 2018).
#'
#' Unregularised estimates become noisy when many variables are analysed
#' relative to the sample size, and they cannot be computed if the correlation
#' matrix is singular. That happens when there are at least as many variables
#' as observations, or when variables are collinear. A near-singular matrix
#' gives a warning. In those cases, [build_glasso()] estimates a sparse
#' network.
#'
#' @details
#' ## Rescaling signed weights
#'
#' Zero weights remain zero under every `scaling` option. For `"minmax"` and
#' `"rank"`, rescaling reads the signed weight, so networks with negative edges
#' (`cor`, `pcor`, `glasso`, `ising`, `mgm`) receive positive values and the
#' most negative edge gets the lowest value. For example, a partial correlation
#' of `-0.10` among positive edges becomes a small positive weight. By
#' contrast, `"max"` and `"normalize"` preserve signs, and options can be
#' combined such as `c("rank", "minmax")`.
#'
#' @param data Supplies the input variables as a data frame with rows as
#'   observations and columns as variables, or as a square symmetric correlation
#'   or covariance matrix. When you pass a matrix, you must supply the sample
#'   size in `params`, such as `params = list(n = 250)`. The function drops
#'   non-numeric columns, a column named `rid`, columns with non-syntactic names,
#'   all-missing columns, constant columns, and rows with missing values, while a
#'   data frame of two or more character or factor columns and fewer than two
#'   numeric columns is read as sequences and first converted to per-row state
#'   counts. Dropped columns and rows are reported in messages, except for
#'   non-numeric columns and `rid`. At least 2 variables and 3 complete rows must
#'   remain. A numeric id column that is not named in `actor` or `metadata_cols`
#'   is read as a variable.
#' @param actor Identifies the column that names the person or unit behind each
#'   row, defaulting to `NULL`. When paired with `level`, it groups the
#'   multilevel decomposition; otherwise it is excluded from the variables and
#'   dropped without being modelled.
#' @param level Controls multilevel decomposition when `actor` is supplied,
#'   with default `NULL` for no decomposition. Setting `"between"` estimates the
#'   network of person means, `"within"` estimates the network of deviations from
#'   those means, and `"both"` returns both networks together. Persons with a
#'   single row are left out of the within network, with a message.
#' @param ... Passes additional arguments to [build_network()], except
#'   `method`, which cannot be supplied here.
#' @param cor_method Selects the correlation coefficient passed to
#'   `stats::cor()`, choosing among `"pearson"` (the default), `"spearman"`, and
#'   `"kendall"`. Changing it alters how pairwise associations are measured
#'   before inverting the matrix.
#' @param predictability Controls whether each node's predictability, defined
#'   as the R-squared of predicting the node from all other variables, is
#'   calculated, defaulting to `TRUE`. When enabled, the value is stored on the
#'   network and `cograph::splot()` draws it as a ring around each node.
#' @param metadata_cols Lists extra columns to exclude from the variables,
#'   defaulting to `NULL`. Because association networks keep no metadata, these
#'   columns are dropped and the returned metadata slot is `NULL`.
#' @param group Names a column used to split the data before estimation,
#'   defaulting to `NULL`. Supplying it estimates one network for each group
#'   value.
#' @param scaling Applies post-estimation rescaling to edge weights in the
#'   order listed, defaulting to `NULL`. `"minmax"` maps weights to `[0, 1]` over
#'   all cells for transition methods and into `(0, 1]` over non-zero weights for
#'   other methods, `"max"` divides by the largest absolute weight, `"rank"`
#'   replaces non-zero weights with their ranks (`1` for the smallest, with ties
#'   sharing the average rank), and `"normalize"` scales each row's absolute
#'   weights to sum to `1`, keeping their signs. When the matrix becomes
#'   asymmetric, the network becomes directed, so both of a pair's values are
#'   kept.
#' @param threshold Sets edge weights whose absolute value falls below this
#'   cutoff to zero, defaulting to `0`. Filtering runs after `scaling`, so
#'   `scaling = "max"` with `threshold = 0.5` removes any edge below half the
#'   largest weight.
#' @param labels Supplies replacement display labels after estimation via a
#'   two-column data frame (`name`, `label`), a named character vector, or a
#'   named list, defaulting to `NULL`. It updates node display labels, matrix
#'   dimension names, data states, and initial names while keeping original node
#'   names and leaving unlisted nodes unchanged.
#' @param params Passes estimator settings as a named list, such as `n`, the
#'   sample size for a correlation or covariance matrix, defaulting to `list()`.
#'   The network stores these settings, so [bootstrap_network()] re-estimates
#'   with them.
#' @return
#' Returns the network object produced by [build_network()]: a single network
#' object by default, a grouped network object when `group` is used, or a
#' multilevel network object when `level = "both"`.
#' @references
#' Epskamp, S., & Fried, E. I. (2018). A tutorial on regularized partial
#' correlation networks. _Psychological Methods_, 23(4), 617-634.
#' \doi{10.1037/met0000167}
#' @seealso
#' [build_network()] for every method; [build_cor()], [build_glasso()], and
#' [build_ising()] for the other association networks.
#' @examples
#' build_network(srl_strategies, method = "pcor")
#' build_pcor(srl_strategies)
#' @export
build_pcor <- function(data, actor = NULL, level = NULL, ...,
                       cor_method = c("pearson", "spearman", "kendall"),
                       predictability = TRUE, metadata_cols = NULL,
                       group = NULL, scaling = NULL, threshold = 0,
                       labels = NULL, params = list()) {
  .forward_to_build_network("build_pcor", "pcor", ...names())
}

#' Estimate an EBIC graphical lasso network
#'
#' @description
#' `build_glasso()` estimates an EBIC graphical lasso network from numeric
#' variables. It is a shorthand for calling [build_network()] with
#' `method = "glasso"`. The model is a Gaussian graphical model in which an
#' edge between two variables represents their partial correlation given all
#' other variables, shrunk by the graphical lasso.
#'
#' An L1 penalty sets small partial correlations to exactly zero. EBIC chooses
#' the penalty along a path of `nlambda` values (Friedman et al., 2008; Foygel
#' & Drton, 2010). A missing edge means the penalty removed it at the chosen
#' penalty level, not that the two variables are shown to be independent. You
#' can check the stability of edges and centralities with [boot_glasso()].
#'
#' @param data Supplies the numeric variables as a data frame with one row per
#'   observation and one column per variable, or as a square symmetric
#'   correlation or covariance matrix. If you supply a matrix, pass the sample
#'   size in `params`, such as `params = list(n = 250)`. Non-numeric columns and
#'   a column named `rid` are excluded and dropped because the network stores no
#'   metadata, while a data frame with at least two character or factor columns
#'   and fewer than two numeric columns is read as sequences and converted to
#'   per-row state counts first. Columns with non-syntactic names, all-missing
#'   columns, constant columns, and rows with missing values are dropped with a
#'   message, and fewer than two variables or three complete rows stops
#'   execution. A numeric ID column that is not listed in `actor` or
#'   `metadata_cols` is treated as a variable.
#' @param actor Names the column that identifies the person or unit behind each
#'   row. The default is `NULL`. When paired with `level`, it defines the
#'   grouping for decomposition; without `level`, it is excluded from the
#'   variables and dropped without being modelled.
#' @param level Controls multilevel decomposition when `actor` is supplied. The
#'   default is `NULL`, which performs no decomposition. Setting `"between"`
#'   estimates the network of person means, `"within"` estimates the network of
#'   deviations from those means, and `"both"` returns both networks together.
#'   Persons with a single row are left out of the within network, with a
#'   message.
#' @param ... Passes additional arguments to [build_network()]. Supplying
#'   `method` is not allowed.
#' @param gamma Sets the EBIC hyperparameter that governs sparsity. The default
#'   is `0.5`. Larger values produce sparser networks.
#' @param nlambda Sets how many penalty values are evaluated along the path.
#'   The default is `100`. Changing it alters the grid resolution used to select
#'   the final penalty.
#' @param cor_method Chooses the correlation method passed to `stats::cor()`.
#'   The options are `"pearson"` (default), `"spearman"`, and `"kendall"`.
#' @param predictability Controls whether each node's predictability, defined
#'   as the R-squared of predicting the node from its neighbours before
#'   `threshold` is applied, is computed and stored. The default is `TRUE`. When
#'   enabled, `cograph::splot()` draws this value as a ring around each node.
#' @param metadata_cols Lists columns to exclude from the variables. The
#'   default is `NULL`. Because association networks keep no metadata, these
#'   columns are dropped and stored metadata is `NULL`.
#' @param group Names a column used to split the data and fit one network per
#'   value. The default is `NULL`. Supplying it returns a grouped network object
#'   instead of a single network.
#' @param scaling Applies post-estimation weight rescaling in the order listed.
#'   The default is `NULL`, which leaves weights unscaled.
#'   * `"minmax"`: Rescales weights to `[0, 1]` across all cells for transition
#'     methods, or across non-zero weights into `(0, 1]` for other methods.
#'   * `"max"`: Divides weights by the largest absolute weight while keeping
#'     signs.
#'   * `"rank"`: Replaces non-zero weights with their ranks, starting at `1` for
#'     the smallest with ties averaged.
#'   * `"normalize"`: Scales each row so absolute weights sum to `1`, while
#'     keeping their signs. When the matrix becomes asymmetric, the network
#'     becomes directed, so both of a pair's values are kept.
#'
#'   Zero weights remain zero under every option, and options can be combined, as
#'   in `c("rank", "minmax")`. `"minmax"` and `"rank"` read signed weights, so on
#'   a network with negative edges (`cor`, `pcor`, `glasso`, `ising`, `mgm`)
#'   every weight comes out positive and the most negative edge gets the lowest
#'   value. A partial correlation of `-0.10` among positive ones becomes a small
#'   positive weight.
#' @param threshold Sets edge weights whose absolute value is below this cutoff
#'   to zero. The default is `0`, which removes no edges. Filtering runs after
#'   `scaling`, so `scaling = "max"` with `threshold = 0.5` removes edges below
#'   half the largest weight.
#' @param labels Supplies replacement display labels applied after estimation
#'   as a two-column data frame (`name`, `label`), a named character vector, or a
#'   named list. The default is `NULL`. It updates node display labels, weight
#'   matrix dimension names, state names in the data, and initial names while
#'   keeping original names and unlisted entries unchanged.
#' @param params Supplies estimator options as a named list. The default is
#'   `list()`. Supported entries are `lambda.min.ratio` (default `0.01`),
#'   `penalize.diagonal` (default `FALSE`), `refit` (default `FALSE`, which
#'   re-estimates selected edges without penalty when `TRUE`), and `n`, the
#'   sample size when `data` is a correlation or covariance matrix. The network
#'   stores these settings, so the resampling functions re-estimate with them.
#' @return
#' Returns a network object as produced by [build_network()], or a grouped or
#' multilevel network object when `group` or `level = "both"` is requested.
#' @references
#' Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse covariance
#' estimation with the graphical lasso. _Biostatistics_, 9(3), 432-441.
#' \doi{10.1093/biostatistics/kxm045}
#'
#' Foygel, R., & Drton, M. (2010). Extended Bayesian information criteria for
#' Gaussian graphical models. _Advances in Neural Information Processing
#' Systems_, 23, 604-612.
#' @seealso
#' [build_network()] for every method, [build_pcor()] for the unregularised
#' network, and [boot_glasso()] and [nct()] for inference.
#' @examples
#' build_network(srl_strategies, method = "glasso")
#' build_glasso(srl_strategies)
#'
#' build_glasso(srl_strategies, gamma = 0.75)
#' @export
build_glasso <- function(data, actor = NULL, level = NULL, ..., gamma = 0.5,
                         nlambda = 100L,
                         cor_method = c("pearson", "spearman", "kendall"),
                         predictability = TRUE, metadata_cols = NULL,
                         group = NULL, scaling = NULL, threshold = 0,
                         labels = NULL, params = list()) {
  .forward_to_build_network("build_glasso", "glasso", ...names())
}

#' Estimate an Ising model
#'
#' @description
#' `build_ising()` estimates an Ising model of binary variables, providing a
#' shortcut for `build_network(method = "ising")`. Each edge represents the
#' conditional association between two variables given all others, fitted by
#' L1-penalised logistic regression with the penalty selected by EBIC. The two
#' estimates for each pair are combined into one undirected weight following
#' van Borkulo et al. (2014), and an absent edge means the penalty removed it.
#' The function requires the `glmnet` package.
#'
#' @param data Supplies the binary variables as a data frame with one row per
#'   observation and one column per variable, containing only `0` and `1`.
#'   Non-numeric columns and any column named `rid` are excluded from the
#'   variables and dropped because association networks keep no metadata. Columns
#'   with non-syntactic names, all-missing columns, constant columns, and rows
#'   with missing values are dropped with a message, while fewer than 2
#'   variables, fewer than 3 complete rows, or values other than `0` and `1` stop
#'   estimation.
#' @param actor Names an identifier column indicating whose observation each
#'   row records. The default is `NULL`. The column is excluded from the
#'   variables and dropped rather than modelled.
#' @param ... Passes additional arguments to [build_network()]. The `method`
#'   argument cannot be supplied here.
#' @param gamma Sets the EBIC hyperparameter that governs penalty selection.
#'   The default is `0.25`. Larger values favour sparser networks.
#' @param nlambda Sets how many candidate L1 penalties are evaluated during
#'   regression. The default is `100`. Changing it alters the resolution of the
#'   penalty path.
#' @param rule Controls how the two regression estimates for a variable pair
#'   are combined into an undirected edge. The default is `"AND"`, which keeps an
#'   edge only when both regressions select it, whereas `"OR"` keeps an edge when
#'   either regression selects it.
#' @param metadata_cols Lists columns to exclude from the variables before
#'   estimation. The default is `NULL`. Because association networks keep no
#'   metadata, these columns are dropped and the returned network's `metadata` is
#'   `NULL`.
#' @param group Names a column used to split the data before estimation. The
#'   default is `NULL`. Supplying a column estimates one network per group value
#'   and returns a grouped network object.
#' @param scaling Specifies post-estimation rescaling applied to edge weights
#'   in the order given, with default `NULL` for no rescaling. Options are:
#'   * `"minmax"`: Rescales weights to `[0, 1]` across every cell for transition
#'     methods, or over non-zero weights into `(0, 1]` for other methods.
#'   * `"max"`: Divides weights by the largest absolute weight while keeping
#'     signs.
#'   * `"rank"`: Replaces non-zero weights with their ranks, starting at `1` for
#'     the smallest and averaging tied ranks.
#'   * `"normalize"`: Scales each row so absolute weights sum to `1` while
#'     keeping signs. When the matrix becomes asymmetric, the network becomes
#'     directed, so both of a pair's values are kept.
#'
#'   Zero weights stay zero under every option, and options can be combined such
#'   as `c("rank", "minmax")`. `"minmax"` and `"rank"` read the signed weight, so
#'   on a network with negative edges (`cor`, `pcor`, `glasso`, `ising`, `mgm`)
#'   every weight comes out positive and the most negative edge gets the lowest
#'   value. A partial correlation of `-0.10` among positive ones becomes a small
#'   positive weight.
#' @param threshold Sets edge weights whose absolute value is below this cutoff
#'   to zero. The default is `0`, meaning no thresholding. Applying it after
#'   scaling removes weak edges, such as dropping edges below half the maximum
#'   weight when `scaling = "max"` and `threshold = 0.5`.
#' @param labels Supplies replacement display labels applied after estimation
#'   as a two-column data frame (`name`, `label`), a named character vector
#'   `c(name = "label")`, or a named list. The default is `NULL`. It updates node
#'   display labels, weight matrix dimension names, states in `data`, and names
#'   of `initial`, while keeping original node names and leaving unlisted nodes
#'   unchanged.
#' @param params Stores estimator settings as a named list, defaulting to
#'   `list()`. Resampling verbs reuse these stored settings when re-estimating
#'   the network.
#' @return
#' A network object representing the estimated Ising model, or a grouped
#' network object when `group` is supplied, matching what [build_network()]
#' returns.
#' @references
#' van Borkulo, C. D., Borsboom, D., Epskamp, S., Blanken, T. F., Boschloo, L.,
#' Schoevers, R. A., & Waldorp, L. J. (2014). A new method for constructing
#' networks from binary data. _Scientific Reports_, 4, 5918.
#' \doi{10.1038/srep05918}
#' @seealso
#' [build_network()] for every method; [build_mgm()] for mixed continuous and
#' categorical variables.
#' @examples
#' if (requireNamespace("glmnet", quietly = TRUE)) {
#'   set.seed(1)
#'   binary <- data.frame(matrix(rbinom(200, 1, 0.5), ncol = 5))
#'   build_network(binary, method = "ising")
#'   build_ising(binary, rule = "OR")
#' }
#' @export
build_ising <- function(data, actor = NULL, ..., gamma = 0.25, nlambda = 100L,
                        rule = c("AND", "OR"), metadata_cols = NULL,
                        group = NULL, scaling = NULL, threshold = 0,
                        labels = NULL, params = list()) {
  .forward_to_build_network("build_ising", "ising", ...names())
}

#' Estimate a mixed graphical model (MGM)
#'
#' @description
#' `build_mgm()` estimates a mixed graphical model (MGM) for datasets that mix
#' continuous and categorical variables. It is a shorthand for calling
#' [build_network()] with `method = "mgm"`. Each edge represents the strength
#' of the interaction between two variables, estimated through penalised
#' node-wise regression with the penalty selected by EBIC (Haslbeck & Waldorp,
#' 2020). It needs the `glmnet` package.
#'
#' @details
#' Factor and character columns are treated as categorical. An integer column
#' with at most 10 distinct values is also treated as categorical, accompanied
#' by a warning.
#'
#' Missing values are imputed, not removed by pairwise deletion. Missing
#' continuous values are filled with the observed column mean, and missing
#' categorical values are filled with the modal level, preserving all rows.
#' This is what the psychnets package calls `na_method = "pairwise"`.
#'
#' Rescaling options for `scaling` behave as follows:
#'
#' * `"minmax"`: Rescales weights to `[0, 1]` across every cell for transition
#'   methods, or into `(0, 1]` across non-zero weights for other methods.
#' * `"max"`: Divides weights by the largest absolute weight while keeping
#'   their signs.
#' * `"rank"`: Replaces non-zero weights with their ranks (`1` for the
#'   smallest, with ties sharing the average rank).
#' * `"normalize"`: Scales rows so that absolute weights in each row sum to
#'   `1`, and when the matrix becomes asymmetric the network becomes directed,
#'   so both of a pair's values are kept.
#'
#' `"minmax"` and `"rank"` read the signed weight, so on a network with
#' negative edges every weight comes out positive and the most negative edge
#' gets the lowest value. `"max"` and `"normalize"` preserve signs. Options can
#' be combined, such as `c("rank", "minmax")`.
#'
#' When `labels` is provided, it updates node display labels, weight matrix
#' dimension names, states in `data`, and names of `initial`, while keeping the
#' original node identifiers in the node name field.
#'
#' @param data A data frame containing the variables to model, with one row per
#'   observation and one column per variable. Variables may be continuous or
#'   categorical.
#' @param actor Identifies the column that names the person or entity behind
#'   each row. When `level` is supplied, the decomposition groups by this column;
#'   otherwise the column is excluded from the variables and dropped rather than
#'   modelled. The default is `NULL`.
#' @param level Specifies a multilevel decomposition when `actor` is supplied,
#'   using `"between"`, `"within"`, or `"both"` as in [build_cor()]. The
#'   decomposition keeps numeric columns only. Passing a numeric vector instead
#'   gives one category count per modelled variable, with `1` for continuous
#'   variables; it is checked and kept for compatibility while the fit reads
#'   categories from the data. The default is `NULL`.
#' @param lambdaGam Sets the EBIC hyperparameter that controls model selection
#'   during penalised regression. The default is `0.25`. Changing it alters how
#'   strongly the criterion penalises extra edges.
#' @param ruleReg Controls how two node-wise regressions are combined when
#'   deciding whether an edge is retained. `"AND"` (the default) keeps an edge
#'   only when both regressions select it, whereas `"OR"` keeps an edge when
#'   either regression selects it.
#' @param metadata_cols Names columns to leave out of the modelled variables.
#'   Because association networks do not retain metadata, these columns are
#'   dropped and the `metadata` of the network is `NULL`. The default is `NULL`.
#' @param group Names a column used to split the data before estimation so that
#'   one network is returned per group value. The default is `NULL`.
#' @param scaling Applies post-estimation rescaling to edge weights in the
#'   order given, leaving zero weights at zero under every option. The default is
#'   `NULL` (no rescaling).
#' @param threshold Sets a numeric cutoff for the edge weights or mgm's rule
#'   for thresholding the regression coefficients, `"LW"` or `"none"`. A number
#'   (default `0`) zeroes weights whose absolute value falls below it after the
#'   fit while leaving mgm's `"LW"` rule active, so the default matches
#'   `threshold = "LW"`; `"none"` disables that rule, and a string threshold
#'   skips the numeric cutoff.
#' @param labels Supplies replacement display labels for nodes after
#'   estimation. It accepts a two-column data frame (`name`, `label`), a named
#'   character vector (`c(name = "label")`), or a named list, and unlisted nodes
#'   keep their original names everywhere. The default is `NULL`.
#' @param params Passes additional estimator settings as a named list that is
#'   stored on the returned network object. The default is `list()`.
#' @param ... Forwards extra arguments to [build_network()]. Supplying `method`
#'   is not allowed.
#' @return
#' Returns a network object as produced by [build_network()], a grouped
#' collection of network objects when `group` is supplied, or a multilevel
#' network object when `level = "both"`.
#' @references
#' Haslbeck, J. M. B., & Waldorp, L. J. (2020). mgm: Estimating time-varying
#' mixed graphical models in high-dimensional data. _Journal of Statistical
#' Software_, 93(8), 1-46. \doi{10.18637/jss.v093.i08}
#' @seealso
#' [build_network()] for every method; [build_ising()] for binary variables,
#' [build_glasso()] for continuous ones.
#' @examples
#' if (requireNamespace("glmnet", quietly = TRUE)) {
#'   set.seed(1)
#'   mixed <- data.frame(x = rnorm(100), y = rnorm(100),
#'                       g = factor(sample(c("a", "b"), 100, TRUE)))
#'   build_network(mixed, method = "mgm")
#'   build_mgm(mixed)
#' }
#' @export
build_mgm <- function(data, actor = NULL, level = NULL, lambdaGam = 0.25,
                      ruleReg = c("AND", "OR"), metadata_cols = NULL,
                      group = NULL, scaling = NULL, threshold = 0,
                      labels = NULL, params = list(), ...) {
  .forward_to_build_network("build_mgm", "mgm", ...names())
}
