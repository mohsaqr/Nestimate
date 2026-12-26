# Estimate a transition network analysis (TNA) model

`build_tna()` is a short way to call
`build_network(method = "relative")`. It estimates a transition network
analysis model from sequences of states. Each directed edge from state A
to state B gives the probability that B comes next after A, computed as
the count of transitions from A to B divided by all transitions leaving
A (Saqr et al., 2025).

The edge weights for a given state compare transitions within that
state's row, not across rows. The returned weights are point estimates.
Check how far they move under resampling with
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
and compare groups with
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md).

## Usage

``` r
build_tna(
  data,
  start = FALSE,
  end = FALSE,
  actor = NULL,
  action = NULL,
  time = NULL,
  session = NULL,
  ...,
  order = NULL,
  time_threshold = 900,
  timezone = "UTC",
  state_cols = NULL,
  metadata_cols = NULL,
  codes = NULL,
  window_size = 3L,
  mode = c("non-overlapping", "overlapping"),
  group = NULL,
  scaling = NULL,
  threshold = 0,
  labels = NULL,
  params = list()
)
```

## Arguments

- data:

  Supplies the sequences or transition weights to model. Accepted forms
  are:

  - A wide data frame with one row per sequence and one column per
    position.

  - An event log with one row per event when `action` is supplied.

  - One-hot indicator columns declared through `codes`.

  - A square matrix of transition counts or weights, which is
    row-normalised and requires a positive sum in every row.

- start:

  Controls whether a start state is placed before each sequence so the
  network shows entry points. The default `FALSE` adds no start state,
  `TRUE` adds one labelled `"Start"`, and a single string uses that
  label. It cannot be used with one-hot data, whose rows represent time
  points rather than sequences.

- end:

  Controls whether an end state is inserted after each sequence's last
  observed state to show exit points. It has no outgoing edges and no
  self-loop, unlike
  [`mark_terminal_state()`](https://pak.dynasite.org/Nestimate/reference/mark_terminal_state.md),
  which fills trailing missing cells with an absorbing state. Values
  follow `start`: `FALSE` (default), `TRUE` (`"End"`), or a single
  string.

- actor:

  Names the column identifying who owns each row, such as a person or
  team. In an event log, each actor's events form a sequence that
  `session` or `time_threshold` can split further; in one-hot data, rows
  are grouped by actor. The default is `NULL`.

- action:

  Names the column holding each event's state and marks `data` as an
  event log. Column names alone do not assign roles, because `action`,
  `actor`, `time`, and `session` are read only when named here. A column
  called `Action` with nothing declared is therefore refused, and an
  undeclared time or session column beside `action` is named in a
  message. The default is `NULL`.

- time:

  Names the timestamp column of an event log. Events are sorted by this
  column, and gaps longer than `time_threshold` start a new sequence.
  The default is `NULL`.

- session:

  Names the session identifier column in an event log. Each session
  forms its own sequence, even when `actor` is omitted. The default is
  `NULL`.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  such as `format` (`"auto"`, `"wide"`, `"long"`, or `"onehot"`) and the
  event-log time options `unix_time_unit`, `is_unix_time`, and
  `custom_format`. Do not supply `method`, because each alias fixes its
  own method.

- order:

  Names a tie-breaking column for events that share the same timestamp.
  When `NULL` (the default), tied events keep their original row order.

- time_threshold:

  Sets the maximum gap, in seconds, allowed between consecutive events
  in the same event-log sequence. Longer gaps start a new sequence, and
  `FALSE` disables gap splitting so each actor or actor-session stays
  one sequence. The default is `900`.

- timezone:

  Sets the Olson time zone for timestamps that lack an offset.
  Timestamps carrying an offset (such as `...Z` or `+02:00`) are
  converted from that offset instead. The default is `"UTC"`.

- state_cols:

  Names the wide-table columns that represent sequence positions; all
  other columns become network metadata. Declared columns stay positions
  even when they contain only `0` and `1`. When `NULL` (the default),
  the table must have one column or a numbered run of position columns
  (such as `T1`, `T2` or `1`, `2`), with extra numeric columns treated
  as covariates and outside character or factor columns treated as
  covariates. Any other table, and columns of only `0` and `1`, must be
  declared, because nothing says whether they are positions or one-hot
  codes.

- metadata_cols:

  Names columns to retain as network metadata (covariates) rather than
  sequence positions, with no overlap with `state_cols`. A column left
  out of a numbered run is named in a message, and listing it here or in
  `state_cols` settles its role. The default is `NULL`.

- codes:

  Names the one-hot indicator columns (one per state, `1` when active)
  and marks `data` as one-hot data. The default is `NULL`.

- window_size:

  Sets how many consecutive rows form one window for one-hot data,
  defaulting to `3L`. For sequence data, windowing is configured inside
  `params` instead.

- mode:

  Chooses `"non-overlapping"` (the default) or `"overlapping"` windows
  for one-hot data. See
  [`build_wtna()`](https://pak.dynasite.org/Nestimate/reference/build_wtna.md)
  for how overlapping window counts are computed.

- group:

  Names a column used to split the data into separate networks,
  returning a grouped network object. The default is `NULL`.

- scaling:

  Applies post-estimation rescaling to edge weights in the order given,
  while keeping zero weights at zero. Options are:

  - `"minmax"`: Rescales weights to `[0, 1]` across all cells for
    transition methods (so with no zero cell the smallest weight becomes
    `0`) or across non-zero weights into `(0, 1]` for other methods.

  - `"max"`: Divides weights by the largest absolute weight while
    preserving signs.

  - `"rank"`: Replaces non-zero weights with their ranks (`1` for the
    smallest; ties receive the average rank).

  - `"normalize"`: Scales each row so absolute weights sum to `1`,
    preserving signs; an undirected matrix that becomes asymmetric is
    kept as directed edges for both directions.

  Both `"minmax"` and `"rank"` read the signed weight, so on a network
  with negative edges (`cor`, `pcor`, `glasso`, `ising`, `mgm`) every
  weight comes out positive and the most negative edge gets the lowest
  value. A partial correlation of `-0.10` among positive ones becomes a
  small positive weight. Options can be combined, such as
  `c("rank", "minmax")`. The default is `NULL`.

- threshold:

  Sets a cutoff on scaled edge weights after `scaling`; weights with
  absolute value below this number become zero. For example,
  `scaling = "max"` with `threshold = 0.5` drops edges below half the
  largest weight. The default is `0`.

- labels:

  Supplies replacement display labels applied after estimation as a
  two-column data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. It updates node display labels,
  weight-matrix dimnames, states in `data`, and names of `initial`,
  while leaving underlying node names and unlisted nodes unchanged. The
  default is `NULL`.

- params:

  Supplies estimator settings as a named list, defaulting to
  [`list()`](https://rdrr.io/r/base/list.html). It carries
  transition-counting options (`weighted`, `concat`) and windowing
  options (`window_size` with `window_span`, or `windowed = TRUE` for
  size `2`). With a window, transitions are counted between consecutive
  non-overlapping blocks of that many positions, as
  [`tna::tna()`](https://sonsoles.me/tna/reference/build_model.html)
  does, and `mode = "overlapping"` has no effect and gives a warning.
  The network keeps these settings, and the resampling verbs such as
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  estimate again with them.

## Value

Returns a network object (or a grouped network object when `group` is
set), matching
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
Printing the object gives an overview,
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
returns the edges,
[`extract_transition_matrix()`](https://pak.dynasite.org/Nestimate/reference/extract_transition_matrix.md)
returns the weights, and
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws the network.

## References

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. In *Proceedings of the 15th International
Learning Analytics and Knowledge Conference (LAK25)* (pp. 351-361). ACM.
[doi:10.1145/3706468.3706513](https://doi.org/10.1145/3706468.3706513)

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R package for
transition network analysis. *Applied Psychological Measurement*.
[doi:10.1177/01466216251348840](https://doi.org/10.1177/01466216251348840)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_ftna()`](https://pak.dynasite.org/Nestimate/reference/build_ftna.md),
[`build_atna()`](https://pak.dynasite.org/Nestimate/reference/build_atna.md),
and
[`build_cna()`](https://pak.dynasite.org/Nestimate/reference/build_cna.md)
for the other transition networks;
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
and
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
for inference.

## Examples

``` r
build_network(trajectories, method = "relative")
#> Transition Network (relative probabilities) [directed]
#>   Weights: [0.035, 0.698]  |  mean: 0.333
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     0.698 
#>    Average    Average    0.610 
#>    Disengaged Disengaged 0.483 
#>    Disengaged Average    0.397 
#>    Active     Average    0.267 
#>    Average    Active     0.204 
#>    Average    Disengaged 0.186 
#>    Disengaged Active     0.120 
#>    Active     Disengaged 0.035  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_tna(trajectories)
#> Transition Network (relative probabilities) [directed]
#>   Weights: [0.035, 0.698]  |  mean: 0.333
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     0.698 
#>    Average    Average    0.610 
#>    Disengaged Disengaged 0.483 
#>    Disengaged Average    0.397 
#>    Active     Average    0.267 
#>    Average    Active     0.204 
#>    Average    Disengaged 0.186 
#>    Disengaged Active     0.120 
#>    Active     Disengaged 0.035  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.

build_tna(group_regulation_long, actor = "Actor", action = "Action",
          time = "Time", group = "Course", threshold = 0.05)
#> Group Networks (3 groups, group_col: Course)
#> 
#>   Group  Nodes  Edges  Weights
#>   A      9      42     [0.053, 0.581]
#>   B      9      47     [0.050, 0.479]
#>   C      9      48     [0.055, 0.440]
```
