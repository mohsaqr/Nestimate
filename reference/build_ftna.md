# Estimate a frequency transition network analysis (FTNA) model

`build_ftna()` is a short form of `build_network(method = "frequency")`,
and it estimates a frequency transition network analysis model from
sequences of states. The edge from state A to state B equals the number
of times B comes immediately after A (Saqr et al., 2025).

Counts grow with the number and length of sequences, so they are
comparable within one network. When you want transition probabilities
instead, use
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md).
A matrix passed to `data` must hold non-negative whole counts, and you
can check how far the counts move under resampling with
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

## Usage

``` r
build_ftna(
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

  Supplies the sequences as a wide data frame, an event log, one-hot
  code columns, or a square matrix of transition counts. A wide data
  frame has one row per sequence and one column per position, and an
  event log has one row per event and needs `action`. One-hot columns
  are declared with `codes`. A square matrix must hold non-negative
  whole numbers and is used as it is.

- start:

  Adds a start state before every sequence so the network shows where
  sequences begin, with an edge from it to each first state. The default
  is `FALSE` (no start state); `TRUE` adds `"Start"`, and a single
  string sets a custom label. One-hot data cannot use this option
  because its rows represent time points rather than sequences.

- end:

  Adds an end state in the cell after each sequence's last observed
  state so the network shows where sequences stop. It has no outgoing
  edges and no self-loop, unlike
  [`mark_terminal_state()`](https://pak.dynasite.org/Nestimate/reference/mark_terminal_state.md),
  which fills all trailing missing cells with an absorbing state. The
  default is `FALSE`, `TRUE` uses `"End"`, and a single string sets a
  custom label.

- actor:

  Names the column that identifies who each row belongs to, such as a
  person or a team. In an event log, each actor's events form a sequence
  that `session` or `time_threshold` can split further; in one-hot data,
  each actor's rows form the sequence. The default is `NULL`.

- action:

  Names the column holding each event's state and declares the data to
  be an event log. Column names carry no automatic role, so `action`,
  `actor`, `time`, and `session` are read only when set. A column called
  `Action` with nothing declared is therefore refused, and an undeclared
  time or session column beside `action` is named in a message. The
  default is `NULL`.

- time:

  Names the timestamp column of an event log. Events are ordered by this
  column, and a gap longer than `time_threshold` starts a new sequence.
  The default is `NULL`.

- session:

  Names the column that identifies sessions in an event log, where each
  session forms its own sequence even without `actor`. The default is
  `NULL`.

- ...:

  Passes further arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  including `format` (`"auto"`, `"wide"`, `"long"`, or `"onehot"`) and
  the event-log time options `unix_time_unit`, `is_unix_time`, and
  `custom_format`. You cannot pass `method` here because each alias
  fixes its own method.

- order:

  Names the column that orders events sharing the same timestamp.
  Without it, tied events keep their original row order. The default is
  `NULL`.

- time_threshold:

  Sets the longest allowed gap, in seconds, between two events in the
  same event-log sequence before a new sequence starts. Setting `FALSE`
  disables this split so each actor or actor-session stays one sequence.
  The default is `900`.

- timezone:

  Sets the Olson time zone for timestamps without an offset. Timestamps
  that already include an offset, such as `...Z` or `+02:00`, are
  converted from that offset. The default is `"UTC"`.

- state_cols:

  Names the columns of a wide table that represent sequence positions,
  sending all other columns to network metadata. Declared columns count
  as positions even when they contain only `0` and `1`. With `NULL` (the
  default), the table must have one column or a numbered run of position
  columns such as `T1`, `T2` or `1`, `2`, with other numeric, character,
  or factor columns treated as covariates. Any other table, and columns
  of only `0` and `1`, must be declared, because nothing says whether
  they are positions or one-hot codes.

- metadata_cols:

  Names columns to keep as network metadata (covariates) rather than
  sequence positions, and they cannot overlap `state_cols`. A column
  left out of a numbered run is named in a message, and listing it here
  or in `state_cols` settles its role. The default is `NULL`.

- codes:

  Names the one-hot code columns, one per state with `1` when active,
  which declares the input as one-hot data. The default is `NULL`.

- window_size:

  Sets how many consecutive rows form one window for one-hot data. The
  default is `3L` (`3`). Windows on sequence data are controlled through
  `params` instead.

- mode:

  Chooses `"non-overlapping"` (the default) or `"overlapping"` windows
  for one-hot data. See
  [`build_wtna()`](https://pak.dynasite.org/Nestimate/reference/build_wtna.md)
  for how overlapping windows are counted.

- group:

  Names a column used to split the data into separate networks, one per
  group value, returned together as a group of networks. The default is
  `NULL`.

- scaling:

  Applies post-estimation weight rescaling in the order given, leaving
  zero weights at zero. Options are `"minmax"`, `"max"`, `"rank"`, and
  `"normalize"`, which can be combined as in `c("rank", "minmax")`. The
  default is `NULL`.

- threshold:

  Sets a cutoff on absolute weights after `scaling`, replacing values
  below it with zero. For example, `scaling = "max"` with
  `threshold = 0.5` removes every edge below half the largest weight.
  The default is `0`.

- labels:

  Supplies replacement display labels after estimation as a two-column
  data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. It updates `nodes$label`,
  weight-matrix dimnames, states in `data`, and names of `initial`,
  while `nodes$name` and unlisted nodes keep their original names. The
  default is `NULL`.

- params:

  Supplies a named list of estimator settings, including `weighted`,
  `concat`, and `window_size` (with `window_span`, or `windowed = TRUE`
  for size `2`). The network stores these settings so resampling verbs
  such as
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  can re-estimate with them. The default is
  [`list()`](https://rdrr.io/r/base/list.html).

## Value

Returns a network (or a group of networks when `group` is set), matching
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
Print it for an overview, read edges with
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md),
read counts with
[`extract_transition_matrix()`](https://pak.dynasite.org/Nestimate/reference/extract_transition_matrix.md),
and plot it with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

## Details

### Scaling rules

- `"minmax"`: Rescales weights to `[0, 1]`. For transition methods, it
  scales over every cell (so with no zero cell, the smallest weight
  becomes `0`). For other methods, it scales non-zero weights into
  `(0, 1]`.

- `"max"`: Divides weights by the largest absolute weight while keeping
  their signs.

- `"rank"`: Replaces non-zero weights with their ranks (`1` for the
  smallest; ties share the average rank).

- `"normalize"`: Scales each row so its absolute weights sum to `1`
  while keeping their signs. If this makes an undirected network's
  matrix asymmetric, the result becomes directed and keeps both values
  of a pair as edges.

### Windowed estimation in `params`

When `window_size` is passed inside `params` (with `window_span`, or
`windowed = TRUE` for size `2`), transitions are counted between
consecutive non-overlapping blocks of that many positions, as
[`tna::tna()`](https://sonsoles.me/tna/reference/build_model.html) does.
Setting `mode = "overlapping"` then has no effect and gives a warning.

## References

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. In *Proceedings of the 15th International
Learning Analytics and Knowledge Conference (LAK25)* (pp. 351-361). ACM.
[doi:10.1145/3706468.3706513](https://doi.org/10.1145/3706468.3706513)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md),
[`build_atna()`](https://pak.dynasite.org/Nestimate/reference/build_atna.md)
and
[`build_cna()`](https://pak.dynasite.org/Nestimate/reference/build_cna.md)
for the other transition networks.

## Examples

``` r
build_network(trajectories, method = "frequency")
#> Transition Network (frequency counts) [directed]
#>   Weights: [23.000, 459.000]  |  mean: 192.667
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     459   
#>    Average    Average    458   
#>    Active     Average    176   
#>    Disengaged Disengaged 157   
#>    Average    Active     153   
#>    Average    Disengaged 140   
#>    Disengaged Average    129   
#>    Disengaged Active      39   
#>    Active     Disengaged  23    
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_ftna(trajectories)
#> Transition Network (frequency counts) [directed]
#>   Weights: [23.000, 459.000]  |  mean: 192.667
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     459   
#>    Average    Average    458   
#>    Active     Average    176   
#>    Disengaged Disengaged 157   
#>    Average    Active     153   
#>    Average    Disengaged 140   
#>    Disengaged Average    129   
#>    Disengaged Active      39   
#>    Active     Disengaged  23    
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.

build_ftna(group_regulation_long, actor = "Actor", action = "Action",
           time = "Time", group = "Achiever")
#> Group Networks (2 groups, group_col: Achiever)
#> 
#>   Group  Nodes  Edges  Weights
#>   High   9      76     [2.000, 1236.000]
#>   Low    9      75     [1.000, 1356.000]
```
