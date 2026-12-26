# Estimate an attention transition network analysis (ATNA) model

`build_atna()` estimates an attention transition network analysis (ATNA)
model, which is a shorthand call to
`build_network(method = "attention")`. In this model, every later state
in a sequence contributes to the network, not only the immediately
following state. A pair of positions `d` steps apart adds
`exp(-d / lambda)` to the edge from the earlier state to the later one,
so nearby successors carry the largest weight (Saqr et al., 2025).

The resulting weights are summed decay weights rather than counts or
probabilities. They are comparable within one network, and you can set
`scaling = "normalize"` to make rows sum to `1`. Attention networks read
sequences and event logs, not one-hot data.

## Usage

``` r
build_atna(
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
  lambda = 1,
  direction = c("forward", "backward", "both"),
  decay = NULL,
  group = NULL,
  scaling = NULL,
  threshold = 0,
  labels = NULL,
  params = list()
)
```

## Arguments

- data:

  Supplies the sequences as a data frame with one row per sequence and
  one column per position, or as an event log with one row per event
  when `action` is set.

- start:

  Controls whether a start state is inserted before every sequence so
  the network shows where sequences begin. It is linked to every state
  of the sequence, most strongly to the first. The default is `FALSE`,
  which adds no start state; `TRUE` adds one labelled `"Start"`, and a
  single string uses that label.

- end:

  Controls whether an end state is placed after each sequence's last
  observed state to show where sequences stop. The default is `FALSE`,
  while `TRUE` uses `"End"` and a single string sets a custom label.
  Unlike
  [`mark_terminal_state()`](https://pak.dynasite.org/Nestimate/reference/mark_terminal_state.md),
  which fills all trailing missing cells with an absorbing state, this
  end state fills one cell and has no self-loop. With the default
  `direction` it has no outgoing edges.

- actor:

  Names the column that identifies who each row belongs to, such as a
  person or a team. The default is `NULL`. In an event log, each actor's
  events form a sequence that can be split further by `session` or
  `time_threshold`.

- action:

  Names the column holding each event's state and marks the input as an
  event log. The default is `NULL`. Column names alone do not assign
  roles, so `action`, `actor`, `time`, and `session` are read only when
  explicitly set. A column called `Action` with nothing declared is
  therefore refused, and an undeclared time or session column beside
  `action` is named in a message.

- time:

  Names the timestamp column of an event log. The default is `NULL`.
  Events are ordered by this column, and any gap longer than
  `time_threshold` starts a new sequence.

- session:

  Names the column that identifies sessions in an event log. The default
  is `NULL`. Each session forms its own sequence, even when `actor` is
  not supplied.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  including `format` (`"auto"`, `"wide"`, or `"long"`, to force a
  reading of `data`) and the event-log time options `unix_time_unit`,
  `is_unix_time`, and `custom_format` from
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md).
  Supplying `method` is not allowed because this alias fixes the method
  to attention.

- order:

  Names the column that breaks ties among events sharing the same
  timestamp. The default is `NULL`, which leaves tied events in their
  original row order.

- time_threshold:

  Sets the longest allowed gap, in seconds, between two events in the
  same sequence of an event log. The default is `900`, and a longer gap
  starts a new sequence. Setting `FALSE` disables the split so each
  actor or actor-session stays one sequence.

- timezone:

  Sets the Olson time zone for timestamps that do not include an offset,
  passed to
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md).
  The default is `"UTC"`. Timestamps that already carry an offset, such
  as `...Z` or `+02:00`, are converted from that offset.

- state_cols:

  Identifies which columns of a wide table are sequence positions,
  sending all other columns to network metadata. The default is `NULL`.
  Declared columns are treated as positions even if they contain only
  `0` and `1`, whereas leaving it unset requires a single column or a
  numbered run such as `T1`, `T2` or `1`, `2`. Numeric columns beside
  the run and character or factor columns outside it are then
  covariates. Any other table must have its columns declared, and so
  must a table of only `0` and `1` columns, because nothing says whether
  those are positions or one-hot codes.

- metadata_cols:

  Identifies columns to keep as network metadata rather than sequence
  positions. The default is `NULL`. These columns cannot overlap
  `state_cols`, and a column left out of a numbered run is named in a
  message, which listing it here or in `state_cols` settles.

- lambda:

  Sets the decay length that controls how far along a sequence attention
  reaches. The default is `1`. Larger values let more distant states
  contribute more strongly to the edge weights.

- direction:

  Controls which pairs of positions are linked in the network. The
  default is `"forward"`, which links each state to later states;
  `"backward"` links to earlier states, and `"both"` links in both
  directions.

- decay:

  Supplies a custom function of `(ti, tj, lambda)` that returns one
  weight per pair of positions. The default is `NULL`, which uses
  exponential decay.

- group:

  Names a column used to split the data and estimate one network per
  group value. The default is `NULL`.

- scaling:

  Specifies post-estimation weight rescaling applied in the order given.
  The default is `NULL` (no rescaling), and options can be combined such
  as `c("rank", "minmax")`.

- threshold:

  Sets a cutoff below which scaled weights are replaced by zero. The
  default is `0` (no thresholding). Filtering happens after `scaling`,
  so `scaling = "max"` with `threshold = 0.5` removes edges below half
  the largest weight.

- labels:

  Supplies replacement display labels applied after estimation as a
  two-column data frame (`name`, `label`), a named character vector, or
  a named list. The default is `NULL`. It updates `nodes$label`, matrix
  dimnames, states in `data`, and names of `initial`, while leaving
  `nodes$name` and unlisted nodes unchanged.

- params:

  Supplies estimator settings as a named list, as in
  [`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md),
  although the window settings described there are not available for
  this method and `weighted` has no effect. The default is
  [`list()`](https://rdrr.io/r/base/list.html). It also accepts
  `duration` (one value per position, accumulated into times) or
  `time_matrix` (one row per sequence, one column per position), which
  measure the distance in time instead of positions.

## Value

A network object (or a grouped network object when `group` is supplied),
as returned by
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).

## Details

### Scaling options

- `"minmax"`: Rescales weights to `[0, 1]` across every cell for
  transition methods (following `tna`, so with no zero cell the smallest
  weight becomes `0`), or into `(0, 1]` over non-zero weights for other
  methods.

- `"max"`: Divides weights by the largest absolute weight while
  preserving signs.

- `"rank"`: Replaces non-zero weights with their ranks (`1` for the
  smallest, with ties sharing the average rank).

- `"normalize"`: Scales each row so its absolute weights sum to `1`
  while preserving signs. An undirected network whose matrix becomes
  asymmetric becomes directed, so both of a pair's values are kept.

Zero weights remain zero under every scaling option.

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
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md)
for the transitions to the next state only.

## Examples

``` r
build_network(trajectories, method = "attention")
#> Attention Network (decay-weighted transitions) [directed]
#>   Weights: [15.638, 251.913]  |  mean: 107.233
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight 
#>    Average    Average    251.913
#>    Active     Active     251.098
#>    Active     Average    101.100
#>    Average    Active      89.399
#>    Disengaged Disengaged  85.083
#>    Average    Disengaged  76.872
#>    Disengaged Average     71.697
#>    Disengaged Active      22.296
#>    Active     Disengaged  15.638 
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_atna(trajectories)
#> Attention Network (decay-weighted transitions) [directed]
#>   Weights: [15.638, 251.913]  |  mean: 107.233
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight 
#>    Average    Average    251.913
#>    Active     Active     251.098
#>    Active     Average    101.100
#>    Average    Active      89.399
#>    Disengaged Disengaged  85.083
#>    Average    Disengaged  76.872
#>    Disengaged Average     71.697
#>    Disengaged Active      22.296
#>    Active     Disengaged  15.638 
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.

build_atna(trajectories, lambda = 2, direction = "both")
#> Attention Network (decay-weighted transitions) [directed]
#>   Weights: [101.161, 1217.841]  |  mean: 526.043
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight  
#>    Average    Average    1217.841
#>    Active     Active     1211.021
#>    Average    Active      482.735
#>    Active     Average     482.735
#>    Disengaged Disengaged  401.810
#>    Disengaged Average     367.961
#>    Average    Disengaged  367.961
#>    Disengaged Active      101.161
#>    Active     Disengaged  101.161 
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
```
