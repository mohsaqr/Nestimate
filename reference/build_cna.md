# Estimate a co-occurrence network analysis (CNA) model

`build_cna()` estimates a co-occurrence network analysis (CNA) model. It
is a shorthand call to `build_network(method = "co_occurrence")`. The
result is an undirected network of states that appear in the same
sequence. An edge between state A and state B counts pairs of positions
in one sequence that hold A and B in either order (Saqr et al., 2025).

The network shows how often two states occur together, not which state
came first. Use
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md)
when you need transition order. For one-hot coded data, co-occurrences
are counted inside windows, as in
[`build_wtna()`](https://pak.dynasite.org/Nestimate/reference/build_wtna.md).

## Usage

``` r
build_cna(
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
  type = c("frequency", "relative"),
  group = NULL,
  scaling = NULL,
  threshold = 0,
  labels = NULL,
  params = list()
)
```

## Arguments

- data:

  Supplies the sequences to analyze. It can be a wide data frame with
  one row per sequence and one column per position, an event log with
  `action` set, one-hot columns named in `codes`, or a square matrix of
  counts or weights. A square matrix must hold non-negative whole
  numbers, and its counts are used as they are.

- start:

  Adds a start state before each sequence. The network is undirected, so
  this state is linked to every state of the sequence, not only to the
  first. The default is `FALSE` (no start state); `TRUE` adds `"Start"`,
  and a single string uses that label. It cannot be used with one-hot
  data, because those rows represent time points rather than sequences.

- end:

  Places an end state in the cell after the last observed state of each
  sequence. The default is `FALSE` (no end state); `TRUE` uses `"End"`,
  and a single string sets a custom label. It is linked to every state
  of the sequence and has no self-loop.
  [`mark_terminal_state()`](https://pak.dynasite.org/Nestimate/reference/mark_terminal_state.md)
  instead fills all trailing missing cells with an absorbing state. Like
  `start`, it cannot be used with one-hot data.

- actor:

  Names the column that identifies who owns each row, such as a person
  or team. The default is `NULL`. In event logs, events are grouped by
  actor and split further by `session` or `time_threshold`; in one-hot
  data, rows are grouped by actor.

- action:

  Names the column holding each event's state and marks `data` as an
  event log. The default is `NULL`. Column names alone do not assign
  roles, so `action`, `actor`, `time`, and `session` are read only when
  declared. A column called `Action` that is not declared is refused,
  and a message names a time or session column left undeclared beside
  `action`.

- time:

  Names the timestamp column in an event log. The default is `NULL`.
  Events are sorted by this column, and gaps longer than
  `time_threshold` start a new sequence.

- session:

  Names the column that groups events into sessions within an event log.
  The default is `NULL`. Each session forms its own sequence, even when
  `actor` is omitted.

- ...:

  Passes extra arguments to the underlying network builder. You can
  supply `format` (`"auto"`, `"wide"`, `"long"`, or `"onehot"`) to force
  how `data` is read. For event logs, you can also pass time-parsing
  options (`unix_time_unit`, `is_unix_time`, `custom_format`). `method`
  cannot be given.

- order:

  Names the column that breaks ties among events with identical
  timestamps. The default is `NULL`, which keeps tied events in their
  original row order.

- time_threshold:

  Sets the maximum gap in seconds between two events in the same
  sequence of an event log. The default is `900`. Setting `FALSE`
  disables gap splitting so each actor or actor-session stays one
  sequence.

- timezone:

  Sets the Olson time zone for timestamps that lack an offset. The
  default is `"UTC"`. Timestamps that already include an offset, such as
  `...Z` or `+02:00`, are converted from that offset.

- state_cols:

  Names the columns of a wide table that hold sequence positions. The
  default is `NULL`. Declared columns are treated as positions even if
  they contain only `0` and `1`, while all other columns move to
  metadata.

- metadata_cols:

  Names columns to retain as network metadata rather than sequence
  positions. The default is `NULL`. These columns cannot overlap
  `state_cols`. A message names a column left out of a numbered run of
  positions, and listing it here or in `state_cols` settles its role.

- codes:

  Names the one-hot indicator columns, one per state, where `1` marks an
  active state. The default is `NULL`. Setting `codes` declares the
  input as one-hot data.

- window_size:

  Sets how many consecutive rows form one window for one-hot data. The
  default is `3L`. Windows on sequence data are configured through
  `params` instead.

- mode:

  Chooses `"non-overlapping"` (default) or `"overlapping"` windows for
  one-hot data. Overlapping window counts follow the rules described for
  [`build_wtna()`](https://pak.dynasite.org/Nestimate/reference/build_wtna.md).

- type:

  Chooses whether edge weights stay as counts (`"frequency"`, default)
  or divide each row by its sum (`"relative"`). Relative scaling makes
  the resulting network directed.

- group:

  Names a column used to split `data` and estimate one network per
  group. The default is `NULL`.

- scaling:

  Applies post-estimation rescaling to weights in the order listed. The
  default is `NULL`. Combining options such as `c("rank", "minmax")`
  runs them sequentially.

- threshold:

  Sets weights whose absolute value falls below this cutoff to zero. The
  default is `0`. The cutoff is applied after `scaling`, so
  `scaling = "max"` with `threshold = 0.5` drops edges below half the
  largest weight.

- labels:

  Replaces node display labels after estimation using a two-column data
  frame (`name`, `label`), a named character vector, or a named list.
  The default is `NULL`. It updates displayed labels, matrix dimension
  names, states in `data`, and `initial` names while keeping original
  identifiers and unlisted nodes unchanged.

- params:

  Supplies estimator settings as a named list, defaulting to
  [`list()`](https://rdrr.io/r/base/list.html). It carries
  transition-counting options, window settings for sequence data, and
  settings reused by resampling functions.

## Value

A network object, or a grouped collection of network objects when
`group` is supplied, matching the return value of
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).

## Details

Use `build_cna()` when your research question asks which states co-occur
within the same learner trajectory, session, or window. In a wide table
without `state_cols`, a single column or a numbered prefix run such as
`T1`, `T2` is read as positions; extra numeric columns act as
covariates, and character or factor columns outside the run are
covariates. Any other frame, and a frame of only `0` and `1`, needs its
columns declared.

### Scaling weights

Zero weights remain zero under every `scaling` option.

- `"minmax"`: Rescales weights to `[0, 1]` over all cells, so with no
  zero cell the smallest weight becomes `0`.

- `"max"`: Divides weights by the largest absolute weight while keeping
  signs.

- `"rank"`: Replaces non-zero weights with their ranks, starting at `1`
  with average ranks for ties.

- `"normalize"`: Divides each row so its absolute weights sum to `1`,
  which can turn an undirected matrix asymmetric and make the network
  directed.

### Estimator parameters

`params` accepts the `weighted` and `concat` options of `tna`. Windowed
sequence estimation uses `window_size` (with `window_span`, or
`windowed = TRUE` for a size of `2`) and counts the pairs of positions
inside each non-overlapping block, including each position with itself.
`mode = "overlapping"` is then ignored with a warning. Resampling
functions such as
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
re-estimate with these settings.

## References

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. In *Proceedings of the 15th International
Learning Analytics and Knowledge Conference (LAK25)* (pp. 351-361). ACM.
[doi:10.1145/3706468.3706513](https://doi.org/10.1145/3706468.3706513)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for all available methods, and
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md)
for directed state order.

## Examples

``` r
build_network(trajectories, method = "co_occurrence")
#> Co-occurrence Network [undirected]
#>   Weights: [663.000, 3179.000]  |  mean: 2134.000
#> 
#>   Strongest edges (6 of 6):
#>    from       to         weight
#>    Average    Average    3179  
#>    Active     Active     3156  
#>    Active     Average    2783  
#>    Average    Disengaged 2075  
#>    Disengaged Disengaged  948  
#>    Active     Disengaged  663   
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
build_cna(trajectories)
#> Co-occurrence Network [undirected]
#>   Weights: [663.000, 3179.000]  |  mean: 2134.000
#> 
#>   Strongest edges (6 of 6):
#>    from       to         weight
#>    Average    Average    3179  
#>    Active     Active     3156  
#>    Active     Average    2783  
#>    Average    Disengaged 2075  
#>    Disengaged Disengaged  948  
#>    Active     Disengaged  663   
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.

build_cna(trajectories, scaling = "max", threshold = 0.1)
#> Co-occurrence Network [undirected]
#>   Weights: [0.209, 1.000]  |  mean: 0.671
#> 
#>   Strongest edges (6 of 6):
#>    from       to         weight
#>    Average    Average    1.000 
#>    Active     Active     0.993 
#>    Active     Average    0.875 
#>    Average    Disengaged 0.653 
#>    Disengaged Disengaged 0.298 
#>    Active     Disengaged 0.209  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Scaling: max
#>   Threshold: 0.1
```
