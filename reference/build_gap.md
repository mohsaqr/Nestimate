# Estimate a gap transition network analysis model

`build_gap()` estimates a gap transition network analysis model. It is a
shorthand for `build_network(method = "gap")`. The model links each
state to states that appear up to `max_gap + 1` positions later,
weighting each pair by one over its distance, as
`tna::build_model(type = "gap")` does. The resulting weights are raw
weighted counts. Set `scaling = "normalize"` to obtain row
probabilities.

## Usage

``` r
build_gap(
  data,
  start = FALSE,
  end = FALSE,
  actor = NULL,
  action = NULL,
  time = NULL,
  session = NULL,
  order = NULL,
  time_threshold = 900,
  timezone = "UTC",
  state_cols = NULL,
  metadata_cols = NULL,
  max_gap = 1L,
  group = NULL,
  scaling = NULL,
  threshold = 0,
  labels = NULL,
  params = list(),
  ...
)
```

## Arguments

- data:

  Provides the sequences as a data frame with one row per sequence and
  one column per position, or as an event log with one row per event and
  `action` set. This method does not read one-hot data.

- start:

  Adds a start state before every sequence so the network shows where
  sequences begin, with an edge to each sequence's first state and, as
  for any other state, weaker edges to later states up to `max_gap + 1`
  positions away. The default is `FALSE` (no start state). `TRUE` adds a
  state labelled `"Start"`, and a single string uses that label.

- end:

  Places an end state in the cell after each sequence's last observed
  state so the network shows where sequences stop. The default is
  `FALSE` (no end state). `TRUE` uses `"End"`, and a single string uses
  that label. Unlike
  [`mark_terminal_state()`](https://pak.dynasite.org/Nestimate/reference/mark_terminal_state.md),
  which fills all trailing missing cells with an absorbing state, an end
  state has no outgoing edges and no self-loop.

- actor:

  Names the column that identifies who each row belongs to, such as a
  person or a team. The default is `NULL`. In an event log, each actor's
  events form a sequence that `session` or `time_threshold` can split
  further.

- action:

  Names the column holding each event's state, and setting it marks the
  data as an event log. The default is `NULL`. Column names alone assign
  no role, so `action`, `actor`, `time`, and `session` are read only
  when declared. A column called `Action` with nothing declared is
  therefore refused, and an undeclared time or session column beside
  `action` is named in a message.

- time:

  Names the timestamp column of an event log. The default is `NULL`.
  Events are ordered by this column, and a gap longer than
  `time_threshold` starts a new sequence.

- session:

  Names the column that identifies sessions in an event log. The default
  is `NULL`. Each session forms its own sequence, even when `actor` is
  not set.

- order:

  Names the column that orders events sharing a timestamp. The default
  is `NULL`. Without it, tied events keep their original row order.

- time_threshold:

  Sets the longest allowed gap, in seconds, between two events in the
  same sequence of an event log. The default is `900`. A longer gap
  starts a new sequence, whereas `FALSE` disables the split so each
  actor or actor-session stays one sequence.

- timezone:

  Sets the Olson time zone for timestamps that have no offset. The
  default is `"UTC"`. Timestamps that carry an offset, such as `...Z` or
  `+02:00`, are converted from it.

- state_cols:

  Names the columns of a wide table that represent sequence positions.
  The default is `NULL`. Any other column moves to the network's
  metadata, and declared columns stay positions even when they contain
  only `0` and `1`. When left `NULL`, the table must have one column or
  a numbered run of position columns such as `T1`, `T2`, or `1`, `2`;
  numeric columns beside the run and character or factor columns outside
  it act as covariates. Any other table must have its columns declared,
  and so must a table of only `0` and `1` columns, because nothing says
  whether those are positions or one-hot codes.

- metadata_cols:

  Names columns to keep as network metadata (covariates) rather than
  positions. The default is `NULL`. These columns cannot overlap
  `state_cols`, and a column left out of a numbered run is named in a
  message, which listing it here or in `state_cols` settles.

- max_gap:

  Sets how many states may lie between the two states of a pair, as a
  whole number of at least `0`. The default is `1`.

- group:

  Names a column used to split the data into one network per value. The
  default is `NULL`.

- scaling:

  Applies post-estimation rescaling to the weights in the order listed.
  The default is `NULL` (no rescaling). Options are:

  - `"minmax"`: Rescales weights to `[0, 1]` across every cell for
    transition methods (following `tna`'s rule, so with no zero cell the
    smallest weight becomes `0`), or across non-zero weights into
    `(0, 1]` for other methods.

  - `"max"`: Divides weights by the largest absolute weight while
    keeping signs.

  - `"rank"`: Replaces non-zero weights with their ranks (starting at
    `1`, with ties sharing the average rank).

  - `"normalize"`: Scales each row so absolute weights sum to `1`; an
    undirected network made asymmetric becomes directed so both values
    remain as edges.

  - Zero weights stay zero under every option, and options can be
    combined such as `c("rank", "minmax")`.

- threshold:

  Sets weights whose absolute value falls below this number to zero. The
  default is `0` (no thresholding). The cutoff applies after `scaling`,
  so `scaling = "max"` with `threshold = 0.5` removes every edge below
  half the largest weight.

- labels:

  Supplies replacement display labels for nodes after estimation, as a
  two-column data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. The default is `NULL`. It
  updates node labels, weight matrix dimension names, data states, and
  initial names while keeping original names as node names and leaving
  unlisted nodes unchanged.

- params:

  Supplies estimator settings as a named list, as in
  [`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md).
  The default is [`list()`](https://rdrr.io/r/base/list.html). The
  window settings described there are not available for this method, and
  `weighted` has no effect.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  including `format` (`"auto"`, `"wide"`, or `"long"`, to force a
  reading of `data`) and the event-log time options `unix_time_unit`,
  `is_unix_time`, and `custom_format`. `method` cannot be supplied
  because each alias fixes its own method.

## Value

A network object, or a grouped collection of network objects when
`group` is supplied, matching what
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
returns.

## Details

Setting `max_gap = 0` restricts pairs to adjacent positions, while
larger values also link states up to `max_gap + 1` positions away.

## References

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R package for
transition network analysis. *Applied Psychological Measurement*.
[doi:10.1177/01466216251348840](https://doi.org/10.1177/01466216251348840)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_ngram()`](https://pak.dynasite.org/Nestimate/reference/build_ngram.md)
and
[`build_reverse()`](https://pak.dynasite.org/Nestimate/reference/build_reverse.md)
for the other tna model types.

## Examples

``` r
build_network(trajectories, method = "gap", max_gap = 2)
#> Network (method: gap) [directed]
#>   Weights: [51.167, 783.333]  |  mean: 336.315
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight 
#>    Average    Average    783.333
#>    Active     Active     783.167
#>    Active     Average    321.333
#>    Average    Active     284.500
#>    Disengaged Disengaged 261.667
#>    Average    Disengaged 243.333
#>    Disengaged Average    227.833
#>    Disengaged Active      70.500
#>    Active     Disengaged  51.167 
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_gap(trajectories, max_gap = 2)
#> Network (method: gap) [directed]
#>   Weights: [51.167, 783.333]  |  mean: 336.315
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight 
#>    Average    Average    783.333
#>    Active     Active     783.167
#>    Active     Average    321.333
#>    Average    Active     284.500
#>    Disengaged Disengaged 261.667
#>    Average    Disengaged 243.333
#>    Disengaged Average    227.833
#>    Disengaged Active      70.500
#>    Active     Disengaged  51.167 
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
```
