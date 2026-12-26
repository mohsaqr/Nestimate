# Estimate a reverse transition network analysis model

`build_reverse()` estimates a reverse, or reply, transition network
analysis model. It is a shortcut for
`build_network(method = "reverse")`. In this network, an edge from state
A to state B counts how often A appears immediately after B, so each
state points to the state it answers. The result is the transpose of the
frequency network, as `tna::build_model(type = "reverse")` computes it.

By default, edge weights are raw counts. Set `scaling = "normalize"` to
obtain row probabilities. To weight the same replies by speed instead,
use
[`build_latency()`](https://pak.dynasite.org/Nestimate/reference/build_latency.md).

## Usage

``` r
build_reverse(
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
  weighted = FALSE,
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

  Supplies the sequences as a data frame with one row per sequence and
  one column per position, or as an event log with one row per event
  when `action` is set. This method does not read one-hot data.

- start:

  Adds a start state before every sequence so the network shows where
  sequences begin. Because reply edges point backward, the edge runs
  from each sequence's first state to the start state. The default
  `FALSE` adds no start state, `TRUE` adds one labelled `"Start"`, and a
  single string uses that label.

- end:

  Places an end state in the cell after each sequence's last observed
  state to show where sequences stop. In a reverse network its only
  edges go from it to those last states. The default `FALSE` adds none,
  `TRUE` uses `"End"`, and a single string sets a custom label. Unlike
  [`mark_terminal_state()`](https://pak.dynasite.org/Nestimate/reference/mark_terminal_state.md),
  which fills all trailing missing cells with an absorbing state, this
  end state fills one cell and has no self-loop.

- actor:

  Names the column that identifies who each row belongs to, such as a
  person or team. In an event log, each actor's events form a sequence,
  split further by `session` or `time_threshold`. The default is `NULL`.

- action:

  Names the column holding each event's state, which marks `data` as an
  event log. Column names do not assign roles on their own because
  `action`, `actor`, `time`, and `session` are read only when named. The
  default is `NULL`.

- time:

  Names the timestamp column of an event log used to order events. Gaps
  longer than `time_threshold` start a new sequence. The default is
  `NULL`.

- session:

  Names the column identifying sessions in an event log so each session
  forms its own sequence, even without `actor`. The default is `NULL`.

- order:

  Names the column that breaks ties among events sharing a timestamp.
  Without it, tied events keep their original row order. The default is
  `NULL`.

- time_threshold:

  Sets the longest allowed gap, in seconds, between two events in the
  same sequence of an event log before a new sequence starts. Passing
  `FALSE` disables gap splitting so each actor or actor-session forms
  one sequence. The default is `900`.

- timezone:

  Sets the Olson time zone for timestamps that lack an offset, passed to
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md).
  Timestamps that include an offset, such as `...Z` or `+02:00`, are
  converted from it. The default is `"UTC"`.

- state_cols:

  Names the wide-table columns that hold sequence positions, while all
  other columns become metadata. Declared columns act as positions even
  when they contain only `0` and `1`. When left as `NULL` (the default),
  the table must have one column or a numbered run of position columns
  such as `T1`, `T2`, or `1`, `2`; extra numeric columns are then
  covariates, and character or factor columns outside the run are
  covariates. Any other table must have its columns declared, and so
  must a table of only `0` and `1` columns, because nothing says whether
  those are positions or one-hot codes.

- metadata_cols:

  Names columns to keep as network metadata (covariates) rather than
  sequence positions, and they cannot overlap `state_cols`. A column
  left out of a numbered run of positions is named in a message, and
  listing it here or in `state_cols` settles its role. The default is
  `NULL`.

- weighted:

  Controls whether each pair is weighted by `1 / length` of its
  sequence. The default is `FALSE`.

- group:

  Names a column used to split the data and estimate one network per
  group value. The default is `NULL`.

- scaling:

  Applies post-estimation rescaling to weights in the order given,
  keeping zero weights at zero under every option. The default is `NULL`
  (no rescaling).

  - `"minmax"`: Rescales weights to `[0, 1]` across every cell for
    transition methods (following `tna`, so with no zero cell the
    smallest weight becomes `0`), or across non-zero weights into
    `(0, 1]` for other methods.

  - `"max"`: Divides weights by the largest absolute weight while
    preserving signs.

  - `"rank"`: Replaces non-zero weights with their ranks, starting at
    `1` for the smallest with ties averaged.

  - `"normalize"`: Scales each row so absolute weights sum to `1` while
    preserving signs. An undirected network whose matrix becomes
    asymmetric becomes directed, so both of a pair's values are kept.

- threshold:

  Sets the cutoff below which weights (by absolute value) are set to
  zero after `scaling`. For example, `scaling = "max"` with
  `threshold = 0.5` removes edges below half the largest weight. The
  default is `0` (no thresholding).

- labels:

  Supplies replacement display labels after estimation as a two-column
  data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. It updates `nodes$label`, weight
  matrix dimnames, states in `data`, and names of `initial`, while
  `nodes$name` keeps original names and unlisted nodes stay unchanged.
  The default is `NULL`.

- params:

  Supplies estimator settings as a named list, as in
  [`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md),
  except that the window settings described there are not available for
  this method. The default is
  [`list()`](https://rdrr.io/r/base/list.html).

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  including `format` (`"auto"`, `"wide"`, or `"long"`, to force a
  reading of `data`) and, for event logs,
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
  options `unix_time_unit`, `is_unix_time`, and `custom_format`. Passing
  `method` is not allowed because each alias fixes its own method.

## Value

Returns a network object, or a grouped network object when `group` is
supplied, matching the output of
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).

## Details

A column named `Action` with nothing declared is refused. An undeclared
time or session column beside `action` is named in a message.

### Scaling

Options can be combined in order, such as `c("rank", "minmax")`.

## References

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R package for
transition network analysis. *Applied Psychological Measurement*.
[doi:10.1177/01466216251348840](https://doi.org/10.1177/01466216251348840)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_latency()`](https://pak.dynasite.org/Nestimate/reference/build_latency.md)
for replies weighted by speed.

## Examples

``` r
build_network(trajectories, method = "reverse")
#> Network (method: reverse) [directed]
#>   Weights: [23.000, 459.000]  |  mean: 192.667
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     459   
#>    Average    Average    458   
#>    Average    Active     176   
#>    Disengaged Disengaged 157   
#>    Active     Average    153   
#>    Disengaged Average    140   
#>    Average    Disengaged 129   
#>    Active     Disengaged  39   
#>    Disengaged Active      23    
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_reverse(trajectories)
#> Network (method: reverse) [directed]
#>   Weights: [23.000, 459.000]  |  mean: 192.667
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     459   
#>    Average    Average    458   
#>    Average    Active     176   
#>    Disengaged Disengaged 157   
#>    Active     Average    153   
#>    Disengaged Average    140   
#>    Average    Disengaged 129   
#>    Active     Disengaged  39   
#>    Disengaged Active      23    
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
```
