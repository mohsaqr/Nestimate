# Estimate an n-gram transition network analysis model

`build_ngram()` estimates an n-gram transition network analysis model
from windows of `n_gram` consecutive states. It is a short call for
`build_network(method = "ngram")`. Each window adds each of its adjacent
pairs once, so a pair inside a sequence is counted up to `n_gram - 1`
times, as `tna::build_model(type = "n-gram")` counts it.

Windows run over every position of the row, including missing cells.
Because of this rule, a pair near the end of a sequence followed by
missing cells can be counted more often than the same pair at the end of
a full row. With `n_gram = 3`, the row `A, B, C` gives `B -> C` a count
of `1`, and the row `A, B, C, NA, NA` gives a count of `2` from the
windows `A B C` and `B C NA`.

The returned weights are raw counts by default. Set
`scaling = "normalize"` to obtain row probabilities. When `n_gram = 2`,
the network matches
[`build_ftna()`](https://pak.dynasite.org/Nestimate/reference/build_ftna.md).

## Usage

``` r
build_ngram(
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
  n_gram = 2L,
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
  when `action` is set. One-hot data cannot be used with this method.

- start:

  Controls whether a start state is placed before every sequence so the
  network shows where sequences begin. The default is `FALSE` for no
  start state; `TRUE` adds `"Start"`, and a single string uses that
  label, creating an edge from the start state to each sequence's first
  state.

- end:

  Controls whether an end state is placed in the cell after each
  sequence's last observed state to show where sequences stop. The
  default is `FALSE`; `TRUE` uses `"End"`, and a single string uses that
  label. Unlike
  [`mark_terminal_state()`](https://pak.dynasite.org/Nestimate/reference/mark_terminal_state.md),
  which fills all trailing missing cells with an absorbing state, this
  state has no outgoing edges and no self-loop.

- actor:

  Names the column that identifies who owns each row, such as a person
  or team. The default is `NULL`. Setting it groups event logs by actor
  before any `session` or `time_threshold` split.

- action:

  Names the column holding each event's state and marks the data as an
  event log. The default is `NULL`, and column names alone do not assign
  roles. `actor`, `time`, and `session` are read only when declared. A
  column called `Action` that is not declared is refused, and a message
  names a time or session column left undeclared beside `action`.

- time:

  Names the timestamp column of an event log. The default is `NULL`.
  When supplied, events are ordered by time and gaps longer than
  `time_threshold` start a new sequence.

- session:

  Names the column that identifies sessions in an event log. The default
  is `NULL`. Each session forms its own sequence, even when `actor` is
  not set.

- order:

  Names the column that breaks ties among events sharing a timestamp.
  The default is `NULL`, which leaves tied events in their original row
  order.

- time_threshold:

  Sets the longest allowed gap in seconds between two events of the same
  sequence in an event log. The default is `900`. Longer gaps start a
  new sequence, while `FALSE` disables the split so each actor or
  actor-session stays one sequence.

- timezone:

  Sets the Olson time zone used for timestamps without an offset. The
  default is `"UTC"`. Timestamps that already include an offset, such as
  `...Z` or `+02:00`, are converted from that offset.

- state_cols:

  Names the columns of a wide table that hold sequence positions,
  sending all other columns to network metadata. The default is `NULL`.
  Declared columns count as positions even if they contain only `0` and
  `1`, whereas leaving it `NULL` expects one column or a numbered run
  such as `T1, T2` or `1, 2`. Numeric columns beside the run, and
  character or factor columns outside it, are then covariates. Any other
  frame, and a frame of only `0` and `1`, needs its columns declared.

- metadata_cols:

  Names columns to retain as network metadata rather than sequence
  positions. The default is `NULL`. These columns cannot overlap
  `state_cols`, and a message names a column left out of a numbered run
  of positions. Listing it here or in `state_cols` settles its role.

- n_gram:

  Sets the window length as a whole number of at least `2`. The default
  is `2L`. Larger values allow an adjacent pair inside a sequence to be
  counted across more overlapping windows.

- group:

  Names a column used to split the data and estimate one network per
  value. The default is `NULL`. Setting it changes the return object to
  a grouped network collection.

- scaling:

  Controls post-estimation rescaling of edge weights in the order
  listed. The default is `NULL`.

  - `"minmax"`: Rescales weights to `[0, 1]` across all cells, so with
    no zero cell the smallest weight becomes `0`.

  - `"max"`: Divides weights by the largest absolute weight while
    keeping signs.

  - `"rank"`: Replaces non-zero weights with their ranks, starting at
    `1` for the smallest and averaging ties.

  - `"normalize"`: Scales each row so its absolute weights sum to `1`,
    keeping signs.

  - Zero weights remain zero under every option, `"minmax"` and `"rank"`
    read signed weights so negative edges can become positive, and
    options can be combined such as `c("rank", "minmax")`.

- threshold:

  Sets the cutoff below which scaled weights are set to zero by absolute
  value. The default is `0`. Applying it after `scaling` removes edges
  below the cutoff on the rescaled weights. With `scaling = "max"` and
  `threshold = 0.5`, every edge under half the largest weight is
  removed.

- labels:

  Supplies replacement display labels after estimation as a two-column
  data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. The default is `NULL`. It
  updates node display labels, weight matrix dimension names, states in
  `data`, and names of `initial`, while keeping original node names and
  leaving unlisted nodes unchanged.

- params:

  Supplies estimator settings as a named list, such as the `concat`
  option of `tna`. The default is
  [`list()`](https://rdrr.io/r/base/list.html). The windows of this
  method are set with `n_gram`, not with `window_size` in `params`.

- ...:

  Passes extra arguments to the underlying network builder, including
  `format` (`"auto"`, `"wide"`, or `"long"`) and event-log time options
  (`unix_time_unit`, `is_unix_time`, `custom_format`). A separate method
  argument cannot be supplied here.

## Value

Returns a network object representing the estimated n-gram model, or a
grouped network object when `group` is supplied, as
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
returns it.

## Details

### How to read the result

Start with the edge weights and node labels in the returned object. Raw
counts show how often each transition appeared inside overlapping
windows of length `n_gram`. Use `scaling = "normalize"` when you want
row-wise transition shares.

### Window counting and missing values

Each window of `n_gram` consecutive cells contributes each adjacent pair
once. Because trailing missing values stay inside the sliding window,
short sequences with `NA` padding can accumulate higher counts on late
pairs than complete rows of the same length.

## References

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R package for
transition network analysis. *Applied Psychological Measurement*.
[doi:10.1177/01466216251348840](https://doi.org/10.1177/01466216251348840)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_gap()`](https://pak.dynasite.org/Nestimate/reference/build_gap.md)
and
[`build_reverse()`](https://pak.dynasite.org/Nestimate/reference/build_reverse.md)
for the other tna model types.

## Examples

``` r
build_network(trajectories, method = "ngram", n_gram = 3)
#> Network (method: ngram) [directed]
#>   Weights: [38.000, 861.000]  |  mean: 357.667
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     861   
#>    Average    Average    853   
#>    Active     Average    324   
#>    Disengaged Disengaged 292   
#>    Average    Active     285   
#>    Average    Disengaged 266   
#>    Disengaged Average    233   
#>    Disengaged Active      67   
#>    Active     Disengaged  38    
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_ngram(trajectories, n_gram = 3)
#> Network (method: ngram) [directed]
#>   Weights: [38.000, 861.000]  |  mean: 357.667
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     861   
#>    Average    Average    853   
#>    Active     Average    324   
#>    Disengaged Disengaged 292   
#>    Average    Active     285   
#>    Average    Disengaged 266   
#>    Disengaged Average    233   
#>    Disengaged Active      67   
#>    Active     Disengaged  38    
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
```
