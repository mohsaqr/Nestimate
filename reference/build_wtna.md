# Estimate a window transition network analysis (WTNA) model

`build_wtna()` estimates a window transition network analysis model from
one-hot encoded event data. It is a shorthand call for
`build_network(method = "wtna")`.

The function divides the rows into windows of `window_size` rows. An
edge from code A to code B counts pairs of rows where A is active in one
window and B is active in the next window. Specifically, it multiplies
A's active rows in a window by B's active rows in the following window,
then sums those products across consecutive windows.

With `window_size = 2`, the rows A, A, B, B form two windows and yield
an A-to-B weight of `2 * 2 = 4`, not `1`. A shorter final window counts
as the successor of the last full window. Windows never cross actors or
sessions.

For co-occurrence within the same window instead of lagged transitions,
use `build_network(method = "wtna_cooccurrence")`. Use
[`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md) when
you want both the transition network and the co-occurrence network
together.

## Usage

``` r
build_wtna(
  data,
  codes = NULL,
  window_size = 3L,
  mode = c("non-overlapping", "overlapping"),
  type = c("frequency", "relative"),
  actor = NULL,
  session = NULL,
  metadata_cols = NULL,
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

  Provides one-hot data, with one row per time point and one column of
  `0` and `1` per code.

- codes:

  Names the columns that act as one-hot state indicators, defaulting to
  `NULL`. When `NULL`, all columns outside `actor`, `session`,
  `metadata_cols`, and `group` must contain only `0`, `1`, or missing
  values. If any of those columns contains other values, the table is
  not read as one-hot data. It is then either refused or read as a
  sequence, where every column is a position and its values become
  states. For example,
  `data.frame(A = c(1, 0, 1, 1), B = c(0, 1, 1, 0), s = c("a", "b", "c", "d"))`
  gives the nodes `"0"`, `"1"`, `"a"`, and so on. Supply `codes` or
  declare the non-code columns whenever extra columns are present.

- window_size:

  Sets how many consecutive rows make up one window, defaulting to `3L`.
  Changing it alters the span over which counts are accumulated before
  moving to the next window.

- mode:

  Chooses `"non-overlapping"` (the default) or `"overlapping"` windows.
  Overlapping windows slide by one row, as
  `tna::import_onehot(window_type = "sliding")` does, and are counted in
  blocks of `window_size`.

- type:

  Chooses `"frequency"` (the default) to keep raw counts or `"relative"`
  to divide each row by its row sum.

- actor:

  Names the column identifying each actor so windows do not cross
  actors, defaulting to `NULL`.

- session:

  Names the column identifying each session so windows do not cross
  sessions, defaulting to `NULL`.

- metadata_cols:

  Names columns to retain as network metadata rather than codes,
  defaulting to `NULL`.

- group:

  Names a column used to split the data and estimate one network per
  value, defaulting to `NULL`.

- scaling:

  Applies post-estimation rescaling to edge weights in the order given,
  defaulting to `NULL` for no rescaling. Options can be combined, such
  as `c("rank", "minmax")`.

- threshold:

  Sets a cutoff below which weights are replaced with `0`, defaulting to
  `0`. The comparison runs after `scaling` on the scaled weights.

- labels:

  Supplies replacement display labels after estimation as a two-column
  data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list, defaulting to `NULL`. Unlisted
  nodes keep their original names.

- params:

  Passes estimator-specific settings as a named list that the network
  retains, defaulting to [`list()`](https://rdrr.io/r/base/list.html).

- ...:

  Forwards additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  excluding `method`.

## Value

Returns a network object, or a grouped network object when `group` is
supplied, matching
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).

## Details

### Scaling options

- `"minmax"`: Rescales the non-zero weights of this network into
  `(0, 1]`.

- `"max"`: Divides weights by the largest absolute weight while keeping
  signs.

- `"rank"`: Replaces non-zero weights with their ranks starting at `1`
  for the smallest, sharing average ranks on ties.

- `"normalize"`: Scales each row so its absolute weights sum to `1`,
  keeping their signs.

Zero weights remain `0` under every scaling option. `"minmax"` and
`"rank"` read the signed weight, so on a network with negative edges
(`cor`, `pcor`, `glasso`, `ising`, `mgm`) every weight comes out
positive and the most negative edge gets the lowest value. A partial
correlation of `-0.10` among positive ones becomes a small positive
weight.

### Labels and filtering

With `scaling = "max"` and `threshold = 0.5`, any edge below half the
largest weight becomes `0`. Applying `labels` updates node labels,
matrix dimension names, and the code columns of the stored data while
keeping original identifiers in `nodes$name`.

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for all estimation methods,
[`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md) for
transition and co-occurrence networks together and for the details of
the windows, and
[`action_to_onehot()`](https://pak.dynasite.org/Nestimate/reference/action_to_onehot.md)
for converting event logs to one-hot indicators.

## Examples

``` r
codes <- c("Reading", "Video", "Forum", "Quiz", "Coding", "Review")
build_network(learning_activities, method = "wtna", codes = codes,
              actor = "student")
#> Window TNA (transitions) [directed]
#>   Weights: [2493.000, 4314.000]  |  mean: 3025.056
#> 
#>   Strongest edges (10 of 36):
#>    from    to      weight
#>    Video   Video   4314  
#>    Reading Reading 4297  
#>    Review  Review  4206  
#>    Coding  Coding  4005  
#>    Forum   Forum   3881  
#>    Quiz    Quiz    3695  
#>    Review  Video   3113  
#>    Coding  Video   3094  
#>    Video   Review  3018  
#>    Reading Review  3008   
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
build_wtna(learning_activities, codes = codes, actor = "student")
#> Window TNA (transitions) [directed]
#>   Weights: [2493.000, 4314.000]  |  mean: 3025.056
#> 
#>   Strongest edges (10 of 36):
#>    from    to      weight
#>    Video   Video   4314  
#>    Reading Reading 4297  
#>    Review  Review  4206  
#>    Coding  Coding  4005  
#>    Forum   Forum   3881  
#>    Quiz    Quiz    3695  
#>    Review  Video   3113  
#>    Coding  Video   3094  
#>    Video   Review  3018  
#>    Reading Review  3008   
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
```
