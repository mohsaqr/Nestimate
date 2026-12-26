# Build a window-based transition network from one-hot data

`wtna()` builds a network from one-hot data to study how codes follow
one another or appear together over time. Each row represents a time
point, and each code column holds `1` when that code is active. The
function counts codes across windows of consecutive rows and returns a
directed transition network, an undirected co-occurrence network, or
both.

A transition network links codes active in one window to codes active in
the next window. A co-occurrence network links codes active in the same
window. When `actor` is supplied, each actor's rows are counted
separately before summing, so no window spans two actors. These networks
match `build_network(method = "wtna")` and
`build_network(method = "wtna_cooccurrence")`.

Edge weights count pairs of active codes rather than single events. A
row with several active codes contributes to several edges at once, and
wider windows pair more rows. Compare networks only when they share the
same `window_size` and `mode`. Use
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
to check how weights vary under actor resampling, and use
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
to compare two networks by permuting actors; both functions require
`actor`.

## Usage

``` r
wtna(
  data,
  method = c("transition", "cooccurrence", "both"),
  type = c("frequency", "relative"),
  codes = NULL,
  window_size = 3L,
  mode = c("non-overlapping", "overlapping"),
  actor = NULL
)

# S3 method for class 'wtna_mixed'
print(x, ...)
```

## Arguments

- data:

  A data frame or matrix whose rows are ordered time points containing
  the one-hot code columns and, optionally, the `actor` column. Code
  columns named in `codes` accept `0`, `1`, or missing values, with
  missing cells treated as inactive. Any other value is refused. Under
  the default `codes = NULL`, columns outside that pattern are ignored
  as codes.

- method:

  Selects which network to build, defaulting to `"transition"`. Use
  `"transition"` for a directed network from one window to the next,
  `"cooccurrence"` for an undirected network within each window, or
  `"both"` to return both networks together.

- type:

  Controls how edge weights are scaled, defaulting to `"frequency"` for
  raw counts. Choosing `"relative"` divides each row by its sum while
  leaving rows with zero sum at zero. On a co-occurrence network,
  `"relative"` produces an asymmetric, directed matrix of conditional
  co-occurrences, so keep `"frequency"` when you need symmetric counts.

- codes:

  Identifies the one-hot columns by name, by column position, or as a
  single `"first:last"` range string. By default (`NULL`), the function
  selects every numeric or logical column containing only `0`, `1`, and
  missing values, except `actor`. At least two code columns are
  required, and unknown column names stop execution.

- window_size:

  Sets how many consecutive rows form a window as a single whole number
  of at least `1`, defaulting to `3`. Setting `1` disables windowing so
  transitions run from each row to the next, co-occurrences stay within
  each row, and `mode` is ignored.

- mode:

  Controls how windows are formed when `window_size` is greater than
  `1`, defaulting to `"non-overlapping"`. Non-overlapping mode splits
  rows into separate blocks of `window_size` rows. Overlapping mode
  first builds `n - window_size + 1` sliding windows of step `1` marked
  active if any row is active, then counts those in blocks of
  `window_size`, matching `tna::import_onehot(window_type = "sliding")`.

- actor:

  Names one or more columns identifying who owns each row, defaulting to
  `NULL` so all rows form one sequence. No identifier may be missing.
  Counts are computed within each actor or combination of values and
  then summed. With multiple columns, the initial-state distribution
  groups rows by the first column only.

- x:

  The object passed to the
  [`print()`](https://rdrr.io/r/base/print.html) method for combined
  transition and co-occurrence output.

- ...:

  Additional arguments passed to
  [`print()`](https://rdrr.io/r/base/print.html), which are ignored.

## Value

For `method = "transition"` or `"cooccurrence"`, the function returns a
network object matching
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
with method set to `"wtna_transition"` or `"wtna_cooccurrence"`. It is
directed for transitions and for a co-occurrence network with
`type = "relative"`, stores the original `data`, and records `type`,
`window_size`, `mode`, `codes`, and `actor` in `params`. Printing it
shows the weights and, for transitions, the initial probabilities.
Transition networks also store `initial`: for each actor (or the first
`actor` column), active codes in the first non-empty row split its
weight equally and are averaged across actors, or taken from the first
non-empty row overall when `actor` is `NULL`.

For `method = "both"`, the function returns a list containing
`transition` and `cooccurrence` network objects and method
`"wtna_both"`. Its [`print()`](https://rdrr.io/r/base/print.html) method
displays the node and edge counts of each network, notes whether the
co-occurrence network is row-normalised and directed or undirected, and
returns the object invisibly.

## Details

Use `method = "both"` when you want to pass both networks into
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
or
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
at once.

Read the result by checking the edge table with
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
and the starting probabilities with
[`extract_initial_probs()`](https://pak.dynasite.org/Nestimate/reference/extract_initial_probs.md).
Plot the network with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

### Counting rules

- Transitions: With `window_size = 1`, `crossprod(X[-n, ], X[-1, ])`
  counts how often code `i` is active at row `t` and code `j` at row
  `t + 1`. With larger windows, every row in a window pairs with every
  row in the next window, equal to the outer product of the two windows'
  column sums; a shorter final window counts as the successor of the
  last full window.

- Co-occurrence: With `window_size = 1`, `crossprod(X)` counts codes
  active in the same row, so the diagonal holds each code's active
  count. With larger windows, every row in a window pairs with every row
  in that window, including itself, equal to the outer product of the
  window's column sums.

- Windows: In non-overlapping windows, each active code contributes once
  per row in which it appears, following the windowed algorithm of
  `tna`.

- Per actor: When `actor` is set, counts are calculated within each
  group and summed across groups.

## See also

`build_network`

## Examples

``` r
oh <- matrix(c(1,0,0, 0,1,0, 0,0,1, 1,0,0), nrow = 4, byrow = TRUE,
             dimnames = list(NULL, c("A","B","C")))
w <- wtna(oh)

# Simple one-hot data
df <- data.frame(
  A = c(1, 0, 1, 0, 1),
  B = c(0, 1, 0, 1, 0),
  C = c(0, 0, 1, 0, 0)
)

# Transition network
net <- wtna(df)
print(net)
#> Network (method: wtna_transition) [directed]
#>   Weights: [1.000, 2.000]  |  mean: 1.333
#> 
#>   Strongest edges (6 of 6):
#>    from to weight
#>    A    A  2     
#>    A    B  2     
#>    B    A  1     
#>    B    B  1     
#>    C    A  1     
#>    C    B  1      
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.

# Both networks
nets <- wtna(df, method = "both")
print(nets)   # the transition and the co-occurrence network
#> Mixed Window TNA (transition + co-occurrence)
#> -- Transition (directed) --
#>   Nodes: 3  |  Edges: 6
#> -- Co-occurrence (undirected) --
#>   Nodes: 3  |  Edges: 6

# With windowing
net <- wtna(df, window_size = 2, mode = "non-overlapping")
```
