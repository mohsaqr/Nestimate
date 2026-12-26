# Detect over- and under-represented paths with HYPA

`build_hypa()` tests which paths in a set of sequences occur more or
less often than expected under the HYPA method (LaRock et al., 2020).
For a given order `k`, the function builds the order-`k` De Bruijn
graph. Its nodes are runs of `k` states, and its edges are paths of
`k + 1` states. Each path count is compared against a hypergeometric
null model that keeps every node's observed in-strength and
out-strength. Paths rarer than the null model allows are labelled
under-represented, paths more common than it allows are labelled
over-represented, and the rest are normal. Unobserved paths that the
observed transitions allow are tested too, so a path that never occurs
can be under-represented. One call can test several orders at once.

A path is over-represented when its last state follows its `k`-state
context more often than the De Bruijn node strengths predict on their
own. At order `2`, that baseline comes from the first-order transitions.
Each path is tested separately at `alpha`, so testing many paths flags
some by chance. `p_adjust` corrects for multiple testing. With small
counts, the upper-tail test rejects more often than `alpha`, as
explained under `p_adjust`. Testing whether sequences need a higher
order overall is a separate question, tested by
[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md);
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
selects an order, and
[`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md)
builds a network of variable order.

## Usage

``` r
build_hypa(
  data,
  order = 2L,
  alpha = 0.05,
  min_count = 5L,
  p_adjust = "none",
  k = NULL
)

# S3 method for class 'net_hypa'
print(x, ...)

# S3 method for class 'net_hypa'
summary(
  object,
  n = 10L,
  type = c("all", "over", "under"),
  order_by = c("sig", "freq", "frequency", "ratio", "path"),
  ...
)
```

## Arguments

- data:

  Sequence input to test. It accepts a wide data frame with numbered
  position columns only, a character matrix in that layout, a list of
  character vectors, a `tna` model, or a network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  built from sequences. Numeric state codes in a `tna` model are
  converted to labels. Frames with other columns beside the positions,
  binary `0`/`1` tables, grouped networks, and one-hot or association
  networks are rejected.

- order:

  Order or orders of the De Bruijn graph, supplied as whole numbers of
  at least `1` with no duplicates. The default is `2`. Order `k` tests
  paths of `k + 1` states (`k` transitions), conditioning on the `k`
  states before the final state. When multiple orders are given, layers
  are built in ascending order. Any order with no paths is dropped with
  a warning, and an error is raised if no order remains. Top-level
  network fields describe the lowest order built, while `scores`
  contains all built orders.

- alpha:

  Significance cutoff for anomaly labels, as a number strictly between
  `0` and `0.5`. The default is `0.05`. A path is under-represented when
  `p_adjusted_under` is below `alpha`, over-represented when
  `p_adjusted_over` is at most `alpha` otherwise, and normal otherwise.

- min_count:

  Minimum count required for a path to receive an anomaly label, as a
  whole number of at least `1`. The default is `5`. Over-represented
  paths must have `observed >= min_count`, and under-represented paths
  must have `expected >= min_count`. Paths below this threshold stay
  normal.

- p_adjust:

  Multiple-testing adjustment method from
  [`stats::p.adjust.methods`](https://rdrr.io/r/stats/p.adjust.html),
  such as `"BH"` for Benjamini-Hochberg false discovery rate control.
  The default is `"none"`, which compares raw p-values with `alpha` as
  in LaRock et al. (2020). Lower- and upper-tail p-values are adjusted
  separately within each order across all possible paths. With small
  counts, the paper's upper-tail score `P(X > f)` rejects more often
  than `alpha` under the null, so neither raw nor adjusted labels
  guarantee exact type-I error or false discovery control; `min_count`
  limits the problem.

- k:

  Deprecated alias for `order`. When supplied, it replaces `order` with
  a deprecation warning. The default is `NULL`.

- x:

  Model object passed to [`print()`](https://rdrr.io/r/base/print.html).

- ...:

  Unused extra arguments for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).

- object:

  Model object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- n:

  Maximum number of paths shown and returned per direction by
  [`summary()`](https://rdrr.io/r/base/summary.html). The default is
  `10`.

- type:

  Anomaly directions included by
  [`summary()`](https://rdrr.io/r/base/summary.html), chosen from
  `"all"` (default), `"over"`, or `"under"`.

- order_by:

  Ranking rule used by
  [`summary()`](https://rdrr.io/r/base/summary.html) within each
  direction before taking the top `n` rows. Options are `"sig"`
  (default, tail probability for that direction), `"freq"` or
  `"frequency"` (descending `observed`), `"ratio"` (descending `ratio`
  for over-represented paths, ascending for under-represented paths),
  and `"path"` (alphabetical). When `type = "all"`, the combined
  returned rows are ranked together by the same rule, using
  `abs(log(ratio))` for `"ratio"`.

## Value

An object with the tested paths and the De Bruijn graph.
[`print()`](https://rdrr.io/r/base/print.html) reports the built orders,
total tested paths, and anomaly counts (per order when multiple orders
are built), returning its input invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) prints the settings,
anomaly counts, and top `n` paths per direction, and invisibly returns a
data frame with one row per path and columns `order` (the order the path
was tested at), `path`, `observed`, `expected`, `ratio`, `p_tail`
(`p_over` for over-represented paths, `p_under` for under-represented
paths), and `direction` (`"over"` or `"under"`). When no path of the
requested `type` is anomalous,
[`summary()`](https://rdrr.io/r/base/summary.html) returns a zero-row
data frame with the same columns except `order`.
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md)
extracts anomalous paths as pathway strings for
[`cograph::plot_simplicial()`](https://sonsoles.me/cograph/reference/plot_simplicial.html).

### Test tables and summaries

- `scores`: Data frame with one row per possible path in each order,
  including unobserved paths allowed by the observed transitions
  (`observed = 0`). Within each order, over-represented rows appear
  first (decreasing `ratio`), then under-represented rows (increasing
  `ratio`), then normal rows. Columns are `path` (`"A -> B -> C"`),
  `from` (conditioning context), `to` (next state), `observed`,
  `expected` (null-model count from the continuous propensity fit,
  matching `n(a,b,.) * n(.,b,c) / n(.,b,.)` at order `2`), `ratio`
  (`observed / expected`), `p_under` (lower-tail hypergeometric
  probability `P(X <= observed)` using rounded propensities, so its mean
  can differ from `expected` by up to about `0.5 / m`, where `m` is the
  number of observed paths of that order), `p_value` (alias for
  `p_under`), `p_over` (`P(X > observed) = 1 - p_under`, so
  `p_over <= alpha` matches a HYPA score of at least `1 - alpha`),
  `p_adjusted_under`, `p_adjusted_over`, `anomaly` (`"over"`, `"under"`,
  or `"normal"`), and `order`.

- `ho_edges`: Same table as `scores`, matching the naming convention of
  other higher-order builders.

- `over`: Rows of `scores` labelled over-represented.

- `under`: Rows of `scores` labelled under-represented.

### Graph slots and metadata

- `adjacency`: Weighted adjacency matrix of observed path counts for the
  lowest built order.

- `weights`: Same matrix as `adjacency`, stored under the network field
  name.

- `xi`: Fitted propensity matrix for the lowest built order.

- `edges`: Edge data frame for the lowest built order.

- `by_order`: Named list of per-order result objects for each built
  order.

- `order`: Integer vector of built orders in ascending order.

- `k`: Backward-compatible alias for `order`.

- `alpha`: Significance threshold used.

- `p_adjust`: Adjustment method used.

- `n_anomalous`: Total number of over- and under-represented paths
  across all orders.

- `n_over`: Total number of over-represented paths across all orders.

- `n_under`: Total number of under-represented paths across all orders.

- `n_edges`: Total number of possible paths tested across all orders.

- `nodes`: Node data frame (`id`, `label`, `name`) for the lowest built
  order, with `label`, `name`, and dimnames of `adjacency`, `weights`,
  and `xi` joined by `"\x01"`.

- `directed`: Always `TRUE`.

- `meta`: Metadata list for the lowest built order.

- `node_groups`: Always `NULL`.

## Details

Internal missing states split a trajectory into separate pieces, so no
path crosses a gap. Pieces shorter than two states are dropped. State
labels must not contain the control characters `"\x01"` or `"\x02"`,
which serve as internal separators; such labels raise an error.

Possible paths of order `k` connect each node with an observed outgoing
path to every node with an observed incoming path that continues it. A
continuation matches the last `k - 1` states of the first node to the
first `k - 1` states of the second through an observed first-order
transition. At order `1`, the possible paths are the observed
transitions.

### Estimation and convergence

The null model's propensity matrix is fitted on the possible paths by
continuous iterative proportional fitting. If the fit does not reach its
tolerance, a warning is issued. The original Python implementation
rounds propensities inside every sweep, so its expected counts can
differ from these values by a few thousandths.

### Edge cases

When an order has only one possible path, its upper-tail p-value is `0`.
That path is therefore labelled over-represented once
`observed >= min_count`, even if its count equals `expected`.

## References

LaRock, T., Nanumyan, V., Scholtes, I., Casiraghi, G., Eliassi-Rad, T.,
& Schweitzer, F. (2020). HYPA: Efficient Detection of Path Anomalies in
Time Series Data on Networks. *SDM 2020*, 460-468.

## See also

[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md),
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md),
[`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md),
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md)

## Examples

``` r
seqs <- list(c("A","B","C"), c("B","C","A"), c("A","C","B"), c("A","B","C"))
hyp <- build_hypa(seqs, order = 2)

# \donttest{
trajs <- list(c("A","B","C"), c("A","B","C"), c("A","B","C"),
              c("A","B","D"), c("C","B","D"), c("C","B","A"))
h <- build_hypa(trajs, order = 2)
print(h)
#> HYPA: Path Anomaly Detection
#>   Order(s):     2
#>   Edges:        6
#>   Anomalous:    0 (alpha=0.05, p_adjust=none)
#>     Over-repr:  0
#>     Under-repr: 0
# }
```
