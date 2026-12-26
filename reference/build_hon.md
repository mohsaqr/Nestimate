# Build a higher-order network from sequences

`build_hon()` builds a higher-order network from sequences using the
BuildHON algorithm (Xu, Wickramarathne & Chawla, 2016) or its faster
variant BuildHON+ (Saebi et al., 2020). It solves the problem that a
first-order network averages away earlier history by keeping only one
node per state.

In a higher-order network, a node holds a state together with as much
earlier history as changes where the sequence goes next. For example,
`"B"` is a first-order node, and `"A -> B"` is state B reached from A
when that history shifts the next-state distribution enough or starts a
longer kept history such as `"A -> B -> C"`. Edge weights give the
probability of moving from a source node to a target node.

Whether a history extends follows a divergence rule rather than a
hypothesis test. The Kullback-Leibler divergence between the longer and
shorter history distributions must exceed a threshold that rises with
order and falls with observation count. Raising `min_freq` sets aside
noisy histories that rest on few observations.

To test whether sequences need memory beyond first order, use
[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md).
Use
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
to select an order by likelihood, and use
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md)
to list the higher-order paths found here.

## Usage

``` r
build_hon(
  data,
  max_order = 5L,
  min_freq = 1L,
  collapse_repeats = FALSE,
  method = "hon+"
)

# S3 method for class 'net_hon'
print(x, ...)

# S3 method for class 'net_hon'
summary(object, ...)
```

## Arguments

- data:

  The sequences to analyze, read as character values. A wide data frame
  or character matrix uses one row per sequence and one column per
  position, and multi-column data frames must use numbered position
  columns (`T1`, `T2`, ...) or be a sequence table from a verb such as
  [`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md).
  For any other data frame, declare its positions with
  `build_network(state_cols = )` and pass the network. A plain list
  supplies one state vector per sequence, and a network or `tna` model
  built from sequences contributes its stored sequences, with the
  numeric state codes of a `tna` model converted to their labels.
  Missing values split a sequence into separate runs, and sequences
  shorter than two states are dropped. At least one sequence of two
  states must remain. One-hot networks, association networks, grouped
  networks, and a matrix or data frame of only 0 and 1 are not accepted.
  A state label must not contain `" -> "`, the separator of the node
  names.

- max_order:

  The highest history order a node may reach, that is, how many states
  of history it carries, the current state included. The default is `5`,
  and values must be at least `1` with fractional values truncated to an
  integer. Lower orders appear when the data cannot support longer
  histories, and printing shows the observed maximum beside the
  requested one.

- min_freq:

  The minimum transition count kept during estimation. The default is
  `1`, and values must be at least `1` with fractional values truncated
  to an integer. Counts below `min_freq` are set to zero, including
  inside the totals that set the divergence threshold.

- collapse_repeats:

  Controls whether consecutive identical states are merged into one
  state after splitting at missing values. The default is `FALSE`.
  Leaving it `FALSE` preserves repeated-state transitions in the counts.

- method:

  Selects the extraction algorithm, with `"hon+"` as the default.
  `"hon+"` is BuildHON+, which counts a longer history only when it is
  needed. It skips an extension when even the largest divergence the
  history could reach would not pass the threshold. `"hon"` is the
  original BuildHON, which first counts the transitions from every
  history of up to `max_order` states. Both stop at `max_order`.

- x:

  The fitted network object passed to the print method.

- ...:

  Additional arguments accepted for method compatibility. They are
  ignored by both the print and summary methods.

- object:

  The fitted network object passed to the summary method.

## Value

The function returns a higher-order network object. Printing it reports
node counts (including first-order states), edge counts, observed and
requested maximum order, `min_freq`, and trajectory count, returning the
object invisibly. Calling
[`summary()`](https://rdrr.io/r/base/summary.html) prints those items
plus the first-order states and node counts by order, and returns the
edge table.

Related functions work with the returned object:
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
returns node-name edge weights (pairs with zero weight are left out, and
self-loops are included only when `include_self = TRUE`),
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md)
extracts higher-order paths,
[`build_honem()`](https://pak.dynasite.org/Nestimate/reference/build_honem.md)
builds a node embedding, `build_simplicial(type = "pathway")` builds a
simplicial complex, and
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws it.

- `weights`: Weighted adjacency matrix with rows as sources and columns
  as targets in arrow notation.

- `matrix`: Compatibility copy of the weighted adjacency matrix with
  arrow-notation row and column names.

- `ho_edges`: Higher-order edge table, one row per edge, with these
  columns:

  - `path`: The full state sequence, such as `"A -> B -> C"`.

  - `from`: The source node, that is, its history.

  - `to`: The next state.

  - `count`: How often the transition was observed.

  - `probability`: The transition probability.

  - `from_order`, `to_order`: The orders of the source and target nodes.

- `edges`: Edge table with one row per non-zero cell of `weights`, using
  integer `from` and `to` node indices and numeric `weight`.

- `nodes`: Data frame with one row per node and columns `id`, `label`,
  and `name`, where `label` and `name` hold the node names in arrow
  notation.

- `n_nodes`: Number of nodes in the network.

- `n_edges`: Number of rows in `ho_edges`.

- `first_order_states`: Sorted distinct states remaining after splitting
  at missing values, collapsing repeats, and dropping short sequences.

- `max_order_requested`: Requested `max_order` value.

- `max_order_observed`: Highest order reached in the fitted network.

- `min_freq`: `min_freq` value used during estimation.

- `n_trajectories`: Number of sequences analyzed after splitting and
  dropping short sequences.

- `directed`: Logical flag that is always `TRUE`.

- `meta`: Metadata list containing `source`, `layout`, and
  `tna$method = "hon"`.

- `node_groups`: Always `NULL`.

## Details

Start with a small example to see node naming. Suppose a sequence moves
from `A` to `B` and then to `C`. The first-order node for the current
state is `"B"`, the second-order node for arriving at `B` from `A` is
`"A -> B"`, and the third-order node is `"A -> B -> C"`.

### Algorithm

1.  Count transitions from histories up to `max_order` states, which
    correspond to subsequences up to `max_order + 1` states. BuildHON+
    counts the longer histories only when they are needed.

2.  Convert counts into next-state distributions after setting counts
    below `min_freq` to zero.

3.  For each first-order source, extend histories one state at a time
    and keep a longer history when its base-2 Kullback-Leibler
    divergence from the currently kept history exceeds
    `order / log2(1 + n)`. Here `order` is the new order, and `n` is the
    number of transitions counted from the longer history after counts
    below `min_freq` are set to zero.

4.  Build the network from the kept histories and rewire edges so
    higher-order nodes connect to each other.

This implementation follows the reference Python code of the two papers
(pyHON and pyHON+).

## References

Xu, J., Wickramarathne, T. L., & Chawla, N. V. (2016). Representing
higher-order dependencies in networks. *Science Advances*, 2(5),
e1600028.

Saebi, M., Xu, J., Kaplan, L. M., Ribeiro, B., & Chawla, N. V. (2020).
Efficient modeling of higher-order dependencies in networks: from
algorithm to application for anomaly detection. *EPJ Data Science*,
9(1), 15.

## See also

[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md),
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md),
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md),
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md),
[`build_honem()`](https://pak.dynasite.org/Nestimate/reference/build_honem.md),
[`build_simplicial()`](https://pak.dynasite.org/Nestimate/reference/build_simplicial.md).

## Examples

``` r
seqs <- list(c("A","B","C","D"), c("A","B","C","A"), c("B","C","D","A"))
hon <- build_hon(seqs, max_order = 2)

# \donttest{
# From list of trajectories
trajs <- list(
  c("A", "B", "C", "D", "A"),
  c("A", "B", "D", "C", "A"),
  c("A", "B", "C", "D", "A")
)
hon <- build_hon(trajs, max_order = 3, min_freq = 1)
print(hon)
#> Higher-Order Network (HON)
#>   Nodes:        4 (4 first-order states)
#>   Edges:        7
#>   Max order:    1 (requested 3)
#>   Min freq:     1
#>   Trajectories: 3
summary(hon)
#> Higher-Order Network (HON) Summary
#>   Nodes: 4 | Edges: 7 | Trajectories: 3
#>   First-order states: A, B, C, D
#>   Max order observed: 1 (requested: 3)
#>   Min frequency: 1
#>   Node order distribution:
#>     Order 1: 4 nodes
#>   from to    weight
#> 1    3  1 0.3333333
#> 2    4  1 0.6666667
#> 3    1  2 1.0000000
#> 4    2  3 0.6666667
#> 5    4  3 0.3333333
#> 6    2  4 0.3333333
#> 7    3  4 0.6666667

# From data.frame (rows = trajectories)
df <- data.frame(T1 = c("A", "A"), T2 = c("B", "B"),
                 T3 = c("C", "D"), T4 = c("D", "C"))
hon <- build_hon(df, max_order = 2)
# }
```
