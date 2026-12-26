# Build a node-level network with clusters as node groups

`as_htna()` builds a single node-level network from your data and
attaches a cluster label to each node. Researchers use it when they want
to keep every state and every transition, including transitions between
clusters, rather than collapsing the network to cluster-level summaries
as
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
does. You can pass data with a clustering, a
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
result that already holds cluster assignments, or a mixture fitted by
[`cluster_mmm()`](https://pak.dynasite.org/Nestimate/reference/cluster_mmm.md).
The returned network works with the package's inference and plotting
functions, including
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md),
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
and
[`cograph::plot_htna()`](https://sonsoles.me/cograph/reference/plot_htna.html).

## Usage

``` r
as_htna(x, clusters = NULL, method = "relative", ...)

# S3 method for class 'mcml'
as_htna(x, clusters = NULL, method = "relative", data = NULL, ...)

# S3 method for class 'net_mmm'
as_htna(x, clusters = NULL, method = "relative", ...)

# Default S3 method
as_htna(x, clusters = NULL, method = "relative", ...)
```

## Arguments

- x:

  Supplies the input to convert into a node-level network. It accepts
  data that
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  reads (a sequence data frame, an event log, or a transition matrix), a
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  result, or a mixture fitted by
  [`cluster_mmm()`](https://pak.dynasite.org/Nestimate/reference/cluster_mmm.md)
  on an HTNA network. A
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  result provides the cluster of each node and, when it keeps its
  source, the data as well. When `x` is a fitted mixture, the function
  materialises one HTNA network per sequence cluster using its preserved
  actor partition.

- clusters:

  Defines which cluster each node belongs to. By default (`NULL`), the
  function uses the clusters stored in a
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  result. For any other data, `clusters` is required. You can supply a
  named list of node-name vectors, a membership vector with one value
  per node, in the node order of the network (alphabetical for sequence
  data) or named by node, or a two-column data frame of node and cluster
  names; every node must be assigned, and a fitted mixture does not
  accept `clusters`.

- method:

  Sets the network estimator passed to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  The default is `"relative"`, which computes row-normalised
  transitions.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  such as `actor`, `action`, and `time` for an event log. Supplying a
  `group` argument is not supported because `as_htna()` expects a single
  network.

- data:

  Provides the original data when `x` is a
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  result. The default is `NULL`. The argument is optional when `x` was
  built from a wide sequence frame, a character sequence matrix, or an
  event log, because that source is kept on the object. It is required
  when `x` was built from a transition matrix, an edge list, a network,
  or a `tna` model. The data you pass must be of a kind that `x`
  accepts, such as the original sequences.

## Value

For data and
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
results, `as_htna()` returns a single HTNA network over all nodes.
Printing the object shows an overview,
[`summary()`](https://rdrr.io/r/base/summary.html) reports network
metrics, and
[`cograph::plot_htna()`](https://sonsoles.me/cograph/reference/plot_htna.html)
draws the grouped network. Cluster labels are stored as a factor in the
`groups` column of the node table and as character values in `group`
inside `node_groups`, with `actor_levels` recording their order on both
the object and `node_groups`. For backward compatibility, the node table
also includes a `cluster` column, and membership is stored in the
`"cluster_members"` attribute. For a fitted mixture, the function
returns a group containing one HTNA network per sequence cluster along
with the mixture diagnostics, provided the model carries an HTNA actor
partition.

## Details

### Why it rebuilds from data

A
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
result does not preserve a complete node-level network because its macro
sequences are recoded to cluster labels and its per-cluster data keep
only states within each cluster. As a result, transitions between states
in different clusters remain only in the original data. `as_htna()`
takes the cluster membership from the
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
result and rebuilds the transitions from the retained source or from
`data`.

## See also

`build_mcml`, `build_network`; plot with
[`cograph::plot_htna()`](https://sonsoles.me/cograph/reference/plot_htna.html).

## Examples

``` r
seqs <- data.frame(
  t1 = c("A", "C", "E", "B"), t2 = c("B", "D", "F", "A"),
  t3 = c("C", "A", "E", "D"), stringsAsFactors = FALSE
)
clusters <- list(C1 = c("A", "B"), C2 = c("C", "D"), C3 = c("E", "F"))
net <- as_htna(seqs, clusters)
net
#> Transition Network (relative probabilities) [directed]
#>   Weights: [0.500, 1.000]  |  mean: 0.750
#> 
#>   Strongest edges (8 of 8):
#>    from to weight
#>    C    D  1.0   
#>    D    A  1.0   
#>    E    F  1.0   
#>    F    E  1.0   
#>    A    B  0.5   
#>    A    D  0.5   
#>    B    A  0.5   
#>    B    C  0.5    
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
if (requireNamespace("cograph", quietly = TRUE)) cograph::plot_htna(net)
#> Using 'groups' column for node groups
```
