# Convert MCML layers to a group of networks

`as_tna()` converts an MCML model into a group of networks for
downstream analysis. It creates one network for the cluster-level macro
layer, followed by one network for each within-cluster layer. The
function keeps the stored weights as they are without re-normalising
them, so the result preserves the aggregation and type chosen when the
model was built. Despite its name, it returns Nestimate network objects
rather than TNA models, and it returns a TNA model unchanged.

## Usage

``` r
as_tna(x, ...)

# S3 method for class 'mcml'
as_tna(x, expand = NULL, ...)

# Default S3 method
as_tna(x, ...)
```

## Arguments

- x:

  An MCML model created by
  [`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md)
  or
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md).
  The default method also accepts a TNA model and returns it as is. Any
  other input is rejected.

- ...:

  Unused extra arguments passed to methods.

- expand:

  Clusters whose member states replace the collapsed cluster node in the
  macro network, matching
  [`macro_network()`](https://pak.dynasite.org/Nestimate/reference/macro_network.md).
  The default is `NULL`, which leaves the macro network fully collapsed
  and does not change the within-cluster networks. Providing `expand`
  requires an MCML model built from a wide sequence frame, a sequence
  matrix, or an event log.

## Value

A named list of layer networks whose first element, `macro`, is the
`k x k` cluster-level network, followed by one network per cluster. With
`expand`, `macro` is the mixed-resolution network from
[`macro_network()`](https://pak.dynasite.org/Nestimate/reference/macro_network.md)
instead of the fully collapsed one. Each element holds the layer's
weights, initial probabilities, node and edge tables, and underlying
data.

The returned layers record `"relative"` for row-normalised weights and
`"frequency"` for counts or
[`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md)
aggregates. Undirected fits also record `params$symmetrize = TRUE`,
weighted edge-list fits keep edge weights for recounting during
resampling, and non-sum aggregations record `params$aggregation` for
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
with `"density"` recorded only on the macro layer.

## Details

### Workflow

Use `as_tna()` after fitting an MCML model so the layers can be passed
to group-network functions. The layers keep their stored weights and,
when built from sequences, the sequences needed by resampling functions
such as
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).
The layers of a
[`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md)
result carry no sequences.
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws a layer.

    # Full MCML workflow
    net <- build_network(data, method = "relative")
    cs   <- cluster_summary(net, clusters = group_assignments)
    nets <- as_tna(cs)

    # Every layer is an ordinary network object
    print(nets)      # one line per layer
    summary(nets)    # network metrics per layer

### Sink nodes

Every cluster is returned regardless of its row sums. A node with no
outgoing weight is a terminal sink state, and its row stays all zero for
both `"relative"` and `"frequency"` weights. Because stored weights are
never re-normalised, sink rows need no special adjustment.

## See also

- [`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md)
  and
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  to create the input object.

- [`macro_network()`](https://pak.dynasite.org/Nestimate/reference/macro_network.md)
  for a macro layer with one cluster expanded.

- [`as_networks()`](https://pak.dynasite.org/Nestimate/reference/as_networks.md)
  for the psychometric-network counterpart.

## Examples

``` r
set.seed(1)
mat <- matrix(runif(36), 6, 6)
rownames(mat) <- colnames(mat) <- LETTERS[1:6]
clusters <- list(G1 = c("A", "B"), G2 = c("C", "D"), G3 = c("E", "F"))
cs <- cluster_summary(mat, clusters)
nets <- as_tna(cs)
nets
#> Group Networks (4 groups)
#> 
#>   Group  Nodes  Edges  Weights
#>   macro  3      9      [1.076, 2.706]
#>   G1     2      4      [0.266, 0.945]
#>   G2     2      4      [0.212, 0.935]
#>   G3     2      4      [0.340, 0.870]
summary(nets)
#> Network metrics by group:
#>                       metric  macro     G1      G2     G3
#>                   Node Count      3      2       2      2
#>                   Edge Count      9      4       4      4
#>              Network Density      1      1       1      1
#>                Mean Distance  1.863 0.6584  0.7162 0.5839
#>            Mean Out-Strength  6.181  1.122   1.207  1.353
#>              SD Out-Strength 0.5072 0.1253  0.7034 0.4867
#>             Mean In-Strength  6.181  1.122   1.207  1.353
#>               SD In-Strength 0.8432 0.6844 0.08534 0.2021
#>              Mean Out-Degree      3      2       2      2
#>                SD Out-Degree      0      0       0      0
#>  Centralization (Out-Degree)      0      0       0      0
#>   Centralization (In-Degree)      0      0       0      0
#>                  Reciprocity      1      1       1      1
```
