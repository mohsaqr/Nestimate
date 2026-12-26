# Aggregate a network's weights to clusters of nodes

`cluster_summary()` aggregates a node-level weight matrix to clusters of
nodes. It returns an object with two levels: a macro network and one
within-cluster network per cluster. Entry `(i, j)` of the macro network
combines every edge from a node of cluster `i` to a node of cluster `j`,
and the diagonal combines the edges inside a cluster. Each
within-cluster network is the submatrix of its cluster's nodes.

Use `cluster_summary()` when you start from a weight matrix, a network
object from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
or a bare network object, or a `tna` model. It also accepts an existing
result of `cluster_summary()` or
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
and returns it unchanged. This is the matrix route of Multi-Cluster
Multi-Level analysis, and
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
calls it for matrix input.

The macro weights are arithmetic aggregates of existing weights,
controlled by `method`. They are not row-normalised and are not
transition probabilities over clusters. Transitions between clusters can
be counted only from sequences, which
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
does (its default `type = "tna"` gives transition probabilities between
clusters).
[`as_tna()`](https://pak.dynasite.org/Nestimate/reference/as_tna.md)
keeps the macro weights as they are and does not normalise them.

## Usage

``` r
cluster_summary(
  x,
  clusters = NULL,
  method = c("sum", "mean", "median", "max", "min", "density", "geomean"),
  directed = TRUE,
  compute_within = TRUE
)
```

## Arguments

- x:

  The node-level network. It can be a numeric square matrix with finite
  weights (such as transition counts, co-occurrence frequencies, or
  probabilities) whose identical row and column names label the nodes in
  the same order. It can also be a network object from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  a bare network object, or a `tna` model, in which case its weight
  matrix is used. A matrix without names labels its nodes `"1"`, `"2"`,
  and so on, and an existing result of `cluster_summary()` or
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  is returned unchanged.

- clusters:

  The cluster assignment for each node, which is required: the default
  `NULL` raises an error
  ([`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  reads clusters from a network's node table instead). Every node must
  belong to exactly one cluster, and an unknown node, a duplicate, an
  omission, or an empty cluster raises an error. Accepted forms are:

  - Membership vector: One value per node in matrix-row order, or a
    named vector matched by name; numeric values sort clusters, while
    character values follow first appearance.

  - Data frame: Node names in the first column and cluster names in the
    second, producing clusters in alphabetical order.

  - Named list: Cluster names mapped to their node vectors, keeping the
    list's order.

- method:

  Controls how edges between or within two clusters are combined into
  one weight, after leaving out zero edges. The default is `"sum"`.

  - `"sum"`: Keeps the total weight and total flow, which fits counts
    such as transition frequencies.

  - `"mean"`: Computes the mean weight so a five-node cluster does not
    get five times the weight of a one-node cluster, which fits
    probability matrices.

  - `"median"`: Computes the median weight to reduce the effect of
    extreme weights.

  - `"max"`: Takes the strongest connection.

  - `"min"`: Takes the weakest connection.

  - `"density"`: Divides the total weight by `n_i * n_j` possible edges,
    matching `"mean"` with no zero edges and falling below it otherwise.

  - `"geomean"`: Computes the geometric mean of positive weights for
    multiplicative processes.

- directed:

  Controls whether `A -> B` and `B -> A` are treated as separate edges.
  The default is `TRUE`. Setting `FALSE` replaces the matrix by the mean
  of itself and its transpose before aggregating, making each layer
  symmetric so each undirected edge counts once: a cluster's macro
  self-loop aggregates the upper triangle of its block with the
  diagonal, and `"density"` divides it by `n_i * (n_i + 1) / 2`.

- compute_within:

  Controls whether to build the `n_i x n_i` within-cluster networks. The
  default is `TRUE`. Setting `FALSE` skips those matrices when only the
  macro network is needed, and summary tables then report their totals
  as `NA`.

## Value

The function returns an object with the macro network and the
within-cluster networks. Printing it shows the aggregation method, node
and cluster counts, the clusters with their nodes, and the macro
weights. Calling [`summary()`](https://rdrr.io/r/base/summary.html)
returns a data frame with one row per cluster containing its size, total
absolute within-cluster weight, and between-cluster weight sent and
received (with `directed = FALSE`, the received weight is `NA`;
described under
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)).
[`as_tna()`](https://pak.dynasite.org/Nestimate/reference/as_tna.md)
converts the layers into a network group, and
[`simplicial_features()`](https://pak.dynasite.org/Nestimate/reference/simplicial_features.md)
summarises each within-cluster network's topology. Expanding a chosen
cluster back into its states with
[`macro_network()`](https://pak.dynasite.org/Nestimate/reference/macro_network.md)
requires an object built from sequences by
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md);
on this result it raises an error.

The object contains these fields:

- `macro`: The cluster-level layer containing `weights` (the `k x k`
  unnormalised matrix including the diagonal), `inits` (column sums
  normalised to sum to `1`, or equal shares when their total is not
  positive), `labels` (cluster names), and `data` (`NULL` on this
  route).

- `clusters`: A named list with one layer per cluster, holding its
  `n_i x n_i` submatrix including self-loops and its normalised column
  sums as `inits` (`1` for a single-node cluster), or `NULL` when
  `compute_within = FALSE`.

- `cluster_members`: A named list mapping each cluster name to its node
  labels.

- `edges`: `NULL`, because a matrix carries no node-level transitions;
  sequence and edge-list routes in
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  populate it.

- `meta`: A list containing `type` (always `"aggregate"` here),
  `method`, `directed`, `n_nodes`, `n_clusters`, `cluster_sizes` (a
  named integer vector), and `source` (`"matrix"`).

## Details

### Workflow

A typical Multi-Cluster Multi-Level analysis follows four steps:

    # 1. Create the node-level network
    net <- build_network(data, method = "relative")

    # 2. Aggregate its edges to cluster level (arithmetic aggregation)
    cs <- cluster_summary(net, clusters = group_assignments, method = "sum")

    # 3. Read the result
    print(cs)      # macro weights
    summary(cs)    # one row per cluster

    # 4. Promote the layers to netobjects for downstream verbs
    nets <- as_tna(cs)

### The macro matrix

The macro matrix places clusters on both rows and columns. An
off-diagonal entry `(i, j)` aggregates weights from cluster `i` to
cluster `j`, and a diagonal entry `(i, i)` aggregates weights inside
cluster `i`.

Rows are not normalised, so each entry is the aggregate `method`
produces. Row-normalising an arithmetic aggregate (the old
`type = "tna"`) previously produced rows summing to `1` that did not
form a probability distribution, so `type` was removed from the matrix
route. Sequence and edge-list routes in
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
keep `type` because their aggregates are counts.

### Choosing method

- Edge counts: `"sum"` keeps the total flow between clusters.

- Transition matrix: `"mean"` avoids cluster-size bias.

- Correlation matrix: `"mean"` averages correlations.

- Dense weighted: `"median"` reduces sensitivity to single weights, and
  `"max"` keeps the strongest connection.

## See also

`build_mcml` to build the same kind of model from raw transitions
instead of a weight matrix, `as_tna` to promote the layers to networks,
`macro_network` for the cluster-level network with one cluster expanded
back into its member states

## Examples

``` r
# -----------------------------------------------------
# Basic usage with matrix and cluster vector
# -----------------------------------------------------
set.seed(1)
mat <- matrix(runif(100), 10, 10)
rownames(mat) <- colnames(mat) <- LETTERS[1:10]

cs <- cluster_summary(mat, c(1, 1, 1, 2, 2, 2, 3, 3, 3, 3))
cs            # cluster-level (macro) weights
#> MCML Network
#> ============
#> Type: aggregate  | Method: sum 
#> Nodes: 10  | Clusters: 3 
#> 
#> Clusters:
#>   1 (3): A, B, C
#>   2 (3): D, E, F
#>   3 (4): G, H, I, J
#> 
#> Macro (cluster-level) weights:
#>        1      2      3
#> 1 4.0786 5.6031 5.6788
#> 2 4.4388 3.9691 6.6812
#> 3 6.7692 5.8665 8.6995
summary(cs)   # one row per cluster
#>   cluster size within_total between_out between_in
#> 1       1    3     4.078562    11.28182   11.20801
#> 2       2    3     3.969112    11.12004   11.46957
#> 3       3    4     8.699460    12.63571   12.35999

# -----------------------------------------------------
# Named list clusters (more readable)
# -----------------------------------------------------
clusters <- list(
  Alpha = c("A", "B", "C"),
  Beta = c("D", "E", "F"),
  Gamma = c("G", "H", "I", "J")
)
cluster_summary(mat, clusters)
#> MCML Network
#> ============
#> Type: aggregate  | Method: sum 
#> Nodes: 10  | Clusters: 3 
#> 
#> Clusters:
#>   Alpha (3): A, B, C
#>   Beta (3): D, E, F
#>   Gamma (4): G, H, I, J
#> 
#> Macro (cluster-level) weights:
#>        Alpha   Beta  Gamma
#> Alpha 4.0786 5.6031 5.6788
#> Beta  4.4388 3.9691 6.6812
#> Gamma 6.7692 5.8665 8.6995

# -----------------------------------------------------
# A netobject as input: its weight matrix is aggregated
# -----------------------------------------------------
seqs <- data.frame(
  T1 = c("A", "C", "B", "D"), T2 = c("B", "D", "A", "C"),
  T3 = c("C", "A", "D", "B")
)
net <- build_network(seqs, method = "relative")
cluster_summary(net, list(G1 = c("A", "B"), G2 = c("C", "D")))
#> MCML Network
#> ============
#> Type: aggregate  | Method: sum 
#> Nodes: 4  | Clusters: 2 
#> 
#> Clusters:
#>   G1 (2): A, B
#>   G2 (2): C, D
#> 
#> Macro (cluster-level) weights:
#>    G1 G2
#> G1  1  1
#> G2  1  1

# -----------------------------------------------------
# Different aggregation methods
# -----------------------------------------------------
summary(cluster_summary(mat, clusters, method = "sum"))   # total flow
#>   cluster size within_total between_out between_in
#> 1   Alpha    3     4.078562    11.28182   11.20801
#> 2    Beta    3     3.969112    11.12004   11.46957
#> 3   Gamma    4     8.699460    12.63571   12.35999
summary(cluster_summary(mat, clusters, method = "mean"))  # average
#>   cluster size within_total between_out between_in
#> 1   Alpha    3     4.078562    1.095792   1.057301
#> 2    Beta    3     3.969112    1.049971   1.111438
#> 3   Gamma    4     8.699460    1.052976   1.029999
summary(cluster_summary(mat, clusters, method = "max"))   # strongest
#>   cluster size within_total between_out between_in
#> 1   Alpha    3     4.078562    1.774085   1.900114
#> 2    Beta    3     3.969112    1.800406   1.655449
#> 3   Gamma    4     8.699460    1.786146   1.805074

# -----------------------------------------------------
# Skip within-cluster computation for speed
# -----------------------------------------------------
cluster_summary(mat, clusters, compute_within = FALSE)
#> MCML Network
#> ============
#> Type: aggregate  | Method: sum 
#> Nodes: 10  | Clusters: 3 
#> 
#> Clusters:
#>   Alpha (3): A, B, C
#>   Beta (3): D, E, F
#>   Gamma (4): G, H, I, J
#> 
#> Macro (cluster-level) weights:
#>        Alpha   Beta  Gamma
#> Alpha 4.0786 5.6031 5.6788
#> Beta  4.4388 3.9691 6.6812
#> Gamma 6.7692 5.8665 8.6995

# -----------------------------------------------------
# Promote the layers to netobjects
# (as_tna() stores the aggregated weights as they are)
# -----------------------------------------------------
as_tna(cluster_summary(mat, clusters, method = "sum"))
#> Group Networks (4 groups)
#> 
#>   Group  Nodes  Edges  Weights
#>   macro  3      9      [3.969, 8.699]
#>   Alpha  3      9      [0.177, 0.935]
#>   Beta   3      9      [0.071, 0.827]
#>   Gamma  4      16     [0.084, 0.961]
```
