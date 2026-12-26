# Build an MCML model of a psychometric network

`build_mcml_pc()` collapses a psychometric network whose nodes are
assigned to clusters into a cluster-level macro network and one
within-cluster network per cluster. It is the counterpart of
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
for undirected association networks. The function reads a network object
estimated with `cor`, `pcor`, or `glasso`, or a numeric data frame of
observations from which it estimates the node-level network first. This
function is experimental, so the API and aggregation formulas may change
between releases.

Partial correlations do not aggregate by arithmetic. A submatrix of a
partial-correlation matrix is not the partial-correlation network of
that subsystem because the conditioning set changes, and averaging
entries across blocks is descriptive only. The aggregations therefore
differ in status:

- Score paths, re-estimated (`"scaled"`, `"composite"`, `"mean"`,
  `"median"`, `"loadings"`): Each observation receives one score per
  cluster from the member items, and the estimator in `method` is
  re-fitted on these scores. The macro network is then a correlation,
  partial-correlation, or EBICglasso network among clusters. These paths
  require raw data.

- `"average"` (descriptive): The macro edge between clusters A and B is
  the mean of the signed node-level weights between members of A and
  members of B. The macro diagonal is the mean within-block off-diagonal
  weight. It needs only the weight matrix, so it works on a network
  object without data. Signed averaging can cancel opposite-sign edges,
  so read it as a net average association rather than a connection
  strength.

- `"escoufier"` (descriptive, multivariate): The macro edge is
  Escoufier's RV coefficient between the member blocks, a matrix
  correlation in `[0, 1]` computed from the block covariance structure.
  No scores are formed and nothing is re-estimated, so nothing is lost
  to averaging. Signs are not represented, and raw data are required.

- `"cancor"` (descriptive, multivariate): The macro edge is the first
  canonical correlation between the member blocks. It gives the
  strongest linear relationship any weighting of A's items can have with
  any weighting of B's items, acting as an upper bound on what score
  paths can recover. It requires raw data.

Every aggregation inherits the cluster assignment. Before reading the
macro network, inspect the item table with
[`item_loadings()`](https://pak.dynasite.org/Nestimate/reference/item_loadings.md).
An item more strongly connected to another cluster than to its own is
flagged as a misfit and named in a warning. Fix the cluster assignment
rather than ignore the flag, because every aggregation then carries a
doubtful membership. Check how far composite weights move under case
resampling with
[`loading_stability()`](https://pak.dynasite.org/Nestimate/reference/loading_stability.md).
The macro network of a score path carries its scores as data, so
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
(edge-weight intervals) and, with at least three clusters,
[`vertex_bootstrap()`](https://pak.dynasite.org/Nestimate/reference/vertex_bootstrap.md)
(network-level intervals) work on it directly, as in
`bootstrap_network(macro_network(fit))`.
[`vertex_compare()`](https://pak.dynasite.org/Nestimate/reference/vertex_compare.md),
also with at least three clusters, compares the macro networks of two
fits, and
[`macro_network()`](https://pak.dynasite.org/Nestimate/reference/macro_network.md)
extracts the macro network.

## Usage

``` r
build_mcml_pc(
  x,
  clusters,
  aggregation = c("scaled", "composite", "mean", "median", "loadings", "average",
    "escoufier", "cancor"),
  method = c("pcor", "glasso", "cor"),
  within = c("reestimate", "subnetwork"),
  weighting = c("equal", "strength", "eigen", "closeness", "betweenness",
    "expected_influence", "specificity", "pca", "factor", "item_total"),
  cor_method = c("pearson", "spearman", "polychoric"),
  signed = TRUE,
  id_col = NULL,
  fa_method = c("ml", "paf", "minres", "cfa"),
  ...
)

# S3 method for class 'mcml_pc'
print(x, digits = 3, ...)

# S3 method for class 'mcml_pc'
summary(object, ...)

# S3 method for class 'mcml_pc'
plot(x, digits = 2, ...)
```

## Arguments

- x:

  The network or data for `build_mcml_pc()`, or a fitted model for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). For
  `build_mcml_pc()`, pass an undirected association network object
  (`cor`, `pcor`, `glasso`, or their aliases) to reuse its weights,
  stored data, and method, or pass a numeric data frame (one row per
  observation, one column per item) to estimate the node-level network
  with `method` and `cor_method`. Directed networks (use
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  for transition networks) and non-numeric data frames are rejected, as
  are other inputs such as matrices.

- clusters:

  Cluster membership for all nodes, in one of three forms: a named list
  of node-label vectors (list names become cluster labels), a data frame
  whose first column holds node names and second column holds cluster
  labels (read by position, ignoring column names), or a named vector of
  cluster labels. Every node must appear in exactly one cluster, every
  member must be a node, and at least two clusters are required.

- aggregation:

  How clusters are collapsed into the macro network, defaulting to
  `"scaled"`. Score paths re-estimate the network on one score per
  cluster and observation: `"scaled"` takes the weighted mean of
  standardised member items; `"composite"` is an alias for `"scaled"`;
  `"mean"` takes the weighted mean of raw items; `"median"` takes the
  row-wise median of raw, sign-corrected items (using only the signs
  from a sign-carrying weighting); `"loadings"` uses `"scaled"` with
  within-cluster strength weights unless `weighting` is supplied.
  Descriptive paths relate blocks without forming scores: `"average"`
  uses the mean item-pair edge, `"escoufier"` uses Escoufier's RV
  coefficient, and `"cancor"` uses the first canonical correlation.
  Every path except `"average"` requires raw data.

- method:

  The network estimator for the node-level network of a data frame, the
  macro network of score paths, and re-estimated within-cluster
  networks. The default is `"pcor"`, with `"glasso"` and `"cor"` also
  supported. When `x` is a `"cor"`, `"pcor"`, or `"glasso"` network
  object and `method` is omitted, the network's own method is used;
  other undirected network objects default to `"pcor"`.

- within:

  How within-cluster networks are formed, defaulting to `"reestimate"`
  to re-fit the estimator on each cluster's items. `"subnetwork"` slices
  the node-level weight matrix instead, and inputs without raw data
  always use `"subnetwork"`.

- weighting:

  How items are weighted inside cluster scores on score paths,
  defaulting to `"equal"` (or `"strength"` under
  `aggregation = "loadings"`). Descriptive aggregations ignore it and
  keep `"strength"` weights in the item table; on `"median"`, only the
  signs of a sign-carrying scheme are used. Within each cluster, weights
  are normalised to absolute values summing to `1`.

  ### Built-in weighting schemes

  - `"equal"`: Assigns `1 / m` per item, matching unweighted scale
    scoring.

  - `"strength"`: Uses each item's mean absolute connection to other
    members of its cluster in the node-level network. This is
    Nestimate's own weighting, related in spirit to network loadings
    (Christensen & Golino 2021) but not a reimplementation of any
    EGA-family estimator. It is what `aggregation = "loadings"` selects,
    giving equal weights with a warning when all within-cluster
    connections are zero.

  - `"eigen"`: Uses the leading eigenvector of the cluster's block in
    the node-level network, emphasising items linked to other
    well-connected items.

  - `"pca"`: Uses the first principal component of the member items'
    correlation matrix, giving equal weights with a warning if
    non-finite entries appear.

  - `"factor"`: Uses standardised loadings from a one-factor model per
    cluster using `fa_method` and `cor_method`, falling back to `"pca"`
    with a warning if a cluster has fewer than three items or factor
    fitting fails.

  - `"closeness"`, `"betweenness"`: Use closeness or betweenness
    centrality on absolute weights within the cluster's block, falling
    back to equal weights with a warning when all values are zero, which
    can happen for betweenness in a densely connected cluster.

  - `"expected_influence"`: Uses each item's mean signed connection to
    other members of its cluster (Robinaugh et al. 2016), where negative
    values mark reverse-keyed items.

  - `"specificity"`: Uses own-cluster strength minus the strongest
    cross-cluster strength, floored at `0`, falling back to equal
    weights with a warning when no item has a positive margin.

  - `"item_total"`: Uses the corrected item-total correlation with the
    mean of the other standardised, sign-corrected members.

  `weighting` also accepts a named numeric vector (one entry per item;
  its signs apply after orientation when `signed = TRUE`) or a function
  `function(W_block, data_block, nodes)` returning one finite weight per
  item, evaluated per cluster. A vector missing an item, or a function
  returning anything else, stops with an error. Network-based and
  data-based schemes can diverge when the network view differs from the
  latent-variable view. Schemes that cannot be negative (`"equal"`,
  `"strength"`, `"closeness"`, `"betweenness"`, `"specificity"`) keep
  eigenvector-based signs, whereas sign-carrying schemes set signs from
  their own values after orienting them so their sum is non-negative.
  Marking the reverse-keyed items of a cluster negative therefore works
  only when they do not outweigh the rest in total.

- cor_method:

  Correlation method when estimating from raw data, defaulting to
  `"pearson"`, with `"spearman"` and `"polychoric"` (requiring
  `lavaan`). For a network object, it defaults to the correlation used
  to estimate the network when re-estimating correlations
  (`within = "reestimate"` or `weighting = "factor"`). If a network
  object uses an unsupported correlation for re-estimation (such as
  `"kendall"`), pass `cor_method` explicitly or use
  `within = "subnetwork"` with any `weighting` but `"factor"`.

- signed:

  Logical controlling whether reverse-keyed items are flipped in cluster
  scores, defaulting to `TRUE`.

- id_col:

  Character vector of identifier columns to drop from a data frame
  before analysis, defaulting to `NULL`. Use it for identifier columns
  such as those added by
  `convert_sequence_format(..., format = "frequency")`, including `.rid`
  on wide tables. A `rid` column is already excluded from node-level
  network estimation except when `cor_method = "polychoric"`, where it
  must be listed. A column that is not in the data stops with an error,
  and network objects ignore this argument.

- fa_method:

  Extraction method for `weighting = "factor"`, ignored otherwise.
  Options are `"ml"` (default,
  [`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) on the
  correlation matrix), `"paf"` (iterated principal axis factoring from
  squared multiple correlations), `"minres"` (minimum residual
  unweighted least squares), and `"cfa"` (one-factor
  [`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html) with
  ordered items when `cor_method = "polychoric"`). On well-behaved
  unidimensional clusters the four agree closely. Divergence across the
  four methods signals clusters prone to Heywood cases or
  multidimensionality.

- ...:

  Named arguments forwarded to the `fa_method` backend when
  `weighting = "factor"`
  ([`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html) arguments
  for `"cfa"`,
  [`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) arguments
  for `"ml"`, and `max_iter` or `tol` for `"paf"`; `"minres"` accepts
  none). Backend-managed arguments (`model` and `data` for `"cfa"`;
  `covmat`, `n.obs`, `factors`, `x`, and `data` for `"ml"`; `R` for
  `"paf"` and `"minres"`) are dropped with a warning, because the model
  is always the one-factor model per cluster. `"paf"` and `"minres"`
  also drop any other name they do not read with a warning; `"cfa"`
  fails on an unknown name, and the cluster falls back to `"pca"` with a
  warning. An extraction by `"paf"` or `"minres"` that stops before
  converging keeps its last loadings, with a warning. Any argument given
  without `weighting = "factor"`, an unnamed one, and `estimator` with
  an `fa_method` other than `"cfa"` stop with an error. Ignored by
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- digits:

  Number of decimal places for
  [`print()`](https://rdrr.io/r/base/print.html) (default `3`) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (default
  `2`).

- object:

  A fitted model for [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

The fitted model. [`print()`](https://rdrr.io/r/base/print.html)
displays the aggregation, estimator, cluster sizes, the misfit count
and, on score paths, the flipped-item count when positive, and macro
weights, returning `x` invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with columns `from`, `to`, and `weight` for the upper triangle of the
macro network. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns a `ggplot` heatmap of the macro weights in a diverging palette
with tile labels.
[`item_loadings()`](https://pak.dynasite.org/Nestimate/reference/item_loadings.md),
[`composites()`](https://pak.dynasite.org/Nestimate/reference/composites.md),
[`macro_network()`](https://pak.dynasite.org/Nestimate/reference/macro_network.md),
[`as_networks()`](https://pak.dynasite.org/Nestimate/reference/as_networks.md),
[`loading_stability()`](https://pak.dynasite.org/Nestimate/reference/loading_stability.md),
and
[`cograph::plot_mcml()`](https://sonsoles.me/cograph/reference/plot_mcml.html)
inspect or visualise the result.

- `macro`: Cluster-level undirected network object of size `k x k`.

- `clusters`: Named list of within-cluster network objects (`NULL` for
  singleton clusters).

- `cluster_members`: Named list of node labels per cluster.

- `loadings`: Data frame returned by
  [`item_loadings()`](https://pak.dynasite.org/Nestimate/reference/item_loadings.md),
  one row per node.

- `node_network`: Node-level network object used for diagnostics and
  [`loading_stability()`](https://pak.dynasite.org/Nestimate/reference/loading_stability.md).

- `data`: Raw data frame when available, otherwise `NULL`.

- `composites`: Data frame of the cluster scores for score paths,
  otherwise `NULL`.

- `meta`: List containing `aggregation` (the name as you gave it),
  `method` (`NA` on descriptive paths), `within`, `weighting` (`NA` on
  descriptive paths), `weighting_spec` (the scheme itself, a custom
  vector or function included), `fa_method` (only for
  `weighting = "factor"`), `fa_args` (only for `weighting = "factor"`),
  `scale`, `cor_method`, `signed`, `n_nodes`, `n_clusters`,
  `cluster_sizes`, `n_misfit`, `n_flipped`, `directed = FALSE`,
  `source = "pc"`, and `experimental = TRUE`.

## Details

### Item diagnostics

For every item, `build_mcml_pc()` computes its mean absolute connection
to the other members of every cluster in the node-level network.
[`item_loadings()`](https://pak.dynasite.org/Nestimate/reference/item_loadings.md)
returns one row per node with the own-cluster loading (signed by
eigenvector orientation; a sign-carrying weighting is recorded in `sign`
instead), composite weight, strongest cross-cluster loading, target
cluster name, and `misfit` flag (set when cross-cluster loading exceeds
own-cluster loading). Singleton clusters have no within-cluster
connections, so their items are never flagged.

### Reverse-keyed items

When `signed = TRUE`, item signs come from the leading eigenvector of
the cluster's block in the node-level network, oriented so its elements
sum to a positive number. Because this is not a majority vote, more than
half of a cluster's items can flip if a few items hold most of the
eigenvector weight. Blocks with all-zero off-diagonal weights keep signs
at `+1`. Negative signs multiply the item by `-1` in cluster scores so
reverse-keyed items reinforce rather than cancel the score, and flips
are noted in the `sign` column of
[`item_loadings()`](https://pak.dynasite.org/Nestimate/reference/item_loadings.md)
and, on score paths, in a warning. Sign-carrying weightings on score
paths set signs from their own values instead.

### Missing data

Cluster scores are row-wise weighted means over observed members with
weights renormalised per row; rows with no observed members become `NA`
and are dropped with a message. Node-level estimation uses each
estimator's complete-case handling, while `"escoufier"` and `"cancor"`
use rows complete on every item.

### Ordinal items

`cor_method = "polychoric"` (requiring `lavaan`) estimates node-level
and within-cluster networks from polychoric correlations for ordinal or
Likert items. Because cluster scores are continuous, the macro network
is always re-estimated from their Pearson correlations.

### Within-cluster networks

Under `within = "reestimate"`, the estimator re-fits on each cluster's
member columns to show the conditional subsystem structure. Under
`within = "subnetwork"`, the function slices the node-level weight
matrix, keeping conditioning on outside items for `pcor` and `glasso`.
Inputs without raw data always use `"subnetwork"`, and singleton
clusters receive `NULL`. All constituent networks are undirected
(`directed = FALSE` in `meta`), so renderers such as
[`cograph::plot_mcml()`](https://sonsoles.me/cograph/reference/plot_mcml.html)
omit arrowheads.

## References

Escoufier, Y. (1973). Le traitement des variables vectorielles.
*Biometrics*, 29(4), 751-760.

Hotelling, H. (1936). Relations between two sets of variates.
*Biometrika*, 28(3/4), 321-377.

Robinaugh, D. J., Millner, A. J., & McNally, R. J. (2016). Identifying
highly influential nodes in the complicated grief network. *Journal of
Abnormal Psychology*, 125(6), 747-757.

Christensen, A. P., & Golino, H. (2021). On the equivalency of factor
and network loadings. *Behavior Research Methods*, 53, 1563-1580.

Epskamp, S., & Fried, E. I. (2018). A tutorial on regularized partial
correlation networks. *Psychological Methods*, 23(4), 617-634.

## See also

[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
for transition networks;
[`loading_stability()`](https://pak.dynasite.org/Nestimate/reference/loading_stability.md)
for the stability of the composite weights;
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
and
[`vertex_bootstrap()`](https://pak.dynasite.org/Nestimate/reference/vertex_bootstrap.md)
for the uncertainty of the macro network.

## Examples

``` r
set.seed(1)
n <- 200
sigma <- matrix(0.15, 6, 6)
sigma[1:3, 1:3] <- 0.5
sigma[4:6, 4:6] <- 0.5
diag(sigma) <- 1
z <- matrix(rnorm(n * 6), n, 6) %*% chol(sigma)
df <- as.data.frame(z)
names(df) <- c("a1", "a2", "a3", "b1", "b2", "b3")
clusters <- list(A = c("a1", "a2", "a3"), B = c("b1", "b2", "b3"))

fit <- build_mcml_pc(df, clusters, aggregation = "composite",
                     method = "cor")
fit            # macro (cluster-level) weights
#> MCML for Psychometric Networks (experimental)
#>   Aggregation: composite | Estimator: cor | Within: reestimate | cor: pearson | Weights: equal
#>   6 nodes in 2 clusters (A: 3, B: 3)
#> 
#> Macro weights:
#>       A     B
#> A 0.000 0.235
#> B 0.235 0.000
summary(fit)   # one row per macro edge
#>   from to   weight
#> 1    A  B 0.235001
plot(fit)      # heatmap of the same weights

```
