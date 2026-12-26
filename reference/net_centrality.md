# Compute centrality measures for a network

`net_centrality()` scores how central each node is in a network across
one or more measures, and returns one row per node. It accepts a single
network or a group of networks, scoring each one separately.

Centralities describe the estimated network rather than the population
behind it. Because rankings built on a few weak edges can shift from
sample to sample, check them with
[`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md)
before reporting which node is most central.

## Usage

``` r
net_centrality(
  x,
  measures = NULL,
  loops = FALSE,
  normalize = FALSE,
  invert = TRUE,
  centrality_fn = NULL,
  format = c("long", "wide"),
  ...
)

# S3 method for class 'net_centrality'
print(x, n = 20L, digits = 2L, ...)

# S3 method for class 'net_centrality'
summary(object, ...)

# S3 method for class 'net_centrality_group'
print(x, n = 20L, digits = 2L, ...)

# S3 method for class 'net_centrality_group'
summary(object, ...)

# S3 method for class 'net_centrality_group'
x[i, j, ...]

# S3 method for class 'net_centrality'
x[i, j, ...]

# S3 method for class 'net_centrality'
plot(
  x,
  reorder = TRUE,
  ncol = 3L,
  type = c("bar", "line", "heatmap"),
  scales = c("free_x", "fixed"),
  profile_scale = c("measure", "none"),
  labels = TRUE,
  drop_zero = FALSE,
  ...
)

# S3 method for class 'net_centrality_group'
plot(
  x,
  reorder = TRUE,
  ncol = 3L,
  type = c("bar", "line", "delta"),
  scales = c("free_x", "fixed"),
  palette = "Set2",
  profile_scale = c("measure", "none"),
  labels = FALSE,
  drop_zero = FALSE,
  ...
)
```

## Arguments

- x:

  The network to score, or a centrality result when calling
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). For
  `net_centrality()`, pass a single network or a group of networks; a
  group can also be the clusters of a multi-cluster model from
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md).
  A model from the tna package is first rebuilt as a network from its
  own sequences (see
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md)).

- measures:

  Character vector of centrality measures to compute. The default is
  `"InStrength"`, `"Betweenness"`, and `"Diffusion"`, while `"all"`
  requests every built-in measure. When you supply `centrality_fn`, list
  its output names here so they are returned.

- loops:

  Controls whether self-transitions (edges from a node to itself) remain
  in the calculation. The default is `FALSE`, which removes them from
  every measure and prints a message. Setting `TRUE` includes
  self-transitions.

- normalize:

  Controls whether every requested measure is rescaled to the range `0`
  to `1`. The default is `FALSE`, which rescales only `"Diffusion"`.
  Setting `TRUE` rescales all measures to `0` to `1`.

- invert:

  Controls whether stronger edges act as shorter steps in shortest-path
  measures (`1 / weight`). The default is `TRUE`. Setting `FALSE` uses
  edge weights directly as distances. It has no effect on
  `"BetweennessRSP"`.

- centrality_fn:

  Optional user function that takes the weight matrix and returns a
  named list of centrality vectors. The default is `NULL`, which uses
  only the built-in measures.

- format:

  Controls table layout for a group of networks, either `"long"`
  (default) or `"wide"`. Changing it to `"wide"` puts one row per node
  with separate columns per measure and network; for a single network,
  the argument is ignored.

- ...:

  Not used.

- n:

  Number of rows printed by
  [`print()`](https://rdrr.io/r/base/print.html), defaulting to `20`.
  Larger values display more rows before truncation.

- digits:

  Number of decimal places shown when
  [`print()`](https://rdrr.io/r/base/print.html) formats values,
  defaulting to `2`. Higher values keep more precision in the console
  output.

- object:

  A centrality result passed to
  [`summary()`](https://rdrr.io/r/base/summary.html). It determines
  which table is extracted and returned.

- i, j:

  Row and column indices for subsetting, matching standard data-frame
  indexing. Subsetting returns a plain data frame without centrality
  attributes.

- reorder:

  Controls whether
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) sorts nodes
  in each panel by their score (or mean score across groups). The
  default is `TRUE`, which orders the nodes from highest to lowest
  value; setting `FALSE` keeps the original order. The line plot always
  sorts the nodes.

- ncol:

  Number of columns in the facet grid of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), defaulting
  to `3`. Changing it widens or narrows the panel layout.

- type:

  Chooses the chart kind in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
  Single-network plots accept `"bar"` (default), `"line"` (also
  `"profile"`), or `"heatmap"`; group plots accept `"bar"` (default),
  `"line"` (also `"profile"`), or `"delta"`. The section Plots describes
  each kind.

- scales:

  Controls whether the panels of the bar plot share one axis (`"fixed"`)
  or use separate axes (`"free_x"`, default). Switching to `"fixed"`
  makes magnitudes directly comparable across panels.

- profile_scale:

  Controls scaling for `type = "line"`, either `"measure"` (default) or
  `"none"`. Choosing `"measure"` rescales each measure to `0` to `1` for
  profile comparison; choosing `"none"` plots raw values.

- labels:

  Controls whether numeric values are printed on the plot. For a single
  network, the default is `TRUE`; for a group of networks, the default
  is `FALSE`. The line plot prints them only when you set
  `labels = TRUE`.

- drop_zero:

  Controls whether measures that are zero for every node are omitted
  from [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The
  default is `FALSE`; setting `TRUE` hides all-zero panels. For a single
  network, only the bar plot reads it.

- palette:

  ColorBrewer palette name used for group plots, defaulting to `"Set2"`.
  For `type = "delta"` with two networks, it is ignored, with a warning
  when you supply it, because the bars are coloured by which network is
  higher.

## Value

For a single network, `net_centrality()` returns a centrality data frame
with one row per node, a `state` column, and one column per requested
measure, with node names also set as row names. For a group of networks
in `"long"` format, it returns a grouped centrality data frame with
`group` and `state` columns and one column per measure; in `"wide"`
format, it returns one row per node with `<measure>_<network>` columns.

Result objects store settings as attributes, and
[`print()`](https://rdrr.io/r/base/print.html) shows up to `n` rounded
rows. [`summary()`](https://rdrr.io/r/base/summary.html) returns all
rows as a plain data frame, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` object.

## Details

A centrality measure summarises a node's position in a network from a
specific angle. Strength sums the incoming or outgoing edge weights of a
node. Closeness and betweenness rely on shortest paths, where a heavier
edge is a shorter step by default. Diffusion sums weighted walks
starting from a node, and clustering measures how tightly a node's
neighbours connect to one another.

### Built-in measures

- `"OutStrength"` and `"InStrength"`: Sum outgoing or incoming edge
  weights for each node.

- `"ClosenessOut"`, `"ClosenessIn"`, and `"Closeness"`: Take the inverse
  of summed shortest-path distances from, to, or ignoring edge direction
  over reachable nodes; unreachable nodes are excluded, and a node with
  no reachable nodes in that direction receives `NaN`.

- `"InCloseness"` and `"OutCloseness"`: Accepted aliases for
  `"ClosenessIn"` and `"ClosenessOut"`.

- `"Betweenness"`: Counts how many shortest paths pass through each
  node.

- `"BetweennessRSP"`: Computes betweenness over randomised shortest
  paths, which also accounts for near-shortest routes. It is `NA` for
  every node when some node has no outgoing edge.

- `"Diffusion"`: Sums the weights of walks of length `1` to `n` starting
  from each node.

- `"Clustering"`: Computes a weighted clustering coefficient on
  `W + t(W)`, treating directed networks as undirected.

### Computation and scaling

Strength is read directly from the weight matrix. Closeness and
betweenness use all-pairs shortest paths (Floyd-Warshall), without the
igraph package. The values agree with
[`tna::centralities()`](https://sonsoles.me/tna/reference/centralities.html).

Diffusion is always range-normalised to `0` to `1`, as in `tna`.
Range-normalising a measure that is identical for every node is
undefined and yields `NaN`, with a warning. On a relative network with
`loops = TRUE`, if every state is left at least once, each row sums to
`1` and all nodes share the same diffusion.

### Plots

- `"bar"`: Draws one panel of bars per measure, with grouped bars for
  several networks.

- `"line"`: Draws one panel per measure, with the nodes along the axis,
  and one line per network when there are several.

- `"heatmap"`: Draws a grid of nodes by measures for a single network.
  The colour shows each measure scaled to `0` to `1`, and the tile
  prints the raw value.

- `"delta"`: Draws bars of the differences between networks. With two
  networks it shows the second minus the first, and with more it shows
  each network's deviation from the per-node mean.

## References

Freeman, L. C. (1978). Centrality in social networks: conceptual
clarification. *Social Networks*, 1(3), 215-239. (betweenness,
closeness)

Opsahl, T., Agneessens, F. & Skvoretz, J. (2010). Node centrality in
weighted networks: generalizing degree and shortest paths. *Social
Networks*, 32(3), 245-251. (weighted strength and geodesics)

Kivimaki, I., Lebichot, B., Saramaki, J. & Saerens, M. (2016). Two
betweenness centrality measures based on randomized shortest paths.
*Scientific Reports*, 6, 19668. ('BetweennessRSP')

Banerjee, A., Chandrasekhar, A. G., Duflo, E. & Jackson, M. O. (2013).
The diffusion of microfinance. *Science*, 341(6144), 1236498.
('Diffusion')

Onnela, J.-P., Saramaki, J., Kertesz, J. & Kaski, K. (2005). Intensity
and coherence of motifs in weighted complex networks. *Physical Review
E*, 71, 065103. ('Clustering')

## Examples

``` r
seqs <- data.frame(
  V1 = c("A","B","A","C"), V2 = c("B","C","B","A"),
  V3 = c("C","A","C","B"))
net <- build_network(seqs, method = "relative")
net_centrality(net)
#> centralities computed excluding loops (diagonal). Pass `loops = TRUE` to include self-transitions.
#> Warning: Diffusion is the same for every node, so it cannot be range-normalised and is NaN.
#>  state InStrength Betweenness Diffusion
#>  A     1          1           NaN      
#>  B     1          1           NaN      
#>  C     1          1           NaN      
```
