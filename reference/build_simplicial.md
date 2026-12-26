# Build a simplicial complex

`build_simplicial()` builds a simplicial complex to represent the
higher-order structure of a network. In addition to nodes (0-simplices)
and edges (1-simplices), the object stores filled triangles
(2-simplices), tetrahedra, and larger groups of connected nodes.

Researchers can choose among three constructions through `type`. A
clique complex fills every complete subgraph whose absolute edge weights
reach `threshold`. A pathway complex builds simplices from observed
sequences of states, and a Vietoris-Rips complex builds simplices from
pairwise distances up to `max_scale`.

A clique complex is fixed by the thresholded network, and its Betti
numbers count the holes that remain, such as cycles of edges that no
triangles fill. It depends on the chosen cutoff, so inspect
[`betti_numbers()`](https://pak.dynasite.org/Nestimate/reference/betti_numbers.md)
across thresholds or trace features with
[`persistent_homology()`](https://pak.dynasite.org/Nestimate/reference/persistent_homology.md).
A pathway complex shows which states appear together along a path. Use
[`simplicial_degree()`](https://pak.dynasite.org/Nestimate/reference/simplicial_degree.md)
and
[`q_analysis()`](https://pak.dynasite.org/Nestimate/reference/q_analysis.md)
to examine how nodes participate in the complex.

## Usage

``` r
build_simplicial(
  x,
  type = "clique",
  threshold = 0,
  max_dim = 10L,
  max_pathways = NULL,
  anomaly = c("all", "over", "under"),
  max_scale = NULL,
  ...
)

# S3 method for class 'simplicial_complex'
print(x, ...)

# S3 method for class 'simplicial_complex'
plot(x, combined = TRUE, ...)
```

## Arguments

- x:

  Provides the network or the fitted complex object. For
  `build_simplicial()`, supply a square weight matrix, a `tna` model, a
  network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  or `cograph`, or a higher-order model from
  [`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md),
  [`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md),
  or
  [`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md).
  The clique and Vietoris-Rips constructions read the weight matrix of
  any of these. With `type = "vr"`, the matrix holds non-negative
  distances, and with `type = "pathway"`, a `cograph` network or a
  matrix is rejected. For [`print()`](https://rdrr.io/r/base/print.html)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html), supply a
  fitted complex object.

- type:

  Selects the construction rule, defaulting to `"clique"`. You can also
  request `"pathway"` or `"vr"` (with `"rips"` accepted as an alias
  stored as `"vr"`). Changing `type` changes how nodes and groups are
  combined into simplices.

- threshold:

  Sets the minimum absolute edge weight required for an edge to enter a
  clique complex, defaulting to `0`. Edges equal to `threshold` are
  included, while zero weights are never treated as edges. The function
  requires a single non-negative number, and the argument is ignored for
  `"vr"` and `"pathway"`.

- max_dim:

  Sets the highest simplex dimension to build, where a k-simplex
  contains `k + 1` nodes; the default is `10L` and must be a single
  non-negative whole number. Larger cliques are cut at this dimension
  and marked as truncated, which makes the top Betti number unreliable.
  Pathways with more than `max_dim + 1` distinct states are cut to faces
  of that size without the truncated mark.

- max_pathways:

  Limits how many pathways are kept when `type = "pathway"`, defaulting
  to `NULL` to keep all of them. For a
  [`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md)
  model, it keeps the most frequent higher-order paths; for a
  [`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
  model, the most frequent transitions at the optimal order (or highest
  fitted order when optimal is `0`); for a
  [`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md)
  model, the first anomalous paths ranked by observed-to-expected ratio
  (see `anomaly`).

- anomaly:

  Chooses which anomalous paths of a
  [`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md)
  model become simplices when `type = "pathway"`, with default `"all"`
  and options `"over"` or `"under"`. Over-represented and `"all"` paths
  are ranked from largest to smallest ratio, whereas under-represented
  paths are ranked from smallest to largest. Unobserved paths are
  omitted because pathway simplices require states observed together.

- max_scale:

  Sets the largest distance at which an edge enters a Vietoris-Rips
  complex, defaulting to `NULL` for the largest finite distance. Longer
  distances are excluded from the complex.

- ...:

  Passes extra arguments when `type = "pathway"` is used on a `tna`
  model or a network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  Here `method` defaults to `"hon"` (or `"hypa"` or `"mogen"`), and
  remaining arguments go to the matching builder; other types ignore
  `...` with a warning, and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) ignore it.

- combined:

  Controls the layout of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), defaulting
  to `TRUE` to arrange four panels (`f_vector`, `betti`, `degree`,
  `degree_heatmap`) in a 2 by 2 grid using `gridExtra`. Setting
  `combined = FALSE` returns the four ggplot objects in a named list so
  you can print, save, or arrange them separately. A complex with no
  edges (dimension `0`) cannot be plotted because no simplicial degree
  exists.

## Value

Returns a fitted complex object summarizing the simplices and topology.
[`print()`](https://rdrr.io/r/base/print.html) displays counts, density,
the f-vector, the Euler characteristic, and non-zero Betti numbers,
returning its input invisibly.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
f-vector, Betti numbers, simplicial degree per node, and degree by
dimension, returning the combined grob invisibly when `combined = TRUE`
or the named list of four plots when `combined = FALSE`.

The returned object contains these fields:

- `simplices`: List of integer vectors holding sorted node indices for
  each simplex, including all faces and all 0-simplices.

- `nodes`: Character vector of node labels indexed by `simplices`.

- `n_nodes`: Number of nodes in the complex.

- `n_simplices`: Total number of simplices in the complex.

- `dimension`: Highest simplex dimension present in the complex.

- `f_vector`: Named integer vector (`dim_0`, `dim_1`, ...) giving
  simplex counts by dimension.

- `density`: Ratio of `n_simplices` to the simplex count of a complete
  complex on `n_nodes` nodes up to `dimension`.

- `mean_dim`: Mean dimension across simplices.

- `type`: Construction label (`"clique"`, `"pathway"`, or `"vr"`).

- `truncated`: For the clique and Vietoris-Rips complexes, whether
  `max_dim` cut a larger clique.

- `filtration`, `max_scale`: For a Vietoris-Rips complex, the scale at
  which each simplex enters, in the order of `simplices`, and the
  largest scale used.
  [`persistent_homology()`](https://pak.dynasite.org/Nestimate/reference/persistent_homology.md)
  reads them.

## Details

For both clique and Vietoris-Rips complexes, the input matrix is made
symmetric before building simplices. The function takes the larger
absolute weight across directions for a clique complex and the larger
distance for a Vietoris-Rips complex, while ignoring the diagonal.
Cliques are detected with
[`igraph::cliques()`](https://r.igraph.org/reference/cliques.html) when
`igraph` is available, and otherwise with the Bron-Kerbosch algorithm.

In a pathway complex, each pathway of a higher-order model (or of one
built from a `tna` model or a network) contributes its set of distinct
states as a simplex. Thus `A -> B -> A` yields the edge between `A` and
`B`, and paths with fewer than two distinct states such as `A -> A`
yield no simplex. Pathways come from the edges that leave higher-order
nodes in a
[`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md)
model, the observed anomalous paths in a
[`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md)
model, and every transition at the selected order in a
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
model (plain transitions at order `1`).

In a Vietoris-Rips complex, every group of nodes whose pairwise
distances are at most `max_scale` forms a simplex. Each simplex records
the largest pairwise distance among its nodes as its entry scale so
[`persistent_homology()`](https://pak.dynasite.org/Nestimate/reference/persistent_homology.md)
can read the filtration.

## See also

`betti_numbers`, `persistent_homology`, `simplicial_degree`,
`q_analysis`

## Examples

``` r
mat <- matrix(c(0,.6,.5,.6,0,.4,.5,.4,0), 3, 3)
colnames(mat) <- rownames(mat) <- c("A","B","C")
sc <- build_simplicial(mat, threshold = 0.3)
print(sc)
#> Clique Complex 
#>   3 nodes, 7 simplices, dimension 2
#>   Density: 100.0%  |  Mean dim: 0.71  |  Euler: 1
#>   f-vector: (f0=3 f1=3 f2=1)
#>   Betti: b0=1
#>   Nodes: A, B, C 
betti_numbers(sc)
#> b0 b1 b2 
#>  1  0  0 

# Vietoris-Rips on a distance matrix:
d <- 1 - mat
diag(d) <- 0
sc_vr <- build_simplicial(d, type = "vr", max_scale = 0.6)
```
