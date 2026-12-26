# Compare two or more networks

`compare_networks()` compares two or more networks cell by cell, node by
node, and across global metrics. It returns a comparison object that
holds every pairwise result in one place. You can compare every pair of
networks, or compare every network against one reference. The function
accepts any mix of network objects, groups of networks, transition
network models, and square weight matrices, provided they share the same
nodes in the same order. Each table includes a `pair` column, so one
call to a table helper returns results for every pair. By default, the
comparison is descriptive. Setting `test` adds permutation, Bayesian, or
bootstrap evidence to the same tables.

Every difference is `diff = a - b`, subtracting network `b` from network
`a` in a pair of point estimates. Similarity metrics such as Pearson,
cosine, and Jaccard in the global table show how alike two weight
matrices are. Neither a similarity metric nor a large `diff` shows
whether a difference exceeds sampling variation. To test that, rerun
with `test = "permutation"` (or `test = "bayes"` for relative or
frequency networks) and read the `sig` column. Use `adjust` when you
read many edges at once.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws one view
of the comparison per call.

## Usage

``` r
compare_networks(
  ...,
  reference = NULL,
  scaling = c("none", "minmax", "max", "rank", "zscore", "robust", "log", "log1p",
    "softmax", "quantile", "frobenius", "row"),
  measures = c("InStrength", "OutStrength", "Betweenness"),
  labels = NULL,
  test = "none",
  iter = 1000L,
  alpha = 0.05,
  adjust = "none",
  paired = FALSE,
  rope = NULL,
  seed = NULL,
  actor = NULL
)

# S3 method for class 'net_network_comparison'
print(x, digits = 2L, ...)

# S3 method for class 'net_network_comparison'
plot(
  x,
  type = c("networks", "difference", "edges", "nodes", "global", "heatmap", "scatter",
    "inference"),
  pair = NULL,
  combined = TRUE,
  top_n = 20L,
  measure = NULL,
  labels = TRUE,
  digits = 2L,
  what = NULL,
  ...
)
```

## Arguments

- ...:

  Two or more networks to compare, supplied as a mix of networks from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  network groups (compared individually while keeping their names),
  networks from the cograph and psychnets packages,
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  models, models and group models from the tna package, square numeric
  matrices, or one unnamed list of these inputs. Name arguments to label
  the networks, as in `early = a, late = b`; an unnamed network takes
  its estimation method as a name, and an unnamed matrix is called
  `network_1`, `network_2` and so on by its position. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), extra
  arguments are passed to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  in the `"networks"` and `"difference"` views (such as `layout`,
  `node_size`, or `minimum`) and ignored elsewhere;
  [`print()`](https://rdrr.io/r/base/print.html) ignores them.

- reference:

  The network against which every other network is compared, given by
  name or index. It always serves as `network_a` in its pairs, so
  `diff = reference - other`. The default is `NULL`, which compares all
  pairs.

- scaling:

  A rescaling applied to every weight matrix before comparison. `"none"`
  (the default) keeps the weights as estimated. `"minmax"`, `"max"`,
  `"rank"`, `"zscore"`, `"robust"` (median and median absolute
  deviation), `"log"`, `"log1p"`, `"softmax"`, and `"quantile"`
  (empirical percentile) transform all cells of a matrix together.
  `"frobenius"` divides by the Frobenius norm, and `"row"` scales each
  row so absolute weights sum to `1`. `"log"` requires strictly positive
  weights, and `"log1p"` requires weights of at least `-1`. Statistical
  tests are defined on unscaled estimates, so `scaling` must remain
  `"none"` when `test` is used. See *Networks on different scales*.

- measures:

  Centrality measures included in the node table, defaulting to
  `c("InStrength", "OutStrength", "Betweenness")`. You may supply any
  subset of `"OutStrength"`, `"InStrength"`, `"ClosenessIn"`,
  `"ClosenessOut"`, `"Closeness"`, `"Betweenness"`, `"BetweennessRSP"`,
  `"Diffusion"`, and `"Clustering"`, or `"all"` for all nine. `NULL` or
  `character(0)` skips the node table, and unknown names are dropped
  with a warning.

- labels:

  Replacement names for the networks, one per network after expanding
  groups, overriding argument names. The default is `NULL`. In
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), `labels`
  controls whether the edge and node views print signed differences and
  the inference view prints p-values (default `TRUE`); heatmaps always
  print their values.

- test:

  Inference methods to add, chosen from `"none"` (default),
  `"permutation"`, `"bayes"`, and `"bootstrap"`. Each method populates
  its own columns (see *Details*). Permutation and Bayesian tests
  require networks that carry their underlying data and share one
  estimation method, and the Bayesian test requires `"relative"` or
  `"frequency"` networks. Permutation and bootstrap tests are not
  allowed on latency networks.

- iter:

  The number of permutations, posterior draws, or bootstrap replicates
  per pair, at least `2`. The default is `1000L`.

- alpha:

  The significance level for permutation and bootstrap tests, strictly
  between `0` and `1` (default `0.05`). Bayesian credible intervals
  cover `1 - alpha`.

- adjust:

  The multiplicity adjustment for permutation p-values, accepting any
  method supported by
  [`p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"none"`). It is applied within each pair and separately to the edge
  and node tables.

- paired:

  Whether networks contain paired observations so permutations swap
  members within each pair instead of shuffling all labels (default
  `FALSE`). Paired networks must have the same number of sequences, and
  `paired = TRUE` cannot be combined with `actor`.

- rope:

  The half-width of a region of practical equivalence on the difference
  scale for the Bayesian test (default `NULL`). When set, it adds
  `bayes_p_rope` and `bayes_decision` to the edge table.

- seed:

  An integer seed passed unchanged to every pairwise test for
  reproducibility (default `NULL`). The results are those of
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  and
  [`vertex_compare()`](https://pak.dynasite.org/Nestimate/reference/vertex_compare.md)
  called with the same seed.

- actor:

  Column name or nested hierarchy of column names identifying the actor
  for each sequence, such as `"student_id"` or `c("Group", "Student")`
  from outermost to innermost (default `NULL`). It requires
  `test = "permutation"` and shuffles whole actors or nested units; see
  *Nested data and actor* and *ICC and design effect* in the permutation
  documentation. Use it when groups contain distinct actors so shuffling
  sequences is not too liberal; when the groups vary within the same
  actors, such as pre-test and post-test sessions of the same students,
  `actor` shuffles within each actor and the plain test is also valid.
  With several columns, labels are shuffled at the level where they are
  assigned, within the units above it, and the ICC is that of the
  innermost level.

- x:

  A comparison object returned by `compare_networks()`, passed to
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- digits:

  The number of decimal places shown in printed and plotted values
  (default `2L`).

- type:

  The plot view to draw, one per call.

  - `"networks"` (default): Draws each network once.

  - `"difference"`: Draws the signed difference network of each pair.
    With `test = "permutation"`, it draws the graph of that pair's
    [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
    result, with the significant differences starred.

  - `"edges"`: Draws a ranked dumbbell of the largest edge differences.

  - `"nodes"`: Draws the same dumbbell for the centralities.

  - `"global"`: Shows the 22 comparison metrics as points, plus the
    inference rows when `test` was run. Bootstrap intervals are drawn,
    and p-values are printed when one pair is shown.

  - `"heatmap"`: Draws the signed difference matrix.

  - `"scatter"`: Plots the weights of one network against those of the
    other.

  - `"inference"`: Draws a forest of the edge differences, with credible
    intervals when the Bayesian test ran and the p-value printed per
    edge. It requires `test` to have been run.

- pair:

  Which pairwise comparisons to plot (default `NULL` for all pairs). You
  can pass pair labels such as `"A vs B"`, two network names in either
  order such as `c("A", "B")`, one network name to select all pairs
  containing it, or pair indices; for `"networks"`, this selects the
  participating networks.

- combined:

  Whether multi-pair views appear in one figure (default `TRUE`,
  faceting ggplot views and tiling base plots on one page). When
  `FALSE`, ggplot views return a named list of single-pair plots and
  base views draw one panel per page.

- top_n:

  The number of edges shown per pair in `"edges"` and `"inference"`
  plots, ordered by largest absolute difference (default `20L`).

- measure:

  Centrality measures shown in the `"nodes"` plot (default `NULL`,
  meaning all measures present in the comparison object).

- what:

  Deprecated alias for `type`, kept for backward compatibility.

## Value

The function returns a comparison object.
[`print()`](https://rdrr.io/r/base/print.html) prints one line per pair
(Pearson correlation, mean and maximum absolute difference, and largest
change) and returns the object invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns one row per
pair,
[`edge_differences()`](https://pak.dynasite.org/Nestimate/reference/comparison_tables.md),
[`node_differences()`](https://pak.dynasite.org/Nestimate/reference/comparison_tables.md),
[`global_differences()`](https://pak.dynasite.org/Nestimate/reference/comparison_tables.md)
and
[`network_metrics()`](https://pak.dynasite.org/Nestimate/reference/comparison_tables.md)
return the full tables, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws one view
per call. The object contains:

- `networks`: Input networks converted to network objects with scaled
  weights.

- `matrices`: Scaled weight matrices.

- `pairs`: Pair metadata with `pair`, `network_a`, and `network_b`.

- `edges`: Edge comparison rows with `pair`, `network_a`, `network_b`,
  `from`, `to`, `weight_a`, `weight_b`, `diff`, `abs_diff`, `rel_diff`,
  `ratio`, `log_ratio`, `rank_a`, `rank_b` (within-network cell rank,
  smallest `1`, ties averaged), `rank_diff` (`rank_a - rank_b`),
  `percentile_diff` (the cell's empirical percentile among the cells of
  `a` minus that in `b`), `status` (`"both"`, `"only_a"`, `"only_b"`, or
  `"neither"`, a weight counting as absent when its absolute value is at
  most `sqrt(.Machine$double.eps)`), `higher` (the name of the higher
  network, or `"equal"`), and inference columns.

- `nodes`: Node centrality comparison rows with `pair`, `network_a`,
  `network_b`, `node`, `measure`, `value_a`, `value_b`, `diff`,
  `abs_diff`, `rank_a`, `rank_b` (the node's rank on the measure within
  its network, smallest `1`, ties averaged), `higher`, and inference
  columns, or `NULL` when `measures` is empty.

- `global`: Pairwise global metrics (22 descriptive metrics across five
  categories plus inference rows) with `pair`, `network_a`, `network_b`,
  `category`, `metric`, `key`, `value`, and inference columns.

- `network_metrics`: Per-network structural metrics with `network`,
  `metric`, and `value`.

- `differences`: Pairwise difference objects from
  [`subtract_networks()`](https://pak.dynasite.org/Nestimate/reference/subtract_networks.md),
  one per pair.

- `permutations`: Pairwise permutation outputs, named by pair, when
  `test = "permutation"`.

- Settings fields: `scaling`, `reference`, `measures`, `test`, `iter`,
  `alpha`, `adjust`, `paired`, `rope`, `actor`, `directed`,
  `n_networks`, and `n_pairs`.

For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), ggplot
views (`"edges"`, `"nodes"`, `"global"`, `"heatmap"`, `"scatter"`,
`"inference"`) return a plot or, with `combined = FALSE`, an invisible
named list of single-pair plots. Base graphics views (`"networks"` and
`"difference"`) draw with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
when cograph is installed, and otherwise with a built-in circular drawer
that ignores `...`. They return `NULL` invisibly.

## Details

### Cells and guarding

Every cell of the weight matrix becomes a row in the edge table,
including the diagonal and absent edges with weight `0`. When both
networks in a pair are undirected, only cells with `from <= to` are
kept. Any difference smaller than `sqrt(.Machine$double.eps)` is treated
as no difference (`higher = "equal"`).

Ratios are guarded against `Inf` and `NaN` without adding pseudo-counts.
`ratio` is `NA` when `weight_b` is `0`. `rel_diff`, computed as
`abs(diff) / (abs(a) + abs(b))`, is `NA` when both weights are `0`.
`log_ratio`, computed as `log1p(a) - log1p(b)`, is `NA` when either
weight is negative.

### Inference

- `"permutation"`: Runs pairwise permutation tests and adds
  `perm_effect`, `perm_p`, and `perm_sig` to the edge and node tables.
  It also adds two global rows with permutation p-values: `M` (sum of
  absolute differences across all cells) and `S` (largest absolute
  difference). With `actor`, whole actors are shuffled and the global
  table gains `"ICC"`, `"Design effect (edges)"`, and
  `"Design effect (M)"` under the category `"Nesting"`.

- `"bayes"`: Runs pairwise Bayesian comparisons with prior `0.5` and
  `iter` draws, adding `bayes_diff` (the posterior mean difference),
  `bayes_ci_lower`, `bayes_ci_upper`, `bayes_pd` (the probability of
  direction), `bayes_p` (`2 * (1 - pd)`), and `bayes_sig` to the edge
  table. For frequency networks, `bayes_diff` is the posterior median
  log rate ratio, and its interval and `rope` are on that scale. For
  relative networks, `bayes_sig` requires the credible interval to
  exclude `0`, the absolute posterior mean difference to exceed `0.01`,
  and the bound nearest `0` to exceed `0.001` in absolute value;
  frequency networks use rate-ratio rules. With `rope`, it also adds
  `bayes_p_rope` (normal-approximation probability inside
  `[-rope, rope]`) and `bayes_decision`, which is `"different"` when the
  credible interval lies wholly outside the region, `"equivalent"` when
  it lies wholly inside, and `"undecided"` otherwise.

- `"bootstrap"`: Runs pairwise vertex bootstraps and adds structural
  rows (density, mean weight, centralization, and reciprocity for
  directed networks) to the global table with `boot_observed_a`,
  `boot_observed_b`, `boot_se`, `boot_ci_lower`, `boot_ci_upper`,
  `boot_z`, `boot_p`, and `boot_sig`. Bootstrap uses weights only, so
  plain matrices work, whereas permutation and Bayesian tests require
  networks from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  that keep their data, or tna models. A tna model is rebuilt from its
  sequences when these reproduce its weights.

- Summary columns: `sig` and `evidence` take permutation results when
  available (edge and node tables), and otherwise Bayesian results (edge
  table only).

### Networks on different scales

Weights are compared as estimated unless `scaling` is set. A message
notes that differences are unreliable when networks mix weight types
(counts versus probabilities, or probabilities versus correlations),
hold raw counts or co-occurrences with different totals, or, for weights
of unknown origin, differ more than tenfold in maximum weight. Raw
counts grow with the amount of data. Prefer networks built with the same
normalization such as `"relative"`, or use `scaling = "row"` for
transition counts, which gives the differences of relative networks, and
`scaling = "frobenius"` for co-occurrence, which keeps the matrix
symmetric.

### Reading the figures

Every view that shows a difference follows one colour contract:
`"#4A6FE3"` marks `network_a` (the reference when set) as higher,
`"#D33F6A"` marks `network_b` as higher, and grey marks no difference,
always plotting `diff = a - b`. Line style repeats the sign on the edge,
node and inference views: solid lines mean `a` is higher and dashed
lines mean `b` is higher. Printed labels keep their signs. On the edge
and node views, a circle marks the value of `a` and a square the value
of `b`. When a permutation or Bayesian test is run, these three views
fade non-significant differences rather than deleting them. Significant
differences are starred on the edge and node views (`**` for `p < 0.01`,
`***` for `p < 0.001`, `*` otherwise) and carry their p-values on the
inference view. The heatmap outlines non-significant cells with a dotted
border.

## See also

[`compare_model()`](https://pak.dynasite.org/Nestimate/reference/compare_model.md)
(two-network predecessor),
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
[`vertex_compare()`](https://pak.dynasite.org/Nestimate/reference/vertex_compare.md),
[`subtract_networks()`](https://pak.dynasite.org/Nestimate/reference/subtract_networks.md).

## Examples

``` r
# Regulation networks for the three courses, compared pairwise.
courses <- build_network(group_regulation_long, method = "relative",
                         actor = "Actor", action = "Action", time = "Time",
                         group = "Course")
cmp <- compare_networks(courses)
cmp
#> Network comparison (descriptive): 3 networks, 3 pairs, scaling = none
#>   networks: A (9 nodes, directed), B (9 nodes, directed), C (9 nodes, directed)
#> 
#>  pair   pearson mean|diff| max|diff| largest change                   
#>  A vs B 0.94    0.03       0.18      discuss -> consensus (A higher)  
#>  A vs C 0.91    0.04       0.22      synthesis -> consensus (A higher)
#>  B vs C 0.99    0.01       0.07      synthesis -> discuss (C higher)  
#> 
#> Tables: summary(x), edge_differences(x), node_differences(x), global_differences(x), network_metrics(x). Plot: plot(x, type = ...)
summary(cmp)
#>    pair network_a network_b n_cells n_differing share_higher_a share_higher_b
#>  A vs B         A         B      81          78           0.47           0.49
#>  A vs C         A         C      81          78           0.43           0.53
#>  B vs C         B         C      81          77           0.48           0.47
#>  mean_abs_diff max_abs_diff pearson spearman cosine jaccard
#>           0.03         0.18    0.94     0.93   0.97    0.78
#>           0.04         0.22    0.91     0.90   0.95    0.73
#>           0.01         0.07    0.99     0.98   0.99    0.88
#>                top_edge top_edge_higher
#>    discuss -> consensus               A
#>  synthesis -> consensus               A
#>    synthesis -> discuss               C
# `pair` takes the two network names, in either order.
edge_differences(cmp, pair = c("A", "B"))
#>    pair network_a network_b       from         to weight_a weight_b  diff
#>  A vs B         A         B      adapt      adapt        0        0     0
#>  A vs B         A         B      adapt   cohesion     0.26     0.28 -0.03
#>  A vs B         A         B      adapt  consensus     0.52     0.48  0.04
#>  A vs B         A         B      adapt coregulate        0     0.03 -0.03
#>  A vs B         A         B      adapt    discuss     0.03     0.05 -0.02
#>  A vs B         A         B      adapt    emotion     0.15     0.12  0.03
#>  A vs B         A         B      adapt    monitor     0.03     0.02  0.01
#>  A vs B         A         B      adapt       plan     0.02     0.01     0
#>  A vs B         A         B      adapt  synthesis        0        0     0
#>  A vs B         A         B   cohesion      adapt        0        0     0
#>  A vs B         A         B   cohesion   cohesion     0.05     0.01  0.03
#>  A vs B         A         B   cohesion  consensus     0.53     0.48  0.06
#>  A vs B         A         B   cohesion coregulate     0.08     0.16 -0.07
#>  A vs B         A         B   cohesion    discuss     0.04     0.08 -0.04
#>  A vs B         A         B   cohesion    emotion     0.12     0.09  0.03
#>  A vs B         A         B   cohesion    monitor     0.02     0.04 -0.02
#>  A vs B         A         B   cohesion       plan     0.15     0.14     0
#>  A vs B         A         B   cohesion  synthesis     0.01        0  0.01
#>  A vs B         A         B  consensus      adapt        0     0.01     0
#>  A vs B         A         B  consensus   cohesion     0.02     0.01  0.01
#>  A vs B         A         B  consensus  consensus     0.08     0.09 -0.01
#>  A vs B         A         B  consensus coregulate     0.17     0.21 -0.04
#>  A vs B         A         B  consensus    discuss     0.23     0.15  0.09
#>  A vs B         A         B  consensus    emotion     0.08     0.06  0.02
#>  A vs B         A         B  consensus    monitor     0.04     0.06 -0.02
#>  A vs B         A         B  consensus       plan     0.37     0.41 -0.05
#>  A vs B         A         B  consensus  synthesis     0.01     0.01     0
#>  A vs B         A         B coregulate      adapt     0.02     0.01  0.01
#>  A vs B         A         B coregulate   cohesion     0.04     0.03  0.01
#>  A vs B         A         B coregulate  consensus     0.11     0.15 -0.04
#>  A vs B         A         B coregulate coregulate     0.01     0.03 -0.02
#>  A vs B         A         B coregulate    discuss     0.24     0.28 -0.04
#>  A vs B         A         B coregulate    emotion     0.21     0.16  0.04
#>  A vs B         A         B coregulate    monitor     0.09     0.08  0.01
#>  A vs B         A         B coregulate       plan     0.26     0.24  0.03
#>  A vs B         A         B coregulate  synthesis     0.02     0.02     0
#>  A vs B         A         B    discuss      adapt     0.02     0.11 -0.09
#>  A vs B         A         B    discuss   cohesion     0.06     0.04  0.03
#>  A vs B         A         B    discuss  consensus     0.42     0.24  0.18
#>  A vs B         A         B    discuss coregulate     0.07     0.09 -0.02
#>  A vs B         A         B    discuss    discuss     0.17     0.21 -0.05
#>  A vs B         A         B    discuss    emotion     0.11     0.10  0.01
#>  A vs B         A         B    discuss    monitor     0.02     0.03 -0.01
#>  A vs B         A         B    discuss       plan     0.01     0.01     0
#>  A vs B         A         B    discuss  synthesis     0.11     0.17 -0.06
#>  A vs B         A         B    emotion      adapt        0        0     0
#>  A vs B         A         B    emotion   cohesion     0.33     0.33     0
#>  A vs B         A         B    emotion  consensus     0.34     0.29  0.05
#>  A vs B         A         B    emotion coregulate     0.02     0.04 -0.02
#>  A vs B         A         B    emotion    discuss     0.12     0.10  0.02
#>  A vs B         A         B    emotion    emotion     0.06     0.08 -0.02
#>  A vs B         A         B    emotion    monitor     0.03     0.04 -0.01
#>  A vs B         A         B    emotion       plan     0.09     0.11 -0.02
#>  A vs B         A         B    emotion  synthesis     0.01        0     0
#>  A vs B         A         B    monitor      adapt     0.01     0.01     0
#>  A vs B         A         B    monitor   cohesion     0.05     0.05     0
#>  A vs B         A         B    monitor  consensus     0.16     0.16     0
#>  A vs B         A         B    monitor coregulate     0.05     0.06 -0.01
#>  A vs B         A         B    monitor    discuss     0.37     0.38     0
#>  A vs B         A         B    monitor    emotion     0.09     0.09     0
#>  A vs B         A         B    monitor    monitor     0.02     0.02     0
#>  A vs B         A         B    monitor       plan     0.22     0.23     0
#>  A vs B         A         B    monitor  synthesis     0.02     0.01  0.01
#>  A vs B         A         B       plan      adapt        0        0     0
#>  A vs B         A         B       plan   cohesion     0.03     0.02  0.01
#>  A vs B         A         B       plan  consensus     0.29     0.28  0.02
#>  A vs B         A         B       plan coregulate     0.02     0.01  0.01
#>  A vs B         A         B       plan    discuss     0.06     0.07 -0.01
#>  A vs B         A         B       plan    emotion     0.18     0.13  0.05
#>  A vs B         A         B       plan    monitor     0.07     0.07     0
#>  A vs B         A         B       plan       plan     0.33     0.41 -0.08
#>  A vs B         A         B       plan  synthesis        0        0     0
#>  A vs B         A         B  synthesis      adapt     0.15     0.30 -0.15
#>  A vs B         A         B  synthesis   cohesion     0.03     0.04 -0.01
#>  A vs B         A         B  synthesis  consensus     0.58     0.41  0.17
#>  A vs B         A         B  synthesis coregulate     0.01     0.07 -0.05
#>  A vs B         A         B  synthesis    discuss     0.02     0.06 -0.04
#>  A vs B         A         B  synthesis    emotion     0.07     0.07 -0.01
#>  A vs B         A         B  synthesis    monitor        0     0.02 -0.02
#>  A vs B         A         B  synthesis       plan     0.14     0.04  0.10
#>  A vs B         A         B  synthesis  synthesis        0        0     0
#>  abs_diff rel_diff ratio log_ratio rank_a rank_b rank_diff percentile_diff
#>         0       NA    NA         0      3      3         0               0
#>      0.03     0.05  0.91     -0.02     70     72        -2           -0.02
#>      0.04     0.04  1.08      0.02     79     81        -2           -0.02
#>      0.03        1     0     -0.03      3     27       -24           -0.27
#>      0.02     0.27  0.58     -0.02  32.50     36     -3.50           -0.04
#>      0.03     0.12  1.27      0.03     60     56         4            0.05
#>      0.01     0.20  1.50      0.01  32.50     23      9.50            0.12
#>         0     0.11  1.25         0     18     17         1            0.01
#>         0       NA    NA         0      3      3         0               0
#>         0     0.43  2.54         0     10      9         1            0.01
#>      0.03     0.61  4.12      0.03     38     14        24            0.30
#>      0.06     0.06  1.12      0.04     80     80         0               0
#>      0.07     0.31  0.53     -0.07     49     61       -12           -0.15
#>      0.04     0.34  0.50     -0.04     37     45        -8           -0.10
#>      0.03     0.15  1.35      0.03     57     49         8            0.10
#>      0.02     0.38  0.45     -0.02  20.50     32    -11.50           -0.14
#>         0     0.01  1.02         0     59     58         1            0.01
#>      0.01        1    NA      0.01     12      3         9            0.09
#>         0     0.15  0.74         0      9     10        -1           -0.01
#>      0.01     0.35  2.08      0.01     24     13        11            0.14
#>      0.01     0.05  0.90     -0.01     47     48        -1           -0.01
#>      0.04     0.10  0.81     -0.03     64     65        -1           -0.01
#>      0.09     0.22  1.58      0.07     68     59         9            0.11
#>      0.02     0.16  1.37      0.02     48     38        10            0.12
#>      0.02     0.25  0.60     -0.02     35     39        -4           -0.05
#>      0.05     0.06  0.89     -0.03     76     79        -3           -0.04
#>         0     0.06  0.88         0     13     12         1            0.01
#>      0.01     0.28  1.76      0.01     25     16         9            0.11
#>      0.01     0.12  1.27      0.01     36     26        10            0.12
#>      0.04     0.15  0.74     -0.03     54     60        -6           -0.07
#>      0.02     0.51  0.32     -0.02     14     28       -14           -0.17
#>      0.04     0.07  0.86     -0.03     69     70        -1           -0.01
#>      0.04     0.12  1.26      0.04     66     63         3            0.04
#>      0.01     0.08  1.17      0.01     52     46         6            0.07
#>      0.03     0.06  1.12      0.02     71     68         3            0.04
#>         0     0.03  0.93         0  20.50     22     -1.50           -0.01
#>      0.09     0.68  0.19     -0.09     26     55       -29           -0.36
#>      0.03     0.28  1.78      0.03     43     29        14            0.17
#>      0.18     0.28  1.77      0.14     78     69         9            0.11
#>      0.02     0.13  0.77     -0.02     45     51        -6           -0.07
#>      0.05     0.12  0.78     -0.04     63     66        -3           -0.04
#>      0.01     0.07  1.15      0.01     55     53         2            0.02
#>      0.01     0.22  0.64     -0.01     19     25        -6           -0.07
#>         0     0.01  1.02         0     16     15         1            0.01
#>      0.06     0.20  0.66     -0.05     53     64       -11           -0.14
#>         0        1    NA         0      8      3         5            0.04
#>         0     0.01  0.99         0     73     75        -2           -0.02
#>      0.05     0.08  1.17      0.04     75     73         2            0.02
#>      0.02     0.32  0.51     -0.02     27     34        -7           -0.09
#>      0.02     0.10  1.23      0.02     56     52         4            0.05
#>      0.02     0.16  0.73     -0.02     42     47        -5           -0.06
#>      0.01     0.17  0.71     -0.01     31     33        -2           -0.02
#>      0.02     0.09  0.84     -0.02     51     54        -3           -0.04
#>         0     0.64  4.63         0     11      8         3            0.04
#>         0     0.24  1.65         0     17     11         6            0.07
#>         0     0.01  0.98         0     39     35         4            0.05
#>         0     0.01  1.02         0     62     62         0               0
#>      0.01     0.05  0.91         0     40     37         3            0.04
#>         0        0  0.99         0     77     76         1            0.01
#>         0     0.01  0.98         0     50     50         0               0
#>         0     0.07  1.15         0  22.50     21      1.50            0.02
#>         0     0.01  0.98         0     67     67         0               0
#>      0.01     0.19  1.48      0.01  22.50     18      4.50            0.06
#>         0     0.55  3.47         0      6      6         0               0
#>      0.01     0.15  1.36      0.01     34     24        10            0.12
#>      0.02     0.03  1.06      0.01     72     71         1            0.01
#>      0.01     0.22  1.56      0.01     29     19        10            0.12
#>      0.01     0.08  0.86     -0.01     41     42        -1           -0.01
#>      0.05     0.18  1.43      0.05     65     57         8            0.10
#>         0     0.01  0.99         0     46     44         2            0.02
#>      0.08     0.11  0.81     -0.06     74     78        -4           -0.05
#>         0     0.59  3.90         0      7      7         0               0
#>      0.15     0.33  0.50     -0.12     61     74       -13           -0.16
#>      0.01     0.15  0.73     -0.01     30  30.50     -0.50           -0.01
#>      0.17     0.18  1.43      0.12     81     77         4            0.05
#>      0.05     0.70  0.18     -0.05     15     41       -26           -0.32
#>      0.04     0.45  0.38     -0.04     28     40       -12           -0.15
#>      0.01     0.06  0.89     -0.01     44     43         1            0.01
#>      0.02        1     0     -0.02      3     20       -17           -0.19
#>      0.10     0.58  3.77      0.09     58  30.50     27.50            0.33
#>         0       NA    NA         0      3      3         0               0
#>   status higher
#>  neither  equal
#>     both      B
#>     both      A
#>   only_b      B
#>     both      B
#>     both      A
#>     both      A
#>     both      A
#>  neither  equal
#>     both      A
#>     both      A
#>     both      A
#>     both      B
#>     both      B
#>     both      A
#>     both      B
#>     both      A
#>   only_a      A
#>     both      B
#>     both      A
#>     both      B
#>     both      B
#>     both      A
#>     both      A
#>     both      B
#>     both      B
#>     both      B
#>     both      A
#>     both      A
#>     both      B
#>     both      B
#>     both      B
#>     both      A
#>     both      A
#>     both      A
#>     both      B
#>     both      B
#>     both      A
#>     both      A
#>     both      B
#>     both      B
#>     both      A
#>     both      B
#>     both      A
#>     both      B
#>   only_a      A
#>     both      B
#>     both      A
#>     both      B
#>     both      A
#>     both      B
#>     both      B
#>     both      B
#>     both      A
#>     both      A
#>     both      B
#>     both      A
#>     both      B
#>     both      B
#>     both      B
#>     both      A
#>     both      B
#>     both      A
#>     both      A
#>     both      A
#>     both      A
#>     both      A
#>     both      B
#>     both      A
#>     both      B
#>     both      B
#>     both      A
#>     both      B
#>     both      B
#>     both      A
#>     both      B
#>     both      B
#>     both      B
#>   only_b      B
#>     both      A
#>  neither  equal
global_differences(cmp, pair = c("A", "B"))
#>    pair network_a network_b             category               metric
#>  A vs B         A         B    Weight Deviations      Mean Abs. Diff.
#>  A vs B         A         B    Weight Deviations    Median Abs. Diff.
#>  A vs B         A         B    Weight Deviations            RMS Diff.
#>  A vs B         A         B    Weight Deviations       Max Abs. Diff.
#>  A vs B         A         B    Weight Deviations Rel. Mean Abs. Diff.
#>  A vs B         A         B    Weight Deviations             CV Ratio
#>  A vs B         A         B         Correlations              Pearson
#>  A vs B         A         B         Correlations             Spearman
#>  A vs B         A         B         Correlations              Kendall
#>  A vs B         A         B         Correlations             Distance
#>  A vs B         A         B      Dissimilarities            Euclidean
#>  A vs B         A         B      Dissimilarities            Manhattan
#>  A vs B         A         B      Dissimilarities             Canberra
#>  A vs B         A         B      Dissimilarities          Bray-Curtis
#>  A vs B         A         B      Dissimilarities            Frobenius
#>  A vs B         A         B         Similarities               Cosine
#>  A vs B         A         B         Similarities              Jaccard
#>  A vs B         A         B         Similarities                 Dice
#>  A vs B         A         B         Similarities              Overlap
#>  A vs B         A         B         Similarities                   RV
#>  A vs B         A         B Pattern Similarities       Rank Agreement
#>  A vs B         A         B Pattern Similarities       Sign Agreement
#>              key value
#>    mean_abs_diff  0.03
#>  median_abs_diff  0.02
#>         rms_diff  0.05
#>     max_abs_diff  0.18
#>     rel_mean_abs  0.25
#>         cv_ratio  1.09
#>          pearson  0.94
#>         spearman  0.93
#>          kendall  0.79
#>     distance_cor  0.94
#>        euclidean  0.41
#>        manhattan  2.25
#>         canberra 18.40
#>      bray_curtis  0.13
#>        frobenius  0.19
#>           cosine  0.97
#>          jaccard  0.78
#>             dice  0.87
#>          overlap  0.87
#>               rv  0.93
#>   rank_agreement  0.90
#>   sign_agreement  0.95
plot(cmp)                                    # each network once

plot(cmp, type = "difference")               # signed difference per pair

plot(cmp, type = "edges", pair = c("A", "B"))

# \donttest{
# High against low achievers, with a permutation test on every edge.
achievers <- build_network(group_regulation_long, method = "relative",
                           actor = "Actor", action = "Action",
                           time = "Time", group = "Achiever")
cmp_perm <- compare_networks(achievers, test = "permutation",
                             iter = 20, seed = 1)
summary(cmp_perm)
#>         pair network_a network_b n_cells n_differing share_higher_a
#>  High vs Low      High       Low      81          78           0.51
#>  share_higher_b mean_abs_diff max_abs_diff pearson spearman cosine jaccard
#>            0.46          0.03         0.21    0.92     0.92   0.95    0.75
#>              top_edge top_edge_higher n_sig_edges n_sig_nodes m_stat   m_p
#>  discuss -> consensus            High          39          16   2.61 0.048
#>  s_stat   s_p
#>    0.21 0.048
plot(cmp_perm, type = "inference", top_n = 10)

# }
```
