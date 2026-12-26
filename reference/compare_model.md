# Compare two networks descriptively

`compare_model()` compares two networks or two weight matrices edge by
edge. It returns a battery of descriptive agreement measures across five
families: weight deviations, correlations, dissimilarities,
similarities, and pattern agreements, as defined in the Measures
section. It also places both networks' metrics side by side and, when
requested, compares their centralities.

These measures describe how alike two estimated networks are, not
whether their difference exceeds sampling variation. For formal testing,
use
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
on two transition networks or
[`nct()`](https://pak.dynasite.org/Nestimate/reference/nct.md) on the
observations of two groups. To compare several networks at once with
tidy tables and single-view plots, use
[`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md).

## Usage

``` r
compare_model(x, ...)

# Default S3 method
compare_model(x, ...)

# S3 method for class 'netobject'
compare_model(
  x,
  y,
  scaling = "none",
  measures = character(0),
  network = TRUE,
  ...
)

# S3 method for class 'cograph_network'
compare_model(
  x,
  y,
  scaling = "none",
  measures = character(0),
  network = TRUE,
  ...
)

# S3 method for class 'matrix'
compare_model(
  x,
  y,
  scaling = "none",
  measures = character(0),
  network = TRUE,
  ...
)

# S3 method for class 'netobject_group'
compare_model(
  x,
  i = 1L,
  j = 2L,
  scaling = "none",
  measures = character(0),
  network = TRUE,
  ...
)

# S3 method for class 'net_comparison'
print(x, ...)

# S3 method for class 'net_comparison'
plot(
  x,
  type = c("scatter", "heatmap", "diff_hist", "weight_dist", "all"),
  combined = TRUE,
  ...
)
```

## Arguments

- x:

  The first network to compare, or a group of networks whose members `i`
  and `j` are compared. A model from the `tna` package is rebuilt as a
  network from its own sequences before comparison; see
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md).
  For [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), supply the
  comparison result returned by `compare_model()`.

- ...:

  Extra arguments are not used.

- y:

  The second network, in any form accepted for a single network; not
  used for a group input. Both inputs must share the same nodes and have
  no missing weights. Named inputs align by node name, so node order may
  differ, whereas mismatched, missing, empty, or duplicate names stop
  execution. An unnamed matrix matches the other input by position and
  adopts its node names; if neither input has names, nodes are labeled
  `V1`, `V2`, and so on.

- scaling:

  The rescaling applied to each weight matrix before comparison,
  defaulting to `"none"`. Scalings that produce negative weights, such
  as `"zscore"` and `"robust"`, work with `network = TRUE`, and their
  side-by-side distances use absolute weights.

  - `"none"`: Leaves weights unchanged.

  - `"minmax"`: Applies `(w - min) / (max - min)` to map weights to
    `[0, 1]`, leaving a constant matrix unchanged.

  - `"max"`: Divides by `max(|w|)` to keep signs, leaving an all-zero
    matrix unchanged.

  - `"rank"`: Converts values to average ranks and maps them to `[0, 1]`
    by min-max scaling; a constant matrix keeps equal ranks.

  - `"zscore"`: Computes `(w - mean(w)) / sd(w)`, only centering a
    constant matrix.

  - `"robust"`: Computes `(w - median(w)) / mad(w)` for lower outlier
    sensitivity, only centering when the median absolute deviation is
    zero.

  - `"log"`: Computes `log(w)` and requires weights strictly above `0`;
    values at or below `0` stop execution, so use `"log1p"` when zeros
    are present.

  - `"log1p"`: Computes `log(1 + w)` for values greater than `-1`;
    values at or below `-1` stop execution.

  - `"softmax"`: Applies a numerically stable softmax across all cells.

  - `"quantile"`: Replaces cell values with their empirical cumulative
    distribution.

  - `"frobenius"`: Divides the matrix by its Frobenius norm
    `sqrt(sum(w_ij^2))`.

  - `"row"`: Divides each row by the sum of its absolute values so
    non-negative rows sum to `1`, leaving zero-sum rows unchanged.

- measures:

  Centrality measures to compare, defaulting to `character(0)` (none).
  Supply names accepted by
  [`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md):
  `"OutStrength"`, `"InStrength"`, `"ClosenessIn"`, `"ClosenessOut"`,
  `"Closeness"`, `"Betweenness"`, `"BetweennessRSP"`, `"Diffusion"`, and
  `"Clustering"` (`"InCloseness"` and `"OutCloseness"` map to
  `"ClosenessIn"` and `"ClosenessOut"`). Unrecognized names are dropped
  with a warning, and centralities run on the scaled matrices as
  directed networks without self-loops.

- network:

  Controls whether side-by-side network metrics are added to the output,
  defaulting to `TRUE`.

- i, j:

  Indices or names of the two group members to compare when `x` is a
  group object, defaulting to `1` and `2`. The two must refer to
  different existing members.

- type:

  The plot view drawn by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

  - `"scatter"` (default): Plots `y` weights against `x` weights with a
    dashed identity line, an OLS fit with a 95% band, and Pearson,
    Spearman, and Kendall correlations.

  - `"heatmap"`: Draws `x - y` on a diverging scale with blue where `x`
    is larger, red where `y` is larger, and white where they agree.

  - `"diff_hist"`: Shows a histogram of `|x - y|` with a density curve,
    a cell rug, and lines at the mean and median.

  - `"weight_dist"`: Overlays the distributions of `|x|` and `|y|`.

  - `"all"`: Arranges all four views in a 2 by 2 grid.

- combined:

  Controls whether `type = "all"` returns one 2 by 2 layout (default
  `TRUE`, which needs `gridExtra`) or a named list of separate plots
  (`FALSE`). Ignored for other `type` values.

## Value

A comparison object containing descriptive summaries and aligned
matrices. Printing it displays summary metrics, side-by-side network
metrics when present, and non-empty centrality correlations, returning
the object invisibly. Plotting returns a plot object, or for
`type = "all"` draws the 2 by 2 grid and returns it invisibly (or
returns the four plots invisibly as a named list when
`combined = FALSE`).

- `matrices`: Aligned, scaled weight matrices for `x` and `y`.

- `difference_matrix`: Scaled `x` minus scaled `y`.

- `edge_metrics`: Data frame with one row per cell (`source`, `target`,
  including self-loops) and columns `weight_x`, `weight_y`,
  `raw_difference` (`x - y`), `absolute_difference` (`|x - y|`),
  `squared_difference`, `relative_difference` (`|x - y| / (x + y)`),
  `similarity_strength_index` (`x / y`), `difference_index`
  (`(x - y) / y`), `rank_difference` (`|rank(x) - rank(y)|` with
  averaged ties within each matrix), `percentile_difference` (absolute
  difference in empirical percentiles), `logarithmic_ratio`
  (`log(1 + x) - log(1 + y)`, `NA` for weights at or below `-1`),
  `standardized_weight_x`, `standardized_weight_y` (centered and scaled
  by each matrix's standard deviation, `NA` for constant matrices), and
  `standardized_score_inflation` (their ratio). Unlike `rank_diff` and
  `percentile_diff` in
  [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md),
  rank and percentile differences here are absolute; ratios with a zero
  denominator are `NA`.

- `summary_metrics`: Data frame of 22 agreement measures with columns
  `category`, `metric`, and `value`.

- `network_metrics`: When `network = TRUE`, a data frame with columns
  `metric`, `x`, and `y` holding one row per network metric.

- `centrality_differences`, `centrality_correlations`: When `measures`
  is non-empty (empty data frames if no names are valid), tables of
  node-level values (`state`, `centrality`, `x`, `y`, `difference`) and
  per-measure correlations.

## Details

Agreement measures, scalings, and edge metrics match
[`tna::compare()`](https://sonsoles.me/tna/reference/compare.html)
(version 1.5.4 and later) numerically. The distance correlation is that
of Szekely, Rizzo and Bakirov (2007), `NA` when one network is constant,
and the RV coefficient that of Robert and Escoufier (1976).

Directionality comes from each network's own directed setting. A rebuilt
`tna` model uses the directed setting of its resulting network.
Matrices, and `cograph` networks without a directed setting, are treated
as directed if asymmetric and as undirected if symmetric, after their
rows and columns are matched by node name.

## Measures

The names below are those in the `metric` column of `summary_metrics`.
Every measure uses all cells of the two weight matrices after `scaling`,
including self-loops and edges with weight `0`. An undirected edge
between two nodes fills two cells and counts twice.

When both inputs list the nodes in the same order, exchanging `x` and
`y` changes only `Rel. Mean Abs. Diff.` and `CV Ratio`. The four
correlations are `NA` when all weights of one network are equal.

**Weight deviations** summarize the typical and extreme sizes of
edge-by-edge differences between the two inputs, except for `CV Ratio`,
which compares their spread. The first four keep the scale of the
weights, so large values can reflect either large discrepancies or
generally large weights. The last two are ratios without a unit.

- `Mean Abs. Diff.`: The arithmetic average of the absolute edge
  differences, in the units of the weights, starting at `0` for
  identical weights. Larger values indicate greater average discrepancy,
  and it can be pulled upward by a few large edge differences.

- `Median Abs. Diff.`: The middle value of the absolute edge
  differences, in the units of the weights, starting at `0` for
  identical weights. It reflects the typical edge difference without
  being heavily shifted by a few extreme edges, so a small value does
  not rule out large differences. It is also `0` for different networks
  when more than half of the cells are equal, which is common when most
  edges are absent from both.

- `RMS Diff.`: The square root of the mean squared edge difference, in
  the units of the weights, starting at `0` for identical weights.
  Because squaring magnifies large gaps, it penalizes isolated large
  discrepancies more than `Mean Abs. Diff.` does.

- `Max Abs. Diff.`: The largest absolute difference among all compared
  edges, in the units of the weights, starting at `0` for identical
  weights. It marks the worst-case gap, so it should not be read as how
  far most edges are apart.

- `Rel. Mean Abs. Diff.`: The mean absolute edge difference divided by
  the mean absolute weight of `y`, starting at `0` for identical weights
  (`NA` when all weights of `y` are zero). A value of `0.2` means that
  the edges differ on average by 20% of the average weight in `y`. It
  can exceed `1`, and it changes when `x` and `y` are exchanged because
  `y` anchors the denominator.

- `CV Ratio`: The coefficient of variation of the weights in `x` divided
  by that of the weights in `y`, where the coefficient of variation is
  the standard deviation divided by the mean. Values above `1` mean that
  the weights of `x` vary more relative to their mean, and exchanging
  `x` and `y` gives the reciprocal. It compares relative spread rather
  than edge-by-edge agreement, so a ratio near `1` does not mean the two
  networks have the same edges. With negative weights a mean can be
  close to zero or negative, and the ratio is then hard to interpret. It
  is `NA` when the mean of `x` is zero or all weights of `y` are equal.

**Correlations** measure whether the edges that are strong in one
network are also strong in the other. They do not depend on the size of
the weights: two networks can correlate at 1 while every edge is twice
as strong in one of them.

**Pearson.** The linear correlation between the edge weights of the two
networks, from -1 to 1. A few very strong edges can largely determine
it.

**Spearman.** The correlation between the ranks of the edge weights,
from -1 to 1. It is high when the edges have a similar order of strength
in both networks, and it is less affected by a few very strong edges
than Pearson.

**Kendall.** The share of pairs of edges that have the same order in
both networks minus the share that have the opposite order, with a
correction for ties, from -1 to 1. It is usually smaller than Spearman
for the same networks, so the two should not be compared with each
other.

**Distance.** The distance correlation (Székely et al., 2007), from 0
to 1. It also detects relations that are not linear. It has no sign, so
a high value does not show whether strong edges in one network are
strong or weak in the other.

**Dissimilarities** express how far apart the two networks are, so
higher numbers mean less alike and `0` means identical weights.
`Bray-Curtis` is a proportion. The other four depend on the size of the
network, which makes them hard to compare across networks with different
numbers of nodes.

- `Euclidean`: The straight-line distance between the two sets of edge
  weights, which is the square root of the sum of the squared edge
  differences, in the units of the weights. Larger values indicate
  greater separation, and it grows with the number of nodes even when
  the average difference per edge stays constant.

- `Manhattan`: The sum of the absolute differences across all edges, in
  the units of the weights. It adds the differences without squaring
  them, and it cannot be compared directly across networks with
  different numbers of nodes.

- `Canberra`: The sum of the relative differences of the edges, where
  each absolute difference is divided by the sum of the two absolute
  weights. Each edge contributes between `0` and `1`, and an edge that
  is present in only one network contributes `1` whatever its weight.
  Edges absent from both networks contribute nothing, so the largest
  possible value is the number of edges present in at least one network.
  It weights small edges as strongly as large ones, so tiny differences
  on near-zero edges can inflate it even when major edges agree.

- `Bray-Curtis`: The sum of the absolute edge differences divided by the
  sum of all absolute weights in both networks, from `0` to `1` (`NA`
  when all weights in both networks are zero). Values near `0` indicate
  close agreement, and `1` means that no edge has weights of the same
  sign in both networks. It is not a true metric distance because it can
  violate the triangle inequality.

- `Frobenius`: The `Euclidean` value divided by the square root of half
  the number of nodes, `sqrt(n / 2)`, in the units of the weights. Lower
  values indicate closer agreement. Because of this division, it should
  not be read as an unscaled Frobenius distance, and it still grows with
  the number of nodes when the average difference per edge stays
  constant.

**Similarities** measure how much weight or structure the two networks
share, where higher values indicate closer alignment and `1` is the
maximum. Zero or missing values can arise whenever one or both networks
have no non-zero weight. `Jaccard`, `Dice` and `Overlap` use absolute
weights, so they do not distinguish positive from negative edges.

- `Cosine`: The cosine of the angle between the two sets of edge
  weights, from `-1` to `1` (`NA` when all weights of either network are
  zero). It is `1` when the weights of one network are a positive
  multiple of those of the other, so it ignores overall differences in
  magnitude. Negative values indicate opposite signs and can occur only
  with negative weights. Without negative weights it runs from `0` to
  `1`, and `0` means that the networks have no edge in common.

- `Jaccard`: The weight that the two networks share divided by the
  weight that they cover together, from `0` to `1` (`NA` when all
  weights in both networks are zero). The shared weight of an edge is
  the smaller of its two absolute weights, and the covered weight is the
  larger. It falls below `1` when the same edges are present with
  different weights, so it is not the proportion of edges in common.

- `Dice`: Twice the weight that the two networks share divided by the
  sum of all absolute weights in both networks, from `0` to `1` (`NA`
  when all weights in both networks are zero). It behaves like `Jaccard`
  but gives more weight to the shared part, so it is never lower than
  `Jaccard` on the same pair, and the two should not be compared with
  each other.

- `Overlap`: The weight that the two networks share divided by the total
  absolute weight of the network with the smaller total, from `0` to `1`
  (`NA` when all weights of either network are zero). A value of `1`
  means that no edge of the network with the smaller total is stronger
  than the same edge in the other network. A high score can therefore
  occur even when the other network has many extra edges.

- `RV`: The RV coefficient of Robert and Escoufier (1976), from `0` to
  `1`, which compares the two networks by how similar their nodes are to
  one another in their outgoing weights. Values closer to `1` indicate
  that the same nodes resemble each other in both networks. It does not
  show that the edges are the same, because it is also `1` when all
  weights of one network are shifted by a constant, multiplied or
  reversed in sign. It is `NA` when all nodes of a network have the same
  outgoing weights.

**Pattern agreements** check whether the weights have the same local
order or the same sign in the two networks. They summarize qualitative
consistency rather than how large the weights are. Their category in
`summary_metrics` is `Pattern Similarities`.

- `Rank Agreement`: The proportion of comparisons between neighboring
  rows of the weight matrix that have the same result in both networks,
  from `0` to `1` (`NA` when there is only one node). For each target
  node, the weight from one source node is compared with the weight from
  the next source node. The two networks agree when both weights rise,
  both fall or both stay equal. It does not compare the ranks of all
  edges, and its value depends on the order of the nodes in `x`.

- `Sign Agreement`: The proportion of edges whose weights are both
  positive, both negative or both zero in the two networks, from `0` to
  `1`. Values near `1` indicate consistent signs across edges. Edges
  absent from both networks count as agreement, so networks with few
  edges can score high without sharing any edge. Without negative
  weights it only shows whether the same edges are present.

## References

Szekely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and
testing dependence by correlation of distances. *The Annals of
Statistics*, 35(6), 2769-2794.
[doi:10.1214/009053607000000505](https://doi.org/10.1214/009053607000000505)

Robert, P., & Escoufier, Y. (1976). A unifying tool for linear
multivariate statistical methods: The RV-coefficient. *Journal of the
Royal Statistical Society, Series C (Applied Statistics)*, 25(3),
257-265. [doi:10.2307/2347233](https://doi.org/10.2307/2347233)

## Examples

``` r
nets <- build_network(group_regulation_long, method = "relative",
                      actor = "Actor", action = "Action", time = "Time",
                      group = "Achiever")
compare_model(nets)
#> Network comparison
#> ==================
#> Summary metrics:
#>              category               metric   value
#>     Weight Deviations      Mean Abs. Diff. 0.03225
#>     Weight Deviations    Median Abs. Diff. 0.01813
#>     Weight Deviations            RMS Diff. 0.05217
#>     Weight Deviations       Max Abs. Diff.  0.2103
#>     Weight Deviations Rel. Mean Abs. Diff.  0.2902
#>     Weight Deviations             CV Ratio   1.103
#>          Correlations              Pearson  0.9211
#>          Correlations             Spearman  0.9153
#>          Correlations              Kendall  0.7672
#>          Correlations             Distance  0.9156
#>       Dissimilarities            Euclidean  0.4695
#>       Dissimilarities            Manhattan   2.612
#>       Dissimilarities             Canberra   19.76
#>       Dissimilarities          Bray-Curtis  0.1451
#>       Dissimilarities            Frobenius  0.2213
#>          Similarities               Cosine   0.954
#>          Similarities              Jaccard  0.7466
#>          Similarities                 Dice  0.8549
#>          Similarities              Overlap  0.8549
#>          Similarities                   RV  0.8983
#>  Pattern Similarities       Rank Agreement  0.8194
#>  Pattern Similarities       Sign Agreement  0.9383
#> 
#> Network metrics (x vs y):
#>                       metric       x       y
#>                   Node Count       9       9
#>                   Edge Count      76      75
#>              Network Density       1       1
#>                Mean Distance 0.04229 0.05596
#>            Mean Out-Strength       1       1
#>              SD Out-Strength       0       0
#>             Mean In-Strength       1       1
#>               SD In-Strength  0.9141  0.7186
#>              Mean Out-Degree   8.444   8.333
#>                SD Out-Degree    1.13   0.866
#>  Centralization (Out-Degree) 0.04688  0.0625
#>   Centralization (In-Degree) 0.04688  0.0625
#>                  Reciprocity  0.9565  0.9412
```
