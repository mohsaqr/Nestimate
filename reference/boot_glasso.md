# Bootstrap a graphical lasso network

`boot_glasso()` assesses how accurately an EBIC graphical lasso network
is estimated and how stable its centralities are by resampling
observations (Epskamp, Borsboom, & Fried, 2018). A single call runs two
procedures. The nonparametric bootstrap gives percentile intervals and
inclusion probabilities for every edge, intervals for each node's
centralities and predictability, and bootstrap difference tests for
every pair of edges and nodes. The case-dropping bootstrap gives the
correlation-stability (CS) coefficient for each centrality measure. The
function accepts raw data or a network built with `method = "glasso"`.

An edge interval shows how precisely an edge weight is estimated across
resamples. A wide interval means the weight changes substantially
between samples. Because the lasso shrinks estimates toward zero,
Epskamp et al. (2018) caution that these intervals do not test whether
an edge differs from zero. The thresholded network and the significant
count in [`print()`](https://rdrr.io/r/base/print.html) still read them
that way, while inclusion probability summarizes how often an edge is
non-zero in a separate calculation. The CS-coefficient is the largest
proportion of cases that can be dropped while more than 95% of
subsamples keep a correlation above 0.7 with the original centralities.
Epskamp et al. (2018) recommend values not below 0.25 and preferably
above 0.5 before interpreting centrality order, and
[`print()`](https://rdrr.io/r/base/print.html) labels the values
accordingly. Pairwise difference tests are not adjusted for multiple
comparisons.

## Usage

``` r
boot_glasso(
  x,
  iter = 1000L,
  cs_iter = 500L,
  cs_drop = seq(0.1, 0.9, by = 0.1),
  alpha = 0.05,
  gamma = 0.5,
  nlambda = 100L,
  centrality = c("strength", "expected_influence", "betweenness", "closeness"),
  centrality_fn = NULL,
  cor_method = "pearson",
  ncores = 1L,
  seed = NULL
)

# S3 method for class 'boot_glasso'
print(x, ...)

# S3 method for class 'boot_glasso'
summary(object, type = "edges", ...)

# S3 method for class 'boot_glasso'
plot(x, type = "edges", measure = NULL, ...)
```

## Arguments

- x:

  Input for `boot_glasso()`,
  [`print()`](https://rdrr.io/r/base/print.html), or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). For
  `boot_glasso()`, supply a data frame or numeric matrix with one row
  per observation and one column per variable, cleaned as in
  [`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md).
  Non-numeric columns and a column named `rid` are set aside; columns
  with non-syntactic names, all-missing columns, constant columns, and
  rows with missing values are dropped with a message. The data must
  have at least 2 variables, at least 3 complete rows, and more rows
  than variables. A square symmetric matrix with matching row and column
  names is treated as a correlation or covariance matrix and rejected
  because it has no observations to resample. Alternatively, supply a
  network object built with `method = "glasso"`, whose stored data are
  resampled. Any `gamma`, `nlambda`, or `cor_method` stored in the
  network's parameters replaces the matching argument, and its
  `lambda.min.ratio`, `penalize.diagonal`, `refit`, and `threshold`
  settings are also used. For an unscaled network, the network's own
  threshold is applied too, so `original_pcor` matches its weights and
  every resample is thresholded alike. For a scaled network,
  `original_pcor` holds the partial correlations before scaling. Other
  network types are rejected. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), supply a
  result of `boot_glasso()`.

- iter:

  Number of nonparametric bootstrap resamples, at least `2`. The default
  is `1000L`.

- cs_iter:

  Total number of case-dropping iterations, at least `1`. The default is
  `500L`. Following `bootnet`, each iteration draws one proportion from
  `cs_drop` at random, so iterations spread across `cs_drop` (about
  `cs_iter / length(cs_drop)` each) rather than repeating `cs_iter`
  times at each proportion.

- cs_drop:

  Proportions of cases to drop in the case-dropping bootstrap, each
  strictly between `0` and `1`. The default is
  `seq(0.1, 0.9, by = 0.1)`.

- alpha:

  Significance level used for percentile intervals and difference tests,
  defaulting to `0.05`. Intervals run from the `alpha / 2` to the
  `1 - alpha / 2` quantile.
  [`print()`](https://rdrr.io/r/base/print.html) and the `"edge_diff"`
  and `"centrality_diff"` plots mark difference-test p-values below
  `alpha` as differing.

- gamma:

  EBIC hyperparameter controlling sparsity, defaulting to `0.5`. Larger
  values produce sparser networks. For a network object, the network's
  own value is used (or the estimator's default if none is stored), and
  a different argument is ignored with a warning.

- nlambda:

  Number of lambda values in the regularisation path, at least `2`. The
  default is `100L`. For a network object, the network's own value is
  used as described for `gamma`.

- centrality:

  Centrality measures to compute, defaulting to
  `c("strength", "expected_influence", "betweenness", "closeness")`.
  Strength sums absolute edge weights; expected influence sums signed
  edge weights; betweenness and closeness use shortest paths with
  distance `1 / |weight|`. Without `centrality_fn`, names may be
  abbreviated. Any other name requires `centrality_fn` to compute it,
  while built-in measures are still computed internally.

- centrality_fn:

  Function for custom centrality measures beyond the four built-in ones,
  defaulting to `NULL`. It receives the partial correlation matrix and
  returns a named list of centrality vectors, such as
  `list(my_metric = ...)`. Any measure in `centrality` that is neither
  built in nor returned by `centrality_fn` is rejected.

- cor_method:

  Correlation method, one of `"pearson"` (default), `"spearman"`, or
  `"kendall"`. For a network object, the network's own value is used as
  described for `gamma`.

- ncores:

  Number of cores for resampling through
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html),
  which forks the R process, defaulting to `1L` (sequential). On
  Windows, only `1` is supported; larger values are rejected.

- seed:

  Optional numeric seed for reproducible resampling, defaulting to
  `NULL` (current random stream). The session's random state is restored
  before returning. With `ncores > 1`, resamples are reproducible only
  under `RNGkind("L'Ecuyer-CMRG")`.

- ...:

  Additional arguments for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), ignored by
  the other views and by [`print()`](https://rdrr.io/r/base/print.html)
  and [`summary()`](https://rdrr.io/r/base/summary.html). For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
  `type = "edge_diff"` or `"centrality_diff"`, `order` may be `"sample"`
  (default, sorting edges by absolute weight or nodes by centrality) or
  `"id"` (alphabetical). For `type = "edge_diff"`, `pos_color` (default
  `"#C0392B"`) and `neg_color` (default `"#2C6E8A"`) set fills where the
  x-axis edge has a larger or smaller mean bootstrap weight than the
  y-axis edge.

- object:

  A result of `boot_glasso()` passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- type:

  Output or plot type. For
  [`summary()`](https://rdrr.io/r/base/summary.html), choose `"edges"`
  (default, edge intervals sorted by decreasing absolute weight),
  `"centrality"` (centrality intervals), `"cs"` (case-dropping table),
  `"predictability"` (predictability intervals), or `"all"` (all four
  together). For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), choose
  `"edges"` (default, weights and intervals), `"stability"` (mean
  correlation against drop proportion with a dashed line at `0.7`),
  `"edge_diff"` (heatmap of mean bootstrap edge differences, faint when
  non-significant at `alpha` and starred when significant, with weights
  on the diagonal), `"centrality_diff"` (heatmap of node differences on
  `measure`, with values on the diagonal), or `"inclusion"` (edge
  inclusion probabilities with a dashed line at `0.5`).

- measure:

  Centrality measure compared in `plot(..., type = "centrality_diff")`,
  defaulting to `NULL` (the first computed measure). Names may be
  abbreviated.

## Value

A bootstrap result. [`print()`](https://rdrr.io/r/base/print.html)
reports data dimensions, `alpha`, `gamma`, edges whose interval excludes
zero, mean inclusion probability, failed resamples when any occur, each
measure's CS-coefficient and label, differing edge pairs, and timing; it
returns `x` invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
for `type = "edges"` (`edge_ci` sorted by decreasing absolute weight),
`"cs"` (`cs_data`), or `"predictability"` (`predictability_ci`), a named
list of data frames for `"centrality"` (`centrality_ci`), or a named
list of all four for `"all"`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` object, drawn when the call is made at the top level;
`"edge_diff"` is not available when the test was skipped for more than
`500` edges.

The object contains these fields:

- `original_pcor`: Partial correlation matrix of the original data.

- `original_precision`: Precision matrix of the original data.

- `original_centrality`: Named list of centrality vectors for the
  original data.

- `original_predictability`: Named vector of each node's R-squared in
  the original data.

- `edge_ci`: Data frame with columns `edge`, `weight`, `ci_lower`,
  `ci_upper`, and `inclusion`.

- `edge_inclusion`: Named vector of edge inclusion probabilities.

- `thresholded_pcor`: Partial correlation matrix with edges whose
  interval includes zero set to `0`.

- `centrality_ci`: Named list of data frames with columns `node`,
  `value`, `ci_lower`, and `ci_upper`.

- `cs_coefficient`: Named vector of CS-coefficients by centrality
  measure.

- `cs_data`: Data frame with columns `drop_prop`, `measure`, `mean_cor`,
  `prop_above` (share of iterations at that proportion correlating above
  `0.7`), and `n_samples` (the iterations that drew that proportion),
  one row per proportion and measure.

- `edge_diff_p`: Symmetric matrix of edge-difference p-values, or `NULL`
  when the network has more than `500` edges.

- `centrality_diff_p`: Named list of symmetric matrices of
  node-difference p-values.

- `predictability_ci`: Data frame with columns `node`, `r2`, `ci_lower`,
  and `ci_upper`.

- `boot_edges`: Matrix of bootstrap edge weights with `iter` rows and
  one column per edge.

- `boot_centrality`: Named list of matrices of bootstrap centralities,
  each `iter` by `p`.

- `boot_predictability`: Matrix of bootstrap R-squared values, `iter` by
  `p`.

- `nodes`: Node names.

- `n`: Sample size.

- `p`: Number of variables.

- `iter`, `cs_iter`, `cs_drop`, `alpha`, `gamma`, `nlambda`: Settings
  used.

- `centrality_measures`: Centrality measures computed.

- `cor_method`: Correlation method used.

- `lambda_path`: Lambda path used for every fit.

- `lambda_selected`: Lambda selected on the original data.

- `n_failed`, `cs_n_failed`: Counts of failed bootstrap and
  case-dropping resamples excluded from summaries.

- `timing`: Named vector of elapsed seconds (`total`, `phase1`,
  `bootstrap`, `case_drop`, `statistics`).

## Details

### Workflow and estimation

The function was written as a faster, single-call alternative to running
`bootnet` several times. A network object is estimated with its stored
`params` (`lambda.min.ratio`, `penalize.diagonal`, `refit`), while raw
data use
[`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md)
defaults (smallest lambda `0.01` times the largest, no diagonal penalty,
the selected penalty re-solved exactly, no unregularised refit). The
lambda path is computed once from the original correlation matrix and
reused across every resample under the same settings. Penalties are
chosen on that path by EBIC with `gamma`.

Strength sums a node's absolute edge weights, and expected influence
sums its signed weights. Betweenness and closeness use shortest paths
with distance `1 / |weight|`, computed without `igraph`. Node
predictability is `1 - 1 / Theta[i, i]`, where `Theta` is the precision
matrix, bounded between `0` and `1`.

### Case-dropping and difference tests

In the case-dropping bootstrap, each of the `cs_iter` iterations draws
one proportion from `cs_drop` at random, drops that share of rows, and
keeps `floor(n * (1 - proportion))` rows (at least `p + 1`) without
replacement. It correlates the subsample centralities with the original
ones using Pearson correlation; constant or non-finite centralities
score `0`.

Pairwise difference tests return the two-sided bootstrap p-value
`2 * min(P(d >= 0), P(d <= 0))` for the difference `d` between two edges
or nodes, capped at `1`, with ties counted in both tails. The
edge-difference test is skipped when a network has more than `500`
edges.

### Failed resamples

If a resample fails to estimate (for example, because a variable is
constant in that resample), it is kept as missing and excluded from
intervals and case-dropping results. Failures are counted in `n_failed`
and `cs_n_failed`, shown by
[`print()`](https://rdrr.io/r/base/print.html), and reported in a
warning.

## References

Epskamp, S., Borsboom, D., & Fried, E. I. (2018). Estimating
psychological networks and their accuracy: A tutorial paper. *Behavior
Research Methods* 50(1), 195-212.
[doi:10.3758/s13428-017-0862-1](https://doi.org/10.3758/s13428-017-0862-1)
(source of the CS-coefficient and of the case-dropping, edge-difference
and centrality-difference procedures reproduced here.)

## See also

`build_network`, `bootstrap_network`

## Examples

``` r
set.seed(1)
dat <- as.data.frame(matrix(rnorm(60), ncol = 3))
net <- build_network(dat, method = "glasso")
bg <- boot_glasso(net, iter = 10, cs_iter = 5, centrality = "strength")
# \donttest{
set.seed(42)
mat <- matrix(rnorm(60), ncol = 4)
colnames(mat) <- LETTERS[1:4]
net <- build_network(as.data.frame(mat), method = "glasso")
# iter = 20 keeps the example fast; a real analysis uses 1000 or more.
boot <- boot_glasso(net, iter = 20, cs_iter = 10, seed = 42,
  centrality = c("strength", "expected_influence"))
print(boot)
#> GLASSO Bootstrap (20 iterations, 10 case-drop iterations)
#>   Data: 15 x 4  |  Alpha: 0.05  |  Gamma: 0.50
#>   Edges: 0/6 significant (CI excludes zero)
#>   Mean inclusion probability: 0.34
#> 
#>   Centrality Stability (CS-coefficient):
#>     strength:              0.00 [Unstable]
#>     expected_influence:    0.00 [Unstable]
#> 
#>   Edge differences: 0/15 pairs significantly different
#>   Timing: 2.1s (bootstrap: 1.2s, case-drop: 0.8s)
summary(boot, type = "edges")
#>     edge weight    ci_lower  ci_upper inclusion
#> 1 A -- B      0 -0.11158199 0.2237159      0.35
#> 2 A -- C      0 -0.35185567 0.0000000      0.45
#> 3 B -- C      0 -0.30946900 0.2065199      0.25
#> 4 A -- D      0  0.00000000 0.3570903      0.50
#> 5 B -- D      0 -0.15048304 0.3105727      0.35
#> 6 C -- D      0 -0.03724162 0.1787669      0.15
# }
```
