# Estimate the case-dropping stability of edge weights

`casedrop_reliability()` measures how stable a network's edge weights
stay when cases are dropped. It re-estimates the network on random
subsets that drop each proportion in `drop_prop` of the cases. Each
subset's edge vector is compared with the original edge vector.

The function reports a CS-coefficient for the edge weights. This is the
largest proportion of cases that can be dropped while the correlation
between original and re-estimated weights stays at or above `threshold`
in at least `certainty` of iterations (Epskamp, Borsboom, & Fried,
2018). It also records the mean, median, and largest absolute change in
edge weights.

Cases are sequences for a transition network and rows of the data for
other networks. For a
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
result built from an edge list, each row of the data is one transition,
so dropping cases drops edges. The function accepts a single network, a
grouped network, or a
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
result, and evaluates each network in turn.

This check complements
[`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md).
That function tests whether centrality rankings hold up, whereas
`casedrop_reliability()` tests the edge-weight structure itself. Because
the CS-coefficient can only be one of the values in `drop_prop`, and
smaller proportions need not pass, inspect the correlation across the
full grid with [`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). A high
correlation can still hide a large shift in a few edges, which
`max_abs_dev` reveals. Case-dropping shows that estimates do not rest on
a few cases, but it does not give an interval for a single edge; use
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
for that.

## Usage

``` r
casedrop_reliability(
  x,
  iter = 1000L,
  drop_prop = seq(0.1, 0.9, by = 0.1),
  threshold = 0.7,
  certainty = 0.95,
  method = c("spearman", "pearson", "kendall"),
  include_diag = FALSE,
  seed = NULL,
  target = c("auto", "existing", "all"),
  actor = NULL
)

# S3 method for class 'net_casedrop_reliability'
print(x, digits = 3, ...)

# S3 method for class 'net_casedrop_reliability'
summary(object, ...)

# S3 method for class 'net_casedrop_reliability_group'
print(x, ...)

# S3 method for class 'net_casedrop_reliability_group'
summary(object, drop_prop = NULL, ...)

# S3 method for class 'summary.net_casedrop_reliability_group'
print(x, ...)

# S3 method for class 'net_casedrop_reliability'
plot(x, combined = TRUE, ...)

# S3 method for class 'net_casedrop_reliability_group'
plot(
  x,
  metric = c("correlation", "mean_abs_dev", "median_abs_dev", "max_abs_dev"),
  ...
)
```

## Arguments

- x:

  The network to assess, or a result object for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). For
  `casedrop_reliability()`, supply a network that carries its data, a
  grouped network, or a
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  result (whose macro network and cluster networks are assessed one by
  one). A `tna` or `group_tna` model is rebuilt from its sequences
  first; see
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md).
  Networks without data, single-sequence or one-hot inputs without an
  actor or session, and latency networks are not accepted. Neither are
  networks built with `level`, `actor_weight`, or
  `scaling_scope = "all"`, nor
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  results that combine transitions by anything other than their sum.

- iter:

  The number of random subsets drawn for each drop proportion. It must
  be at least `2`, and the default is `1000`. Changing it alters the
  Monte Carlo precision of the summaries and CS-coefficient.

- drop_prop:

  The proportions of cases to drop, each strictly between `0` and `1`,
  in any order. The default is `seq(0.1, 0.9, by = 0.1)`. A proportion
  that drops zero cases (`floor(n_cases * p) == 0`) is skipped with a
  warning, leaves its metrics as `NA`, and counts as not passing. For
  [`summary()`](https://rdrr.io/r/base/summary.html) on a group result,
  this is the single proportion to report, and it must match one in the
  object's grid; the default is `NULL`, which selects the middle
  proportion of the grid (the lower of the two middle ones for an even
  number).

- threshold:

  The lowest correlation between original and re-estimated edge weights
  for an iteration to count as stable. It must lie between `0` and `1`,
  with default `0.7`. Raising it makes the CS-coefficient stricter.

- certainty:

  The share of all iterations at a proportion that must reach
  `threshold` to pass. It must lie between `0` and `1`, with default
  `0.95`. Iterations with undefined correlations or failed
  re-estimations count as not reaching `threshold`.

- method:

  The correlation used to compare edge vectors. `"spearman"` (default)
  compares ranks and resists large weight-scale differences; `"pearson"`
  compares magnitudes; `"kendall"` computes Kendall's tau.

- include_diag:

  Controls whether diagonal cells (self-loops) are included in the
  compared edge vector. The default is `FALSE`. Setting it to `TRUE`
  adds self-loop weights to the comparison.

- seed:

  A single numeric seed that makes subset draws reproducible without
  altering the session's random stream. The default is `NULL`. For
  grouped input and
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  results, every network starts from the same seed.

- target:

  Controls which matrix cells are compared, alongside `include_diag`.
  `"auto"` (default) uses `"existing"` for unscaled, unthresholded
  transition networks and `"all"` otherwise. `"existing"` keeps only
  cells that are non-zero in the original network; `"all"` keeps every
  non-missing cell, including zeros so newly appearing edges count.

- actor:

  Name of the column identifying the actor of each sequence, as in
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).
  It is looked up in the metadata of the network or in its wide sequence
  data, and it must be complete. Several names, outermost first, are
  nested levels, of which the outermost is dropped. The argument is
  available for transition networks (`relative`, `frequency`,
  `co_occurrence`), and whole actors are then dropped together; see
  Nested data and actor. The default is `NULL`, which drops individual
  sequences.

- digits:

  Number of decimal places shown in the metric table printed for a
  single result. The default is `3`.

- ...:

  Extra arguments passed to
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), which are
  ignored.

- object:

  A result returned by `casedrop_reliability()`, passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- combined:

  Controls layout in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for a single
  result. `TRUE` (default) draws a four-panel faceted plot; `FALSE`
  returns a named list of four single-panel plots invisibly.

- metric:

  The metric drawn by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for a group
  result. Choose from `"correlation"` (default), `"mean_abs_dev"`,
  `"median_abs_dev"`, or `"max_abs_dev"`.

## Value

A result object for a single network, or a named list with one result
per network for a grouped network or a
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
result. Printing a single result returns it invisibly after showing the
CS-coefficient and mean plus or minus SD tables;
[`summary()`](https://rdrr.io/r/base/summary.html) returns its `summary`
data frame; [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns a `ggplot` (or an invisible list of four plots when
`combined = FALSE`) that shows the mean across iterations as a line with
a band of plus and minus one standard deviation. For a group,
[`print()`](https://rdrr.io/r/base/print.html) shows a table of
`n_cases`, `n_edges`, and `CS`;
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per network, `n_edges`, and the columns `cor`,
`mean_abs_dev`, `median_abs_dev`, and `max_abs_dev`, each written as
`"mean +/- sd"` at the selected proportion;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws one curve
and band per network for the chosen metric.

Single results contain these fields:

- `cs`: Largest `drop_prop` passing `threshold` in at least `certainty`
  of iterations, `0` if none pass, or `NA` when the original edge
  weights are constant up to rounding error.

- `summary`: Data frame with one row per metric and drop proportion,
  containing `metric`, `drop_prop`, `mean`, `sd`, `median`, `mad`,
  `q025`, and `q975` of the metric over the iterations.

- `metrics`: Named list of four matrices (`mean_abs_dev`,
  `median_abs_dev`, `correlation`, `max_abs_dev`), each with `iter` rows
  and `length(drop_prop)` columns.

- `correlations`: Same matrix as `metrics$correlation`.

- `drop_prop`, `threshold`, `certainty`, `iter`, `method`,
  `include_diag`: The settings used for the run.

- `n_cases`: Number of cases resampled from: sequences for a transition
  network (actors when `actor` is set), and rows of the data otherwise.

- `actor`: Included only when `actor` is supplied, holding the actor
  column specification.

- `n_edges`: Number of cells compared under `target` and `include_diag`.

The resolved `target` is stored as the `target` attribute. When original
edge weights have zero variance, a warning is emitted and `cs`, summary
statistics, and metric matrices are `NA`. On correlation plots, a dashed
line marks `threshold`. Undefined results draw an explanatory panel for
single objects and are omitted and named in the caption for groups.

## Details

For each proportion `p` in `drop_prop`, the function draws `iter`
subsets of size `n_cases - floor(n_cases * p)` without replacement. Each
subset re-estimates the network using the input's method, scaling, and
threshold, then compares the selected cells against the original weight
matrix.

Transition networks precompute per-sequence counts once and sum them
over each subset. Other networks re-estimate from the subset of rows. If
re-estimation fails or drops a state label, that iteration records `NA`
and counts as below `threshold`. A warning gives the number of such
iterations.

With `target = "auto"`, unscaled and unthresholded transition networks
compare only non-zero original cells. Absent transitions cannot appear
in a subset, so shared zeros would inflate correlations. Association
networks and scaled or thresholded networks compare all non-missing
cells because dropping cases can turn a zero into a non-zero weight; set
`target = "existing"` to restrict them.

### Nested data and actor

Random case-dropping treats cases as independent. When sequences are
nested within actors, the remaining sequences of an actor stand in for
the dropped ones, and the CS-coefficient overstates the stability.
Supplying `actor` drops all sequences of a selected actor together,
matching `tna::estimate_cs(actor = )`. With one sequence per actor,
results match `actor = NULL`.

## References

Epskamp, S., Borsboom, D., & Fried, E. I. (2018). Estimating
psychological networks and their accuracy: A tutorial paper. *Behavior
Research Methods* 50(1), 195-212.
[doi:10.3758/s13428-017-0862-1](https://doi.org/10.3758/s13428-017-0862-1)

## See also

[`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md),
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

## Examples

``` r
set.seed(1)
seqs <- data.frame(
  V1 = sample(LETTERS[1:4], 30, TRUE),
  V2 = sample(LETTERS[1:4], 30, TRUE),
  V3 = sample(LETTERS[1:4], 30, TRUE)
)
net <- build_network(seqs, method = "relative")
es  <- casedrop_reliability(net, iter = 20, drop_prop = c(0.1, 0.3, 0.5),
                      seed = 1)
print(es)
#> Edge-weight Case-dropping Stability
#>   Cases (resampled)     : 30
#>   Edges assessed        : 12 (diagonal excluded)
#>   Iterations / prop     : 20
#>   Correlation method    : spearman
#>   CS-coefficient (r)    : 0.10  (threshold=0.70, certainty=0.95)
#> 
#> Model-level reliability across iterations (mean +/- sd per drop):
#>   drop_prop      p=0.1        p=0.3        p=0.5      
#>   mean|diff|      0.026+- 0.005   0.072+- 0.019   0.104+- 0.020
#>   median|diff|    0.019+- 0.008   0.062+- 0.020   0.087+- 0.016
#>   cor             0.938+- 0.035   0.790+- 0.148   0.688+- 0.198
#>   max|diff|       0.073+- 0.019   0.178+- 0.055   0.258+- 0.084
```
