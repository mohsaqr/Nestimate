# Tabulate item loadings of a psychometric MCML fit

`item_loadings()` returns the item diagnostic table from a
[`build_mcml_pc()`](https://pak.dynasite.org/Nestimate/reference/build_mcml_pc.md)
fit. It shows how strongly each item connects to its own cluster, how
much weight it carries into the cluster score, and whether it connects
more strongly to some other cluster.

## Usage

``` r
item_loadings(x, ...)

# S3 method for class 'mcml_pc'
item_loadings(x, misfit = NULL, ...)
```

## Arguments

- x:

  A fitted object returned by
  [`build_mcml_pc()`](https://pak.dynasite.org/Nestimate/reference/build_mcml_pc.md).
  It must contain a node-level item loading table.

- ...:

  Ignored.

- misfit:

  Filters which items are returned. The default `NULL` returns every
  item, `TRUE` keeps only items whose strongest cross-cluster link
  exceeds their own-cluster loading, and `FALSE` keeps only items that
  match their assigned cluster; it must be a single non-missing logical
  value or `NULL`.

## Value

A data frame with one row per selected item and these columns:

- `node`: Item identifier.

- `cluster`: Assigned cluster label.

- `loading`: Mean absolute connection to other members of the same
  cluster, signed by the leading eigenvector of that cluster's block.
  When the fit was built with `signed = FALSE`, it has no sign.

- `weight`: Weight in the cluster score, or the item's strength weight
  for a descriptive aggregation. The weights of a cluster sum to `1`.

- `sign`: `+1`, or `-1` for a reverse-keyed item. Under a weighting that
  carries its own signs, this column holds the sign actually used, which
  can differ from the sign of `loading`.

- `max_cross`: Strongest mean absolute connection to any other cluster.

- `cross_cluster`: Cluster that supplies `max_cross`.

- `misfit`: Logical indicator of whether the item is flagged for misfit.

## Details

These values are network loadings computed from the node-level network,
not factor loadings. An item flagged as `misfit` links more strongly to
another cluster than to its own, which is evidence that it is assigned
to the wrong cluster. Every aggregation of the fit inherits that
assignment. A `sign` of `-1` marks an item treated as reverse-keyed. A
lone item in a cluster has loading `0`, weight `1`, and is never
flagged.

## See also

[`build_mcml_pc()`](https://pak.dynasite.org/Nestimate/reference/build_mcml_pc.md)
to fit the model,
[`loading_stability()`](https://pak.dynasite.org/Nestimate/reference/loading_stability.md)
to check resampling stability, and
[`composites()`](https://pak.dynasite.org/Nestimate/reference/composites.md)
for the resulting scores.

## Examples

``` r
set.seed(1)
f <- stats::rnorm(200)
g <- stats::rnorm(200)
df <- data.frame(a1 = f + stats::rnorm(200), a2 = f + stats::rnorm(200),
                 a3 = f + stats::rnorm(200), b1 = g + stats::rnorm(200),
                 b2 = g + stats::rnorm(200), b3 = g + stats::rnorm(200))
clusters <- list(A = c("a1", "a2", "a3"), B = c("b1", "b2", "b3"))
fit <- build_mcml_pc(df, clusters, aggregation = "loadings",
                     method = "cor")
item_loadings(fit)
#>   node cluster   loading    weight sign  max_cross cross_cluster misfit
#> 1   a1       A 0.4535516 0.3288962    1 0.02471784             B  FALSE
#> 2   a2       A 0.4572043 0.3315450    1 0.04824045             B  FALSE
#> 3   a3       A 0.4682554 0.3395588    1 0.05652080             B  FALSE
#> 4   b1       B 0.5363571 0.3493775    1 0.05405353             A  FALSE
#> 5   b2       B 0.4977645 0.3242387    1 0.01233061             A  FALSE
#> 6   b3       B 0.5010576 0.3263838    1 0.06309494             A  FALSE
item_loadings(fit, misfit = TRUE)
#> [1] node          cluster       loading       weight        sign         
#> [6] max_cross     cross_cluster misfit       
#> <0 rows> (or 0-length row.names)
```
