# Compare clusterings across k, dissimilarities and methods

`cluster_choice()` runs
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
on the same sequences for every combination of cluster counts,
dissimilarities, and clustering algorithms. It returns one row per fit
with the average silhouette width, mean within-cluster distance, and
cluster-size balance. This function is the distance-based counterpart to
[`compare_mmm()`](https://pak.dynasite.org/Nestimate/reference/compare_mmm.md),
which compares mixtures of Markov chains across cluster counts. Setting
`dissimilarity = "all"` or `method = "all"` expands that argument to
every supported option.

The silhouette (Rousseeuw, 1987) compares each sequence's mean distance
to its own cluster with its mean distance to the nearest other cluster.
Values near `1` mean the sequence sits well inside its cluster. Values
near `0` mean it lies between two clusters, and values below `0` mean it
is closer to another cluster. Rows that share a dissimilarity compare
cluster counts and algorithms on one distance scale. Across different
dissimilarities, silhouettes and within-cluster distances rest on
different distances and compare less directly.

The table marks the row with the highest silhouette, but that mark is
not a decision by itself. A high silhouette can accompany a cluster with
very few sequences, so you should also check `min_size` and
`size_ratio`. After choosing a configuration, fit it with
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
and inspect it with [`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), and
[`cluster_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/cluster_diagnostics.md).

## Usage

``` r
cluster_choice(
  data,
  k = 2:5,
  dissimilarity = "hamming",
  method = "ward.D2",
  ...
)

# S3 method for class 'cluster_choice'
print(x, digits = 3L, ...)

# S3 method for class 'cluster_choice'
summary(object, ...)

# S3 method for class 'cluster_choice'
plot(
  x,
  type = c("auto", "lines", "bars", "heatmap", "tradeoff", "facet"),
  abbrev = FALSE,
  combined = TRUE,
  ...
)
```

## Arguments

- data:

  The sequences passed unchanged to
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md).
  It accepts any input that
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  accepts, such as a wide data frame of sequences or a network built
  from sequences.

- k:

  The cluster counts to evaluate, defaulting to `2:5`. Each entry must
  be a finite whole number, and
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  also requires each count to be at least `2` and at most the number of
  sequences minus `1`.

- dissimilarity:

  The dissimilarity measures to evaluate, defaulting to `"hamming"`.
  Passing `"all"` expands to `"hamming"`, `"osa"`, `"lv"`, `"dl"`,
  `"lcs"`, `"qgram"`, `"cosine"`, `"jaccard"`, and `"jw"`, and it can
  appear alongside named measures without duplicating fits.

- method:

  The clustering algorithms to evaluate, defaulting to `"ward.D2"`,
  whereas
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  defaults to `"pam"`. Passing `"all"` expands to `"pam"`, `"ward.D2"`,
  `"ward.D"`, `"complete"`, `"average"`, `"single"`, `"mcquitty"`,
  `"median"`, and `"centroid"`.

- ...:

  Additional arguments forwarded to
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  for every fit: `weighted`, `lambda`, `q`, `p`, `seed`, `na_syms`,
  `covariates`, and `estimator`. Any other name is refused. Setting
  `weighted = TRUE` works only with `dissimilarity = "hamming"` and
  stops before fitting if any other dissimilarity is in the sweep. The
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods do
  not accept extra arguments.

- x:

  A `cluster_choice()` result passed to
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- digits:

  The number of decimal places shown for silhouette, within-cluster
  distance, and size ratio in
  [`print()`](https://rdrr.io/r/base/print.html), defaulting to `3`. It
  must be a single non-negative whole number.

- object:

  A `cluster_choice()` result passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- type:

  The plot layout for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), chosen from
  `"auto"` (default), `"lines"`, `"bars"`, `"heatmap"`, `"tradeoff"`,
  and `"facet"`. A layout that does not match the swept settings or a
  single-configuration table is rejected.

- abbrev:

  Whether [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  shortens dissimilarity and method labels on axes, point labels, and
  legends, defaulting to `FALSE`. For example, `"hamming"` becomes
  `"ham"` and `"ward.D2"` becomes `"wD2"`.

- combined:

  Controls how `plot(type = "facet")` returns its panels, defaulting to
  `TRUE`. When `TRUE`, it draws one panel per method in one plot; when
  `FALSE`, it returns a named list of single-method plots instead, and
  other plot types ignore it after checking that it is a single logical
  value.

## Value

The function returns a data frame with one row per combination. Calling
[`print()`](https://rdrr.io/r/base/print.html) prints the table with
only the varying sweep columns, marks the highest silhouette row with
`<-- best`, and returns `x` invisibly. Calling
[`summary()`](https://rdrr.io/r/base/summary.html) returns the full
table as a plain data frame with a character `best` column set to
`"silhouette"` on that row. Calling
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
requested `ggplot2` figure and returns it invisibly, except that
`type = "facet"` with `combined = FALSE` returns the named list of plots
invisibly without drawing.

- `k`, `dissimilarity`, `method`: Identify the clustering configuration
  for each row.

- `silhouette`: Gives the average silhouette width across all sequences
  from
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  (computed by
  [`cluster::pam()`](https://rdrr.io/pkg/cluster/man/pam.html) for
  `"pam"` and by
  [`cluster::silhouette()`](https://rdrr.io/pkg/cluster/man/silhouette.html)
  otherwise).

- `mean_within_dist`: Gives the average within-cluster distance weighted
  by cluster size, counting single-member clusters as `0`, in the row's
  dissimilarity units.

- `min_size`, `max_size`, `size_ratio`: Give the smallest cluster size,
  the largest cluster size, and their ratio `max_size / min_size`.

## Details

### Grid order and swept axes

The returned table varies `k` fastest, then `dissimilarity`, then
`method`. The function records which of those three arguments have more
than one value as the swept settings.

### Plot types

Plots display the computed metrics only; they add no best marker and no
recommendation. At least one of `k`, `dissimilarity`, or `method` must
vary before [`plot()`](https://rdrr.io/r/graphics/plot.default.html) can
draw anything.

- `"auto"`: Chooses `"lines"` when `k` varies with at most one other
  setting, `"bars"` when only `dissimilarity` or only `method` varies,
  `"heatmap"` when both vary at one `k`, and `"facet"` when all three
  vary.

- `"lines"`: Plots silhouette across `k` with one line per value of the
  other swept setting. When only `k` varies, `mean_within_dist` appears
  as a second line on the same axis; when all three vary, lines follow
  `dissimilarity` and the methods share them, so use `"facet"` instead.
  It needs `k` to vary.

- `"bars"`: Draws horizontal bars of silhouette sorted by value, with
  numeric labels, per value of the swept setting or per combination when
  several vary.

- `"heatmap"`: Draws tiles of silhouette over `dissimilarity` and
  `method` with printed values. It needs both to vary and is intended
  for a single `k`.

- `"tradeoff"`: Plots silhouette against `size_ratio` and labels each
  point with its swept settings.

- `"facet"`: Plots silhouette across `k` with one line per dissimilarity
  and one panel per method. It needs all three to vary.

## References

Rousseeuw, P. J. (1987). Silhouettes: A graphical aid to the
interpretation and validation of cluster analysis. *Journal of
Computational and Applied Mathematics*, 20, 53-65.
[doi:10.1016/0377-0427(87)90125-7](https://doi.org/10.1016/0377-0427%2887%2990125-7)

## See also

`build_clusters`, `compare_mmm` for the model-based equivalent,
`cluster_diagnostics` for the post-fit diagnostic surface on a single
clustering.

## Examples

``` r
seqs <- data.frame(V1 = sample(c("A","B","C"), 40, TRUE),
                   V2 = sample(c("A","B","C"), 40, TRUE))
cluster_choice(seqs, k = 2:4)
#> Cluster Choice (sweep: k)
#> 
#>  k silhouette within_dist sizes    ratio best    
#>  2 0.403      0.995       [17, 23] 1.353         
#>  3 0.563      0.711       [11, 17] 1.545 <-- best
#>  4 0.541      0.553       [7, 12]  1.714         
# \donttest{
# Sweep dissimilarities at fixed k
cluster_choice(seqs, k = 3, dissimilarity = c("hamming", "lcs", "jaccard"))
#> Cluster Choice (sweep: dissimilarity)
#> 
#>  dissimilarity silhouette within_dist sizes    ratio best    
#>  hamming       0.563      0.711       [11, 17] 1.545 <-- best
#>  lcs           0.403      1.363       [9, 19]  2.111         
#>  jaccard       0.381      0.619       [5, 28]  5.600         

# Full grid of k x dissimilarity
cluster_choice(seqs, k = 2:4, dissimilarity = c("hamming", "lcs"))
#> Cluster Choice (sweep: k x dissimilarity)
#> 
#>  k dissimilarity silhouette within_dist sizes    ratio best    
#>  2 hamming       0.403      0.995       [17, 23] 1.353         
#>  3 hamming       0.563      0.711       [11, 17] 1.545 <-- best
#>  4 hamming       0.541      0.553       [7, 12]  1.714         
#>  2 lcs           0.368      1.709       [19, 21] 1.105         
#>  3 lcs           0.403      1.363       [9, 19]  2.111         
#>  4 lcs           0.519      1.044       [5, 19]  3.800         

# "all" sentinel
cluster_choice(seqs, k = 3, dissimilarity = "all")
#> Cluster Choice (sweep: dissimilarity)
#> 
#>  dissimilarity silhouette within_dist sizes    ratio best    
#>  hamming       0.563      0.711       [11, 17] 1.545         
#>  osa           0.463      0.714       [10, 17] 1.700         
#>  lv            0.563      0.711       [11, 17] 1.545         
#>  dl            0.463      0.714       [10, 17] 1.700         
#>  lcs           0.403      1.363       [9, 19]  2.111         
#>  qgram         0.381      1.237       [5, 28]  5.600         
#>  cosine        0.381      0.619       [5, 28]  5.600         
#>  jaccard       0.381      0.619       [5, 28]  5.600         
#>  jw            0.718      0.209       [12, 14] 1.167 <-- best
# }
```
