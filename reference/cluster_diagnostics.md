# Collect the quality measures of a clustering

`cluster_diagnostics()` collects the quality measures of a clustering in
one object, laid out the same way whichever route produced the clusters.
It accepts a distance clustering from
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md),
a mixed Markov model from
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
or
[`cluster_mmm()`](https://pak.dynasite.org/Nestimate/reference/cluster_mmm.md),
a grouped network object built from one of them by
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)
or
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
or the clustering attribute of such a group. The function packages what
the fit already computed and adds only the per-cluster summaries the fit
does not store, without refitting. These are the silhouette means and
within-cluster distances for a distance clustering, and the
classification error within each cluster for a mixture.

For a distance clustering, it reports the average silhouette width
overall and per cluster, plus each cluster's mean within-cluster
distance. For a mixture model, it reports each cluster's average
posterior probability (AvePP) and mixing proportion, the overall average
posterior probability, normalised entropy, classification error, and the
log-likelihood with BIC, AIC, and ICL.

These measures describe how cleanly one solution separates sequences,
and none of them picks the number of clusters. Compare solutions with
[`cluster_choice()`](https://pak.dynasite.org/Nestimate/reference/cluster_choice.md)
for distance clustering or
[`compare_mmm()`](https://pak.dynasite.org/Nestimate/reference/compare_mmm.md)
for mixtures. Build cluster networks with
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
to see how they differ, and use
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
to check edge stability.

## Usage

``` r
cluster_diagnostics(x, ...)

# S3 method for class 'net_cluster_diagnostics'
print(x, digits = 3L, ...)

# S3 method for class 'net_cluster_diagnostics'
plot(x, type = NULL, ...)

# S3 method for class 'net_cluster_diagnostics'
summary(object, ...)
```

## Arguments

- x:

  The clustering object to inspect, or the diagnostics object for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). For
  `cluster_diagnostics()`, supply a distance clustering, a mixed Markov
  model, a grouped network carrying one of those clusterings, or a
  clustering attribute from such a group. A grouped network without a
  clustering, or another object type, is not accepted.

- ...:

  Unused in `cluster_diagnostics()`,
  [`print()`](https://rdrr.io/r/base/print.html), and
  [`summary()`](https://rdrr.io/r/base/summary.html), where extra
  arguments are rejected. In
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), extra
  arguments pass through to the clustering's own plotting method, such
  as `combined`.

- digits:

  Controls how many decimal places
  [`print()`](https://rdrr.io/r/base/print.html) shows for silhouette
  widths, distances, average posterior probabilities, entropy, and
  information criteria. It takes a non-negative whole number and
  defaults to `3`. Percentages always appear with one decimal place.

- type:

  Controls which view
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws by
  passing the choice to the clustering's own plotting method. The
  default is `NULL`, which draws `"silhouette"` for a distance
  clustering and `"posterior"` for a mixture. Distance clusterings also
  accept `"mds"`, `"heatmap"`, and `"predictors"` (see
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)),
  while mixtures accept `"covariates"` and also `"predictors"` when
  sourced from a clustering attribute (see
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)).

- object:

  The diagnostics object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

A diagnostics object containing the clustering summary and its source
fit. Printing it shows sequence and cluster counts (with method and
dissimilarity for distance fits, or state count for mixtures), overall
quality measures, mixture information criteria, one row per cluster, and
any covariates from the fit. Calling
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
clustering's own views without recomputing anything.

- `family`: Indicates `"distance"` or `"mmm"`.

- `k`, `n`, `sizes`: Give the number of clusters, the number of
  sequences, and the vector of cluster sizes.

- `per_cluster`: A data frame with one row per cluster whose columns
  depend on `family`. Distance fits include `cluster`, `size`, `pct`
  (cluster size as a percentage of all sequences), `mean_within_dist`
  (mean dissimilarity between member pairs, or `0` for a one-member
  cluster), and `sil_mean` (mean silhouette width). Mixture fits include
  `cluster`, `size`, `pct`, `mix_pct` (mixing proportion in percent),
  `avepp` (mean posterior probability over sequences assigned to the
  cluster), and `class_err_pct` (mean of `1` minus the largest posterior
  probability over those sequences, in percent).

- `overall`: A list of overall measures, containing `silhouette` for
  distance fits and `avepp_overall`, `entropy`, and
  `classification_error` (as a proportion) for mixtures.

- `ics`: A list with `BIC`, `AIC`, `ICL`, and `log_likelihood` for
  mixtures, or `NULL` for distance fits.

- `metadata`: Fit settings for the clustering. Distance fits record
  `method`, `dissimilarity`, `weighted`, `lambda`, `medoids`, and
  `covariates`; mixtures record `states`, `n_states`, `iterations`,
  `converged`, and `covariates`. In both families, `covariates` lists
  the design columns of the covariate logit rather than raw covariate
  names (for example, factor `grp` with levels `w`, `x`, `y`, `z` gives
  `"grpx"`, `"grpy"`, `"grpz"`). It is `NULL` without covariates and
  after a chi-square analysis (`estimator = "chisq"`), which fits no
  logit; raw names appear in the `variable` column of
  `source$covariates$profiles$categorical` and
  `source$covariates$profiles$numeric`.

- `source`: The clustering object itself, used by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) to draw views
  without recomputing.

The [`print()`](https://rdrr.io/r/base/print.html) method returns the
input invisibly. The
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method returns
what the clustering's plotting method returns: a `ggplot` object
invisibly, or a named list of `ggplot` objects by cluster for covariate
views with `combined = FALSE`. The
[`summary()`](https://rdrr.io/r/base/summary.html) method returns the
`per_cluster` data frame.

## Details

### Reading the output

Start with the printed summary to check cluster sizes and overall
separation before inspecting individual clusters. For distance
clustering, look at overall silhouette width and per-cluster
within-cluster distances; for mixtures, check overall average posterior
probability, normalised entropy, and the information criteria.

### Mixture quality measures

Normalised entropy of the posterior probabilities equals `0` when every
sequence is assigned with certainty and `1` when all assignments are
equally likely. This ordering is the reverse of the relative entropy
often reported for latent class models.

Classification error is the expected share of sequences misclassified
when each is assigned to its most likely cluster. It equals `1` minus
the largest posterior probability, averaged over all sequences and
within each cluster, so it matches `1` minus the average posterior
probability (Vermunt & Magidson, 2005).

## References

Vermunt, J. K., & Magidson, J. (2005). *Latent GOLD 4.0 User's Guide*.
Statistical Innovations.

## See also

`build_clusters`, `build_mmm`, `cluster_choice`, `compare_mmm` for
k-sweep model selection (MMM only).

## Examples

``` r
seqs <- data.frame(V1 = sample(c("A","B","C"), 30, TRUE),
                   V2 = sample(c("A","B","C"), 30, TRUE))
cl <- build_clusters(seqs, k = 2, method = "ward.D2")
cluster_diagnostics(cl)
#> Cluster Diagnostics (distance) [ward.D2 / hamming]
#>   Sequences: 30  |  Clusters: 2
#>   Quality: silhouette = 0.463
#> 
#>   Cluster  N           Mean within-dist  Silhouette
#>   1        14 (46.7%)  1.132             0.283
#>   2        16 (53.3%)  0.608             0.620
# \donttest{
fit <- cluster_mmm(seqs, k = 2, n_starts = 1, max_iter = 20, seed = 1)
cluster_diagnostics(fit)
#> Cluster Diagnostics (mmm) [k = 2]
#>   Sequences: 30  |  Clusters: 2  |  States: 3
#>   Quality: AvePP = 0.946  |  Entropy = 0.287  |  Class.Err = 5.4%
#>   ICs: LL = -56.481  |  BIC = 170.782  |  AIC = 146.962  |  ICL = 174.190
#> 
#>   Cluster  N           Mix%   AvePP  Class.Err%
#>   1        21 (70.0%)  67.5%  0.943   5.7%
#>   2        9 (30.0%)   32.5%  0.952   4.8%
summary(cluster_diagnostics(fit))
#>   cluster size pct  mix_pct     avepp class_err_pct
#> 1       1   21  70 67.48869 0.9428695      5.713045
#> 2       2    9  30 32.51131 0.9519734      4.802660
# }
```
