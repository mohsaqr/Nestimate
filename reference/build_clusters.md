# Cluster sequences by dissimilarity

`build_clusters()` splits a set of sequences into `k` groups of similar
sequences. The function computes the dissimilarity between every pair of
sequences and partitions that matrix with PAM (partitioning around
medoids) or a hierarchical method.

You can pass wide sequence data, a network object built from sequences,
or a model from the tna package. A one-hot network built with
`"relative"`, `"frequency"`, or `"co_occurrence"` is clustered by unit,
with each actor's or session's windows forming one sequence. Covariates
can be related to the clusters after the fit, and they never change the
assignments.

Every dissimilarity and method returns `k` groups, whether or not the
sequences fall into groups. The average silhouette width (Rousseeuw,
1987), which [`print()`](https://rdrr.io/r/base/print.html) reports,
compares each sequence's mean dissimilarity to its own cluster with that
to the nearest other cluster. It runs from -1 to 1, with values near 1
meaning well-separated clusters and values near 0 meaning overlapping
ones. It describes one solution and is not a test.

To choose among settings, compare values of `k`, dissimilarities, and
methods with
[`cluster_choice()`](https://pak.dynasite.org/Nestimate/reference/cluster_choice.md).
Check the classification with
[`cluster_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/cluster_diagnostics.md),
and build one network per cluster with
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
or
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)
in one call to see how the groups differ.

## Usage

``` r
build_clusters(
  data,
  k,
  dissimilarity = "hamming",
  method = "pam",
  na_syms = c("*", "%"),
  weighted = FALSE,
  lambda = 1,
  seed = NULL,
  q = 2L,
  p = 0.1,
  covariates = NULL,
  estimator = c("auto", "firth", "multinom", "chisq"),
  ...
)

# S3 method for class 'net_clustering'
print(x, digits = 3L, ...)

# S3 method for class 'net_clustering'
summary(object, ...)

# S3 method for class 'net_clustering'
plot(
  x,
  type = c("silhouette", "mds", "heatmap", "predictors"),
  combined = TRUE,
  ...
)

# S3 method for class 'tidy_covariates'
print(x, ...)
```

## Arguments

- data:

  The sequences to cluster. Supply a data frame or matrix with one row
  per sequence and one column per position holding state names, a
  network object built from sequences with method `"relative"`,
  `"frequency"`, `"co_occurrence"`, `"attention"`, `"ngram"`, `"gap"`,
  `"reverse"`, or `"latency"`, or a tna model whose integer-coded
  sequences are decoded to their labels. Columns of a data frame take
  the same roles as in
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md):
  an id or a covariate is not a position, and the set-aside columns are
  named in a message and kept as metadata. A one-hot network needs an
  `actor` or `session` to define its units, and a `"wtna"` network is
  not accepted.

- k:

  The number of clusters, a whole number from 2 to one less than the
  number of sequences. Required.

- dissimilarity:

  How two sequences are compared. `"hamming"` (the default) counts the
  positions where they differ. Edit-based options are `"lv"`
  (Levenshtein insertions, deletions, and substitutions), `"osa"` and
  `"dl"` (which also count a swap of two adjacent states as one edit),
  and `"lcs"` (states left unpaired by the longest common subsequence).
  Gram-based options compare runs of `q` consecutive states: `"qgram"`
  (summed absolute count difference), `"cosine"` (one minus cosine
  similarity), and `"jaccard"` (one minus the share of distinct q-grams
  in common). `"jw"` is the Jaro-Winkler distance, which weighs
  agreement in the first states more (see `p`).

- method:

  The clustering algorithm. `"pam"` (the default) partitions around
  medoids by choosing `k` sequences as centres and assigning each
  sequence to the nearest one (Kaufman & Rousseeuw, 1990). `"ward.D2"`,
  `"ward.D"`, `"complete"`, `"average"`, `"single"`, `"mcquitty"`,
  `"median"`, and `"centroid"` build a tree with that linkage and cut it
  into `k` groups.

- na_syms:

  Symbols read as missing values besides `NA`, defaulting to
  `c("*", "%")`. A missing cell is treated as one more state, so two
  missing cells at the same position match and a missing cell against an
  observed state is a mismatch (a distance of 1 for Hamming). This is
  the usual rule for aligned sequences, because dropping missing cells
  pair by pair would change each pair's effective length and break the
  metric. For every dissimilarity except Hamming, a sequence ends at its
  last observed state, so trailing missing cells are not compared. Drop
  or recode missing cells before the call to handle them differently.

- weighted:

  Whether to weight the Hamming distance by position so early
  differences count more than late ones (see `lambda`). The default is
  `FALSE`, and setting `TRUE` with any dissimilarity other than
  `"hamming"` is not allowed.

- lambda:

  The decay rate of the position weights when `weighted = TRUE`, where
  position `t` receives weight `exp(-lambda * (t - 1))`. A larger value
  puts more of the distance on the earlier positions. It must be a
  finite non-negative number, defaulting to `1`. When
  `weighted = FALSE`, it is ignored and stored as `0`.

- seed:

  An integer used as the random seed for clustering while leaving the
  session's random stream as it was, defaulting to `NULL`. PAM and the
  hierarchical methods are deterministic, so the seed does not change
  the clusters, and it is stored with the result.

- q:

  The length of the q-grams compared by `"qgram"`, `"cosine"`, and
  `"jaccard"`, as a positive whole number. The default is `2`, and it is
  ignored by other dissimilarities.

- p:

  The Winkler prefix weight for `"jw"`, controlling how much agreement
  in the first states (up to four) lowers the Jaro distance. Valid
  values run from `0` (plain Jaro distance) to `0.25`, with default
  `0.1`, and other dissimilarities ignore it.

- covariates:

  Variables describing each sequence that are related to the clusters
  after they are found without changing assignments. Supply a column
  name, a character vector of names, a one-sided formula such as
  `~ Age + Gender` (or `"Age + Gender"`), or a data frame with one row
  per sequence, all of whose columns are used. For a network object,
  names are checked in metadata first and then in data columns; for a
  data frame or matrix, in its columns; a tna model accepts only a data
  frame. Named covariate columns are removed from the sequence data
  before distances are computed, and so are the sequence columns that
  match a column of a covariate data frame in both name and values. For
  a network, a name found in its metadata leaves a same-named data
  column in place as a position. Rows with a missing covariate are
  excluded with a warning, and a constant covariate is not allowed. The
  default is `NULL`.

- estimator:

  How the relation between covariates and clusters is estimated after
  clustering, without affecting assignments. `"auto"` (the default) fits
  a multinomial logit of cluster membership on the covariates. It uses
  Firth's bias-reduced penalised likelihood (package brglm2), which
  stays finite under quasi-complete separation, when any cell of a
  categorical covariate's cluster table has fewer than 5 sequences, and
  maximum likelihood (package nnet) otherwise. `"firth"` forces Firth's
  estimator, which is about 200 times slower on well-conditioned data;
  `"multinom"` forces maximum likelihood and warns that rare cells can
  yield extreme odds ratios with degenerate confidence intervals;
  `"chisq"` runs descriptive tests instead of a logit, as
  WeightedCluster does (chi-square with Cramer's V and standardised
  adjusted residuals for categorical covariates; Kruskal-Wallis with
  eta-squared for numeric ones). Ignored when `covariates` is `NULL`.

- ...:

  Not used. Extra arguments are not accepted, except by
  [`print()`](https://rdrr.io/r/base/print.html) of a covariate table,
  which ignores them.

- x:

  For [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a clustering
  result; for [`print()`](https://rdrr.io/r/base/print.html), also the
  covariate table returned by
  [`summary()`](https://rdrr.io/r/base/summary.html).

- digits:

  Decimal places for silhouette width and within-cluster distances in
  [`print()`](https://rdrr.io/r/base/print.html), as a non-negative
  whole number. The default is `3`.

- object:

  A clustering result for
  [`summary()`](https://rdrr.io/r/base/summary.html).

- type:

  The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) view:
  `"silhouette"` (default) draws bars per sequence grouped by cluster
  with a dashed average line; `"mds"` plots sequences on the first two
  classical multidimensional scaling dimensions coloured and shaped by
  cluster; `"heatmap"` draws the distance matrix ordered by cluster;
  `"predictors"` draws a forest plot of the covariates' odds ratios, on
  a log scale, for each cluster against the reference cluster. It needs
  covariates fitted with a logit estimator; for `"chisq"`,
  [`summary()`](https://rdrr.io/r/base/summary.html) shows the tests.

- combined:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
  `type = "predictors"`, `TRUE` (default) draws one plot with a panel
  per non-reference cluster, while `FALSE` returns a list of plots, one
  per non-reference cluster. Other views ignore it.

## Value

A clustering result object.
[`print()`](https://rdrr.io/r/base/print.html) shows the method,
dissimilarity, average silhouette width, and one row per cluster with
size (count and percentage), mean within-cluster distance (the mean
dissimilarity between pairs of its members, in the units of
`dissimilarity`; a one-member cluster has `0` because it has no pairs,
not because it is tight), and for PAM its medoid row number; after a
covariate analysis it also names the covariates.
[`summary()`](https://rdrr.io/r/base/summary.html) prints the method,
dissimilarity, silhouette width, per-cluster table, and any covariate
profiles and tables, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
requested view.

The object contains these fields:

- `data`: Sequence positions that were clustered, with one row per
  sequence and covariates or set-aside columns removed (one row per unit
  for a one-hot network).

- `k`: Number of clusters.

- `assignments`: Integer vector of cluster memberships from `1` to `k`
  in row order.

- `silhouette`: Average silhouette width over all sequences.

- `sizes`: Named integer vector of cluster sizes.

- `method`: Clustering method used.

- `dissimilarity`: Dissimilarity used.

- `distance`: Pairwise dissimilarities as a distance object.

- `medoids`: For PAM, row numbers of the `k` medoid sequences; `NULL`
  for hierarchical methods.

- `seed`: Seed given, or `NULL`.

- `weighted`: Whether weighted Hamming was used.

- `lambda`: Decay rate used (`0` when not weighted).

- `covariates`: Covariate analysis result, or `NULL` when `covariates`
  is `NULL`.

- `network_method`, `build_args`: For a network object, the source
  network's method and data-reading arguments used to rebuild
  per-cluster networks of the same type; for a one-hot network,
  `build_args` holds only the settings that define its type (or `NULL`);
  `NULL` otherwise.

- `network_settings`: For a network object, non-default threshold and
  scaling plus estimator settings used when rebuilding with
  `inherit = TRUE`; `NULL` when none apply.

- `metadata`: For a network object, per-sequence metadata with one row
  per clustered sequence; for a data frame, columns set aside as
  covariates.
  [`session_ids()`](https://pak.dynasite.org/Nestimate/reference/session_ids.md)
  uses it to name each sequence. It is `NULL` otherwise and for a
  one-hot network.

- `htna_partition`: Preserved node-to-actor partition for restoring
  children when building networks from hierarchical transition inputs.

For return values of the methods:
[`print()`](https://rdrr.io/r/base/print.html) returns its input
invisibly, and printing a covariate table prints a header naming the
estimator before the table.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with `cluster`, `size`, and `mean_within_dist` visibly when there are no
covariates, or invisibly returns a covariate table when covariates are
present, with the per-cluster table, fit statistics and profiles
attached as attributes. That table has one row per cluster and predictor
for a logit and one row per covariate for `"chisq"` (columns `cluster`,
`predictor`, `OR`, `CI_low`, `CI_high`, `p`, `sig` for a logit, or
`variable`, `type`, `statistic`, `df`, `p`, `effect`, `effect_kind`,
`sig` for `"chisq"`).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws and
invisibly returns a plot object, or with `type = "predictors"` and
`combined = FALSE` invisibly returns a named list of plots without
drawing.

## Details

### Fast distance calculation

With the `stringdist` package installed, distances are computed in C,
which is much faster than the base R implementation for edit distances.
The base R implementation is used when `stringdist` is absent, for
weighted Hamming, and when the data hold 62 or more states.

## References

Kaufman, L., & Rousseeuw, P. J. (1990). *Finding Groups in Data: An
Introduction to Cluster Analysis*. Wiley.

Rousseeuw, P. J. (1987). Silhouettes: A graphical aid to the
interpretation and validation of cluster analysis. *Journal of
Computational and Applied Mathematics*, 20, 53-65.
[doi:10.1016/0377-0427(87)90125-7](https://doi.org/10.1016/0377-0427%2887%2990125-7)

## See also

[`cluster_choice()`](https://pak.dynasite.org/Nestimate/reference/cluster_choice.md),
[`cluster_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/cluster_diagnostics.md),
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md),
[`session_ids()`](https://pak.dynasite.org/Nestimate/reference/session_ids.md)

## Examples

``` r
seqs <- data.frame(V1 = c("A","B","C","A","B"), V2 = c("B","C","A","B","A"),
                   V3 = c("C","A","B","C","B"))
cl <- build_clusters(seqs, k = 2)
cl
#> Sequence Clustering [pam]
#>   Sequences: 5  |  Clusters: 2
#>   Dissimilarity: hamming
#>   Quality: silhouette = 0.600
#> 
#>   Cluster  N          Mean within-dist  Medoid
#>   1        2 (40.0%)  0.000             4
#>   2        3 (60.0%)  2.000             5
# \donttest{
seqs <- data.frame(
  V1 = sample(LETTERS[1:3], 20, TRUE), V2 = sample(LETTERS[1:3], 20, TRUE),
  V3 = sample(LETTERS[1:3], 20, TRUE), V4 = sample(LETTERS[1:3], 20, TRUE)
)
cl <- build_clusters(seqs, k = 2)
print(cl)
#> Sequence Clustering [pam]
#>   Sequences: 20  |  Clusters: 2
#>   Dissimilarity: hamming
#>   Quality: silhouette = 0.243
#> 
#>   Cluster  N           Mean within-dist  Medoid
#>   1        9 (45.0%)   2.250             1
#>   2        11 (55.0%)  2.291             16
summary(cl)
#> Sequence Clustering Summary
#>   Method:        pam 
#>   Dissimilarity: hamming 
#>   Silhouette:    0.2433 
#> 
#> Per-cluster statistics:
#>  cluster size mean_within_dist
#>        1    9         2.250000
#>        2   11         2.290909
#>   cluster size mean_within_dist
#> 1       1    9         2.250000
#> 2       2   11         2.290909
# }
```
