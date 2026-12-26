# Fit a mixed Markov model

`build_mmm()` fits a mixture of first-order Markov chains to a set of
sequences by expectation-maximisation. It looks for `k` subgroups whose
members move between states in different ways, each with its own
transition matrix and initial-state distribution. Every sequence
receives a posterior probability of belonging to each subgroup and is
assigned to the most probable one. Covariates can shape the mixing
proportions during estimation or be related to the subgroups afterwards.

Because expectation-maximisation finds a local maximum, the fit runs
from `n_starts` starting configurations. One start comes from k-means on
the transition counts, and the rest are random. Each start is first
screened with `min(25, max_iter)` iterations. The
`max(3, n_starts %/% 10)` starts with the highest log-likelihood after
screening, together with every start that already converged, then
continue from where they stopped for up to `max_iter` further
iterations. A start that already converged is kept as it is, unless
`covariate_effect = "em"`, whose screening runs without the covariates.
The function keeps the fit with the highest log-likelihood.

The [`print()`](https://rdrr.io/r/base/print.html) method reports when
the fit did not converge within `max_iter`; such a fit is not a result.
Information criteria (`BIC`, `AIC`, and `ICL`) compare fits with
different values of `k`, and
[`compare_mmm()`](https://pak.dynasite.org/Nestimate/reference/compare_mmm.md)
fits a range of them. Average posterior probability, entropy, and
classification error describe how cleanly the sequences separate within
one fit. None of these measures picks `k` alone, so also check that the
subgroups differ in interpretable ways and that each subgroup has enough
sequences to estimate its matrix.

## Usage

``` r
build_mmm(
  data,
  k = 2L,
  n_starts = 50L,
  max_iter = 200L,
  tol = 1e-06,
  smooth = 0.01,
  seed = NULL,
  covariates = NULL,
  covariate_effect = c("em", "posthoc"),
  estimator = c("auto", "firth", "multinom", "chisq")
)

# S3 method for class 'net_mmm'
print(x, digits = 3L, ...)

# S3 method for class 'net_mmm'
summary(object, ...)

# S3 method for class 'net_mmm'
plot(x, type = c("posterior", "covariates"), combined = TRUE, ...)

# S3 method for class 'net_mmm_clustering'
print(x, digits = 3L, ...)

# S3 method for class 'net_mmm_clustering'
plot(
  x,
  type = c("posterior", "covariates", "predictors"),
  combined = TRUE,
  ...
)
```

## Arguments

- data:

  The sequences to cluster. It can be a data frame with one row per
  sequence and one column per position, a network object or bare network
  built from sequences, or a `tna` model whose stored states are decoded
  to their labels (a windowed `tna` model, or one without its sequence
  data, is rejected). Columns take the same roles as in
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md):
  an identifier or covariate column is not a position, and columns set
  aside are named in a message and kept as metadata. Association
  networks hold variables rather than sequences and are rejected, as are
  multi-network collections and other fitted objects.

- k:

  The number of subgroups in the mixture, given as a whole finite number
  of at least `2`. The default is `2`.

- n_starts:

  The number of starting configurations to try, given as a positive
  whole finite number. More starts make it more likely that the best
  local maximum is found. The default is `50`. On Unix systems, starts
  are screened in parallel on at most `getOption("mc.cores", 2L)` cores,
  and the fit does not depend on the number of cores. Starts that fail
  during screening are left out with a warning that counts them, and the
  function stops with an error when every start fails.

- max_iter:

  The maximum number of expectation-maximisation iterations a start may
  run, given as a positive whole finite number. The default is `200`.

- tol:

  The convergence tolerance for stopping iterations. Iterations stop
  when the log-likelihood changes by less than `tol` between steps, and
  under `covariate_effect = "em"` also when its relative change falls
  below `tol`. It must be a finite positive number, with default `1e-6`.

- smooth:

  A pseudo-count added to every posterior-weighted transition count and
  every initial-state count of each subgroup before estimating its
  transition matrix and initial-state probabilities. This gives a
  transition or first state unseen in a subgroup a small probability
  instead of zero. It must be a finite non-negative number, with default
  `0.01`.

- seed:

  An integer that makes the random starts reproducible. The default is
  `NULL`, and the session's own random stream is left as it was.

- covariates:

  Variables describing each sequence, such as a course or a grade. They
  can be a column name, a character vector of names, a one-sided
  formula, or a data frame, as in
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md).
  For a network object, names are looked up in its metadata first, so a
  typical call is `build_mmm(net, k = 3, covariates = "session_label")`.
  How they enter the model is controlled by `covariate_effect`, and the
  default is `NULL`.

- covariate_effect:

  Controls how `covariates` enter the model. `"em"` (the default) makes
  the mixing proportions depend on the covariates during estimation, so
  they shape the subgroups found and add `(k - 1) * p` parameters, where
  `p` is the number of columns in the covariates' design matrix. In that
  count, a numeric covariate adds `1`, a factor with `L` levels adds
  `L - 1`, and a collinear column or unused level adds `0`; rows with a
  missing covariate are dropped first with a warning. `"posthoc"` fits a
  plain mixture on every sequence and relates the covariates to the
  subgroups afterwards with a multinomial logit, so neither their values
  nor their missingness change the subgroups. This argument is ignored
  when `covariates` is `NULL`.

- estimator:

  Controls how the after-fit multinomial logit is estimated, without
  affecting the mixture estimation itself. `"auto"` (the default) uses
  Firth's penalised likelihood
  ([`brglm2::brmultinom()`](https://rdrr.io/pkg/brglm2/man/brmultinom.html),
  finite under separation) when a cell in the subgroup-by-covariate
  table has fewer than `5` sequences, and a standard multinomial logit
  ([`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html))
  otherwise. `"firth"` and `"multinom"` force their respective
  estimator, with `"multinom"` warning about separation risk, while
  `"chisq"` runs descriptive tests instead of a logit. See
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  for details; this argument is ignored when `covariates` is `NULL`.

- x:

  For the [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods, a
  fitted model from `build_mmm()` or the clustering attribute of a
  grouped network built from one.

- digits:

  For the [`print()`](https://rdrr.io/r/base/print.html) methods, the
  number of decimal places shown for statistics. Percentages always have
  one. The default is `3`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html); any extra
  argument raises an error.

- object:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method, a
  fitted model from `build_mmm()`.

- type:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods, `"posterior"` (the default) draws a histogram of each
  sequence's largest posterior probability coloured by cluster.
  `"covariates"` draws a forest plot of covariate effects for a model
  fitted with covariates, and `"predictors"` is an alias for
  `"covariates"` on the clustering attribute.

- combined:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods with `type = "covariates"`, `TRUE` (the default) draws the
  forest panels as one faceted plot. `FALSE` returns a list of plots,
  one per cluster.

## Value

An object containing the fitted mixture and diagnostics. Its
[`print()`](https://rdrr.io/r/base/print.html) method shows fit
statistics, classification quality, and subgroup sizes, and returns its
input invisibly. Its [`summary()`](https://rdrr.io/r/base/summary.html)
method prints the same summary plus each subgroup's transition matrix,
and returns a data frame with one row per subgroup and columns
`component` (the subgroup number), `prior` (its mixing proportion),
`n_assigned` (the sequences assigned to it), `mean_posterior`, and
`avepp` (`mean_posterior` and `avepp` hold the same value, the mean
posterior probability of the subgroup over the sequences assigned to it,
`NA` when no sequences are assigned). For a model with covariates,
[`summary()`](https://rdrr.io/r/base/summary.html) also prints covariate
profiles and effects and invisibly returns a data frame of effects with
a `cluster_stats` attribute holding that per-subgroup table. It has one
row per subgroup other than the reference and per predictor term, or one
row per covariate test with `estimator = "chisq"`. Its
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method draws
the posterior probabilities or covariate effects and invisibly returns
the plot (a `ggplot`), or invisibly and without printing returns a list
of plots named by subgroup when `type = "covariates"` and
`combined = FALSE`.
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
turns the fit into one network per subgroup, and
[`cluster_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/cluster_diagnostics.md)
and
[`session_ids()`](https://pak.dynasite.org/Nestimate/reference/session_ids.md)
give the classification and each sequence's subgroup.

The object contains the following fields:

- `data`: The sequence data frame used for estimation, with rows in the
  fitted order.

- `models`: List of per-subgroup network objects, each holding the rows
  assigned to that subgroup in its data slot and the estimated component
  transition matrix.

- `k`: Number of subgroups.

- `mixing`: Numeric vector of mixing proportions summing to `1`; under
  `covariate_effect = "em"`, this is the mean over sequences of each
  sequence's covariate-dependent proportions.

- `posterior`: Matrix of posterior probabilities with `N` rows and `k`
  columns, where entry `(i, m)` is the probability that sequence `i`
  belongs to subgroup `m` and each row sums to `1`.

- `assignments`: Integer vector of hard assignments in `1..k`, giving
  each sequence's most probable subgroup with ties broken toward the
  lowest index.

- `quality`: List of classification measures for `N` sequences and `k`
  subgroups: `avepp` (per-subgroup mean posterior over assigned
  sequences, `NA` if empty), `avepp_overall` (mean of the largest
  posterior across all sequences), `entropy` (normalised entropy
  `-sum_i sum_m p_im log(p_im) / (N log(k))`, where `p_im` is entry
  `(i, m)` of `posterior`, `0` under certainty and `1` when equal),
  `relative_entropy` (`1 - entropy`), `classification_error`
  (`1 - avepp_overall`), and `class_entropy` (minus the sum over
  sequences of the log posterior probability of the assigned subgroup).

- `log_likelihood`, `BIC`, `AIC`, `ICL`: Log-likelihood `LL` of the
  retained fit (sequences without an observed first state contribute no
  initial-state term), `BIC = -2 * LL + n_params * log(N)`,
  `AIC = -2 * LL + 2 * n_params`, and `ICL = BIC + 2 * class_entropy`
  (Biernacki, Celeux & Govaert, 2000), where `N` is the number of
  sequences fitted; lower values are better for all three.

- `n_params`: Number of free parameters used in the information
  criteria. For `S` states, this is `k * S * (S - 1)` transition
  probabilities, `k * (S - 1)` initial-state probabilities, and `k - 1`
  mixing proportions, or `(k - 1) * rank(X)` under
  `covariate_effect = "em"`, where `X` is the covariates' design matrix
  with its intercept. For example, `k = 2` and `S = 3` give
  `12 + 4 + 1 = 17`, and a four-level factor covariate under `"em"` adds
  `3`.

- `iterations`, `converged`: Number of expectation-maximisation
  iterations used by the retained fit and whether it met `tol`. For a
  start that was continued after screening, the screening iterations are
  not counted.

- `states`: Character vector of state names.

- `n_sequences`: Number of sequences actually fitted, after dropping
  rows with missing covariates under `covariate_effect = "em"`.

- `covariates`: List with the post-hoc covariate analysis, or `NULL`
  when `covariates` is `NULL`.

- `network_method`, `build_args`, `htna_partition`: Provenance kept from
  network or partitioned inputs so per-subgroup networks match their
  type, or `NULL` otherwise.

- `network_settings`: Non-default threshold, scaling, and estimator
  settings from a network input, used by
  `build_network(x, inherit = TRUE)`, or `NULL` when none apply.

- `metadata`: Per-sequence metadata from a network input, or the columns
  set aside from a data frame, one row per fitted sequence in
  `posterior` row order, or `NULL` otherwise.

## Details

### Initial states

Each sequence's initial state is the value in its first position column,
read as it stands. The function does not scan forward to the first
observed state, and it does not convert missing-value symbols as
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
does. The states are the distinct non-missing values across all position
columns, so a placeholder such as `"*"` or `"%"` for an empty cell
becomes a state. Recode such placeholders to `NA` first: a missing first
position leaves the sequence without an initial state, so its subgroup
comes from the transitions alone. You can also trim leading empty cells
so every first position holds an observed state.

A one-hot network works differently because its units are windows of
codes rather than positions. Its initial state is the single code active
in the first window, and none when that window holds several codes or
none.

### Methods

Printing a fitted model shows a header with the counts of sequences,
subgroups, and states, the log-likelihood, and the information criteria.
It also shows a quality line with overall average posterior probability,
normalised entropy (`0` when every sequence is classified with
certainty, `1` when all posteriors are equal), and classification error
(the expected share of misclassified sequences, equal to
`1 - avepp_overall`; Vermunt & Magidson, 2005). If estimation did not
converge, a status line reports the iteration count. A table then lists
each subgroup's size, mixing proportion, and average posterior
probability, followed for covariate models by a line naming the
covariates, their count, and whether they entered estimation or were
analysed post hoc. This layout matches
[`print()`](https://rdrr.io/r/base/print.html) for dissimilarity-based
clusterings from
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md).

Building a grouped network from a fit with
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
or clustering a network with
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)
and `cluster_by = "mmm"`, attaches a clustering object (the attribute
`"clustering"`) without the per-subgroup networks. Its
[`print()`](https://rdrr.io/r/base/print.html) method shows the same
quality line, information criteria, and subgroup table, without the
state count, log-likelihood, or non-convergence line. Its
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method provides
the same two views as
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) for a fitted
model, while asking for the distance-based views `"silhouette"`,
`"mds"`, and `"heatmap"` raises an error because the fit has no distance
matrix.

## References

Biernacki, C., Celeux, G., & Govaert, G. (2000). Assessing a mixture
model for clustering with the integrated completed likelihood. *IEEE
Transactions on Pattern Analysis and Machine Intelligence*, 22(7),
719-725. [doi:10.1109/34.865189](https://doi.org/10.1109/34.865189)

Helske, S., & Helske, J. (2019). Mixture hidden Markov models for
sequence data: The seqHMM package in R. *Journal of Statistical
Software*, 88(3), 1-32.
[doi:10.18637/jss.v088.i03](https://doi.org/10.18637/jss.v088.i03)

Vermunt, J. K., & Magidson, J. (2005). *Latent GOLD 4.0 User's Guide*.
Statistical Innovations.

## See also

`compare_mmm`, `build_network`

## Examples

``` r
seqs <- data.frame(V1 = sample(c("A","B","C"), 30, TRUE),
                   V2 = sample(c("A","B","C"), 30, TRUE))
mmm <- build_mmm(seqs, k = 2, n_starts = 1, max_iter = 10, seed = 1)
mmm
#> Mixed Markov Model
#>   Sequences: 30  |  Clusters: 2  |  States: 3
#>   ICs: LL = -62.330  |  BIC = 182.480  |  AIC = 158.659  |  ICL = 184.652
#>   Quality: AvePP = 0.965  |  Entropy = 0.212  |  Class.Err = 3.5%
#> 
#>   Cluster  N           Mix%   AvePP
#>   1        24 (80.0%)  78.1%  0.966
#>   2        6 (20.0%)   21.9%  0.961
# \donttest{
seqs <- data.frame(
  V1 = sample(LETTERS[1:3], 30, TRUE), V2 = sample(LETTERS[1:3], 30, TRUE),
  V3 = sample(LETTERS[1:3], 30, TRUE), V4 = sample(LETTERS[1:3], 30, TRUE)
)
mmm <- build_mmm(seqs, k = 2, seed = 42)
print(mmm)
#> Mixed Markov Model
#>   Sequences: 30  |  Clusters: 2  |  States: 3
#>   ICs: LL = -120.823  |  BIC = 299.466  |  AIC = 275.646  |  ICL = 299.990
#>   Quality: AvePP = 0.992  |  Entropy = 0.035  |  Class.Err = 0.8%
#> 
#>   Cluster  N           Mix%   AvePP
#>   1        12 (40.0%)  40.7%  0.999
#>   2        18 (60.0%)  59.3%  0.987
summary(mmm)
#> Mixed Markov Model
#>   Sequences: 30  |  Clusters: 2  |  States: 3
#>   ICs: LL = -120.823  |  BIC = 299.466  |  AIC = 275.646  |  ICL = 299.990
#>   Quality: AvePP = 0.992  |  Entropy = 0.035  |  Class.Err = 0.8%
#> 
#>   Cluster  N           Mix%   AvePP
#>   1        12 (40.0%)  40.7%  0.999
#>   2        18 (60.0%)  59.3%  0.987
#> 
#> --- Cluster 1 (40.7%, n=12) ---
#>       A     B     C
#> A 0.003 0.365 0.632
#> B 0.002 0.001 0.997
#> C 0.176 0.309 0.515
#> 
#> --- Cluster 2 (59.3%, n=18) ---
#>       A     B     C
#> A 0.438 0.132 0.430
#> B 0.526 0.473 0.001
#> C 0.396 0.603 0.001
#> 
#>   component    prior n_assigned mean_posterior     avepp
#> 1         1 0.407233         12      0.9991433 0.9991433
#> 2         2 0.592767         18      0.9873740 0.9873740
# }
```
