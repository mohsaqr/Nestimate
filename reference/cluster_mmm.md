# Cluster sequences with a mixed Markov model

`cluster_mmm()` clusters sequences by fitting a mixture of first-order
Markov chains and returns the fitted `net_mmm` object: the same fit,
with the same arguments, as
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md).
The fit holds each sequence's subgroup and posterior probabilities, the
mixing proportions, the information criteria and the subgroups'
transition matrices.

Pass the fit to
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
to get one network per subgroup, or use
`cluster_network(..., cluster_by = "mmm")` to fit and build the networks
in one call.
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
explains how to read the fit and what to check before trusting it.

## Usage

``` r
cluster_mmm(
  data,
  k = 2L,
  n_starts = 50L,
  max_iter = 200L,
  tol = 1e-06,
  smooth = 0.01,
  seed = NULL,
  covariates = NULL,
  covariate_effect = c("em", "posthoc"),
  estimator = c("auto", "firth", "multinom", "chisq"),
  cluster_by = "mmm",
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

- cluster_by:

  The clustering family. Only `"mmm"` (the default) is accepted; it is
  there so `cluster_mmm()` and
  [`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)
  share one call shape. Any other value raises an error that points to
  [`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md).

- ...:

  Not used; any extra argument raises an error.

## Value

A `net_mmm` object, exactly as
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
returns it: [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) read it,
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
gives one network per subgroup,
[`cluster_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/cluster_diagnostics.md)
the quality of the classification and, for sequences built from long
data with `actor`/`session`,
[`session_ids()`](https://pak.dynasite.org/Nestimate/reference/session_ids.md)
gives each sequence's subgroup.
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
lists its fields. For HTNA input, the actor partition is kept and
restored when the fit is turned into networks with
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
or
[`as_htna()`](https://pak.dynasite.org/Nestimate/reference/as_htna.md).

## Details

`cluster_mmm()` takes the arguments of
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
plus `cluster_by`, so its call has the same shape as
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md).

## See also

[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md),
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
and
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)
for fitting and building the per-cluster networks in one call.

## Examples

``` r
seqs <- data.frame(V1 = sample(c("A","B","C"), 30, TRUE),
                   V2 = sample(c("A","B","C"), 30, TRUE))
fit <- cluster_mmm(seqs, k = 2, n_starts = 1, max_iter = 10, seed = 1)
fit
#> Mixed Markov Model
#>   Sequences: 30  |  Clusters: 2  |  States: 3
#>   ICs: LL = -64.101  |  BIC = 186.022  |  AIC = 162.201  |  ICL = 188.063
#>   Quality: AvePP = 0.967  |  Entropy = 0.197  |  Class.Err = 3.3%
#>   Status: did not converge in 10 iterations
#> 
#>   Cluster  N           Mix%   AvePP
#>   1        28 (93.3%)  91.6%  0.973
#>   2        2 ( 6.7%)    8.4%  0.888
cluster_diagnostics(fit)
#> Cluster Diagnostics (mmm) [k = 2]
#>   Sequences: 30  |  Clusters: 2  |  States: 3
#>   Quality: AvePP = 0.967  |  Entropy = 0.197  |  Class.Err = 3.3%
#>   ICs: LL = -64.101  |  BIC = 186.022  |  AIC = 162.201  |  ICL = 188.063
#> 
#>   Cluster  N           Mix%   AvePP  Class.Err%
#>   1        28 (93.3%)  91.6%  0.973   2.7%
#>   2        2 ( 6.7%)    8.4%  0.888  11.2%
# \donttest{
# Visualise with sequence_plot
seqs <- data.frame(
  V1 = sample(LETTERS[1:3], 40, TRUE),
  V2 = sample(LETTERS[1:3], 40, TRUE),
  V3 = sample(LETTERS[1:3], 40, TRUE)
)
fit <- cluster_mmm(seqs, k = 2)
sequence_plot(fit, type = "index")

# }
```
