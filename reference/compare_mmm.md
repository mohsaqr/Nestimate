# Compare mixed Markov models across numbers of subgroups

`compare_mmm()` fits a mixed Markov model for each candidate number of
subgroups in `k`. It calls
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
once per value of `k` and returns one row per fit with the
log-likelihood, information criteria (AIC, BIC, and ICL), overall
average posterior probability (`AvePP`), `Entropy`, and convergence
status. Every fit uses the same sequence data and the same
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
settings.

Lower AIC, BIC, and ICL indicate stronger support relative to the other
fits in the comparison. ICL adds a penalty for uncertain classification
to BIC, so it favours subgroups that separate cleanly (Biernacki,
Celeux, & Govaert, 2000). `AvePP` and `Entropy` describe how cleanly the
model separates sequences within each fit. These criteria do not choose
`k` on their own. Check that every fit converged and that the subgroup
transition matrices of the chosen fit, which its
[`summary()`](https://rdrr.io/r/base/summary.html) prints, differ in
interpretable ways. If the criteria keep falling at the largest value of
`k`, extend the range.

## Usage

``` r
compare_mmm(
  data,
  k = 2:5,
  return_fits = FALSE,
  n_starts = 50L,
  max_iter = 200L,
  tol = 1e-06,
  smooth = 0.01,
  seed = NULL,
  covariates = NULL,
  covariate_effect = c("em", "posthoc"),
  estimator = c("auto", "firth", "multinom", "chisq")
)

# S3 method for class 'mmm_compare'
print(x, ...)

# S3 method for class 'mmm_compare'
summary(object, ...)

# S3 method for class 'mmm_compare'
plot(x, ...)
```

## Arguments

- data:

  The sequence data to fit, in any format accepted by
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md).
  You can pass a wide data frame, a network object built from sequences,
  or a `tna` model.

- k:

  A non-empty vector of whole finite numbers of at least `2`, giving the
  numbers of subgroups to compare. One model is fitted for each value,
  and the default is `2:5`.

- return_fits:

  Controls whether the fitted models are kept with the comparison table.
  The default is `FALSE`, which returns only the table. Setting `TRUE`
  attaches the fitted models as a named list in the `fits` attribute so
  you do not need to re-run estimation for the chosen model.

- n_starts:

  The number of starting configurations to try for each fit, given as a
  positive whole number. The default is `50`. More starts make it more
  likely that estimation finds the best local maximum. A start that
  stops with an error is left out, with a warning that counts such
  starts.

- max_iter:

  The maximum number of expectation-maximisation iterations for a start
  that is run to convergence, as a positive whole number. The default is
  `200`. All starts are first screened with at most `25` iterations, and
  only the best ones and those that already converged are kept.

- tol:

  The convergence tolerance for expectation-maximisation, given as a
  finite positive number with default `1e-6`. Iteration stops when the
  log-likelihood changes by less than `tol` between iterations. When
  `covariate_effect = "em"`, iteration also stops when the relative
  change in the log-likelihood is smaller than `tol`.

- smooth:

  A finite non-negative pseudo-count added to each posterior-weighted
  transition count and initial-state count before estimating a
  subgroup's transition matrix and initial-state probabilities. The
  default is `0.01`. Adding a pseudo-count gives transitions or starting
  states not observed in a subgroup a small non-zero probability.

- seed:

  A random seed for reproducible starting configurations, defaulting to
  `NULL`. The seed is applied afresh to each value of `k`, so every
  model starts from the same random state.

- covariates:

  Variables describing each sequence, such as a course or a grade,
  defaulting to `NULL`. You may supply a column name, a character vector
  of column names, a one-sided formula, or a data frame. For a sequence
  network object, names are looked up in its metadata first. How these
  variables enter the model depends on `covariate_effect`.

- covariate_effect:

  Controls how `covariates` enter the model, and is ignored when
  `covariates` is `NULL`. The default `"em"` lets the mixing proportions
  depend on the covariates during estimation, shaping the subgroups and
  adding `(k - 1) * p` parameters. Here `p` is the number of columns in
  the covariate design matrix: a numeric covariate adds `1`, a factor
  with `L` levels adds `L - 1`, and collinear columns or unused levels
  add `0`. Rows with missing covariate values are dropped before
  estimation, with a warning. `"posthoc"` fits an unadjusted mixture on
  all sequences first and relates the covariates to the subgroups
  afterwards with a multinomial logit, so covariate values and
  missingness do not change the subgroups.

- estimator:

  Controls how the post-hoc multinomial logit is estimated, and never
  affects estimation during the mixture fit; it is ignored when
  `covariates` is `NULL`. `"auto"` (the default) uses Firth's penalised
  likelihood
  ([`brglm2::brmultinom()`](https://rdrr.io/pkg/brglm2/man/brmultinom.html)),
  which stays finite under separation, whenever any cell of the
  subgroup-by-covariate table has fewer than `5` sequences, and uses
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html)
  otherwise. `"firth"` and `"multinom"` force the corresponding
  estimator, with a warning about separation risk for `"multinom"`, and
  `"chisq"` runs descriptive tests instead of a logit.
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  has the details.

- x:

  The comparison table passed to
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), which refuse
  any extra argument.

- object:

  The comparison table passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

A data frame with one row per value of `k`, containing these columns:

- `k`: The number of subgroups in the fit.

- `log_likelihood`: The log-likelihood of the retained fit.

- `AIC`: The Akaike information criterion of the fit; lower values
  indicate stronger support.

- `BIC`: The Bayesian information criterion of the fit; lower values
  indicate stronger support.

- `ICL`: The integrated completed likelihood of the fit; lower values
  indicate stronger support.

- `AvePP`: The mean across all sequences of each sequence's highest
  posterior subgroup probability; higher values indicate cleaner
  separation.

- `Entropy`: The normalised entropy of the posterior probabilities,
  ranging from `0` (certain classification for every sequence) to `1`
  (equal posterior probabilities), so lower values indicate cleaner
  separation. This is the reverse of the relative entropy often reported
  for latent class models, which equals `1 - Entropy`.

- `converged`: Whether the retained fit met the convergence tolerance.

When `return_fits = TRUE`, the fitted models are attached as a list
named by `k` in the `fits` attribute.

## Details

### Starting values and estimation

On Unix systems, starting configurations are screened in parallel on at
most `getOption("mc.cores", 2L)` cores. The fitted model does not depend
on the number of cores used.

### Output methods

[`print()`](https://rdrr.io/r/base/print.html) displays the comparison
table and marks the lowest BIC row with `<-- BIC`. When the lowest ICL
falls on a different row, it marks that row with `<-- ICL`. It returns
the marked table invisibly.

[`summary()`](https://rdrr.io/r/base/summary.html) returns the
comparison table as a plain data frame with a `best` column containing
`"BIC"`, `"ICL"`, or `""`. When one row has both minima, it is marked
`"BIC"` only.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws BIC, AIC,
and ICL against `k` using distinct colours and point shapes, then prints
the plot and returns it invisibly.

## References

Biernacki, C., Celeux, G., & Govaert, G. (2000). Assessing a mixture
model for clustering with the integrated completed likelihood. *IEEE
Transactions on Pattern Analysis and Machine Intelligence*, 22(7),
719-725. [doi:10.1109/34.865189](https://doi.org/10.1109/34.865189)

## See also

[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md),
[`cluster_mmm()`](https://pak.dynasite.org/Nestimate/reference/cluster_mmm.md)

## Examples

``` r
seqs <- data.frame(V1 = sample(c("A","B","C"), 30, TRUE),
                   V2 = sample(c("A","B","C"), 30, TRUE))
comp <- compare_mmm(seqs, k = 2:3, n_starts = 1, max_iter = 10, seed = 1)
comp
#> MMM Model Comparison
#> 
#>  k log_likelihood AIC      BIC      ICL      AvePP     Entropy   converged
#>  2 -62.32972      158.6594 182.4798 184.6518 0.9647836 0.2121121  TRUE    
#>  3 -62.32987      176.6597 213.0909 217.2174 0.9343265 0.2487206 FALSE    
#>  best   
#>  <-- BIC
#>         
# \donttest{
seqs <- data.frame(
  V1 = sample(LETTERS[1:3], 30, TRUE), V2 = sample(LETTERS[1:3], 30, TRUE),
  V3 = sample(LETTERS[1:3], 30, TRUE), V4 = sample(LETTERS[1:3], 30, TRUE)
)
comp <- compare_mmm(seqs, k = 2:3, seed = 42)
print(comp)
#> MMM Model Comparison
#> 
#>  k log_likelihood AIC      BIC      ICL      AvePP     Entropy    converged
#>  2 -120.8229      275.6458 299.4661 299.9897 0.9920817 0.03537724 TRUE     
#>  3 -115.1023      282.2045 318.6357 319.2157 0.9908021 0.03304310 TRUE     
#>  best   
#>  <-- BIC
#>         

# Retain the fits so the chosen model needs no re-run; summary() marks
# the minimum-BIC and minimum-ICL rows in its `best` column.
comp_with_fits <- compare_mmm(seqs, k = 2:3, seed = 42, return_fits = TRUE)
summary(comp_with_fits)
#>   k log_likelihood      AIC      BIC      ICL     AvePP    Entropy converged
#> 1 2      -120.8229 275.6458 299.4661 299.9897 0.9920817 0.03537724      TRUE
#> 2 3      -115.1023 282.2045 318.6357 319.2157 0.9908021 0.03304310      TRUE
#>   best
#> 1  BIC
#> 2     
# }
```
