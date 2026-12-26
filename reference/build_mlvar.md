# Estimate multilevel vector autoregression networks

`build_mlvar()` fits a multilevel vector autoregression to intensive
longitudinal panel data and returns three networks. Researchers use it
with experience sampling or ecological momentary assessment data, where
many people are measured on many occasions.

The temporal network is directed and holds fixed-effect lagged
regression coefficients. The weight in row `i`, column `j` is the effect
of variable `i` at an earlier occasion on variable `j` now, so edges run
from the earlier variable to the one it predicts. The contemporaneous
network is undirected and holds partial correlations of within-person
residuals at the same occasion. The between-subjects network is also
undirected and holds partial correlations of person means.

Each variable is regressed, in a mixed model, on every variable `lag`
occasions earlier and on the other variables' person means. Temporal and
contemporaneous effects are fixed, and only intercepts are random.
Temporal and contemporaneous edges describe within-person relations
averaged over people. Between-subjects edges describe how people who
differ in one variable on average differ in another (Epskamp et al.,
2018).

Because only random intercepts are estimated, the networks do not show
how people differ in their dynamics. A temporal edge is a lagged
predictive association, and a contemporaneous edge has no temporal
order. Call
[`coefs()`](https://pak.dynasite.org/Nestimate/reference/coefs.md) for
each temporal coefficient with its standard error, p-value, and
confidence interval, and inspect those values before interpreting any
single temporal edge.

## Usage

``` r
build_mlvar(
  data,
  vars,
  id,
  day = NULL,
  beep = NULL,
  lag = 1L,
  standardize = FALSE
)

# S3 method for class 'net_mlvar'
print(x, ...)

# S3 method for class 'net_mlvar'
summary(object, ...)

# S3 method for class 'net_mlvar'
plot(x, layer = NULL, ...)
```

## Arguments

- data:

  A data frame with one row per measurement occasion. All column names
  listed in `vars`, `id`, `day`, and `beep` must exist in this table.

- vars:

  A character vector of at least two column names to model.

- id:

  A single column name identifying the person on each row.

- day:

  An optional column name identifying the day or session of each row.
  When supplied, lagged pairs are formed only within the same day. The
  default is `NULL`.

- beep:

  An optional column name numbering the measurement occasions. When
  `NULL` (the default), row position within each person and day is used.
  A column given here must number each occasion of a person, or of a
  person and day, only once.

- lag:

  A single number greater than or equal to `1` setting how many
  occasions back the temporal predictors lie. Setting `lag = 2`
  regresses each variable on every variable two occasions earlier, not
  lags `1` and `2`. The default is `1L`.

- standardize:

  A single logical value controlling whether each variable is grand-mean
  centred and divided by its pooled standard deviation before
  augmentation. The default is `FALSE`, matching the `scale = FALSE`
  setting in `mlVAR::mlVAR()` rather than that package's own `TRUE`
  default; `FALSE` is the only setting validated against `mlVAR`.

- x:

  A fitted object passed to
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- ...:

  Additional arguments passed to plotting helpers; not used by
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`summary()`](https://rdrr.io/r/base/summary.html).

- object:

  A fitted object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- layer:

  An optional character string choosing `"temporal"`,
  `"contemporaneous"`, or `"between"` for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The default
  is `NULL`, which draws all three networks side by side.

## Value

A list of three networks with model-level results stored as attributes.
Each layer is a network wrapper built from its weight matrix without raw
data.

- `temporal`: Directed network (method `"mlvar_temporal"`) of
  fixed-effect lagged coefficients, where entry `(i, j)` runs from
  predictor `i` at `t - lag` to outcome `j` at `t`.

- `contemporaneous`: Undirected network (method
  `"mlvar_contemporaneous"`) of partial correlations among within-person
  residuals.

- `between`: Undirected network (method `"mlvar_between"`) of partial
  correlations among person means.

- `coefs` attribute: Data frame returned by
  [`coefs()`](https://pak.dynasite.org/Nestimate/reference/coefs.md),
  with one row per outcome-predictor pair and columns `outcome`,
  `predictor`, `beta`, `se`, `t`, `p`, `ci_lower`, `ci_upper`, and
  `significant`.

- `n_obs` attribute: Number of rows in the augmented panel after
  removing missing values.

- `n_subjects` attribute: Number of remaining subjects.

- `lag` attribute: Lag value used.

- `standardize` attribute: Whether variables were standardised before
  augmentation.

[`print()`](https://rdrr.io/r/base/print.html) reports the counts of
subjects, observations, variables, lag, and significant temporal edges,
then returns its input invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) prints the three
weight matrices and significant temporal edges, then returns the
[`coefs()`](https://pak.dynasite.org/Nestimate/reference/coefs.md) table
visibly, so at the console the table follows the matrices. The package
`idiographic` has its own [`print()`](https://rdrr.io/r/base/print.html)
and [`summary()`](https://rdrr.io/r/base/summary.html) for this result,
but those of Nestimate are the ones that run.

## Details

Estimation is delegated to
[`idiographic::fit_mlvar()`](https://pak.dynasite.org/idiographic/reference/fit_mlvar.html)
with fixed temporal and contemporaneous effects and
`estimator = "lmer"`. The pipeline follows these steps:

1.  Drop rows with missing values in `id`, `day`, or `beep`, and
    grand-mean standardise each variable when `standardize = TRUE`.

2.  Expand the per-person, per-day occasion grid and right-join the
    original values to form the augmented panel.

3.  Add within-person lagged predictors and person-mean predictors.

4.  Fit a mixed model with `REML = FALSE` for each outcome on the
    within-person predictors, the other variables' person means, and a
    random intercept for `id`.

5.  Compute the contemporaneous partial correlations from the
    within-person residuals as
    `cor2pcor(D %*% cov2cor(cor(resid)) %*% D)`, where `D` holds the
    residual standard deviations of the models on its diagonal.

6.  Compute the between-subjects partial correlations as
    `cor2pcor(pseudoinverse(forcePositive(D (I - Gamma))))`. Here
    `Gamma` holds the coefficients of the person means, and `D` holds
    the inverse variances of the random intercepts on its diagonal.

The p-values of the temporal coefficients are two-sided and come from
the normal distribution, and `significant` marks rows with `p < 0.05`.

Results agree with `mlVAR::mlVAR()` to machine precision (largest
difference below `1e-10`) on 25 real ESM datasets from `openesm` and 20
simulated configurations. They also match exactly the implementation
that Nestimate carried before 0.9.0, on all layers, coefficients, and
observation counts, across settings of `lag`, `standardize`, `day`, and
`beep`.

The temporal weight matrix has predictors in rows and outcomes in
columns, matching `mlVAR::getNet(, "temporal")`. It is the transpose of
the matrix `Beta` in `mlVAR`. Because edges are read from row to column,
temporal edges run from the predictor at `t - lag` to the outcome at
`t`. Earlier versions of Nestimate (1.0.9 and before) did not transpose
this matrix, so edges pointed the opposite way.

When there is no between-person variance (a random-intercept standard
deviation of zero), the between-subjects network cannot be estimated.
Since Nestimate 0.9.0 this raises a warning and returns a zero matrix by
convention; earlier versions of Nestimate returned the zero matrix
silently.

### Plotting and dispatch

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws all three
networks side by side, or one network when `layer` is set. It uses
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
when `cograph` is installed and base graphics otherwise, and each
network layer can also be drawn on its own.

Because each layer is a wrapper around its weight matrix and carries no
raw data, the verbs that resample or reread the data,
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`network_reliability()`](https://pak.dynasite.org/Nestimate/reference/network_reliability.md),
and
[`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md),
fail on the fit and on each layer.
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
also refuses them because they are not transition networks.
[`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md)
and [`summary()`](https://rdrr.io/r/base/summary.html) read the weights
and work on each layer, and
[`coefs()`](https://pak.dynasite.org/Nestimate/reference/coefs.md) gives
the model output.

## References

Epskamp, S., Waldorp, L. J., Mõttus, R., & Borsboom, D. (2018). The
Gaussian graphical model in cross-sectional and time-series data.
*Multivariate Behavioral Research*, 53(4), 453-480.
[doi:10.1080/00273171.2018.1454823](https://doi.org/10.1080/00273171.2018.1454823)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)

## Examples

``` r
# A three-variable ESM panel: 20 people x 20 beeps. `tired` is driven by
# `happy` one beep earlier, so the temporal network should recover it.
if (requireNamespace("lme4", quietly = TRUE)) {
  set.seed(1)
  n_beep <- 20
  ar1 <- function(n, phi) as.numeric(stats::filter(stats::rnorm(n), phi,
                                                   method = "recursive"))
  panel <- do.call(rbind, lapply(seq_len(20), function(i) {
    happy <- ar1(n_beep, 0.4)
    data.frame(
      id    = i,
      beep  = seq_len(n_beep),
      happy = happy + stats::rnorm(1),
      calm  = ar1(n_beep, 0.3) + stats::rnorm(1),
      tired = 0.5 * c(0, happy[-n_beep]) + stats::rnorm(n_beep) +
              stats::rnorm(1)
    )
  }))
  fit <- build_mlvar(panel, vars = c("happy", "calm", "tired"),
                     id = "id", beep = "beep")
  fit
  coefs(fit)
  summary(fit)
}
#> === mlVAR Summary ===
#> Subjects: 20  | Observations: 380  | Variables: 3  | Lag: 1 
#> Standardized: FALSE 
#> 
#> --- Temporal Network (rows: predictor at t - lag; columns: outcome) ---
#>         happy    calm   tired
#> happy  0.3034 -0.0699  0.4950
#> calm  -0.0521  0.2252 -0.0236
#> tired  0.0025 -0.0511 -0.0898
#> 
#> Significant temporal edges (p < 0.05):
#>   outcome predictor   beta     se     t        p
#> 1   happy     happy 0.3034 0.0509 5.961 2.50e-09
#> 2    calm      calm 0.2252 0.0507 4.446 8.76e-06
#> 3   tired     happy 0.4950 0.0513 9.656 4.62e-22
#> 
#> --- Contemporaneous Network ---
#>         happy    calm   tired
#> happy  0.0000 -0.1005  0.0356
#> calm  -0.1005  0.0000 -0.0230
#> tired  0.0356 -0.0230  0.0000
#> 
#> --- Between-Subjects Network ---
#>         happy    calm  tired
#> happy  0.0000 -0.2812 0.0967
#> calm  -0.2812  0.0000 0.0838
#> tired  0.0967  0.0838 0.0000
#> 
#>   outcome predictor         beta         se           t            p
#> 1   happy     happy  0.303439780 0.05090043  5.96143847 2.500271e-09
#> 2   happy      calm -0.052058528 0.05405686 -0.96303275 3.355311e-01
#> 3   happy     tired  0.002524451 0.04659591  0.05417753 9.567937e-01
#> 4    calm     happy -0.069875366 0.04770161 -1.46484298 1.429638e-01
#> 5    calm      calm  0.225222041 0.05065968  4.44578533 8.757136e-06
#> 6    calm     tired -0.051100146 0.04366760 -1.17020726 2.419176e-01
#> 7   tired     happy  0.494960751 0.05125695  9.65646054 4.615350e-22
#> 8   tired      calm -0.023644879 0.05443549 -0.43436510 6.640233e-01
#> 9   tired     tired -0.089803421 0.04692228 -1.91387584 5.563602e-02
#>      ci_lower    ci_upper significant
#> 1  0.20367677 0.403202790        TRUE
#> 2 -0.15800803 0.053890974       FALSE
#> 3 -0.08880185 0.093850752       FALSE
#> 4 -0.16336880 0.023618068       FALSE
#> 5  0.12593090 0.324513180        TRUE
#> 6 -0.13668707 0.034486783       FALSE
#> 7  0.39449897 0.595422534        TRUE
#> 8 -0.13033649 0.083046729       FALSE
#> 9 -0.18176940 0.002162561       FALSE
```
