# Coefficient table of a transition regression or a cluster covariate model

The coefficients of a multinomial logit with their standard errors, Wald
intervals, odds ratios, p-values and significance stars, one row per
coefficient:

## Usage

``` r
coef_table(x, intercept = FALSE, level = 0.95, adjust = "none")

# S3 method for class 'net_coef_table'
print(x, digits = 2L, html = FALSE, file = NULL, title = NULL, ...)

# S3 method for class 'net_coef_table'
knit_print(x, options = NULL, title = NULL, ...)

# S3 method for class 'net_coef_table'
plot(x, title = NULL, ...)
```

## Arguments

- x:

  A `net_transition_regression` or `net_transition_mixed` from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
  or a `net_clustering` from
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  or a `net_mmm` from
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
  fitted with `covariates` and a logit estimator, a `net_outcome_model`
  from
  [`outcome_model()`](https://pak.dynasite.org/Nestimate/reference/outcome_model.md),
  or a `net_mlvar` from
  [`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md).
  For the methods: a `net_coef_table`.

- intercept:

  Logical. Keep the intercepts. Default `FALSE`.

- level:

  Numeric. Coverage of the Wald interval. Default `0.95`.

- adjust:

  A method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html), or
  `"none"` (default). It is applied once to the p-values of every row of
  the table (after the intercepts are dropped, unless
  `intercept = TRUE`), across all origin states or clusters together,
  not block by block. With a method other than `"none"`, the stars and
  the grey rows follow the adjusted p-values.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html): decimals of the
  estimates. Default `2`; p-values are shown to three significant
  digits, below 0.001 as `< 0.001`.

- html:

  For [`print()`](https://rdrr.io/r/base/print.html): `TRUE` writes the
  table as an HTML page and opens it in the viewer or the browser (in a
  session that is not interactive it says where the file is). Default
  `FALSE`.

- file:

  For `print(html = TRUE)`: the HTML file to write. `NULL` (default)
  writes a temporary file.

- title:

  For `print(html = TRUE)`, `knit_print()` and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the title.
  `NULL` (default) names the model.

- ...:

  Unused.

- options:

  For `knit_print()`: the chunk options, passed by knitr.

## Value

An object of class `net_coef_table`: a data frame with one row per
coefficient. For a transition regression its columns are `from` (origin
state), `to` (next state) and `baseline` (the next state the log odds
are taken against); for a cluster covariate model `cluster` and
`reference` (the reference cluster); for an outcome model and an mlVAR
fit `outcome` (and `predictor` for mlVAR). Then `term`, `estimate`,
`std_error`, `statistic` (z, or t for a Gaussian outcome model without
groups), `lower`, `upper` (the interval), `odds_ratio` (logit models
only), `p`, `p_adjusted` (with `adjust`) and `stars` (`"***"` below
0.001, `"**"` below 0.01, `"*"` below 0.05). The attribute `blocks`
describes each origin state or cluster.
[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) a ggplot.

## Details

- for a
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
  plain or mixed, the log odds of moving to a next state rather than to
  the baseline next state of its origin state (the first in order), per
  unit of a term, in one block per origin state;

- for the covariate model of
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  or
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
  (fitted with `covariates`), the log odds of belonging to a cluster
  rather than to the reference cluster, in one block per cluster;

- for an
  [`outcome_model()`](https://pak.dynasite.org/Nestimate/reference/outcome_model.md),
  its terms, as log odds for a binomial outcome and on the outcome's
  scale for a Gaussian one;

- for a
  [`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md)
  fit, the fixed lagged (temporal) coefficients, in one block per
  outcome variable.

The table is an addition:
[`effects_table()`](https://pak.dynasite.org/Nestimate/reference/effects_table.md),
[`coefs()`](https://pak.dynasite.org/Nestimate/reference/coefs.md) and
the results of these functions are unchanged.

[`print()`](https://rdrr.io/r/base/print.html) gives the table by block,
and `print(x, html = TRUE)` opens it as a page in the viewer or the
browser. In an R Markdown or Quarto document a chunk that returns the
table sets it as a ruled table, as the latents package sets its result
tables: HTML with rules above and below the table and under its header,
a booktabs table in LaTeX, a Markdown table elsewhere.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
estimates with their intervals.

The standard errors are the square roots of the diagonal of the inverse
information matrix at the estimates. For an origin state fitted with the
penalized estimator the curvature of its normal(0, 5) prior is added, so
they are the standard deviations of the normal approximation to the
posterior; for the bias-reduced estimator they are those of
[`brglm2::brmultinom()`](https://rdrr.io/pkg/brglm2/man/brmultinom.html);
for a mixed fit those of the fixed effects from glmmTMB; for a cluster
covariate model, an outcome model and an mlVAR fit those the fit
reports. The intervals and p-values use the normal distribution, except
for a Gaussian outcome model without groups, which uses t on its
residual degrees of freedom, as
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) does. In a plain
transition regression they treat the transitions as independent, so its
intervals are too narrow when actors differ;
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
gives intervals from resampling actors, on the probability scale.

Read every row against its baseline: a coefficient compares two next
states (or two clusters), so a change in the baseline moves every row of
its block.

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md),
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md),
[`outcome_model()`](https://pak.dynasite.org/Nestimate/reference/outcome_model.md),
[`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
coefficients <- coef_table(fit)
coefficients
#> Coefficients of the transition regression on Achiever
#>   log odds against the baseline next state; 95% Wald intervals; * p < 0.05, ** p < 0.01, *** p < 0.001
#> 
#> From adapt (509 transitions; baseline cohesion; penalized estimator)
#>  Next state        Term Estimate   SE        95% CI Odds ratio     p  
#>   consensus AchieverLow    −0.19 0.24 [−0.65, 0.28]       0.83 0.435  
#>  coregulate AchieverLow     2.58 1.66 [−0.68, 5.83]      13.15 0.121  
#>     discuss AchieverLow     0.56 0.52 [−0.46, 1.57]       1.75 0.281  
#>     emotion AchieverLow    −0.31 0.33 [−0.96, 0.34]       0.73 0.346  
#>     monitor AchieverLow     0.12 0.59 [−1.04, 1.28]       1.13 0.833  
#>        plan AchieverLow     0.01 0.81 [−1.57, 1.59]       1.01 0.988  
#> 
#> From cohesion (1695 transitions; baseline adapt; penalized estimator)
#>  Next state        Term Estimate   SE        95% CI Odds ratio       p   
#>    cohesion AchieverLow     0.21 1.22 [−2.18, 2.59]       1.23   0.864   
#>   consensus AchieverLow     1.92 1.13 [−0.30, 4.15]       6.85  0.0899   
#>  coregulate AchieverLow     2.82 1.14  [0.58, 5.05]      16.73  0.0135  *
#>     discuss AchieverLow     2.82 1.15  [0.56, 5.07]      16.70  0.0143  *
#>     emotion AchieverLow     2.04 1.14 [−0.19, 4.28]       7.73   0.073   
#>     monitor AchieverLow     3.22 1.17  [0.94, 5.51]      25.03 0.00574 **
#>        plan AchieverLow     1.93 1.14 [−0.30, 4.16]       6.90  0.0901   
#>   synthesis AchieverLow    −1.99 3.00 [−7.87, 3.88]       0.14   0.506   
#> 
#> From consensus (6329 transitions; baseline adapt)
#>  Next state        Term Estimate   SE         95% CI Odds ratio      p  
#>    cohesion AchieverLow    −1.04 0.43 [−1.89, −0.20]       0.35 0.0156 *
#>   consensus AchieverLow    −0.32 0.38  [−1.05, 0.42]       0.73  0.402  
#>  coregulate AchieverLow    −0.09 0.37  [−0.81, 0.64]       0.92  0.816  
#>     discuss AchieverLow    −0.81 0.37 [−1.54, −0.08]       0.44  0.029 *
#>     emotion AchieverLow    −0.54 0.38  [−1.28, 0.20]       0.58  0.154  
#>     monitor AchieverLow     0.24 0.38  [−0.51, 1.00]       1.28  0.526  
#>        plan AchieverLow    −0.11 0.37  [−0.83, 0.61]       0.90  0.771  
#>   synthesis AchieverLow    −0.38 0.47  [−1.30, 0.53]       0.68   0.41  
#> 
#> From coregulate (1970 transitions; baseline adapt)
#>  Next state        Term Estimate   SE        95% CI Odds ratio       p   
#>    cohesion AchieverLow     0.71 0.44 [−0.15, 1.56]       2.03   0.104   
#>   consensus AchieverLow     1.06 0.39  [0.30, 1.82]       2.89 0.00613 **
#>  coregulate AchieverLow     1.55 0.50  [0.58, 2.52]       4.72 0.00175 **
#>     discuss AchieverLow     0.96 0.38  [0.22, 1.70]       2.61  0.0106  *
#>     emotion AchieverLow     0.36 0.38 [−0.38, 1.11]       1.44   0.341   
#>     monitor AchieverLow     0.49 0.40 [−0.29, 1.26]       1.63   0.219   
#>        plan AchieverLow     0.49 0.38 [−0.25, 1.23]       1.63   0.194   
#>   synthesis AchieverLow     0.67 0.49 [−0.29, 1.64]       1.96   0.171   
#> 
#> From discuss (3951 transitions; baseline adapt)
#>  Next state        Term Estimate   SE         95% CI Odds ratio       p    
#>    cohesion AchieverLow    −2.25 0.22 [−2.68, −1.81]       0.11 < 0.001 ***
#>   consensus AchieverLow    −2.30 0.17 [−2.63, −1.96]       0.10 < 0.001 ***
#>  coregulate AchieverLow    −1.32 0.19 [−1.70, −0.95]       0.27 < 0.001 ***
#>     discuss AchieverLow    −1.34 0.17 [−1.69, −1.00]       0.26 < 0.001 ***
#>     emotion AchieverLow    −1.74 0.19 [−2.10, −1.37]       0.18 < 0.001 ***
#>     monitor AchieverLow    −1.07 0.27 [−1.60, −0.54]       0.34 < 0.001 ***
#>        plan AchieverLow    −1.76 0.34 [−2.42, −1.10]       0.17 < 0.001 ***
#>   synthesis AchieverLow    −1.10 0.18 [−1.46, −0.75]       0.33 < 0.001 ***
#> 
#> From emotion (2837 transitions; baseline adapt; penalized estimator)
#>  Next state        Term Estimate   SE        95% CI Odds ratio      p  
#>    cohesion AchieverLow     0.80 0.73 [−0.63, 2.23]       2.23  0.272  
#>   consensus AchieverLow     0.70 0.73 [−0.73, 2.13]       2.01   0.34  
#>  coregulate AchieverLow     1.52 0.75  [0.04, 3.00]       4.56 0.0444 *
#>     discuss AchieverLow     0.35 0.74 [−1.09, 1.80]       1.43   0.63  
#>     emotion AchieverLow     1.21 0.74 [−0.24, 2.66]       3.36  0.101  
#>     monitor AchieverLow     1.09 0.75 [−0.39, 2.56]       2.97  0.148  
#>        plan AchieverLow     1.01 0.74 [−0.43, 2.45]       2.75  0.169  
#>   synthesis AchieverLow    −3.14 2.53 [−8.10, 1.82]       0.04  0.214  
#> 
#> From monitor (1433 transitions; baseline adapt)
#>  Next state        Term Estimate   SE        95% CI Odds ratio     p  
#>    cohesion AchieverLow     0.21 0.55 [−0.88, 1.29]       1.23 0.709  
#>   consensus AchieverLow    −0.02 0.52 [−1.04, 1.00]       0.98 0.966  
#>  coregulate AchieverLow     0.21 0.55 [−0.87, 1.30]       1.24 0.697  
#>     discuss AchieverLow     0.01 0.51 [−0.99, 1.01]       1.01 0.984  
#>     emotion AchieverLow    −0.13 0.53 [−1.17, 0.92]       0.88  0.81  
#>     monitor AchieverLow    −0.10 0.64 [−1.35, 1.16]       0.91 0.879  
#>        plan AchieverLow    −0.10 0.52 [−1.11, 0.91]       0.90 0.843  
#>   synthesis AchieverLow    −0.34 0.65 [−1.62, 0.94]       0.71 0.605  
#> 
#> From plan (6157 transitions; baseline adapt)
#>  Next state        Term Estimate   SE        95% CI Odds ratio     p  
#>    cohesion AchieverLow     0.34 0.88 [−1.39, 2.07]       1.41 0.699  
#>   consensus AchieverLow     0.79 0.87 [−0.91, 2.49]       2.21 0.361  
#>  coregulate AchieverLow     0.07 0.89 [−1.67, 1.81]       1.07 0.937  
#>     discuss AchieverLow     1.03 0.87 [−0.68, 2.74]       2.80 0.237  
#>     emotion AchieverLow     0.36 0.87 [−1.34, 2.06]       1.43  0.68  
#>     monitor AchieverLow     0.81 0.87 [−0.90, 2.52]       2.25 0.353  
#>        plan AchieverLow     1.05 0.87 [−0.65, 2.75]       2.86 0.225  
#>   synthesis AchieverLow    −1.61 1.36 [−4.28, 1.06]       0.20 0.237  
#> 
#> From synthesis (652 transitions; baseline adapt; penalized estimator)
#>  Next state        Term Estimate   SE         95% CI Odds ratio       p    
#>    cohesion AchieverLow    −0.49 0.48  [−1.42, 0.44]       0.61   0.302    
#>   consensus AchieverLow    −1.15 0.22 [−1.57, −0.73]       0.32 < 0.001 ***
#>  coregulate AchieverLow     0.76 0.56  [−0.34, 1.85]       2.13   0.175    
#>     discuss AchieverLow     0.36 0.43  [−0.48, 1.20]       1.43   0.403    
#>     emotion AchieverLow    −0.60 0.35  [−1.29, 0.09]       0.55  0.0862    
#>     monitor AchieverLow     2.27 1.69  [−1.04, 5.57]       9.65   0.179    
#>        plan AchieverLow    −2.52 0.41 [−3.33, −1.72]       0.08 < 0.001 ***
plot(coefficients)

```
