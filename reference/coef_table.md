# Tabulate the coefficients of a regression on transitions, clusters or outcomes

`coef_table()` collects the coefficients of a fitted model into one
table. Each row holds one coefficient along with its standard error,
confidence interval, p-value, and, for a logit model, odds ratio. The
table prints in blocks, one per part of the model, renders in R Markdown
or Quarto documents, and can be drawn as a figure. Use it to report a
model in full.

For a transition regression, read the results as probabilities with
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
first. A coefficient compares two next states against each other, so its
sign does not show whether a transition becomes more or less likely. See
How to read a coefficient below.

## Usage

``` r
coef_table(
  x,
  intercept = FALSE,
  level = 0.95,
  adjust = "none",
  baseline = c("first", "common"),
  min_count = 0,
  significant = FALSE,
  style = c("plain", "bars")
)

# S3 method for class 'net_coef_table'
print(x, digits = 2L, html = FALSE, file = NULL, title = NULL, ...)

# S3 method for class 'net_coef_table'
knit_print(x, options = NULL, title = NULL, ...)

# S3 method for class 'net_coef_table'
plot(x, title = NULL, ...)
```

## Arguments

- x:

  A fitted model passed to `coef_table()`. Supported inputs are a
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  fit with or without random intercepts, a
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  or
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
  fit with `covariates` and an estimator other than `"chisq"`, an
  [`outcome_model()`](https://pak.dynasite.org/Nestimate/reference/outcome_model.md)
  fit, or a
  [`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md)
  fit. For [`print()`](https://rdrr.io/r/base/print.html),
  `knit_print()`, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), `x` is the
  table returned by `coef_table()`.

- intercept:

  Controls whether to keep intercept rows, with default `FALSE`. An
  intercept describes a case where every numeric covariate is `0` and
  every categorical covariate is at its reference level, which is often
  not of interest.

- level:

  Sets the coverage of the confidence interval, with default `0.95`.
  Changing it widens or narrows the intervals.

- adjust:

  Sets the multiple-testing correction for p-values using a method from
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) such as
  `"holm"` or `"BH"`, or `"none"` by default. The adjustment spans all
  rows of the table together rather than each block separately, adds
  `p_adjusted`, and governs the significance stars. Confidence intervals
  are not adjusted, and without a correction about 5% of coefficients
  that are truly `0` receive a star.

- baseline:

  Chooses the comparison next state in each block of a transition
  regression. `"first"` (default) uses the first next state in the
  network's state order, regardless of how rare it is, while `"common"`
  uses the most common next state for each origin state, which gives
  more precise comparisons when the first one is rare. The fitted model
  does not change; only the contrasts change.

- min_count:

  Sets the minimum number of times a transition must occur to appear in
  a transition regression table, with default `0` (all transitions).
  Rare transitions can produce very large coefficients with small
  p-values, and when the baseline itself is rarer than `min_count`, the
  whole block is omitted; using `baseline = "common"` avoids that.

- significant:

  Controls whether to keep only rows that have a significance star, with
  default `FALSE`. Filtering uses the p-values from the full table, and
  a coefficient that is left out is not shown to be `0`.

- style:

  Sets the layout of the formatted HTML table and of
  `print(html = TRUE)`. `"plain"` (default) produces one ruled table,
  whereas `"bars"` groups rows under headings for origin state, cluster,
  or outcome, adds a bar for each estimate (blue above `0`, red below,
  grey without a star), and splits a transition regression into one
  table per term; because each table scales its longest bar to its
  largest estimate, bars cannot be compared across tables. Console
  printing and other document formats use the plain table.

- digits:

  Sets the number of decimal places of the table that
  [`print()`](https://rdrr.io/r/base/print.html) writes to the console,
  with default `2`. P-values in it always display three significant
  digits, and values below `0.001` appear as `< 0.001`.

- html:

  Controls whether [`print()`](https://rdrr.io/r/base/print.html) opens
  the table as a web page in the viewer or browser for copying, with
  default `FALSE`. In a non-interactive session, the file is written and
  its path is reported.

- file:

  Sets the output path when `print(html = TRUE)` writes a web page, with
  default `NULL` for a temporary file.

- title:

  Sets the title of the formatted table and the figure, with default
  `NULL` to name the model. With `style = "bars"`, the tables of a
  transition regression are headed by their terms instead.

- ...:

  Unused extra arguments.

- options:

  Chunk options supplied by `knitr` during document rendering.

## Value

`coef_table()` returns a data frame with one row per coefficient. The
leading columns identify the coefficient and depend on the model:

- Transition regression: `from` (origin state), `to` (next state), and
  `baseline` (comparison next state chosen by `baseline`).

- Clusters: `cluster` and `reference` (comparison cluster).

- Outcome model: `outcome` (outcome name).

- Multilevel VAR: `outcome` and `predictor` (variable whose earlier
  value predicts `outcome`).

The remaining columns are shared across models:

- `term`: The covariate, with the level appended for categorical
  predictors (for example, `AchieverLow` compares low achievers to the
  reference level). In a multilevel VAR it is the predictor with its
  lag, such as `happy (lag 1)`.

- `estimate`: The coefficient, on the log-odds scale for logit models
  and on the outcome scale for numeric outcome models and multilevel
  VAR. It is the change for one unit of the covariate, or for its level
  against the reference level.

- `std_error`: The standard error of the coefficient.

- `statistic`: `estimate / std_error`.

- `lower`, `upper`: Bounds of the confidence interval for `estimate`.

- `odds_ratio`: Present only for logit models, equal to `exp(estimate)`
  (the multiplier on the odds per unit change in the covariate, where
  `1` means no change; an odds ratio of `2` does not mean twice as
  likely).

- `p`: The two-sided p-value for testing `estimate = 0`.

- `p_adjusted`: Present only when `adjust` is not `"none"`, holding the
  adjusted p-value.

- `stars`: `"***"` for `p < 0.001` (or `p_adjusted < 0.001`), `"**"` for
  `< 0.01`, and `"*"` for `< 0.05`.

Intervals and test statistics are missing, and the stars are empty, when
the standard error cannot be computed.
[`print()`](https://rdrr.io/r/base/print.html) returns the table
invisibly, and [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns a `ggplot`. A model without covariates produces zero rows unless
`intercept = TRUE`. A table without rows cannot be plotted, and
`baseline` and `min_count` can be changed only for a transition
regression.

## Details

### How to read a coefficient

In the example, `progress` runs from near `0` at the start of a program
to `1` at the end. Starting from `Disengaged`, the coefficient for
moving to `Average` against baseline `Active` is `-1.58`, an odds ratio
of `0.21`. Late in the program, the odds that a disengaged student moves
to `Average` rather than `Active` are about a fifth of their value at
the start.

The sign alone can mislead. The coefficient for staying `Disengaged` is
`-0.26`, which seems to mean staying becomes less likely. In fact, the
predicted probability of staying rises from `0.37` at `progress = 0.1`
to `0.58` at the end, because the baseline move to `Active` grows even
faster in proportion. Use
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
to inspect those probabilities.

Every row in a block uses the same baseline, so switching baselines
changes all rows in the block while leaving the model unchanged. In a
clustering model, the reference cluster plays the same role. A
coefficient without a star is not shown to equal `0`; its confidence
interval shows the values consistent with the data.

### Standard errors

- Transition regression without `actor`: Uses the usual multinomial
  logit standard errors, treating transitions as independent and
  incorporating any penalty used to fit the state.

- Transition regression with `actor`: Clusters standard errors by actor
  following Liang and Zeger (1986). Point estimates stay unchanged,
  while standard errors allow for similarity within an actor's
  transitions. With few actors they are often too small, and they are
  missing, with a warning, when only one actor leaves a state. When a
  next state never occurs at some covariate value, actors cannot differ
  there and clustered errors become far too small, so for origin states
  fitted with `"penalized"` or `"firth"`, or where maximum likelihood
  lacks a finite estimate, the larger of the clustered and usual errors
  is reported.

- Mixed transition regression: Reports the standard errors of the fixed
  coefficients, which describe a typical actor. The random intercepts
  already account for similarity within an actor's sequences.

- Clusters, outcome model, multilevel VAR: Reports the standard errors
  from the fitted model. For clusters, those errors treat the clusters
  as known even though they were estimated from the same data.

Confidence intervals and tests use the reference distribution of the
fitted model: a `t` distribution on the residual degrees of freedom for
an outcome model of a numeric outcome without groups, and the normal
distribution otherwise.

### The figure

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws every
estimate with its confidence interval in one panel per origin state,
cluster, or outcome. A dotted vertical line marks `0` (no association),
and estimates without a star are faded. In a transition regression,
colour and shape distinguish the terms.

## References

Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, 73(1), 13-22.
[doi:10.1093/biomet/73.1.13](https://doi.org/10.1093/biomet/73.1.13)

## See also

[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
for the same model as differences in probability;
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md),
[`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md),
[`outcome_model()`](https://pak.dynasite.org/Nestimate/reference/outcome_model.md)
and
[`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md)
for the models.

## Examples

``` r
# does the next engagement state depend on how far the program has progressed?
net <- build_ftna(trajectories)
fit <- transition_regression(net, covariates = "progress")
coef_table(fit)
#> Coefficients of the transition regression on progress
#>   log odds against the baseline next state; 95% Wald intervals; * p < 0.05, ** p < 0.01, *** p < 0.001
#> 
#> From Active (658 transitions; baseline Active)
#>  Next state     Term Estimate   SE        95% CI Odds ratio      p  
#>     Average progress     0.22 0.31 [−0.38, 0.83]       1.25  0.468  
#>  Disengaged progress    −1.43 0.78 [−2.96, 0.10]       0.24 0.0665  
#> 
#> From Average (751 transitions; baseline Active)
#>  Next state     Term Estimate   SE        95% CI Odds ratio     p  
#>     Average progress     0.40 0.33 [−0.24, 1.04]       1.49 0.221  
#>  Disengaged progress    −0.10 0.41 [−0.90, 0.70]       0.91 0.809  
#> 
#> From Disengaged (325 transitions; baseline Active)
#>  Next state     Term Estimate   SE         95% CI Odds ratio      p  
#>     Average progress    −1.58 0.65 [−2.85, −0.30]       0.21 0.0153 *
#>  Disengaged progress    −0.26 0.63  [−1.49, 0.98]       0.77  0.683  

# p-values corrected for the six coefficients of the table
coef_table(fit, adjust = "holm")
#> Coefficients of the transition regression on progress
#>   log odds against the baseline next state; 95% Wald intervals; * p < 0.05, ** p < 0.01, *** p < 0.001 (holm-adjusted)
#> 
#> From Active (658 transitions; baseline Active)
#>  Next state     Term Estimate   SE        95% CI Odds ratio      p p (adjusted)
#>     Average progress     0.22 0.31 [−0.38, 0.83]       1.25  0.468            1
#>  Disengaged progress    −1.43 0.78 [−2.96, 0.10]       0.24 0.0665        0.333
#>   
#>   
#>   
#> 
#> From Average (751 transitions; baseline Active)
#>  Next state     Term Estimate   SE        95% CI Odds ratio     p p (adjusted)
#>     Average progress     0.40 0.33 [−0.24, 1.04]       1.49 0.221        0.882
#>  Disengaged progress    −0.10 0.41 [−0.90, 0.70]       0.91 0.809            1
#>   
#>   
#>   
#> 
#> From Disengaged (325 transitions; baseline Active)
#>  Next state     Term Estimate   SE         95% CI Odds ratio      p
#>     Average progress    −1.58 0.65 [−2.85, −0.30]       0.21 0.0153
#>  Disengaged progress    −0.26 0.63  [−1.49, 0.98]       0.77  0.683
#>  p (adjusted)  
#>        0.0915  
#>             1  

# against the most common next state, only the coefficients with a star
coef_table(fit, baseline = "common", min_count = 10, significant = TRUE)
#> Coefficients of the transition regression on progress
#>   log odds against the baseline, the most common next state; 95% Wald intervals; * p < 0.05, ** p < 0.01, *** p < 0.001
#> 
#> From Disengaged (325 transitions; baseline Disengaged)
#>  Next state     Term Estimate   SE         95% CI Odds ratio       p   
#>     Average progress    −1.32 0.42 [−2.15, −0.49]       0.27 0.00186 **

# the estimates with their intervals, one panel per origin state
plot(coef_table(fit))

```
