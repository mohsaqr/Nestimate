# Tabulate the coefficients of a regression on transitions, clusters or outcomes

`coef_table()` puts the coefficients of a fitted model in one table,
with one row per coefficient and its standard error, confidence
interval, p-value and, for a logit model, odds ratio. The table prints
in blocks, one per part of the model, becomes a formatted table in an R
Markdown or Quarto document, and can be drawn as a figure. Use it to
report a model in full.

For a transition regression, first read the results as probabilities
with
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md).
A coefficient compares two next states with each other, so its sign does
not say whether a transition becomes more or less likely; see *How to
read a coefficient*.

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

  A fitted model: a
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
  with or without random intercepts; a
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  or
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
  result fitted with `covariates` and an estimator other than `"chisq"`,
  which gives no coefficients; an
  [`outcome_model()`](https://pak.dynasite.org/Nestimate/reference/outcome_model.md);
  or a
  [`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md)
  fit. For the methods, the table that `coef_table()` returns.

- intercept:

  Whether to keep the intercepts (default `FALSE`). An intercept
  describes the case where every numeric covariate is 0 and every
  categorical one is at its reference level, which is often not of
  interest.

- level:

  Coverage of the confidence interval (default 0.95).

- adjust:

  The correction of the p-values for the number of coefficients: a
  method of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  such as `"holm"` or `"BH"`, or `"none"` (default). It covers all rows
  of the table together, not each block on its own, and adds the column
  `p_adjusted`, which then decides the stars. The intervals are not
  adjusted. Without a correction, about 5% of the coefficients that are
  truly 0 have a star.

- baseline:

  For a transition regression, the next state that the others are
  compared with in each block. `"first"` (default) takes the first one
  in the order of the network's states, however rare it is. `"common"`
  takes the most common next state of each origin state, which gives
  more precise comparisons when the first one is rare. The model stays
  the same; only the comparisons change.

- min_count:

  For a transition regression, the number of times a transition must
  occur for its coefficients to be shown (default 0, all). A coefficient
  of a transition that occurs a few times can be very large and still
  have a small p-value. When the baseline itself is rarer than this, the
  whole block is left out; `baseline = "common"` avoids that.

- significant:

  `TRUE` keeps only the coefficients with a star. Default `FALSE`. The
  p-values are those of the full table, and a coefficient that is left
  out is not shown to be 0.

- style:

  The look of the formatted table in an HTML document and of
  `print(html = TRUE)`. `"plain"` (default) is one ruled table. `"bars"`
  groups the rows under a heading for each origin state, cluster or
  outcome, adds a bar for each estimate, blue above 0 and red below, and
  sets a separate table for each term of a transition regression. The
  longest bar of each table is its largest estimate, so bars cannot be
  compared between tables. Printing to the console and other document
  formats use the plain table.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html): the number of
  decimals (default 2). The p-values always have three significant
  digits, and those below 0.001 are shown as `< 0.001`.

- html:

  For [`print()`](https://rdrr.io/r/base/print.html): `TRUE` opens the
  table as a web page in the viewer or browser, from where it can be
  copied into a text. In a session that is not interactive the page is
  written and its location reported. Default `FALSE`.

- file:

  For `print(html = TRUE)`: the file to write. `NULL` (default) uses a
  temporary file.

- title:

  The title of the formatted table and of the figure. `NULL` (default)
  names the model.

- ...:

  Not used.

- options:

  For documents: the chunk options, which knitr supplies.

## Value

A `net_coef_table`, a data frame with one row per coefficient. The first
columns say which coefficient it is and depend on the model:

- Transition regression:

  `from`, the origin state; `to`, the next state; and `baseline`, the
  next state it is compared with, chosen with the argument `baseline`.

- Clusters:

  `cluster`, and `reference`, the cluster it is compared with.

- Outcome model:

  `outcome`, the name of the outcome.

- Multilevel VAR:

  `outcome`, and `predictor`, the variable whose earlier value predicts
  it. The term adds the lag, as in `happy (lag 1)`.

The other columns are the same for all models:

- `term`:

  The covariate. For a categorical covariate the level is added to its
  name, so `AchieverLow` compares low achievers with the reference
  level.

- `estimate`:

  The coefficient. In a logit model it is the change in the log odds for
  one unit of the covariate, or for its level against the reference
  level. In an outcome model of a numeric outcome and in a multilevel
  VAR it is the change in the outcome itself.

- `std_error`:

  The standard error of the coefficient. See *Standard errors*.

- `statistic`:

  The estimate divided by its standard error.

- `lower`, `upper`:

  The confidence interval of the estimate.

- `odds_ratio`:

  Only for logit models: `exp(estimate)`, the number the odds are
  multiplied by for one unit of the covariate. 1 means no change. It is
  a ratio of odds and not of probabilities, so an odds ratio of 2 does
  not mean twice as likely.

- `p`:

  The p-value of the test that the coefficient is 0.

- `p_adjusted`:

  Only with `adjust`: the corrected p-value.

- `stars`:

  `"***"` for a p-value below 0.001, `"**"` below 0.01, `"*"` below
  0.05.

The interval, the test and the stars are missing when the standard error
cannot be computed. [`print()`](https://rdrr.io/r/base/print.html)
returns the table invisibly and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) a ggplot.

A model without covariates gives a table without rows, unless
`intercept = TRUE`. Another object, or a clustering without a covariate
model, raises an error of class `nestimate_bad_input`, and so do
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a table
without rows, and `baseline` or `min_count` for a model other than a
transition regression.

## How to read a coefficient

In the example, `progress` runs from close to 0 at the start of a
program to 1 at its end. From Disengaged, the coefficient for the next
state Average is -1.58 with the baseline Active, an odds ratio of 0.21.
Late in the program the odds that a disengaged student moves to Average
rather than to Active are about a fifth of what they are at the start.

The sign alone can mislead. The coefficient for staying Disengaged is
-0.26, which seems to say that staying becomes less likely. The
predicted probability of staying in fact rises, from 0.37 at a progress
of 0.1 to 0.58 at the end. The coefficient is negative only because the
move to Active, the baseline, increases even more in proportion.
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
gives such probabilities.

Every row of a block is compared with the same baseline, so another
baseline would change all of them, although the model is the same. In a
clustering, the reference cluster has this role.

A coefficient without a star is not shown to be 0. Its interval gives
the values that fit the data.

## Standard errors

- Transition regression without `actor`:

  The usual ones of a multinomial logit, which treat the transitions as
  independent. For a state fitted with the penalty they take it into
  account.

- Transition regression with `actor`:

  Clustered by actor (Liang & Zeger, 1986). The estimates are the same,
  and the standard errors allow for the likeness of one actor's
  transitions. They are often too small with few actors, and missing for
  a state that only one actor leaves, with a warning of class
  `nestimate_few_actors`. When a next state never occurs at some value
  of a covariate, the actors cannot differ there and the clustered error
  becomes far too small. In an origin state fitted with `"penalized"` or
  `"firth"`, or where maximum likelihood has no finite estimate, the
  larger of the clustered and the usual one is therefore given.

- Mixed transition regression:

  Those of the fixed coefficients, which describe a typical actor. The
  random intercepts already allow for the likeness of one actor's
  sequences.

- Clusters, outcome model, multilevel VAR:

  Those the fitted model reports. In a clustering they take the clusters
  as known, although the clusters were found in the same data.

The intervals and tests use the normal distribution. An outcome model of
a numeric outcome without groups uses the t distribution with its
residual degrees of freedom.

## The figure

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws every
estimate with its interval, in one panel per origin state, cluster or
outcome. The dotted line marks 0, no association. Estimates without a
star are faded. In a transition regression, colour and shape show the
term.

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
