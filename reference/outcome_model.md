# Model a unit-level outcome from sequence or network predictors

`outcome_model()` regresses a unit-level outcome on predictor columns,
such as pattern indicators, topological features from
[`simplicial_features()`](https://pak.dynasite.org/Nestimate/reference/simplicial_features.md),
or other numeric covariates. It returns a tidy effect table with
confidence intervals and multiplicity-corrected p-values. A two-valued
outcome uses a logistic regression, and a numeric outcome uses a linear
regression. Supplying `group` adds a random intercept per group, and
`select = "split"` chooses predictors on one half of the data before
fitting on the other.

Each effect is conditional on the other terms in the model. For a
two-valued outcome, the odds ratio is the factor by which the odds of
the outcome coded `1` change per unit of the predictor. P-values are
corrected across every term except the intercept, including the `adjust`
covariates. When a predictor counts events, it also reflects how long
the unit was observed, so pass that exposure through `adjust`.

## Usage

``` r
outcome_model(
  data,
  outcome,
  predictors,
  group = NULL,
  adjust = NULL,
  family = c("auto", "binomial", "gaussian"),
  select = c("none", "split"),
  n_select = 10L,
  correction = "BH",
  ci_level = 0.95,
  seed = NULL
)

# S3 method for class 'net_outcome_model'
print(x, ...)

# S3 method for class 'net_outcome_model'
summary(object, ...)

# S3 method for class 'net_outcome_model'
plot(x, ...)
```

## Arguments

- data:

  A data frame with one row per unit of analysis. The function removes
  rows that have a missing value in `outcome`, any predictor, any
  `adjust` covariate, or `group`. Every named column must exist in
  `data`, and at least one complete row must remain.

- outcome:

  Name of the outcome column. Under `family = "auto"`, a two-valued
  outcome uses the binomial family and any other outcome uses the
  gaussian family. A gaussian model accepts a numeric or logical
  outcome, whereas a binomial model should be given a two-valued
  outcome.

- predictors:

  Character vector of predictor column names. The function keeps only
  numeric columns with positive variance in the complete rows, so
  convert a logical column with
  [`as.integer()`](https://rdrr.io/r/base/integer.html) first, and it
  records any removed columns in `dropped`. At least one predictor must
  remain after filtering.

- group:

  Name of a grouping column, such as the actor in which units are
  nested. When `lme4` is installed, the function adds a random intercept
  per group. Without `lme4`, the function drops the random intercept,
  issues a warning, and fits a plain regression instead. The default is
  `NULL`.

- adjust:

  Character vector of covariate names entered before the predictors. Use
  it for exposure, because a unit observed longer accumulates more of
  every pattern, so an unadjusted effect can be volume in disguise. The
  default is `NULL`.

- family:

  Model family, chosen from `"auto"`, `"binomial"`, or `"gaussian"`. The
  default `"auto"` infers the family from `outcome`. Under binomial
  coding, `TRUE` or the second value in sort order (level order for a
  factor) becomes `1`, and every other value becomes `0`.

- select:

  Predictor-selection mode, chosen from `"none"` or `"split"`. The
  default `"none"` fits all retained predictors. `"split"` ranks
  predictors on a random half of the rows, or of the groups when `group`
  is supplied, by the absolute z or t statistic from a one-predictor fit
  without `adjust` or `group`, keeps `n_select` predictors, and fits the
  reported model on the other half. With `group`, the complete rows must
  contain at least two groups.

- n_select:

  Number of predictors to retain when `select = "split"`. The default is
  `10L`, and the argument is ignored when `select = "none"`.

- correction:

  Multiplicity-correction method passed to
  [`p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). The default is
  `"BH"`.

- ci_level:

  Confidence level for the intervals, strictly between `0` and `1`. The
  default is `0.95`.

- seed:

  Integer seed that makes the `"split"` partition reproducible. The
  function restores the prior random-number state afterwards, and the
  default is `NULL`.

- x:

  A fitted model object passed to
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- ...:

  Additional arguments, which are not used by
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- object:

  A fitted model object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

The function returns a fitted model object whose printed output shows
the outcome, family, unit count (and group count for mixed fits),
selected term count, `adjust` columns, `dropped` columns, correction
method, and effect table before returning the object invisibly. Calling
[`summary()`](https://rdrr.io/r/base/summary.html) returns the effect
table without the intercept, rounded to three decimals except for
p-values.
[`effects_table()`](https://pak.dynasite.org/Nestimate/reference/effects_table.md)
returns the same table and can also keep the intercept, or only the
significant terms. Calling
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot2` forest plot of the estimates (or odds ratios on a log10 scale
for binomial fits) against a dashed reference line at no effect (`0`, or
`1` for odds ratios).

The returned object contains these fields:

- `effects`: Data frame with one row per model term, including the
  intercept and `adjust` covariates, and columns `term`, `estimate`,
  `std_error`, `statistic`, `ci_lower`, `ci_upper`, `p_value`, and
  `p_adj` (`NA` for the intercept), plus `odds_ratio`, `or_lower`, and
  `or_upper` for binomial fits.

- `model`: The fitted model, from
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html), or from `lme4`
  when a random intercept was added.

- `family`: Resolved model family, either `"binomial"` or `"gaussian"`.

- `n`: Number of rows used to fit the reported model.

- `n_groups`: Number of groups in the fit, or `NA` when no random
  intercept was fitted.

- `selected`: Predictor names included in the reported model.

- `dropped`: Predictor names removed because they were non-numeric or
  had zero variance.

- `adjust`: Copy of the `adjust` argument used.

- `select`: Copy of the `select` argument used.

- `correction`: Copy of the `correction` argument used.

- `ci_level`: Copy of the `ci_level` argument used.

- `outcome`: Copy of the `outcome` argument used.

- `mixed`: Logical flag indicating whether a random intercept was
  fitted.

## Details

### Honest inference

Selecting predictors by their association with the outcome and then
testing them on the same rows invalidates the p-values. Setting
`select = "split"` divides the data in two so that ranking happens on
one half and the reported fit uses the other. The returned inference is
then valid for the selected predictors. When `group` is set, the split
divides groups rather than rows, so no group appears in both halves.
Setting `select = "none"` fits all retained predictors without
splitting.

### Confidence intervals and p-values

Ordinary gaussian fits compute confidence limits from the Student t
distribution using the model's residual degrees of freedom. Binomial
fits and mixed fits use normal (Wald) limits. Because linear mixed
models do not report p-values directly, `outcome_model()` computes them
from the normal distribution of the t statistics.

## See also

`simplicial_features`, `effects_table`

## Examples

``` r
set.seed(1)
d <- data.frame(
  hint    = rbinom(300, 1, 0.4),
  think   = rbinom(300, 1, 0.3),
  n_events = rpois(300, 20),
  actor   = rep(letters[1:10], each = 30)
)
d$success <- rbinom(300, 1, plogis(-0.5 + 0.8 * d$hint))
fit <- outcome_model(d, outcome = "success",
                     predictors = c("hint", "think"),
                     adjust = "n_events")
effects_table(fit)
#>       term estimate std_error statistic ci_lower ci_upper     p_value
#> 1 n_events    0.064     0.026     2.434    0.012    0.115 0.014937387
#> 2     hint    0.635     0.245     2.591    0.155    1.116 0.009562848
#> 3    think   -0.048     0.258    -0.188   -0.555    0.458 0.851074699
#>        p_adj odds_ratio or_lower or_upper
#> 1 0.02240608      1.066    1.012    1.122
#> 2 0.02240608      1.888    1.167    3.053
#> 3 0.85107470      0.953    0.574    1.580
```
