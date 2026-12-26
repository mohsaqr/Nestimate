# Estimate how much each transition changes with a covariate

`transition_effects()` compares the networks that a
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
model predicts at two values of a covariate, such as low and high
achievement. Each row of the returned table holds one tested transition
for one contrast. It reports the predicted probability at both values,
the difference between them, the ratio between them, and intervals
around both estimates.

## Usage

``` r
transition_effects(
  x,
  term = NULL,
  values = NULL,
  iter = 200,
  level = 0.95,
  min_probability = 0.05,
  adjust = FALSE,
  sort = TRUE,
  cores = 1L,
  min_resamples = ceiling(iter/2)
)

# S3 method for class 'net_transition_effects'
print(x, digits = 2L, ...)

# S3 method for class 'net_transition_effects'
summary(object, alpha = 0.05, term = NULL, ...)

# S3 method for class 'summary.net_transition_effects'
print(x, digits = 2L, ...)

# S3 method for class 'net_transition_effects'
plot(
  x,
  type = c("network", "bars", "dumbbell", "terms"),
  width = c("change", "probability"),
  minimum = 0.05,
  show_top = Inf,
  label_top = Inf,
  top_n = 20,
  title = NULL,
  term = NULL,
  label_with = c("difference", "probabilities"),
  key = TRUE,
  ...
)

# S3 method for class 'net_transition_effects'
as.data.frame(
  x,
  row.names = NULL,
  optional = FALSE,
  term = NULL,
  what = c("effects", "support"),
  ...
)
```

## Arguments

- x:

  A fitted model from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
  including one fitted with `mixed = TRUE`. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), supply a
  table from `transition_effects()`. For
  [`print()`](https://rdrr.io/r/base/print.html) on a summary, supply
  the output of [`summary()`](https://rdrr.io/r/base/summary.html).

- term:

  A character vector or `NULL` naming the covariate whose effect is
  reported, while other covariates stay at their observed values. The
  default `NULL` reports every covariate of the model, each against its
  own reference value. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), `NULL`
  keeps every covariate in the table, and naming one or more covariates
  filters the contrasts shown or returned. The names must be in the
  table.

- values:

  `NULL` (default) or two values giving the reference first and the
  comparison second, as numbers for a numeric covariate or levels for a
  factor. By default, a numeric covariate is compared at its 75th
  against its 25th percentile over the transitions in the fit (labelled
  `p75` and `p25`), and a factor is compared level by level against its
  first level, so levels `A`, `B` and `C` give `B` against `A` and `C`
  against `A`. The model is fitted once, so any two values can be read
  without refitting. This argument is accepted only when `term` names a
  single covariate, and names on `values` label the table and plots.

- iter:

  The number of bootstrap resamples, defaulting to `200` and requiring
  at least `2`. More resamples make the interval limits more stable
  across runs, without narrowing the intervals.

- level:

  The confidence level of the intervals, defaulting to `0.95`. See
  Intervals below.

- min_probability:

  A numeric threshold, defaulting to `0.05`, for the pooled transition
  probability (the TNA weight ignoring covariates). Only transitions
  meeting this threshold are tested, which keeps rare transitions with
  sparse data out of the tests without favouring large changes (Bourgon
  et al., 2010).

- adjust:

  Controls whether p-values are included and adjusted across the
  transitions of a contrast. `FALSE` (default) omits p-values, `"none"`
  adds `p`, and `TRUE` or `"storey"` adds `p` and `p_adjusted` without
  changing the intervals.

- sort:

  A logical value, defaulting to `TRUE`, that orders rows by the size of
  the difference. Setting `FALSE` orders rows by transition instead.

- cores:

  The number of cores for the bootstrap, defaulting to `1`. Multiple
  cores use forked processes (unavailable on Windows) and separate
  L'Ecuyer-CMRG streams seeded from the session state so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) remains
  reproducible for a fixed `cores` count. The session's generator is
  restored afterwards.

- min_resamples:

  A number between `1` and `iter` (default `ceiling(iter / 2)`) setting
  the fewest usable bootstrap draws needed to report an interval. Draws
  are unusable when the origin state is absent from the resample or its
  refit does not converge; fewer draws leave the interval missing, set
  direction to `"unavailable"`, and give a warning with the number of
  transitions concerned.

- digits:

  The number of decimal places shown by
  [`print()`](https://rdrr.io/r/base/print.html), defaulting to `2`.

- ...:

  Extra arguments forwarded to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  when [`plot()`](https://rdrr.io/r/graphics/plot.default.html) uses
  `type = "network"`, and ignored otherwise.

- object:

  A table from `transition_effects()` passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- alpha:

  The significance threshold, defaulting to `0.05`, used by
  [`summary()`](https://rdrr.io/r/base/summary.html) to count the
  adjusted p-values below it.

- type:

  The plot style for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `"network"`
  (default) draws the change network with
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html),
  while `"bars"`, `"dumbbell"`, and `"terms"` return a ggplot. `"bars"`
  shows differences with intervals, `"dumbbell"` plots transitions whose
  intervals exclude zero from reference (open) to comparison (filled)
  with the difference beside them, and `"terms"` compares the same
  transitions across covariates (needing at least two contrasts).

- width:

  For `type = "network"`, `"change"` (default) draws only transitions
  whose interval excludes zero with width scaled by change size.
  `"probability"` draws all transitions with width scaled by probability
  and marks intervals covering zero in grey and dotted lines.

- minimum:

  For `type = "network"`, transitions below this probability at both
  values are omitted, defaulting to `0.05`.

- show_top:

  For `type = "network"`, the number of largest changes drawn,
  defaulting to all transitions.

- label_top:

  For `type = "network"`, the number of largest changes labelled,
  defaulting to all transitions.

- top_n:

  For `"bars"`, `"dumbbell"`, and `"terms"`, the number of largest
  differences drawn, defaulting to `20`.

- title:

  For `type = "network"`, the plot title; by default it names the
  covariate and its two values.

- label_with:

  For `type = "network"`, `"difference"` (default) labels edges with
  comparison minus reference (such as `-0.13`), while `"probabilities"`
  shows both probabilities with reference first (such as
  `0.24 -> 0.12`).

- key:

  A logical value, defaulting to `TRUE`, that draws a legend beneath
  `type = "network"` explaining colours, line types, and labels.

- row.names:

  Ignored by
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html); output
  rows are numbered sequentially.

- optional:

  Ignored by
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html); output
  rows are numbered sequentially.

- what:

  Selects `"effects"` (default) for the contrast table or `"support"`
  for one summary row per origin state. The support table reports
  `transitions`, `actors` (resampled units departing the state),
  `estimator`, `converged`, `nonconverged_refits` (excluded nonconverged
  bootstrap refits), `tested` (transitions tested per contrast), and
  `min_resamples` (the fewest usable draws among them).

## Value

A data frame with one row per tested transition in each contrast:

- `from`: Origin state of the transition.

- `to`: Destination state of the transition.

- `term`: Covariate name for the contrast.

- `reference`: Reference value of the covariate.

- `comparison`: Comparison value of the covariate.

- `pooled`: Transition probability ignoring covariates, equal to the TNA
  weight.

- `prob_reference`: Predicted probability at the reference value.

- `prob_comparison`: Predicted probability at the comparison value.

- `difference`: `prob_comparison` minus `prob_reference`; positive
  values mean higher probability at the comparison value.

- `lower`: Lower interval limit for `difference`.

- `upper`: Upper interval limit for `difference`.

- `excludes_zero`: Whether the interval for `difference` lies wholly
  above or wholly below zero.

- `ratio`: `prob_comparison / prob_reference`, so `2` means twice as
  likely, or `NA` when `prob_reference` is `0`; low probabilities can
  produce large ratios from small differences.

- `ratio_lower`: Lower interval limit for `ratio` from the same
  resamples.

- `ratio_upper`: Upper interval limit for `ratio` from the same
  resamples.

- `p`: Unadjusted two-sided p-value when requested by `adjust`.

- `p_adjusted`: Adjusted p-value when requested by `adjust`.

- `resamples`: Number of resamples in which the contrast could be
  computed.

[`print()`](https://rdrr.io/r/base/print.html) writes the covariate,
values, tested count, excluding-zero count, and interval note above the
table rounded to `digits`.
[`summary()`](https://rdrr.io/r/base/summary.html) keeps only
transitions whose interval excludes zero with the same columns, and its
[`print()`](https://rdrr.io/r/base/print.html) also reports how many
rise and fall and, with adjusted p-values, how many are below `alpha`.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
every tested transition as a plain data frame with a column `direction`.
It is `"rises"` or `"falls"` when the interval lies above or below zero,
`"unclear"` when it includes zero, and `"unavailable"` when there is no
interval. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
invisibly returns drawn edges (`from`, `to`, `prob_reference`,
`prob_comparison`, `difference`, `direction`) for `"network"` and a
ggplot otherwise.

## Details

A regression coefficient compares one destination state against a
reference destination state on the log-odds scale. That scale is hard to
read as a change in a transition network.

Predicted probability differences sit directly on the network scale. A
difference of `0.10` means the transition is ten percentage points more
likely at the comparison value.

An interval that excludes zero supports a change in that direction under
the fitted model. An interval that includes zero does not prove no
change, because a small difference can go undetected. These estimates
describe associations and do not establish causation.

### Intervals

The intervals come from a cluster bootstrap. Each resample draws actors
with replacement along with all of their transitions, refits the model,
and recomputes differences and ratios. Sampling whole actors accounts
for similarity within an actor's sequences; if the model has no actor,
whole sequences are resampled instead.

Interval limits are percentiles of the resampled estimates. For `B`
resamples and tail share `p`, they sit at ranks `(B + 1) * p` and
`(B + 1) * (1 - p)`, interpolated between neighbouring values (Davison &
Hinkley, 1997).

### P-values

The two-sided p-value `p` counts how often resampled differences fall on
the opposite side of zero. With `B` usable resamples, `n_1` at or below
zero, and `n_2` at or above zero, it equals
`min(1, 2 * (min(n_1, n_2) + 1) / (B + 1))`, or `1` when all resampled
differences are zero. Its minimum therefore depends on `iter`, reaching
about `0.01` when `iter = 200`.

`p_adjusted` controls the expected share of false discoveries within a
contrast using the method of Storey (2002). It never exceeds the
Benjamini-Hochberg adjustment, which is used when no p-value exceeds
`0.5`. Because outgoing probabilities from a state sum to one, tests are
dependent and the adjusted values are approximate.

### Mixed models

For a model fitted with `mixed = TRUE`, probabilities are evaluated at
zero random effects, representing a typical actor and unit. Intervals
and p-values use `iter` draws from the fixed effects' estimated sampling
distribution rather than bootstrap refits, so `cores` and
`min_resamples` are unused.

### The change network

When [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a
change network, blue solid edges indicate higher probability at the
comparison value and red dashed edges indicate lower probability. Edge
labels show the signed probability difference or, with
`label_with = "probabilities"`, both probabilities with the reference
first. Up to four contrasts appear in one row.

## References

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and Their
Application*. Cambridge University Press.
[doi:10.1017/CBO9780511802843](https://doi.org/10.1017/CBO9780511802843)

Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering
increases detection power for high-throughput experiments. *PNAS*,
107(21), 9546-9551.
[doi:10.1073/pnas.0914005107](https://doi.org/10.1073/pnas.0914005107)

Storey, J. D. (2002). A direct approach to false discovery rates.
*Journal of the Royal Statistical Society B*, 64(3), 479-498.
[doi:10.1111/1467-9868.00346](https://doi.org/10.1111/1467-9868.00346)

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
to fit the model;
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
for the network at one value;
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
for the change over many values of a numeric covariate;
[`effects_agreement()`](https://pak.dynasite.org/Nestimate/reference/effects_agreement.md)
to compare two tables of effects.

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = c("Achiever", "progress"),
                             actor = "Group")
set.seed(1)
# 20 resamples for speed; use at least 200 in an analysis
eff <- transition_effects(fit, term = "Achiever", values = c("Low", "High"),
                          iter = 20)
# the transitions whose interval excludes zero
summary(eff)
#> Transition effects of Achiever: High against Low
#>   46 transitions tested; 25 intervals exclude zero (10 rise, 15 fall)
#>   [95% interval]
#> 
#>        from         to  Low High           difference              ratio
#>     discuss  consensus 0.21 0.42    0.21 [0.20, 0.24]  1.98 [1.91, 2.20]
#>   synthesis  consensus 0.38 0.58    0.19 [0.11, 0.30]  1.50 [1.26, 1.87]
#>   synthesis      adapt 0.30 0.14 -0.16 [-0.26, -0.11]  0.47 [0.26, 0.61]
#>   synthesis       plan 0.02 0.14    0.12 [0.07, 0.16] 5.91 [2.27, 14.50]
#>     discuss      adapt 0.12 0.02 -0.10 [-0.11, -0.09]  0.20 [0.16, 0.23]
#>   consensus    discuss 0.14 0.23    0.10 [0.08, 0.12]  1.70 [1.52, 1.96]
#>        plan       plan 0.42 0.33 -0.09 [-0.12, -0.07]  0.79 [0.71, 0.84]
#>    cohesion  consensus 0.45 0.54    0.09 [0.03, 0.14]  1.19 [1.06, 1.33]
#>    cohesion coregulate 0.17 0.08 -0.09 [-0.12, -0.06]  0.49 [0.40, 0.60]
#>  coregulate    discuss 0.31 0.23 -0.07 [-0.09, -0.02]  0.77 [0.71, 0.92]
#>     discuss  synthesis 0.18 0.11 -0.07 [-0.09, -0.05]  0.60 [0.52, 0.72]
#>   consensus       plan 0.43 0.36 -0.07 [-0.09, -0.05]  0.84 [0.80, 0.89]
#>        plan    emotion 0.12 0.18    0.07 [0.04, 0.09]  1.58 [1.34, 1.81]
#>   synthesis    discuss 0.09 0.03 -0.06 [-0.10, -0.02]  0.33 [0.20, 0.79]
#>  coregulate    emotion 0.15 0.20    0.06 [0.02, 0.10]  1.39 [1.13, 1.79]
#>     discuss    discuss 0.22 0.17 -0.05 [-0.08, -0.03]  0.76 [0.66, 0.86]
#>  coregulate       plan 0.22 0.27    0.05 [0.02, 0.11]  1.23 [1.10, 1.67]
#>  coregulate  consensus 0.16 0.11 -0.05 [-0.08, -0.02]  0.69 [0.52, 0.87]
#>     emotion    discuss 0.08 0.12    0.04 [0.02, 0.06]  1.57 [1.19, 1.87]
#>    cohesion    discuss 0.08 0.04 -0.04 [-0.06, -0.03]  0.49 [0.38, 0.62]
#>   consensus coregulate 0.21 0.17 -0.04 [-0.06, -0.02]  0.83 [0.74, 0.88]
#>     emotion    emotion 0.09 0.06 -0.03 [-0.05, -0.01]  0.67 [0.51, 0.91]
#>     discuss coregulate 0.10 0.07 -0.02 [-0.04, -0.01]  0.75 [0.60, 0.91]
#>   consensus    emotion 0.06 0.08    0.02 [0.01, 0.03]  1.30 [1.18, 1.62]
#>        plan    discuss 0.07 0.06 -0.01 [-0.02, -0.00]  0.81 [0.72, 0.94]
#> 
# the largest differences, with or without support
head(eff)
#> Transition effects of Achiever: High against Low
#>   46 transitions tested, 25 with an interval that excludes zero; 6 shown
#>   [95% interval]; * the interval of the difference excludes zero
#> 
#>       from        to  Low High             difference              ratio
#>    discuss consensus 0.21 0.42    0.21 [0.20, 0.24] *  1.98 [1.91, 2.20]
#>  synthesis consensus 0.38 0.58    0.19 [0.11, 0.30] *  1.50 [1.26, 1.87]
#>  synthesis     adapt 0.30 0.14 -0.16 [-0.26, -0.11] *  0.47 [0.26, 0.61]
#>  synthesis      plan 0.02 0.14    0.12 [0.07, 0.16] * 5.91 [2.27, 14.50]
#>    discuss     adapt 0.12 0.02 -0.10 [-0.11, -0.09] *  0.20 [0.16, 0.23]
#>  consensus   discuss 0.14 0.23    0.10 [0.08, 0.12] *  1.70 [1.52, 1.96]
#> 
```
