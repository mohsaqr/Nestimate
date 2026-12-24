# Estimate how much each transition changes with a covariate

`transition_effects()` compares the networks that a
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
predicts at two values of a covariate, such as low and high achievement.
Each row of the result is one transition, with its probability at both
values, the difference between them, their ratio and 95% intervals.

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
  also one with `mixed = TRUE` (see *Mixed models*). For the
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods: a
  table from `transition_effects()`, or its
  [`summary()`](https://rdrr.io/r/base/summary.html) for
  [`print()`](https://rdrr.io/r/base/print.html).

- term:

  Character or `NULL`. The covariate whose effect is reported; the other
  covariates keep their observed values. `NULL` (default) reports every
  covariate of the model, each against its own reference value. For the
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  methods: `NULL` (default) for every covariate of the table, or the
  covariate(s) whose contrasts are drawn or listed, so that a table
  computed for several covariates gives one covariate's change network
  or bars per call. A name absent from the table raises
  `nestimate_bad_input`.

- values:

  `NULL` (default) or two values: the reference, then the comparison.
  Numbers for a numeric covariate, levels for a factor. By default a
  numeric covariate is compared at its 75th against its 25th percentile
  over the transitions the model is fitted on (the interquartile
  contrast; labelled `p75` and `p25`), and a factor level by level
  against its first level, one contrast per other level (with levels
  `A`, `B` and `C`: `B` against `A` and `C` against `A`). `values` is
  accepted only with a single `term`. The model is fitted once, so any
  two values can be read without refitting. Names given to the values
  label the table and the plots.

- iter:

  The number of bootstrap resamples (default 200; at least 2). More
  resamples make the limits of the intervals more stable from run to
  run. They do not make the intervals narrower.

- level:

  The confidence level of the intervals (default 0.95). See *Intervals*.

- min_probability:

  Numeric. Only transitions whose pooled probability (the TNA weight,
  covariates ignored) is at least this value are tested (default 0.05).
  Rare transitions have little data behind them. The choice depends on
  the overall probability and not on the size of the change, so it does
  not favour transitions that differ (Bourgon et al., 2010).

- adjust:

  Whether the table also holds p-values, and whether they are adjusted
  for the number of transitions tested. The intervals are the same with
  every choice.

  - `FALSE` (default) gives the intervals only.

  - `"none"` adds the unadjusted p-value `p`.

  - `TRUE` or `"storey"` adds `p` and the adjusted p-value `p_adjusted`.
    See *P-values*.

- sort:

  Logical. `TRUE` (default) sorts by the size of the difference; `FALSE`
  by transition.

- cores:

  Integer. Cores for the bootstrap. Default `1`. With more than one,
  each core draws from its own L'Ecuyer-CMRG stream, seeded from the
  session's random state, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before the call
  reproduces the result for the same `cores`; the session's generator is
  restored afterwards. Parallel draws use forked processes, which
  Windows does not have.

- min_resamples:

  Number between 1 and `iter`. An interval is reported only when at
  least this many bootstrap draws gave a usable value for the transition
  (default half of `iter`). A draw is not usable for an origin state
  that was absent from the resample or whose refit did not converge.
  With fewer usable draws the interval is missing, the direction is
  `"unavailable"`, and a warning of class `nestimate_few_resamples` says
  how many transitions are concerned.

- digits:

  For the [`print()`](https://rdrr.io/r/base/print.html) method:
  decimals shown. Default `2`.

- ...:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method with `type = "network"`: passed to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).
  Otherwise ignored.

- object:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method: an
  object of class `net_transition_effects`.

- alpha:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method: the
  level at which adjusted p-values are counted. Default `0.05`.

- type:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method: `"network"` (default) draws the change network with
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html);
  the others return a ggplot. `"bars"` draws the differences with their
  intervals. `"dumbbell"` draws one row per transition whose interval
  excludes zero, from its probability at the reference value (open
  circle) to its probability at the comparison value (filled circle),
  with the difference beside it; several contrasts are stacked on one
  probability scale. `"terms"` draws the same transitions under every
  covariate of the table, each difference with its interval, and needs
  at least two contrasts.

- width:

  For `type = "network"`: `"change"` (default) draws only the
  transitions whose interval excludes zero, with width by the size of
  the change; `"probability"` draws every transition, width by
  probability, the ones whose interval includes zero grey and dotted.

- minimum:

  For `type = "network"`: transitions below this probability at both
  values are not drawn. Default `0.05`.

- show_top, label_top:

  For `type = "network"`: the number of largest changes drawn and
  labelled (default all).

- top_n:

  For `type = "bars"`, `"dumbbell"` and `"terms"`: the number of largest
  differences drawn. Default `20`.

- title:

  For `type = "network"`: the title; by default the covariate and its
  two values.

- label_with:

  For `type = "network"`: what the edge labels show. `"difference"`
  (default) the signed difference in probability, comparison minus
  reference, such as `-0.13`; `"probabilities"` the two predicted
  probabilities, reference first, such as `0.24 -> 0.12`.

- key:

  Logical. For `type = "network"`: `TRUE` (default) draws a key under
  the network that says what the colours, the line types and the labels
  mean.

- row.names, optional:

  For the [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  method: ignored; the rows are numbered.

- what:

  For [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html):
  `"effects"` (default) the table of contrasts, or `"support"`, one row
  per origin state with what its intervals rest on: `transitions`,
  `actors` (the resampled units with a departure from the state),
  `estimator`, `converged`, `nonconverged_refits` (bootstrap refits of
  the state that did not converge and were left out), `tested`
  (transitions tested per contrast) and `min_resamples` (the fewest
  usable draws among them).

## Value

A data frame of class `net_transition_effects` with one row per tested
transition of each contrast:

- `from`, `to`:

  The state the transition leaves and the state it enters.

- `term`, `reference`, `comparison`:

  The covariate and the two values that are compared.

- `pooled`:

  The probability of the transition with the covariates ignored, which
  is its TNA weight.

- `prob_reference`, `prob_comparison`:

  The predicted probabilities at the two values.

- `difference`, `lower`, `upper`:

  The comparison probability minus the reference probability, and its
  interval. A positive value means that the transition is more likely at
  the comparison value.

- `excludes_zero`:

  Whether the interval of the difference lies entirely above or below
  zero.

- `ratio`, `ratio_lower`, `ratio_upper`:

  The comparison probability divided by the reference probability, and
  its interval from the same resamples. A ratio of 2 means twice as
  likely. A small difference can have a large ratio when both
  probabilities are low. It is `NA` when the reference probability is 0.

- `p`, `p_adjusted`:

  The p-values, when `adjust` asks for them.

- `resamples`:

  The number of draws in which the contrast could be calculated.

[`print()`](https://rdrr.io/r/base/print.html) names the covariate and
its values above the table, gives the number of transitions tested and
how many intervals exclude zero, and rounds to `digits` decimals.

[`summary()`](https://rdrr.io/r/base/summary.html) returns only the
transitions whose interval excludes zero, with the same columns. Its
print also counts how many rise and fall and, with adjusted p-values,
how many are below `alpha`.

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
every tested transition as a plain data frame, with a further column
`direction`: `"rises"` or `"falls"` when the interval lies above or
below zero, `"unclear"` when it includes zero and `"unavailable"` when
there is no interval.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns
invisibly the drawn edges for `type = "network"` (`from`, `to`,
`prob_reference`, `prob_comparison`, `difference`, `direction`), and a
ggplot for the other types.

## Details

A coefficient of the regression compares one next state with a reference
next state on the log-odds scale, which is hard to read as a change in
the network. The difference is on the scale of the network itself: 0.10
means that the transition is ten percentage points more likely at the
second value. An interval that excludes zero supports a change in that
direction under the fitted model. An interval that includes zero does
not show that the transition stays the same, because a small change can
remain undetected. The effects are associations and do not show that the
covariate causes the change.

## Intervals

The intervals come from a cluster bootstrap. Each resample draws the
actors of the model with replacement, together with all their
transitions, refits the model and calculates the difference and the
ratio again. Drawing whole actors allows for the likeness of one actor's
sequences. Without an `actor` in the model, whole sequences are drawn.

The limits are percentiles of the resampled values. With \\B\\ resamples
and a share \\p\\ left out in each tail, they are the values of rank
\\(B + 1) p\\ and \\(B + 1)(1 - p)\\, interpolated between neighbours
(Davison & Hinkley, 1997).

## P-values

The p-value `p` is two-sided and counts how often the resampled
difference falls on the other side of zero. With \\B\\ usable resamples,
of which \\n_1\\ are at or below zero and \\n_2\\ at or above it, it is
\\\min(1, 2 (\min(n_1, n_2) + 1) / (B + 1))\\, or 1 when every resampled
difference is zero. Its smallest possible value therefore depends on
`iter`: with 200 resamples it is 0.01.

`p_adjusted` controls the expected share of false findings among the
transitions of one contrast that are declared significant (the false
discovery rate) with the method of Storey (2002). It is never larger
than the adjustment of Benjamini and Hochberg, which is used when no
p-value lies above 0.5. The probabilities that leave one state sum to
one, so the tests depend on each other and the adjusted values are
approximate.

## Mixed models

For a model fitted with `mixed = TRUE`, the probabilities are those of a
typical actor and unit, with the random effects at zero. The intervals
and p-values come from `iter` draws of the fixed effects from their
estimated sampling distribution and not from a bootstrap. `cores` and
`min_resamples` are not used.

## The change network

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
transitions that change as a network. Blue solid edges are more likely
at the comparison value, and red dashed edges are less likely. Each
label gives the signed difference in probability or, with
`label_with = "probabilities"`, the two probabilities with the reference
first. Up to four contrasts are drawn in one row.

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
