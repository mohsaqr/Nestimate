# Effect of a covariate on every transition

The difference and the ratio between the networks a
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
predicts at two values of one covariate, for every transition, with
percentile intervals from a cluster bootstrap. The difference is the
absolute effect on the transition probability, the ratio the relative
one: unlike the odds ratio of a coefficient, which compares a next state
with a reference next state, it belongs to the transition itself. Each
resample draws the model's `actor` units with replacement, refits the
model and recomputes the difference.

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

  A `net_transition_regression`. For the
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

  Integer of at least two. Number of bootstrap resamples. Default `200`.

- level:

  Numeric. Coverage of the percentile interval. Default `0.95`.

- min_probability:

  Numeric. Only transitions whose pooled probability (the TNA weight,
  covariates ignored) is at least this value are tested. The filter does
  not look at the contrast (independent filtering, Bourgon, Gentleman &
  Huber 2010). Default `0.05`.

- adjust:

  Whether, and how, the table adjusts for the number of transitions
  tested. `FALSE` (default): the interval only. `TRUE`: adds `p`, the
  two-sided bootstrap p-value, and `p_adjusted`. Of the `B` usable draws
  of the difference, let `n_le` be those at or below 0 and `n_ge` those
  at or above 0; `p` is `min(1, 2 * min(n_le + 1, n_ge + 1) / (B + 1))`,
  and 1 when every draw is 0. `p_adjusted` is Storey's adaptive false
  discovery rate over the tested transitions of a contrast, whose values
  are never larger than Benjamini-Hochberg's (when the upper tail is
  empty, the adjustment uses Benjamini-Hochberg). A type may be named
  instead: `"storey"` is the same as `TRUE`, and `"none"` adds the
  unadjusted `p` only.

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
  least this many bootstrap draws gave a usable value for the
  transition; a draw is not usable for an origin state that was absent
  from the resample or whose refit did not converge. Otherwise the
  interval is missing, the direction is `"unavailable"`, and a warning
  of class `nestimate_few_resamples` says how many. Default: half of
  `iter`.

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

An object of class `net_transition_effects`, a data frame with one row
per tested transition: `from`, `to`, `term`, `reference`, `comparison`,
`pooled` (the TNA weight), `prob_reference`, `prob_comparison`
(predicted probabilities), `difference` (comparison minus reference),
`lower`, `upper` (percentile interval), `excludes_zero`, `ratio`
(comparison divided by reference: how many times as likely the
transition is at the comparison value), `ratio_lower`, `ratio_upper`
(its percentile interval from the same resamples; a resample whose
reference probability is 0 has no ratio), `p` and `p_adjusted` (with
`adjust` `TRUE`, `"none"` or `"storey"`) and `resamples` (draws in which
the contrast could be computed).
[`print()`](https://rdrr.io/r/base/print.html) names the covariate and
its two values once, above the table, gives the number of transitions
tested and how many intervals exclude zero (also for
[`head()`](https://rdrr.io/r/utils/head.html) of the table), and rounds
to `digits` decimals (default `2`), each effect beside its interval,
p-values to two significant digits.
[`summary()`](https://rdrr.io/r/base/summary.html) returns the rows
whose interval of the difference excludes zero (of the covariates in
`term`, when given), with the same columns, as a data frame of class
`summary.net_transition_effects`; its print gives the number of
transitions tested, how many intervals exclude zero, rise and fall, and,
with adjusted p-values, how many are below `alpha`.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
every tested transition (of the covariates in `term`, when given) as a
plain data frame with the same columns and `direction` after
`excludes_zero`: `"rises"` or `"falls"` when the interval lies above or
below zero, `"unclear"` when it includes zero, `"unavailable"` without
an interval. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns invisibly the drawn edges (network: `from`, `to`,
`prob_reference`, `prob_comparison`, `difference`, `direction`) or a
ggplot (bars, dumbbell, terms). Several change networks, up to four, are
drawn in one row.

## Details

In the change network, blue solid edges rise from the reference to the
comparison value and red dashed edges fall, as the key under the network
says. Each label gives the signed difference in probability, or with
`label_with = "probabilities"` the two probabilities, reference first;
it sits beside its edge, away from nodes and other labels where the edge
leaves room. The transitions of one row are dependent, since their
probabilities sum to one, so `p_adjusted` is a network-wide benchmark
rather than an exact error rate.

## Mixed fits

`x` may also be a fit of `transition_regression(mixed = TRUE)`. The
table has the same columns; the probabilities hold the random effects at
zero, and the intervals and the p-values come from `iter` draws of the
fixed effects from their estimated sampling distribution, not from a
bootstrap. `cores` and `min_resamples` are not used.

## References

Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering
increases detection power for high-throughput experiments. *PNAS*,
107(21), 9546-9551.
[doi:10.1073/pnas.0914005107](https://doi.org/10.1073/pnas.0914005107)

Storey, J. D. (2002). A direct approach to false discovery rates.
*Journal of the Royal Statistical Society B*, 64(3), 479-498.
[doi:10.1111/1467-9868.00346](https://doi.org/10.1111/1467-9868.00346)

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md),
[`effects_agreement()`](https://pak.dynasite.org/Nestimate/reference/effects_agreement.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = c("Achiever", "progress"),
                             actor = "Group")
set.seed(1)
eff <- transition_effects(fit, term = "Achiever", values = c("Low", "High"),
                          iter = 20)
summary(eff)
#> Transition effects of Achiever: High against Low
#>   46 transitions tested; 26 intervals exclude zero (10 rise, 16 fall)
#>   [95% interval]
#> 
#>        from         to  Low High           difference              ratio
#>     discuss  consensus 0.21 0.42    0.21 [0.20, 0.24]  1.98 [1.92, 2.19]
#>   synthesis  consensus 0.38 0.58    0.19 [0.13, 0.28]  1.50 [1.31, 1.81]
#>   synthesis      adapt 0.30 0.14 -0.16 [-0.24, -0.11]  0.47 [0.31, 0.60]
#>   synthesis       plan 0.02 0.14    0.12 [0.07, 0.16] 5.91 [2.98, 13.28]
#>     discuss      adapt 0.12 0.02 -0.10 [-0.11, -0.09]  0.20 [0.16, 0.22]
#>   consensus    discuss 0.14 0.23    0.10 [0.08, 0.12]  1.70 [1.54, 1.91]
#>        plan       plan 0.42 0.33 -0.09 [-0.11, -0.07]  0.79 [0.74, 0.83]
#>    cohesion  consensus 0.45 0.54    0.09 [0.03, 0.13]  1.19 [1.07, 1.31]
#>    cohesion coregulate 0.17 0.08 -0.09 [-0.11, -0.06]  0.49 [0.40, 0.59]
#>  coregulate    discuss 0.31 0.23 -0.07 [-0.09, -0.03]  0.77 [0.71, 0.91]
#>     discuss  synthesis 0.18 0.11 -0.07 [-0.09, -0.05]  0.60 [0.53, 0.71]
#>   consensus       plan 0.43 0.36 -0.07 [-0.09, -0.05]  0.84 [0.80, 0.89]
#>        plan    emotion 0.12 0.18    0.07 [0.05, 0.09]  1.58 [1.41, 1.80]
#>   synthesis    discuss 0.09 0.03 -0.06 [-0.09, -0.02]  0.33 [0.20, 0.67]
#>  coregulate    emotion 0.15 0.20    0.06 [0.02, 0.09]  1.39 [1.14, 1.73]
#>     discuss    discuss 0.22 0.17 -0.05 [-0.08, -0.03]  0.76 [0.66, 0.85]
#>  coregulate       plan 0.22 0.27    0.05 [0.02, 0.10]  1.23 [1.11, 1.52]
#>  coregulate  consensus 0.16 0.11 -0.05 [-0.08, -0.02]  0.69 [0.54, 0.85]
#>     emotion    discuss 0.08 0.12    0.04 [0.03, 0.06]  1.57 [1.29, 1.86]
#>    cohesion    discuss 0.08 0.04 -0.04 [-0.06, -0.03]  0.49 [0.38, 0.61]
#>   consensus coregulate 0.21 0.17 -0.04 [-0.06, -0.02]  0.83 [0.74, 0.88]
#>     emotion    emotion 0.09 0.06 -0.03 [-0.05, -0.01]  0.67 [0.52, 0.85]
#>     discuss coregulate 0.10 0.07 -0.02 [-0.04, -0.01]  0.75 [0.63, 0.88]
#>     emotion       plan 0.11 0.09 -0.02 [-0.03, -0.00]  0.81 [0.70, 0.99]
#>   consensus    emotion 0.06 0.08    0.02 [0.01, 0.03]  1.30 [1.18, 1.61]
#>        plan    discuss 0.07 0.06 -0.01 [-0.02, -0.00]  0.81 [0.72, 0.93]
#> 
head(eff)
#> Transition effects of Achiever: High against Low
#>   46 transitions tested, 26 with an interval that excludes zero; 6 shown
#>   [95% interval]; * the interval of the difference excludes zero
#> 
#>       from        to  Low High             difference              ratio
#>    discuss consensus 0.21 0.42    0.21 [0.20, 0.24] *  1.98 [1.92, 2.19]
#>  synthesis consensus 0.38 0.58    0.19 [0.13, 0.28] *  1.50 [1.31, 1.81]
#>  synthesis     adapt 0.30 0.14 -0.16 [-0.24, -0.11] *  0.47 [0.31, 0.60]
#>  synthesis      plan 0.02 0.14    0.12 [0.07, 0.16] * 5.91 [2.98, 13.28]
#>    discuss     adapt 0.12 0.02 -0.10 [-0.11, -0.09] *  0.20 [0.16, 0.22]
#>  consensus   discuss 0.14 0.23    0.10 [0.08, 0.12] *  1.70 [1.54, 1.91]
#> 
```
