# Transition probabilities along a numeric covariate

`transition_curve()` computes the predicted probability of every
observed transition across several values of a numeric covariate. Other
covariates stay at their observed values. Percentile intervals come from
the same cluster bootstrap used by
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md).

## Usage

``` r
transition_curve(x, term, at = NULL, iter = 200, level = 0.95, cores = 1L)

# S3 method for class 'net_transition_curve'
print(x, digits = 2L, ...)

# S3 method for class 'net_transition_curve'
summary(object, ...)

# S3 method for class 'summary.net_transition_curve'
print(x, digits = 2L, ...)

# S3 method for class 'net_transition_curve'
plot(
  x,
  top_n = 4,
  type = c("lines", "panels", "composition"),
  from = NULL,
  ...
)
```

## Arguments

- x:

  A fitted regression model from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  also one fitted with `mixed = TRUE`. For a mixed model, intervals come
  from draws of the fixed effects without refitting, and `cores` is not
  used. For [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), pass a curve
  object, or its summary for
  [`print()`](https://rdrr.io/r/base/print.html).

- term:

  A single character string naming a numeric covariate in the model.

- at:

  A numeric vector of covariate values at which to predict
  probabilities, or `NULL` by default. When `NULL`, the function uses
  rounded values from [`pretty()`](https://rdrr.io/r/base/pretty.html)
  within the observed range of `term`.

- iter:

  The number of bootstrap resamples, defaulting to `200` (at least `2`).
  More resamples make the interval endpoints more stable across runs,
  not narrower.

- level:

  The confidence level for the intervals, defaulting to `0.95`.

- cores:

  The number of CPU cores used for the bootstrap, defaulting to `1L`.
  With more than one core, each core uses its own L'Ecuyer-CMRG stream
  seeded from the session state, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) reproduces results
  for the same `cores` count. The session's generator is restored
  afterwards. Parallel execution uses forked processes, which are
  unavailable on Windows.

- digits:

  The number of decimal places shown by the
  [`print()`](https://rdrr.io/r/base/print.html) methods, defaulting to
  `2L`.

- ...:

  Ignored.

- object:

  A curve object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- top_n:

  The number of largest-changing transitions shown by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), defaulting
  to `4`.

- type:

  The plot layout for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `"lines"`
  (default) puts selected transitions in one panel; `"panels"` gives
  each transition its own panel and scale, coloured blue and solid when
  the change rises, red and dashed when it falls, and grey and dotted
  when the interval includes zero; `"composition"` shows stacked areas
  summing to one for each origin state in `from`.

- from:

  Origin states to draw when `type = "composition"`, one panel per
  state. The default `NULL` selects the origin states of the `top_n`
  transitions with the largest changes, and an unknown state name is
  rejected.

## Value

`transition_curve()` returns a data frame of curve estimates with one
row per observed transition and covariate value:

- `from`: Origin state of the transition.

- `to`: Destination state of the transition.

- `term`: Name of the covariate evaluated.

- `value`: Covariate value in `at`.

- `probability`: Predicted transition probability.

- `lower`: Lower percentile interval bound for `probability`.

- `upper`: Upper percentile interval bound for `probability`.

[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
of transition changes sorted by magnitude, with one row per transition:

- `term`: Name of the covariate evaluated.

- `from`: Origin state of the transition.

- `to`: Destination state of the transition.

- `start`: Predicted probability at the smallest value in `at`.

- `end`: Predicted probability at the largest value in `at`.

- `change`: Difference `end - start`.

- `lower`: Lower percentile interval bound for `change`.

- `upper`: Upper percentile interval bound for `change`.

- `excludes_zero`: Whether the interval for `change` excludes zero. It
  is `FALSE` when there is no interval.

The [`print()`](https://rdrr.io/r/base/print.html) method for
[`summary()`](https://rdrr.io/r/base/summary.html) formats each change
with its interval to `digits` decimals.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` object: one line per transition distinguished by colour, line
type, and point shape for `"lines"`; one panel per transition for
`"panels"`; or one stacked-area panel per origin state for
`"composition"`, keeping individual colours for the seven most probable
destinations and grouping the rest as `"other"`.

## Details

A **transition curve** tracks how a fitted model's predicted transition
probability shifts as one numeric covariate moves across its observed
range. Each covariate enters the logit linearly, so the curve is a
smooth trend. It shows the overall shift and uncertainty across the
range rather than a sharp bend at one point.

### Bootstrap and missing estimates

For a standard regression fit, the bootstrap resamples units and refits
the model to build percentile intervals for both the curve and the net
change from the smallest to the largest value in `at`. An origin state
whose refit does not converge is left out of that draw, and an origin
state whose transitions all come from one actor has no intervals.
Transitions that never occur in the data are omitted from the output.
When `term` has only one value among the transitions from a state, their
change has no interval.

## See also

[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = "progress", actor = "Group")
set.seed(1)
curve <- transition_curve(fit, term = "progress", iter = 20)
summary(curve)
#> Change along progress from 0.2 to 1
#>   78 transitions, 8 with an interval of the change that excludes zero
#>   change [95% interval]; * the interval excludes zero
#> 
#>        from         to progress 0.2 progress 1                 change
#>       adapt   cohesion         0.25       0.30   0.05 [-0.09, 0.12]  
#>     monitor   cohesion         0.04       0.08   0.04 [-0.01, 0.06]  
#>       adapt    emotion         0.13       0.10  -0.04 [-0.11, 0.05]  
#>    cohesion    emotion         0.10       0.14   0.03 [-0.01, 0.06]  
#>    cohesion  consensus         0.51       0.48  -0.03 [-0.11, 0.02]  
#>    cohesion    discuss         0.05       0.08   0.03 [-0.01, 0.07]  
#>   synthesis  consensus         0.45       0.48   0.03 [-0.09, 0.12]  
#>       adapt    monitor         0.05       0.02  -0.03 [-0.06, 0.01]  
#>   consensus       plan         0.41       0.38 -0.02 [-0.05, -0.00] *
#>     discuss  consensus         0.33       0.31  -0.02 [-0.06, 0.01]  
#>    cohesion   cohesion         0.04       0.01 -0.02 [-0.04, -0.00] *
#>   synthesis    emotion         0.06       0.08   0.02 [-0.03, 0.07]  
#>        plan       plan         0.36       0.39   0.02 [-0.01, 0.04]  
#>  coregulate    monitor         0.10       0.07 -0.02 [-0.05, -0.00] *
#>   synthesis      adapt         0.24       0.22  -0.02 [-0.09, 0.07]  
#>     discuss  synthesis         0.13       0.15   0.02 [-0.01, 0.05]  
#>   consensus    monitor         0.04       0.06    0.02 [0.01, 0.04] *
#>       adapt    discuss         0.05       0.07   0.02 [-0.03, 0.09]  
#>       adapt  consensus         0.48       0.46  -0.02 [-0.17, 0.10]  
#>     discuss    discuss         0.19       0.21   0.02 [-0.00, 0.05]  
#>  coregulate   cohesion         0.05       0.03  -0.02 [-0.05, 0.00]  
#>     emotion   cohesion         0.33       0.31  -0.02 [-0.06, 0.02]  
#>     monitor    discuss         0.38       0.36  -0.02 [-0.07, 0.05]  
#>     emotion    emotion         0.07       0.09   0.02 [-0.01, 0.03]  
#>        plan  consensus         0.30       0.28  -0.02 [-0.05, 0.02]  
#>   synthesis   cohesion         0.04       0.02  -0.02 [-0.04, 0.02]  
#>       adapt       plan         0.01       0.03    0.02 [0.01, 0.04] *
#>  coregulate    emotion         0.16       0.18   0.02 [-0.05, 0.05]  
#>   consensus  consensus         0.09       0.07  -0.02 [-0.05, 0.00]  
#>   synthesis coregulate         0.05       0.04  -0.01 [-0.04, 0.07]  
#>     monitor coregulate         0.06       0.05  -0.01 [-0.05, 0.00]  
#>     emotion  consensus         0.33       0.31  -0.01 [-0.04, 0.03]  
#>     discuss      adapt         0.08       0.06 -0.01 [-0.03, -0.00] *
#>    cohesion coregulate         0.11       0.13   0.01 [-0.01, 0.04]  
#>  coregulate       plan         0.23       0.25   0.01 [-0.04, 0.05]  
#>   consensus    emotion         0.07       0.08   0.01 [-0.00, 0.02]  
#>     monitor  consensus         0.16       0.15  -0.01 [-0.05, 0.04]  
#>     monitor    emotion         0.09       0.10   0.01 [-0.03, 0.02]  
#>    cohesion    monitor         0.04       0.03  -0.01 [-0.02, 0.01]  
#>     monitor  synthesis         0.01       0.02   0.01 [-0.00, 0.03]  
#>    cohesion       plan         0.14       0.13  -0.01 [-0.06, 0.03]  
#>     monitor      adapt         0.02       0.01  -0.01 [-0.02, 0.00]  
#>     discuss   cohesion         0.05       0.04  -0.01 [-0.03, 0.01]  
#>        plan   cohesion         0.03       0.02  -0.01 [-0.02, 0.00]  
#>   synthesis    monitor         0.02       0.01  -0.01 [-0.03, 0.00]  
#>        plan    emotion         0.14       0.15   0.01 [-0.02, 0.04]  
#>     emotion    discuss         0.10       0.11   0.01 [-0.02, 0.03]  
#>  coregulate    discuss         0.27       0.28   0.01 [-0.03, 0.05]  
#>       adapt coregulate         0.03       0.02  -0.01 [-0.03, 0.03]  
#>        plan    discuss         0.07       0.06  -0.01 [-0.02, 0.02]  
#>     discuss    monitor         0.03       0.02  -0.01 [-0.01, 0.01]  
#>     discuss    emotion         0.10       0.11   0.01 [-0.02, 0.02]  
#>     emotion       plan         0.10       0.10   0.01 [-0.01, 0.02]  
#>     emotion coregulate         0.04       0.03  -0.01 [-0.02, 0.02]  
#>     emotion  synthesis         0.00       0.01    0.01 [0.00, 0.01] *
#>     monitor       plan         0.22       0.21  -0.01 [-0.06, 0.06]  
#>  coregulate coregulate         0.02       0.03   0.00 [-0.01, 0.02]  
#>   synthesis    discuss         0.06       0.07   0.00 [-0.04, 0.07]  
#>     discuss       plan         0.01       0.01   0.00 [-0.00, 0.02]  
#>        plan    monitor         0.07       0.08   0.00 [-0.01, 0.02]  
#>   consensus coregulate         0.19       0.19   0.00 [-0.02, 0.03]  
#>   consensus  synthesis         0.01       0.01   0.00 [-0.00, 0.01]  
#>        plan  synthesis         0.00       0.00 -0.00 [-0.00, -0.00] *
#>   consensus   cohesion         0.01       0.02   0.00 [-0.00, 0.02]  
#>   synthesis       plan         0.07       0.08   0.00 [-0.04, 0.05]  
#>   consensus    discuss         0.19       0.19  -0.00 [-0.02, 0.01]  
#>   consensus      adapt         0.00       0.01   0.00 [-0.00, 0.00]  
#>     discuss coregulate         0.08       0.08   0.00 [-0.02, 0.03]  
#>     emotion      adapt         0.00       0.00   0.00 [-0.00, 0.01]  
#>    cohesion      adapt         0.00       0.00  -0.00 [-0.01, 0.00]  
#>  coregulate      adapt         0.02       0.02  -0.00 [-0.02, 0.01]  
#>  coregulate  consensus         0.13       0.13   0.00 [-0.04, 0.05]  
#>  coregulate  synthesis         0.02       0.02   0.00 [-0.02, 0.01]  
#>     monitor    monitor         0.02       0.02   0.00 [-0.01, 0.02]  
#>        plan coregulate         0.02       0.02  -0.00 [-0.01, 0.01]  
#>    cohesion  synthesis         0.00       0.00   0.00 [-0.00, 0.01]  
#>        plan      adapt         0.00       0.00   0.00 [-0.00, 0.00]  
#>     emotion    monitor         0.04       0.04   0.00 [-0.02, 0.01]  
```
