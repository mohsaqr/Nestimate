# Simulate sequences from a transition regression

Draws new sequences from the fitted model. Every simulated sequence
keeps the first state, the length and the covariate values of an
observed sequence; each following state is drawn from the fitted
probabilities of the state the simulated sequence is in, at the
covariates of that step. The result is what the model says the data
would look like, for comparing simulated with observed sequences and for
simulation studies.

## Usage

``` r
# S3 method for class 'net_transition_regression'
simulate(object, nsim = 1, seed = NULL, ...)

# S3 method for class 'net_transition_mixed'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- object:

  A `net_transition_regression` from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
  or a `net_transition_mixed` (`mixed = TRUE`). For a mixed fit every
  copy draws new random intercepts for every actor, unit and next state
  from their fitted normal distributions (as
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) does for an lme4
  model by default), so the copies vary between actors as the model
  says. A covariate split by `within_between`, in either fit, is split
  for the state a simulated sequence is in: its between part is the
  actor's mean over its departures from that state, and a sequence stops
  in a state its actor never left in the data. The table must have the
  `position` column of
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md).

- nsim:

  Integer. Number of simulated copies of the data. Default `1`.

- seed:

  `NULL` (default) or an integer passed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html); the session's
  random state is restored afterwards.

- ...:

  Unused.

## Value

A data frame with one row per simulated transition: `sim` (the copy),
`sequence` and `position` (as in the fit), the actor column, `from`,
`to` and the model's covariates. The attribute `seed` holds the random
state the draws started from.

## Details

A sequence stops early when it reaches a state the model cannot leave: a
state that was never left in the data, or a level of a categorical
covariate that never occurred among the departures from that state. Its
remaining steps are not returned. Where a sequence of the data has a
gap, because a state is missing or its transition was left out, the
simulated sequence starts again from the observed state after the gap.

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = "progress", actor = "Group")
drawn <- simulate(fit, nsim = 2, seed = 1)
head(drawn)
#>   sim sequence position Group      from        to  progress
#> 1   1        1        1     1  cohesion consensus 0.1428571
#> 2   1        1        2     1 consensus   discuss 0.2857143
#> 3   1        1        3     1   discuss   discuss 0.4285714
#> 4   1        1        4     1   discuss synthesis 0.5714286
#> 5   1        1        5     1 synthesis     adapt 0.7142857
#> 6   1        1        6     1     adapt   emotion 0.8571429
```
